//! R's `pbeta()` (R 4.6.1, `src/nmath/pbeta.c`): the incomplete beta ratio `I_x(a, b)` by
//! Didonato and Morris's ACM TOMS 708, `bratio`, as R carries it in `src/nmath/toms708.c`
//! (with R's additions: `log_p`, and care for very large `a` and `b`).
//!
//! Every function of `toms708.c` is ported line by line, in R's order of operations, with its
//! own helpers (`alnrel`, `rexpm1`, `gam1`, `gamln1`, `algdiv`, `bcorr`, `erf__`, `erfc1`,
//! `psi`, ...), not R's general ones: R's comment at the top of the file asks for exactly that.
//! The C library's `exp`, `log`, `log1p`, `expm1`, `pow`, `sin` and `cos` are Rust's, which
//! call the platform's maths library. R's warnings (`MATHLIB_WARNING`) are not reproduced;
//! the error codes are returned.

#![allow(
    clippy::excessive_precision, // R's coefficients, digit for digit
    clippy::float_cmp,           // as in R's C
    clippy::many_single_char_names,
    clippy::too_many_arguments,
    clippy::too_many_lines,
    clippy::cast_possible_truncation, // C's (int) casts, of values well within range
    clippy::neg_cmp_op_on_partial_ord, // C's do-while loops, which stop on NaN
    clippy::assign_op_pattern,        // `a = b * a` is not `a *= b` when b is a product
)]

use crate::rnum::CMath;
use std::f64::consts::LN_2;

/// `M_LN_SQRT_2PI`: log(sqrt(2 pi)).
const M_LN_SQRT_2PI: f64 = 0.918_938_533_204_672_741_780_329_736_406;
/// `M_SQRT_PI`: sqrt(pi).
const M_SQRT_PI: f64 = 1.772_453_850_905_516_027_298_167_483_341;
/// `DBL_MIN`.
const DBL_MIN: f64 = f64::MIN_POSITIVE;

/// C's `min(a, b)` macro of `toms708.c`: `(a < b) ? a : b`.
fn min(a: f64, b: f64) -> f64 {
    if a < b { a } else { b }
}

/// C's `max(a, b)` macro of `toms708.c`: `(a > b) ? a : b`.
fn max(a: f64, b: f64) -> f64 {
    if a > b { a } else { b }
}

/// C's `ldexp(x, e)` for the small exponents `toms708.c` uses: `x * 2^e`, which rounds as
/// `ldexp` does (once, and only when the result is subnormal).
fn ldexp(x: f64, e: i32) -> f64 {
    x * 2f64.powi(e)
}

/// `R_D__0` and `R_D__1`: 0 and 1, or their logarithms.
fn d0(log_p: bool) -> f64 {
    if log_p { f64::NEG_INFINITY } else { 0.0 }
}

fn d1(log_p: bool) -> f64 {
    if log_p { 0.0 } else { 1.0 }
}

/// `toms708.c`'s own `R_Log1_Exp(x)`: `log(1 - exp(x))`, through its `rexpm1`.
fn r_log1_exp(x: f64) -> f64 {
    if x > -LN_2 {
        (-rexpm1(x)).c_log()
    } else {
        (-x.c_exp()).c_log1p()
    }
}

/// R's `pbeta(x, a, b, lower.tail, log.p)` (`pbeta.c`): NaN if any argument is NaN (R returns
/// `x + a + b`, so NA stays NA), NaN for a negative `a` or `b` (R warns).
pub fn pbeta(x: f64, a: f64, b: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x.is_nan() || a.is_nan() || b.is_nan() {
        return x + a + b;
    }
    if a < 0.0 || b < 0.0 {
        return f64::NAN;
    }
    pbeta_raw(x, a, b, lower_tail, log_p)
}

/// R's `pbeta_raw` (`pbeta.c`): the limit cases of `a` and `b` (0 or infinite: point masses),
/// then [`bratio`].
pub(crate) fn pbeta_raw(x: f64, a: f64, b: f64, lower_tail: bool, log_p: bool) -> f64 {
    // R_DT_0 and R_DT_1
    let dt_0 = if lower_tail { d0(log_p) } else { d1(log_p) };
    let dt_1 = if lower_tail { d1(log_p) } else { d0(log_p) };
    if x >= 1.0 {
        return dt_1;
    }
    if a == 0.0 || b == 0.0 || !a.is_finite() || !b.is_finite() {
        if a == 0.0 && b == 0.0 {
            return if log_p { -LN_2 } else { 0.5 };
        }
        if a == 0.0 || a / b == 0.0 {
            return dt_1;
        }
        if b == 0.0 || b / a == 0.0 {
            return dt_0;
        }
        // a = b = Inf: point mass 1 at 1/2
        return if x < 0.5 { dt_0 } else { dt_1 };
    }
    if x <= 0.0 {
        return dt_0;
    }
    let x1 = 0.5 - x + 0.5;
    // ierr in {10, 14}: bgrat()'s error codes 1 and 4, which R warns about in bgrat(); R warns
    // here for the other codes. Rust does not warn.
    let (w, wc, _ierr) = bratio(a, b, x, x1, log_p);
    if lower_tail { w } else { wc }
}

/// Where `bratio` goes next: its `goto` labels.
enum Step {
    WBpser,
    W1Bpser,
    Bfrac,
    L140,
    EndFromW,
    EndFromW1,
    EndFromW1Log,
    End,
}

/// TOMS 708's `bratio(a, b, x, y, &w, &w1, &ierr, log_p)`: `w = I_x(a, b)` and
/// `w1 = 1 - I_x(a, b)` (or their logarithms), with `y = 1 - x`, and the error code `ierr`
/// (0 when there is none; 1 to 9 for invalid input, with `w = w1 = R_D__0`; 10 plus `bgrat`'s
/// code).
pub(crate) fn bratio(a: f64, b: f64, x: f64, y: f64, log_p: bool) -> (f64, f64, i32) {
    // eps = 2 * Rf_d1mach(3) == DBL_EPSILON, set to 1e-15 below
    let mut eps = f64::EPSILON;
    let mut w = d0(log_p);
    let mut w1 = d0(log_p);

    if x.is_nan() || y.is_nan() || a.is_nan() || b.is_nan() {
        return (w, w1, 9);
    }
    if a < 0.0 || b < 0.0 {
        return (w, w1, 1);
    }
    if a == 0.0 && b == 0.0 {
        return (w, w1, 2);
    }
    if !(0.0..=1.0).contains(&x) {
        return (w, w1, 3);
    }
    if !(0.0..=1.0).contains(&y) {
        return (w, w1, 4);
    }
    // check that  'y == 1 - x' :
    let z = x + y - 0.5 - 0.5;
    if z.abs() > eps * 3.0 {
        return (w, w1, 5);
    }

    let mut ierr = 0;
    if x == 0.0 {
        // L200
        if a == 0.0 {
            return (w, w1, 6);
        }
        return (d0(log_p), d1(log_p), 0); // L201
    }
    if y == 0.0 {
        // L210
        if b == 0.0 {
            return (w, w1, 7);
        }
        return (d1(log_p), d0(log_p), 0); // L211
    }
    if a == 0.0 {
        return (d1(log_p), d0(log_p), 0); // L211
    }
    if b == 0.0 {
        return (d0(log_p), d1(log_p), 0); // L201
    }

    eps = max(eps, 1e-15);
    let a_lt_b = a < b;
    if (if a_lt_b { b } else { a }) < eps * 0.001 {
        // procedure for a and b < 0.001 * eps: w = a/(a+b) and w1 = b/(a+b)
        if log_p {
            if a_lt_b {
                w = (-a / (a + b)).c_log1p();
                w1 = (a / (a + b)).c_log();
            } else {
                w = (b / (a + b)).c_log();
                w1 = (-b / (a + b)).c_log1p();
            }
        } else {
            w = b / (a + b);
            w1 = a / (a + b);
        }
        return (w, w1, ierr);
    }

    let do_swap;
    let (mut a0, mut b0, x0, y0);
    let mut lambda = 0.0;
    let mut n: i32 = 0;
    let mut ierr1 = 0;
    let mut step;

    if min(a, b) <= 1.0 {
        // ------------------------ a <= 1  or  b <= 1 ----
        do_swap = x > 0.5;
        if do_swap {
            (a0, x0, b0, y0) = (b, y, a, x); // SET_0_swap
        } else {
            (a0, x0, b0, y0) = (a, x, b, y); // SET_0_noswap
        }
        // now have  x0 <= 1/2 <= y0  (still  x0+y0 == 1)

        if b0 < min(eps, eps * a0) {
            // L80:
            w = fpser(a0, b0, x0, eps, log_p);
            w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
            step = Step::End;
        } else if a0 < min(eps, eps * b0) && b0 * x0 <= 1.0 {
            // L90:
            w1 = apser(a0, b0, x0, eps);
            step = Step::EndFromW1;
        } else {
            let mut did_bup = false;
            // Some(goto): a goto out of the if-else below; None: on to L130 (bup), or L131
            let mut jump: Option<Step> = None;
            let mut to_l131 = false;
            if max(a0, b0) > 1.0 {
                // L20:  min(a,b) <= 1 < max(a,b)
                if b0 <= 1.0 {
                    jump = Some(Step::WBpser);
                } else if x0 >= 0.29 {
                    // was 0.3, PR#13786
                    jump = Some(Step::W1Bpser);
                } else if x0 < 0.1 && (x0 * b0).c_pow(a0) <= 0.7 {
                    jump = Some(Step::WBpser);
                } else if b0 > 15.0 {
                    w1 = 0.0;
                    to_l131 = true;
                }
            } else {
                //  a, b <= 1
                if a0 >= min(0.2, b0) || x0.c_pow(a0) <= 0.9 {
                    jump = Some(Step::WBpser);
                } else if x0 >= 0.3 {
                    jump = Some(Step::W1Bpser);
                }
            }
            if let Some(s) = jump {
                step = s;
            } else {
                if !to_l131 {
                    n = 20; // goto L130
                    w1 = bup(b0, a0, y0, x0, n, eps, false);
                    did_bup = true;
                    b0 += f64::from(n);
                }
                // L131:
                bgrat(b0, a0, y0, x0, &mut w1, 15.0 * eps, &mut ierr1, false);
                if w1 == 0.0 || (0.0 < w1 && w1 < DBL_MIN) {
                    // w1=0 or very close: "almost surely" from underflow, try more
                    if did_bup {
                        // re-do that part on log scale:
                        w1 = bup(b0 - f64::from(n), a0, y0, x0, n, eps, true);
                    } else {
                        w1 = f64::NEG_INFINITY; // = 0 on log-scale
                    }
                    bgrat(b0, a0, y0, x0, &mut w1, 15.0 * eps, &mut ierr1, true);
                    if ierr1 != 0 {
                        ierr = 10 + ierr1;
                    }
                    step = Step::EndFromW1Log;
                } else {
                    if ierr1 != 0 {
                        ierr = 10 + ierr1;
                    }
                    // (R warns if w1 < 0)
                    step = Step::EndFromW1;
                }
            }
        }
    } else {
        // L30: -------------------- both  a, b > 1  {a0 > 1  &  b0 > 1} ---
        // lambda := a y - b x  =  (a + b)y - b  =  a - (a+b)x    {using x + y == 1}
        lambda = if (a + b).is_finite() {
            if a > b {
                (a + b) * y - b
            } else {
                a - (a + b) * x
            }
        } else {
            a * y - b * x
        };
        do_swap = lambda < 0.0;
        if do_swap {
            lambda = -lambda;
            (a0, x0, b0, y0) = (b, y, a, x); // SET_0_swap
        } else {
            (a0, x0, b0, y0) = (a, x, b, y); // SET_0_noswap
        }

        if b0 < 40.0 {
            step = if b0 * x0 <= 0.7 || (log_p && lambda > 650.0) {
                Step::WBpser
            } else {
                Step::L140
            };
        } else if a0 > b0 {
            // ----  a0 > b0 >= 40  ----
            step = if b0 <= 100.0 || lambda > b0 * 0.03 {
                Step::Bfrac
            } else {
                Step::End // basym, below
            };
        } else if a0 <= 100.0 || lambda > a0 * 0.03 {
            step = Step::Bfrac;
        } else {
            step = Step::End; // basym, below
        }
        if matches!(step, Step::End) {
            // else if none of the above    L180:
            w = basym(a0, b0, lambda, eps * 100.0, log_p);
            w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
        }
    }

    // EVALUATION OF THE APPROPRIATE ALGORITHM, and TERMINATION OF THE PROCEDURE
    loop {
        match step {
            Step::WBpser => {
                // was L100
                w = bpser(a0, b0, x0, eps, log_p);
                w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
                step = Step::End;
            }
            Step::W1Bpser => {
                // was L110
                w1 = bpser(b0, a0, y0, eps, log_p);
                w = if log_p {
                    r_log1_exp(w1)
                } else {
                    0.5 - w1 + 0.5
                };
                step = Step::End;
            }
            Step::Bfrac => {
                w = bfrac(a0, b0, x0, y0, lambda, eps * 15.0, log_p);
                w1 = if log_p { r_log1_exp(w) } else { 0.5 - w + 0.5 };
                step = Step::End;
            }
            Step::L140 => {
                // b0 := fractional_part( b0 )  in (0, 1]
                n = b0 as i32;
                b0 -= f64::from(n);
                if b0 == 0.0 {
                    n -= 1;
                    b0 = 1.0;
                }
                w = bup(b0, a0, y0, x0, n, eps, false);
                if w < DBL_MIN && log_p {
                    // do not believe it; try bpser() :
                    b0 += f64::from(n);
                    step = Step::WBpser;
                    continue;
                }
                if x0 <= 0.7 {
                    w += bpser(a0, b0, x0, eps, false);
                    step = Step::EndFromW;
                    continue;
                }
                // L150:
                if a0 <= 15.0 {
                    n = 20;
                    w += bup(a0, b0, x0, y0, n, eps, false);
                    a0 += f64::from(n);
                }
                bgrat(a0, b0, x0, y0, &mut w, 15.0 * eps, &mut ierr1, false);
                if ierr1 != 0 {
                    ierr = 10 + ierr1;
                }
                step = Step::EndFromW;
            }
            Step::EndFromW => {
                if log_p {
                    w1 = (-w).c_log1p();
                    w = w.c_log();
                } else {
                    w1 = 0.5 - w + 0.5;
                }
                step = Step::End;
            }
            Step::EndFromW1 => {
                if log_p {
                    w = (-w1).c_log1p();
                    w1 = w1.c_log();
                } else {
                    w = 0.5 - w1 + 0.5;
                }
                step = Step::End;
            }
            Step::EndFromW1Log => {
                // w1 = log(w1) already; w = 1 - w1  ==> log(w) = log(1 - exp(w1))
                if log_p {
                    w = r_log1_exp(w1);
                } else {
                    w = -w1.c_expm1();
                    w1 = w1.c_exp();
                }
                step = Step::End;
            }
            Step::End => {
                if do_swap {
                    std::mem::swap(&mut w, &mut w1);
                }
                return (w, w1, ierr);
            }
        }
    }
}

/// `fpser`: `I_x(a, b)` for `b < min(eps, eps * a)` and `x <= 0.5`.
fn fpser(a: f64, b: f64, x: f64, eps: f64, log_p: bool) -> f64 {
    let mut ans;
    // SET  ans := x^a :
    if log_p {
        ans = a * x.c_log();
    } else if a > eps * 0.001 {
        let t = a * x.c_log();
        if t < exparg(1) {
            // exp(t) would underflow
            return 0.0;
        }
        ans = t.c_exp();
    } else {
        ans = 1.0;
    }

    // NOTE THAT 1/B(A,B) = B
    if log_p {
        ans += b.c_log() - a.c_log();
    } else {
        ans *= b / a;
    }

    let tol = eps / a;
    let mut an = a + 1.0;
    let mut t = x;
    let mut s = t / an;
    loop {
        an += 1.0;
        t *= x;
        let c = t / an;
        s += c;
        if !(c.abs() > tol) {
            break;
        }
    }

    if log_p {
        ans += (a * s).c_log1p();
    } else {
        ans *= a * s + 1.0;
    }
    ans
}

/// `apser`: `I_{1-x}(b, a)` for `a <= min(eps, eps * b)`, `b x <= 1` and `x <= 0.5`.
fn apser(a: f64, b: f64, x: f64, eps: f64) -> f64 {
    const G: f64 = 0.577_215_664_901_533;
    let bx = b * x;

    let mut t = x - bx;
    let c = if b * eps <= 0.02 {
        x.c_log() + psi(b) + G + t
    } else {
        // b > 2e13 : psi(b) ~= log(b)
        bx.c_log() + G + t
    };

    let tol = eps * 5.0 * c.abs();
    let mut j = 1.0;
    let mut s = 0.0;
    loop {
        j += 1.0;
        t *= x - bx / j;
        let aj = t / j;
        s += aj;
        if !(aj.abs() > tol) {
            break;
        }
    }
    -a * (c + s)
}

/// `bpser`: the power series of `I_x(a, b)` when `b <= 1` or `b x <= 0.7`.
fn bpser(a: f64, b: f64, x: f64, eps: f64, log_p: bool) -> f64 {
    if x == 0.0 {
        return d0(log_p);
    }
    // compute the factor  x^a/(a*Beta(a,b))
    let mut ans;
    let mut c;
    let a0 = min(a, b);
    if a0 >= 1.0 {
        //  ------	 1 <= a0 <= b0  ------
        let z = a * x.c_log() - betaln(a, b);
        ans = if log_p { z - a.c_log() } else { z.c_exp() / a };
    } else {
        let mut b0 = max(a, b);
        if b0 < 8.0 {
            if b0 <= 1.0 {
                //	------  a0 < 1  and  a0 <= b0 <= 1  ------
                if log_p {
                    ans = a * x.c_log();
                } else {
                    ans = x.c_pow(a);
                    if ans == 0.0 {
                        // once underflow, always underflow ..
                        return ans;
                    }
                }
                let apb = a + b;
                let z = if apb > 1.0 {
                    let u = a + b - 1.0;
                    (gam1(u) + 1.0) / apb
                } else {
                    gam1(apb) + 1.0
                };
                c = (gam1(a) + 1.0) * (gam1(b) + 1.0) / z;

                if log_p {
                    ans += (c * (b / apb)).c_log();
                } else {
                    ans *= c * (b / apb);
                }
            } else {
                // 	------	a0 < 1 < b0 < 8	 ------
                let mut u = gamln1(a0);
                let m = (b0 - 1.0) as i32;
                if m >= 1 {
                    c = 1.0;
                    for _ in 1..=m {
                        b0 += -1.0;
                        c *= b0 / (a0 + b0);
                    }
                    u += c.c_log();
                }

                let z = a * x.c_log() - u;
                b0 += -1.0; // => b0 in (0, 7)
                let apb = a0 + b0;
                let t = if apb > 1.0 {
                    u = a0 + b0 - 1.0;
                    (gam1(u) + 1.0) / apb
                } else {
                    gam1(apb) + 1.0
                };

                if log_p {
                    ans = z + (a0 / a).c_log() + gam1(b0).c_log1p() - t.c_log();
                } else {
                    ans = z.c_exp() * (a0 / a) * (gam1(b0) + 1.0) / t;
                }
            }
        } else {
            // 		------  a0 < 1 < 8 <= b0  ------
            let u = gamln1(a0) + algdiv(a0, b0);
            let z = a * x.c_log() - u;

            if log_p {
                ans = z + (a0 / a).c_log();
            } else {
                ans = a0 / a * z.c_exp();
            }
        }
    }
    if ans == d0(log_p) || (!log_p && a <= eps * 0.1) {
        return ans;
    }

    // COMPUTE THE SERIES
    let tol = eps / a;
    let mut n = 0.0;
    let mut sum = 0.0;
    let mut w;
    c = 1.0;
    loop {
        // sum is alternating as long as n < b (<==> 1 - b/n < 0)
        n += 1.0;
        c *= (0.5 - b / n + 0.5) * x;
        w = c / (a + n);
        sum += w;
        if !(n < 1e7 && w.abs() > tol) {
            break;
        }
    }
    // (R warns if the series did not converge, |w| > tol, and the result seems to matter)
    if log_p {
        if a * sum > -1.0 {
            ans += (a * sum).c_log1p();
        } else {
            // (R warns: underflow to -Inf)
            ans = f64::NEG_INFINITY;
        }
    } else if a * sum > -1.0 {
        ans *= a * sum + 1.0;
    } else {
        // underflow to
        ans = 0.0;
    }
    ans
}

/// `bup`: `I_x(a, b) - I_x(a + n, b)` for a positive integer `n`.
fn bup(a: f64, b: f64, x: f64, y: f64, n: i32, eps: f64, give_log: bool) -> f64 {
    let mut d;
    let mu;
    // Obtain the scaling factor exp(-mu) and exp(mu)*(x^a * y^b / beta(a,b))/a
    let apb = a + b;
    let ap1 = a + 1.0;
    if n > 1 && a >= 1.0 && apb >= ap1 * 1.1 {
        let mut m = exparg(1).abs() as i32;
        let k = exparg(0) as i32;
        if m > k {
            m = k;
        }
        mu = m;
        d = (-f64::from(mu)).c_exp(); // = exp(-709) = 1.216780751..e-308  nowadays
    } else {
        mu = 0;
        d = 1.0;
    }

    // L10:
    let mut ret_val = if give_log {
        brcmp1(mu, a, b, x, y, true) - a.c_log()
    } else {
        brcmp1(mu, a, b, x, y, false) / a
    };
    if n == 1 || (give_log && ret_val == f64::NEG_INFINITY) || (!give_log && ret_val == 0.0) {
        return ret_val;
    }

    let nm1 = n - 1;
    let mut w = d;

    // LET K BE THE INDEX OF THE MAXIMUM TERM
    let mut k = 0;
    if b > 1.0 {
        if y > 1e-4 {
            let r = (b - 1.0) * x / y - a;
            if r >= 1.0 {
                k = if r < f64::from(nm1) { r as i32 } else { nm1 };
            }
        } else {
            k = nm1;
        }

        // ADD THE INCREASING TERMS OF THE SERIES - if k > 0
        // L30:
        for i in 0..k {
            let l = f64::from(i);
            d *= (apb + l) / (ap1 + l) * x;
            w += d;
        }
    }

    // L40:     ADD THE REMAINING TERMS OF THE SERIES
    for i in k..nm1 {
        let l = f64::from(i);
        d *= (apb + l) / (ap1 + l) * x;
        w += d;
        if d <= eps * w {
            // relativ convergence (eps)
            break;
        }
    }

    // L50: TERMINATE THE PROCEDURE
    if give_log {
        ret_val += w.c_log();
    } else {
        ret_val *= w;
    }
    ret_val
}

/// `bfrac`: the continued fraction of `I_x(a, b)` for `a, b > 1`, with
/// `lambda = (a + b) y - b`.
fn bfrac(a: f64, b: f64, x: f64, y: f64, lambda: f64, eps: f64, log_p: bool) -> f64 {
    const BFRAC_MAXIT: f64 = 1000.0; // was 10000, but have never seen 1000 close to needed
    if !lambda.is_finite() {
        return f64::NAN;
    }
    let brc = brcomp(a, b, x, y, log_p);
    if brc.is_nan() {
        // (R warns)
        return f64::NAN;
    }
    if !log_p && brc == 0.0 {
        return 0.0;
    }

    let c = lambda + 1.0;
    let c0 = b / a;
    let c1 = 1.0 / a + 1.0;
    let yp1 = y + 1.0;
    let mut n = 0.0;
    let mut p = 1.0;
    let mut s = a + 1.0;
    let mut an = 0.0;
    let mut bn = 1.0;
    let mut anp1 = 1.0;
    let mut bnp1 = c / c1;
    let mut r = c1 / c;
    let mut r0;

    // CONTINUED FRACTION CALCULATION
    loop {
        n += 1.0;
        let mut w = n * x * (b - n); // overflows when b is almost DBL_MAX !
        let rescale = !w.is_finite();
        // rescale w  <==> rescaled (alpha, beta) with same factor
        if rescale {
            w = n * x * ldexp(b - n, -20);
        }
        let mut t = n / a;
        let mut e = a / s;
        let alpha = p * (p + c0) * e * e * (w * x);
        e = (t + 1.0) / (c1 + t + t);
        let beta = w / s
            + if rescale {
                ldexp(n + e * (c + n * yp1), -20)
            } else {
                n + e * (c + n * yp1)
            };
        p = t + 1.0;
        s += 2.0;

        // update an, bn, anp1, and bnp1
        t = alpha * an + beta * anp1;
        an = anp1;
        anp1 = t;
        t = alpha * bn + beta * bnp1;
        bn = bnp1;
        bnp1 = t;

        r0 = r;
        r = anp1 / bnp1;
        if (r - r0).abs() <= eps * r {
            break;
        }

        // rescale an, bn, anp1, and bnp1
        an /= bnp1;
        bn /= bnp1;
        anp1 = r;
        bnp1 = 1.0;
        if n >= BFRAC_MAXIT {
            // arbitrary; (R warns if it did not converge)
            break;
        }
    }
    if log_p { brc + r.c_log() } else { brc * r }
}

/// `brcomp`: `x^a y^b / Beta(a, b)`.
fn brcomp(a: f64, b: f64, x: f64, y: f64, log_p: bool) -> f64 {
    // const__ == 1/sqrt(2*pi)
    const CONST: f64 = 0.398_942_280_401_433;
    if x == 0.0 || y == 0.0 {
        return d0(log_p);
    }
    let a0 = min(a, b);
    if a0 < 8.0 {
        let (lnx, lny);
        if x <= 0.375 {
            lnx = x.c_log();
            lny = alnrel(-x);
        } else if y > 0.375 {
            lnx = x.c_log();
            lny = y.c_log();
        } else {
            lnx = alnrel(-y);
            lny = y.c_log();
        }

        let mut z = a * lnx + b * lny;
        if a0 >= 1.0 {
            z -= betaln(a, b);
            return if log_p { z } else { z.c_exp() }; // R_D_exp(z)
        }
        // PROCEDURE FOR a < 1 OR b < 1
        let mut b0 = max(a, b);
        if b0 >= 8.0 {
            // L80:
            let u = gamln1(a0) + algdiv(a0, b0);
            return if log_p {
                a0.c_log() + (z - u)
            } else {
                a0 * (z - u).c_exp()
            };
        }
        if b0 <= 1.0 {
            // algorithm for max(a,b) = b0 <= 1
            let e_z = if log_p { z } else { z.c_exp() }; // R_D_exp(z)
            if !log_p && e_z == 0.0 {
                // exp() underflow
                return 0.0;
            }

            let apb = a + b;
            z = if apb > 1.0 {
                (gam1(apb - 1.0) + 1.0) / apb
            } else {
                gam1(apb) + 1.0
            };
            let c = (gam1(a) + 1.0) * (gam1(b) + 1.0) / z;
            return if log_p {
                e_z + (a0 * c).c_log() - (a0 / b0).c_log1p()
            } else {
                e_z * (a0 * c) / (a0 / b0 + 1.0)
            };
        }

        // ALGORITHM FOR 1 < b0 < 8
        let mut u = gamln1(a0);
        let n = (b0 - 1.0) as i32;
        if n >= 1 {
            let mut c = 1.0;
            for _ in 1..=n {
                b0 += -1.0;
                c *= b0 / (a0 + b0);
            }
            u = c.c_log() + u;
        }
        z -= u;
        b0 += -1.0;
        let apb = a0 + b0;
        let t = if apb > 1.0 {
            u = a0 + b0 - 1.0;
            (gam1(u) + 1.0) / apb
        } else {
            gam1(apb) + 1.0
        };

        if log_p {
            a0.c_log() + z + gam1(b0).c_log1p() - t.c_log()
        } else {
            a0 * z.c_exp() * (gam1(b0) + 1.0) / t
        }
    } else {
        // PROCEDURE FOR a >= 8 AND b >= 8
        let apb = a + b;
        let lambda = if apb.is_finite() {
            if a <= b { a - apb * x } else { apb * y - b }
        } else {
            a * y - b * x
        };
        let (h, x0, y0);
        if a <= b {
            h = a / b;
            x0 = h / (h + 1.0);
            y0 = 1.0 / (h + 1.0);
        } else {
            h = b / a;
            x0 = 1.0 / (h + 1.0);
            y0 = h / (h + 1.0);
        }

        let mut e = -lambda / a;
        let u = if e.abs() > 0.6 {
            e - (x / x0).c_log()
        } else {
            rlog1(e)
        };

        e = lambda / b;
        let v = if e.abs() <= 0.6 {
            rlog1(e)
        } else {
            e - (y / y0).c_log()
        };

        let z = if log_p {
            -(a * u + b * v)
        } else {
            (-(a * u + b * v)).c_exp()
        };
        if log_p {
            -M_LN_SQRT_2PI + 0.5 * (b * x0).c_log() + z - bcorr(a, b)
        } else {
            CONST * (b * x0).sqrt() * z * (-bcorr(a, b)).c_exp()
        }
    }
}

/// `brcmp1`: `exp(mu) x^a y^b / Beta(a, b)`.
fn brcmp1(mu: i32, a: f64, b: f64, x: f64, y: f64, give_log: bool) -> f64 {
    // const__ == 1/sqrt(2*pi)
    const CONST: f64 = 0.398_942_280_401_433;
    let a0 = min(a, b);
    if a0 < 8.0 {
        let (lnx, lny);
        if x <= 0.375 {
            lnx = x.c_log();
            lny = alnrel(-x);
        } else if y > 0.375 {
            // L11:
            lnx = x.c_log();
            lny = y.c_log();
        } else {
            lnx = alnrel(-y);
            lny = y.c_log();
        }

        // L20:
        let mut z = a * lnx + b * lny;
        if a0 >= 1.0 {
            z -= betaln(a, b);
            return esum(mu, z, give_log);
        }
        // PROCEDURE FOR a < 1 OR b < 1
        // L30:
        let mut b0 = max(a, b);
        if b0 >= 8.0 {
            // L80:                  ALGORITHM FOR b0 >= 8
            let u = gamln1(a0) + algdiv(a0, b0);
            return if give_log {
                a0.c_log() + esum(mu, z - u, true)
            } else {
                a0 * esum(mu, z - u, false)
            };
        } else if b0 <= 1.0 {
            //                   a0 < 1, b0 <= 1
            let ans = esum(mu, z, give_log);
            if ans == (if give_log { f64::NEG_INFINITY } else { 0.0 }) {
                return ans;
            }

            let apb = a + b;
            let z = if apb > 1.0 {
                // L40:
                (gam1(apb - 1.0) + 1.0) / apb
            } else {
                gam1(apb) + 1.0
            };
            // L50:
            let c = if give_log {
                gam1(a).c_log1p() + gam1(b).c_log1p() - z.c_log()
            } else {
                (gam1(a) + 1.0) * (gam1(b) + 1.0) / z
            };
            return if give_log {
                ans + a0.c_log() + c - (a0 / b0).c_log1p()
            } else {
                ans * (a0 * c) / (a0 / b0 + 1.0)
            };
        }
        // else:               algorithm for	a0 < 1 < b0 < 8
        // L60:
        let mut u = gamln1(a0);
        let n = (b0 - 1.0) as i32; // have n <= 6
        if n >= 1 {
            let mut c = 1.0;
            for _ in 1..=n {
                b0 += -1.0;
                c *= b0 / (a0 + b0);
                // L61:
            }
            u += c.c_log();
        }
        // L70:
        z -= u;
        b0 += -1.0;
        let apb = a0 + b0;
        let t = if apb > 1.0 {
            // L71:
            (gam1(apb - 1.0) + 1.0) / apb
        } else {
            gam1(apb) + 1.0
        };
        // L72:
        if give_log {
            a0.c_log() + esum(mu, z, true) + gam1(b0).c_log1p() - t.c_log()
        } else {
            a0 * esum(mu, z, false) * (gam1(b0) + 1.0) / t
        }
    } else {
        // PROCEDURE FOR A >= 8 AND B >= 8
        // L100:
        let apb = a + b;
        let lambda = if apb.is_finite() {
            if a <= b { a - apb * x } else { apb * y - b }
        } else {
            a * y - b * x
        };
        let (h, x0, y0);
        if a > b {
            // L101:
            h = b / a;
            x0 = 1.0 / (h + 1.0); // => lx0 := log(x0) = 0 - log1p(h)
            y0 = h / (h + 1.0);
        } else {
            h = a / b;
            x0 = h / (h + 1.0); // => lx0 := log(x0) = - log1p(1/h)
            y0 = 1.0 / (h + 1.0);
        }
        let lx0 = -(b / a).c_log1p(); // in both cases

        // L110:
        let mut e = -lambda / a;
        let u = if e.abs() > 0.6 {
            // L111:
            e - (x / x0).c_log()
        } else {
            rlog1(e)
        };

        // L120:
        e = lambda / b;
        let v = if e.abs() > 0.6 {
            // L121:
            e - (y / y0).c_log()
        } else {
            rlog1(e)
        };

        // L130:
        let z = esum(mu, -(a * u + b * v), give_log);
        if give_log {
            CONST.c_log() + (b.c_log() + lx0) / 2.0 + z - bcorr(a, b)
        } else {
            CONST * (b * x0).sqrt() * z * (-bcorr(a, b)).c_exp()
        }
    }
}

/// `bgrat`: the asymptotic expansion of `I_x(a, b)` for `a >= 15` and `b <= 1`, added to `w`
/// (to `exp(w)` on the log scale, `log_w`). Sets `ierr` (0, or 1 to 4).
fn bgrat(a: f64, b: f64, x: f64, y: f64, w: &mut f64, eps: f64, ierr: &mut i32, log_w: bool) {
    const N_TERMS_BGRAT: usize = 30;
    let mut c = [0.0; N_TERMS_BGRAT];
    let mut d = [0.0; N_TERMS_BGRAT];
    let bm1 = b - 0.5 - 0.5;
    // nu = a + (b-1)/2 =: T, in (9.1) of Didonato & Morris(1992), p.362
    let nu = a + bm1 * 0.5;
    let lnx = if y > 0.375 { x.c_log() } else { alnrel(-y) };
    let z = -nu * lnx; // z =: u in (9.1) of D.&M.(1992)

    if b * z == 0.0 {
        // should not happen, but does, e.g., for pbeta(1e-320, 1e-5, 0.5) (R warns)
        // L_Error:    THE EXPANSION CANNOT BE COMPUTED
        *ierr = 1;
        return;
    }

    // COMPUTATION OF THE EXPANSION
    // r := exp(-z) * z^b / gamma(b), as its log, log_r
    let log_r = b.c_log() + gam1(b).c_log1p() + b * z.c_log() + nu * lnx;
    // u is 'factored out' from the expansion {and multiplied back, at the end}:
    let log_u = log_r - (algdiv(b, a) + b * nu.c_log()); // algdiv(b,a) = log(gamma(a)/gamma(a+b))
    let u = log_u.c_exp();

    if log_u == f64::NEG_INFINITY {
        // L_Error:    THE EXPANSION CANNOT BE COMPUTED
        *ierr = 2;
        return;
    }

    let u_0 = u == 0.0; // underflow --> do work with log(u) == log_u !
    // l := *w/u .. but with care: such that it also works when u underflows to 0:
    let l = if log_w {
        if *w == f64::NEG_INFINITY {
            0.0
        } else {
            (*w - log_u).c_exp()
        }
    } else if *w == 0.0 {
        0.0
    } else {
        (w.c_log() - log_u).c_exp()
    };

    let q_r = grat_r(b, z, log_r, eps); // = q/r of former grat1(b,z, r, &p, &q)
    let v = 0.25 / (nu * nu);
    let t2 = lnx * 0.25 * lnx;
    let mut j = q_r;
    let mut sum = j;
    let mut t = 1.0;
    let mut cn = 1.0;
    let mut n2 = 0.0;
    for n in 1..=N_TERMS_BGRAT {
        let bp2n = b + n2;
        j = (bp2n * (bp2n + 1.0) * j + (z + bp2n + 1.0) * t) * v;
        n2 += 2.0;
        t *= t2;
        cn /= n2 * (n2 + 1.0);
        let nm1 = n - 1;
        c[nm1] = cn;
        let mut s = 0.0;
        if n > 1 {
            #[allow(clippy::cast_precision_loss)] // n <= 30
            let mut coef = b - n as f64;
            for i in 1..=nm1 {
                s += coef * c[i - 1] * d[nm1 - i];
                coef += b;
            }
        }
        #[allow(clippy::cast_precision_loss)] // n <= 30
        let n_f = n as f64;
        d[nm1] = bm1 * cn + s / n_f;
        let dj = d[nm1] * j;
        sum += dj;
        if sum <= 0.0 {
            // L_Error:    THE EXPANSION CANNOT BE COMPUTED
            *ierr = 3;
            return;
        }
        if dj.abs() <= eps * (sum + l) {
            *ierr = 0;
            break;
        } else if n == N_TERMS_BGRAT {
            // e.g. from pbeta(..., 0.001, 1e200) (R warns)
            *ierr = 4;
        }
    }

    // ADD THE RESULTS TO W
    if log_w {
        // *w is in log space already:
        *w = logspace_add(*w, log_u + sum.c_log());
    } else {
        *w += if u_0 {
            (log_u + sum.c_log()).c_exp()
        } else {
            u * sum
        };
    }
}

/// R's `logspace_add(logx, logy)` (`pgamma.c`): `log(exp(logx) + exp(logy))`.
pub(crate) fn logspace_add(logx: f64, logy: f64) -> f64 {
    fmax2(logx, logy) + (-(logx - logy).abs()).c_exp().c_log1p()
}

/// R's `fmax2(x, y)` (`fmax2.c`): NaN if either is, else the larger.
fn fmax2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if x < y { y } else { x }
}

/// `grat_r(a, x, log_r, eps)`: `Q(a, x) / r`, the scaled complement of the incomplete gamma
/// ratio, with `r = exp(-x) x^a / Gamma(a) = exp(log_r)`, for `a <= 1`.
fn grat_r(a: f64, x: f64, log_r: f64, eps: f64) -> f64 {
    if a * x == 0.0 {
        // L130:
        if x <= a {
            // L100:
            (-log_r).c_exp()
        } else {
            // L110:
            0.0
        }
    } else if a == 0.5 {
        // e.g. when called from pt()
        // L120:
        if x < 0.25 {
            let p = erf__(x.sqrt());
            (0.5 - p + 0.5) * (-log_r).c_exp()
        } else {
            // 2013-02-27: improvement for "large" x: direct computation of q/r:
            let sx = x.sqrt();
            erfc1(1, sx) / sx * M_SQRT_PI
        }
    } else if x < 1.1 {
        // L10:  Taylor series for  P(a,x)/x^a
        let mut an = 3.0;
        let mut c = x;
        let mut sum = x / (a + 3.0);
        let tol = eps * 0.1 / (a + 1.0);
        loop {
            an += 1.0;
            c *= -(x / an);
            let t = c / (a + an);
            sum += t;
            if !(t.abs() > tol) {
                break;
            }
        }

        let j = a * x * ((sum / 6.0 - 0.5 / (a + 2.0)) * x + 1.0 / (a + 1.0));
        let z = a * x.c_log();
        let h = gam1(a);
        let g = h + 1.0;

        if (x >= 0.25 && (a < x / 2.59)) || (z > -0.13394) {
            // L40:
            let l = rexpm1(z);
            let q = ((l + 0.5 + 0.5) * j - l) * g - h;
            if q <= 0.0 {
                // L110:
                0.0
            } else {
                q * (-log_r).c_exp()
            }
        } else {
            let p = z.c_exp() * g * (0.5 - j + 0.5);
            // q/r =
            (0.5 - p + 0.5) * (-log_r).c_exp()
        }
    } else {
        // L50: ----  (x >= 1.1)  ---- Continued Fraction Expansion
        let mut a2n_1 = 1.0;
        let mut a2n = 1.0;
        let mut b2n_1 = x;
        let mut b2n = x + (1.0 - a);
        let mut c = 1.0;
        let mut am0;
        let mut an0;
        loop {
            a2n_1 = x * a2n + c * a2n_1;
            b2n_1 = x * b2n + c * b2n_1;
            am0 = a2n_1 / b2n_1;
            c += 1.0;
            let c_a = c - a;
            a2n = a2n_1 + c_a * a2n;
            b2n = b2n_1 + c_a * b2n;
            an0 = a2n / b2n;
            if !((an0 - am0).abs() >= eps * an0) {
                break;
            }
        }
        // q/r = (r * an0)/r =
        an0
    }
}

/// `basym`: the asymptotic expansion of `I_x(a, b)` for large `a` and `b`, with
/// `lambda = (a + b) y - b >= 0`.
fn basym(a: f64, b: f64, lambda: f64, eps: f64, log_p: bool) -> f64 {
    // NUM IS THE MAXIMUM VALUE THAT N CAN TAKE IN THE DO LOOP ... IT IS REQUIRED THAT NUM BE EVEN.
    const NUM_IT: usize = 20;
    // e0 == 2/sqrt(pi); e1 == 2^(-3/2); ln_e0 == ln(e0)
    #[allow(clippy::approx_constant)] // R's value, not the exact constant
    const E0: f64 = 1.128_379_167_095_51;
    const E1: f64 = 0.353_553_390_593_274;
    const LN_E0: f64 = 0.120_782_237_635_245;

    let mut a0 = [0.0; NUM_IT + 1];
    let mut b0 = [0.0; NUM_IT + 1];
    let mut c = [0.0; NUM_IT + 1];
    let mut d = [0.0; NUM_IT + 1];

    let f = a * rlog1(-lambda / a) + b * rlog1(lambda / b);
    let t;
    if log_p {
        t = -f;
    } else {
        t = (-f).c_exp();
        if t == 0.0 {
            return 0.0; // once underflow, always underflow ..
        }
    }
    let z0 = f.sqrt();
    let z = z0 / E1 * 0.5;
    let z2 = f + f;
    let (h, r0, r1, w0);

    if a < b {
        h = a / b;
        r0 = 1.0 / (h + 1.0);
        r1 = (b - a) / b;
        w0 = 1.0 / (a * (h + 1.0)).sqrt();
    } else {
        h = b / a;
        r0 = 1.0 / (h + 1.0);
        r1 = (b - a) / a;
        w0 = 1.0 / (b * (h + 1.0)).sqrt();
    }

    a0[0] = r1 * 0.666_666_666_666_666_63;
    c[0] = a0[0] * -0.5;
    d[0] = -c[0];
    let mut j0 = 0.5 / E0 * erfc1(1, z0);
    let mut j1 = E1;
    let mut sum = j0 + d[0] * w0 * j1;

    let mut s = 1.0;
    let h2 = h * h;
    let mut hn = 1.0;
    let mut w = w0;
    let mut znm1 = z;
    let mut zn = z2;
    let mut n = 2;
    while n <= NUM_IT {
        #[allow(clippy::cast_precision_loss)] // n <= 20
        let n_f = n as f64;
        hn *= h2;
        a0[n - 1] = r0 * 2.0 * (h * hn + 1.0) / (n_f + 2.0);
        let np1 = n + 1;
        s += hn;
        a0[np1 - 1] = r1 * 2.0 * s / (n_f + 3.0);

        for i in n..=np1 {
            #[allow(clippy::cast_precision_loss)] // i <= 21
            let i_f = i as f64;
            let r = (i_f + 1.0) * -0.5;
            b0[0] = r * a0[0];
            for m in 2..=i {
                let mut bsum = 0.0;
                for j in 1..m {
                    let mmj = m - j;
                    #[allow(clippy::cast_precision_loss)] // j, mmj <= 21
                    let (j_f, mmj_f) = (j as f64, mmj as f64);
                    bsum += (j_f * r - mmj_f) * a0[j - 1] * b0[mmj - 1];
                }
                #[allow(clippy::cast_precision_loss)] // m <= 21
                let m_f = m as f64;
                b0[m - 1] = r * a0[m - 1] + bsum / m_f;
            }
            c[i - 1] = b0[i - 1] / (i_f + 1.0);

            let mut dsum = 0.0;
            for j in 1..i {
                dsum += d[i - j - 1] * c[j - 1];
            }
            d[i - 1] = -(dsum + c[i - 1]);
        }

        j0 = E1 * znm1 + (n_f - 1.0) * j0;
        j1 = E1 * zn + n_f * j1;
        znm1 *= z2;
        zn *= z2;
        w *= w0;
        let t0 = d[n - 1] * w * j0;
        w *= w0;
        let t1 = d[np1 - 1] * w * j1;
        sum += t0 + t1;
        if t0.abs() + t1.abs() <= eps * sum {
            break;
        }
        n += 2;
    }

    if log_p {
        LN_E0 + t - bcorr(a, b) + sum.c_log()
    } else {
        let u = (-bcorr(a, b)).c_exp();
        E0 * t * u * sum
    }
}

/// `exparg(l)`: for `l = 0` the largest `w` for which `exp(w)` is finite, otherwise the most
/// negative `w` for which `exp(w)` is not 0, each with a 0.99999 fuzz: 709.7756 and -708.3893
/// (R's comment says -709.0825, but its `Rf_i1mach(15)` is `DBL_MIN_EXP`, -1021).
fn exparg(l: i32) -> f64 {
    #[allow(clippy::approx_constant)] // R's value, not the exact constant
    const LNB: f64 = 0.693_147_180_559_95;
    // Rf_i1mach(16) = DBL_MAX_EXP = 1024; Rf_i1mach(15) = DBL_MIN_EXP = -1021
    let m: i32 = if l == 0 { 1024 } else { -1021 - 1 };
    f64::from(m) * LNB * 0.99999
}

/// `esum(mu, x)`: `exp(mu + x)` (or `mu + x` on the log scale).
fn esum(mu: i32, x: f64, give_log: bool) -> f64 {
    if give_log {
        return x + f64::from(mu);
    }
    let mu_f = f64::from(mu);
    let w;
    if x > 0.0 {
        // L10:
        if mu > 0 {
            return mu_f.c_exp() * x.c_exp();
        }
        w = mu_f + x;
        if w < 0.0 {
            return mu_f.c_exp() * x.c_exp();
        }
    } else {
        // x <= 0
        if mu < 0 {
            return mu_f.c_exp() * x.c_exp();
        }
        w = mu_f + x;
        if w > 0.0 {
            return mu_f.c_exp() * x.c_exp();
        }
    }
    w.c_exp()
}

/// `rexpm1(x)`: `exp(x) - 1`.
fn rexpm1(x: f64) -> f64 {
    const P1: f64 = 9.140_419_148_195_18e-10;
    const P2: f64 = 0.023_808_236_104_446_9;
    const Q1: f64 = -0.499_999_999_085_958;
    const Q2: f64 = 0.107_141_568_980_644;
    const Q3: f64 = -0.011_904_117_976_082_1;
    const Q4: f64 = 5.951_308_118_602_48e-4;

    if x.abs() <= 0.15 {
        x * (((P2 * x + P1) * x + 1.0) / ((((Q4 * x + Q3) * x + Q2) * x + Q1) * x + 1.0))
    } else {
        // |x| > 0.15 :
        let w = x.c_exp();
        if x > 0.0 {
            w * (0.5 - 1.0 / w + 0.5)
        } else {
            w - 0.5 - 0.5
        }
    }
}

/// `alnrel(a)`: `ln(1 + a)`.
fn alnrel(a: f64) -> f64 {
    const P1: f64 = -1.294_189_230_219_93;
    const P2: f64 = 0.405_303_492_862_024;
    const P3: f64 = -0.017_887_454_601_221_4;
    const Q1: f64 = -1.627_522_563_553_23;
    const Q2: f64 = 0.747_811_014_037_616;
    const Q3: f64 = -0.084_510_421_794_556_5;

    if a.abs() > 0.375 {
        return (1.0 + a).c_log();
    }
    // else : |a| <= 0.375
    let t = a / (a + 2.0);
    let t2 = t * t;
    let w = (((P3 * t2 + P2) * t2 + P1) * t2 + 1.0) / (((Q3 * t2 + Q2) * t2 + Q1) * t2 + 1.0);
    t * 2.0 * w
}

/// `rlog1(x)`: `x - ln(1 + x)`.
fn rlog1(x: f64) -> f64 {
    const A: f64 = 0.056_674_943_938_732_4;
    const B: f64 = 0.045_651_260_881_552_4;
    const P0: f64 = 0.333_333_333_333_333;
    const P1: f64 = -0.224_696_413_112_536;
    const P2: f64 = 0.006_208_868_153_757_87;
    const Q1: f64 = -1.274_089_239_336_23;
    const Q2: f64 = 0.354_508_718_369_557;

    if !(-0.39..=0.57).contains(&x) {
        // direct evaluation
        let w = x + 0.5 + 0.5;
        return x - w.c_log();
    }
    let (h, w1);
    if x < -0.18 {
        // L10:
        let h0 = x + 0.3;
        h = h0 / 0.7;
        w1 = A - h * 0.3;
    } else if x > 0.18 {
        // L20:
        h = x * 0.75 - 0.25;
        w1 = B + h / 3.0;
    } else {
        // Argument Reduction
        h = x;
        w1 = 0.0;
    }

    // L30:              	Series Expansion
    let r = h / (h + 2.0);
    let t = r * r;
    let w = ((P2 * t + P1) * t + P0) / ((Q2 * t + Q1) * t + 1.0);
    t * 2.0 * (1.0 / (1.0 - r) - r * w) + w1
}

const ERF_C: f64 = 0.564_189_583_547_756;
const ERF_A: [f64; 5] = [
    7.710_584_950_013_2e-5,
    -0.001_337_337_729_973_39,
    0.032_307_657_922_583_4,
    0.047_913_714_560_768_1,
    0.128_379_167_095_513,
];
const ERF_B: [f64; 3] = [
    0.003_010_486_317_038_95,
    0.053_897_168_774_028_6,
    0.375_795_757_275_549,
];
const ERF_P: [f64; 8] = [
    -1.368_648_573_827_17e-7,
    0.564_195_517_478_974,
    7.211_758_250_883_09,
    43.162_227_222_056_7,
    152.989_285_046_94,
    339.320_816_734_344,
    451.918_953_711_873,
    300.459_261_020_162,
];
const ERF_Q: [f64; 8] = [
    1.0,
    12.782_727_319_629_4,
    77.000_152_935_229_5,
    277.585_444_743_988,
    638.980_264_465_631,
    931.354_094_850_61,
    790.950_925_327_898,
    300.459_260_956_983,
];
const ERF_R: [f64; 5] = [
    2.101_441_264_790_64,
    26.237_014_167_516_9,
    21.368_820_055_508_7,
    4.658_078_287_184_7,
    0.282_094_791_773_523,
];
const ERF_S: [f64; 4] = [
    94.153_775_055_546,
    187.114_811_799_59,
    99.019_181_462_391_4,
    18.012_457_594_874_7,
];

/// `erf__(x)`: the error function.
fn erf__(x: f64) -> f64 {
    let (a, b, p, q, r, s) = (ERF_A, ERF_B, ERF_P, ERF_Q, ERF_R, ERF_S);
    let ax = x.abs();
    if ax <= 0.5 {
        let t = x * x;
        let top = (((a[0] * t + a[1]) * t + a[2]) * t + a[3]) * t + a[4] + 1.0;
        let bot = ((b[0] * t + b[1]) * t + b[2]) * t + 1.0;
        return x * (top / bot);
    }

    // else:  |x| > 0.5
    if ax <= 4.0 {
        //  |x| in (0.5, 4]
        let top =
            (((((p[0] * ax + p[1]) * ax + p[2]) * ax + p[3]) * ax + p[4]) * ax + p[5]) * ax + p[6];
        let top = top * ax + p[7];
        let bot =
            (((((q[0] * ax + q[1]) * ax + q[2]) * ax + q[3]) * ax + q[4]) * ax + q[5]) * ax + q[6];
        let bot = bot * ax + q[7];
        let rr = 0.5 - (-x * x).c_exp() * top / bot + 0.5;
        return if x < 0.0 { -rr } else { rr };
    }

    // else:  |x| > 4
    if ax >= 5.8 {
        return if x > 0.0 { 1.0 } else { -1.0 };
    }

    // else:  4 < |x| < 5.8
    let x2 = x * x;
    let mut t = 1.0 / x2;
    let top = (((r[0] * t + r[1]) * t + r[2]) * t + r[3]) * t + r[4];
    let bot = (((s[0] * t + s[1]) * t + s[2]) * t + s[3]) * t + 1.0;
    t = (ERF_C - top / (x2 * bot)) / ax;
    let rr = 0.5 - (-x2).c_exp() * t + 0.5;
    if x < 0.0 { -rr } else { rr }
}

/// `erfc1(ind, x)`: `erfc(x)` if `ind == 0`, else `exp(x^2) erfc(x)`.
fn erfc1(ind: i32, x: f64) -> f64 {
    let (a, b, p, q, r, s) = (ERF_A, ERF_B, ERF_P, ERF_Q, ERF_R, ERF_S);
    let mut ret_val;

    let ax = x.abs();
    //				|X| <= 0.5
    if ax <= 0.5 {
        let t = x * x;
        let top = (((a[0] * t + a[1]) * t + a[2]) * t + a[3]) * t + a[4] + 1.0;
        let bot = ((b[0] * t + b[1]) * t + b[2]) * t + 1.0;
        ret_val = 0.5 - x * (top / bot) + 0.5;
        if ind != 0 {
            ret_val *= t.c_exp();
        }
        return ret_val;
    }
    // else (L10:):		0.5 < |X| <= 4
    if ax <= 4.0 {
        let top =
            (((((p[0] * ax + p[1]) * ax + p[2]) * ax + p[3]) * ax + p[4]) * ax + p[5]) * ax + p[6];
        let top = top * ax + p[7];
        let bot =
            (((((q[0] * ax + q[1]) * ax + q[2]) * ax + q[3]) * ax + q[4]) * ax + q[5]) * ax + q[6];
        let bot = bot * ax + q[7];
        ret_val = top / bot;
    } else {
        //			|X| > 4
        // L20:
        if x <= -5.6 {
            // L50:            	LIMIT VALUE FOR "LARGE" NEGATIVE X
            ret_val = 2.0;
            if ind != 0 {
                ret_val = (x * x).c_exp() * 2.0;
            }
            return ret_val;
        }
        if ind == 0 && (x > 100.0 || x * x > -exparg(1)) {
            // Underflow to limit for large positive x   when ind = 0
            // L60:
            return 0.0;
        }

        // L30:  -5.6 < x < -4  or  4 < x <= 26.6286..
        let t = 1.0 / (x * x);
        let top = (((r[0] * t + r[1]) * t + r[2]) * t + r[3]) * t + r[4];
        let bot = (((s[0] * t + s[1]) * t + s[2]) * t + s[3]) * t + 1.0;
        ret_val = (ERF_C - t * top / bot) / ax;
    }

    // L40:                 FINAL ASSEMBLY
    if ind != 0 {
        if x < 0.0 {
            ret_val = (x * x).c_exp() * 2.0 - ret_val;
        }
    } else {
        // L41:  ind == 0 :
        let w = x * x;
        let t = w;
        let e = w - t;
        ret_val = (0.5 - e + 0.5) * (-t).c_exp() * ret_val;
        if x < 0.0 {
            ret_val = 2.0 - ret_val;
        }
    }
    ret_val
}

/// `gam1(a)`: `1/gamma(a + 1) - 1` for `-0.5 <= a <= 1.5`.
fn gam1(a: f64) -> f64 {
    let d = a - 0.5;
    // t := if(a > 1/2)  a-1  else  a  ==>  in [-0.5, 0.5]  <==>  |t| <= 0.5
    let t = if d > 0.0 { d - 0.5 } else { a };

    if t < 0.0 {
        // L30:
        const R: [f64; 9] = [
            -0.422_784_335_098_468,
            -0.771_330_383_816_272,
            -0.244_757_765_222_226,
            0.118_378_989_872_749,
            9.303_572_933_603_49e-4,
            -0.011_829_099_344_514_6,
            0.002_230_476_611_582_49,
            2.665_059_790_589_23e-4,
            -1.326_749_097_662_42e-4,
        ];
        const S1: f64 = 0.273_076_135_303_957;
        const S2: f64 = 0.055_939_823_695_737_8;

        let top = (((((((R[8] * t + R[7]) * t + R[6]) * t + R[5]) * t + R[4]) * t + R[3]) * t
            + R[2])
            * t
            + R[1])
            * t
            + R[0];
        let bot = (S2 * t + S1) * t + 1.0;
        let w = top / bot;
        if d > 0.0 {
            t * w / a
        } else {
            a * (w + 0.5 + 0.5)
        }
    } else if t == 0.0 {
        // L10: a in {0, 1}
        0.0
    } else {
        // t > 0;  L20:
        const P: [f64; 7] = [
            0.577_215_664_901_533,
            -0.409_078_193_005_776,
            -0.230_975_380_857_675,
            0.059_727_533_045_223_4,
            0.007_669_681_816_494_9,
            -0.005_148_897_713_235_92,
            5.895_974_286_114_29e-4,
        ];
        const Q: [f64; 5] = [
            1.0,
            0.427_569_613_095_214,
            0.158_451_672_430_138,
            0.026_113_202_144_144_7,
            0.004_232_442_978_969_61,
        ];

        let top = (((((P[6] * t + P[5]) * t + P[4]) * t + P[3]) * t + P[2]) * t + P[1]) * t + P[0];
        let bot = (((Q[4] * t + Q[3]) * t + Q[2]) * t + Q[1]) * t + 1.0;
        let w = top / bot;
        if d > 0.0 {
            // L21:
            t / a * (w - 0.5 - 0.5)
        } else {
            a * w
        }
    }
}

/// `gamln1(a)`: `ln(gamma(1 + a))` for `-0.2 <= a <= 1.25`.
fn gamln1(a: f64) -> f64 {
    if a < 0.6 {
        const P0: f64 = 0.577_215_664_901_533;
        const P1: f64 = 0.844_203_922_187_225;
        const P2: f64 = -0.168_860_593_646_662;
        const P3: f64 = -0.780_427_615_533_591;
        const P4: f64 = -0.402_055_799_310_489;
        const P5: f64 = -0.067_356_221_432_567_1;
        const P6: f64 = -0.002_719_357_083_229_58;
        const Q1: f64 = 2.887_431_954_736_81;
        const Q2: f64 = 3.127_550_889_148_43;
        const Q3: f64 = 1.568_751_932_950_39;
        const Q4: f64 = 0.361_951_990_101_499;
        const Q5: f64 = 0.032_503_886_825_393_7;
        const Q6: f64 = 6.674_656_187_961_64e-4;
        let w = ((((((P6 * a + P5) * a + P4) * a + P3) * a + P2) * a + P1) * a + P0)
            / ((((((Q6 * a + Q5) * a + Q4) * a + Q3) * a + Q2) * a + Q1) * a + 1.0);
        -a * w
    } else {
        // 0.6 <= a <= 1.25
        const R0: f64 = 0.422_784_335_098_467;
        const R1: f64 = 0.848_044_614_534_529;
        const R2: f64 = 0.565_221_050_691_933;
        const R3: f64 = 0.156_513_060_486_551;
        const R4: f64 = 0.017_050_248_402_265;
        const R5: f64 = 4.979_582_076_394_85e-4;
        const S1: f64 = 1.243_133_998_775_07;
        const S2: f64 = 0.548_042_109_832_463;
        const S3: f64 = 0.101_552_187_439_83;
        const S4: f64 = 0.007_133_096_123_91;
        const S5: f64 = 1.161_654_759_896_16e-4;
        let x = a - 0.5 - 0.5;
        let w = (((((R5 * x + R4) * x + R3) * x + R2) * x + R1) * x + R0)
            / (((((S5 * x + S4) * x + S3) * x + S2) * x + S1) * x + 1.0);
        x * w
    }
}

/// `psi(x)`: the digamma function (Cody, Strecok and Thacher), 0 where it cannot be computed.
fn psi(x: f64) -> f64 {
    #[allow(clippy::approx_constant)] // R's value, not the exact constant
    const PIOV4: f64 = 0.785_398_163_397_448; // == pi / 4
    // dx0 = zero of psi() to extended precision :
    const DX0: f64 = 1.461_632_144_968_362_341_262_659_542_325_721_325;
    // COEFFICIENTS FOR RATIONAL APPROXIMATION OF PSI(X) / (X - X0),  0.5 <= X <= 3.
    const P1: [f64; 7] = [
        0.008_953_850_229_819_7,
        4.777_628_280_426_27,
        142.441_585_084_029,
        1_186.452_007_134_25,
        3_633.518_468_064_99,
        4_138.101_612_690_13,
        1_305.602_698_278_97,
    ];
    const Q1: [f64; 6] = [
        44.845_257_342_982_6,
        520.752_771_467_162,
        2_210.007_992_478_3,
        3_641.273_490_793_81,
        1_908.310_765_963,
        6.910_916_827_145_33e-6,
    ];
    // COEFFICIENTS FOR RATIONAL APPROXIMATION OF PSI(X) - LN(X) + 1 / (2*X),  X > 3.
    const P2: [f64; 4] = [
        -2.129_404_451_310_11,
        -7.016_772_277_667_59,
        -4.486_165_439_180_19,
        -0.648_157_123_766_197,
    ];
    const Q2: [f64; 4] = [
        32.270_349_379_114_3,
        89.292_070_048_186_1,
        54.611_773_810_321_5,
        7.777_885_485_229_62,
    ];

    let mut x = x;
    // xmax1 = min(INT_MAX, 0.5 / Rf_d1mach(3) = 2^52)
    let mut xmax1 = f64::from(i32::MAX);
    let d2 = 0.5 / (f64::EPSILON / 2.0);
    if xmax1 > d2 {
        xmax1 = d2;
    }
    // XSMALL = ABSOLUTE ARGUMENT BELOW WHICH PI*COTAN(PI*X) MAY BE REPRESENTED BY 1/X.
    let xsmall = 1e-9;
    let mut aug = 0.0;
    if x < 0.5 {
        // X < 0.5,  USE REFLECTION FORMULA  PSI(1-X) = PSI(X) + PI * COTAN(PI*X)
        if x.abs() <= xsmall {
            if x == 0.0 {
                return 0.0; // L_err
            }
            // 0 < |X| <= XSMALL.  USE 1/X AS A SUBSTITUTE FOR  PI*COTAN(PI*X)
            aug = -1.0 / x;
        } else {
            // |x| > xsmall: REDUCTION OF ARGUMENT FOR COTAN
            // L100:
            let mut w = -x;
            let mut sgn = PIOV4;
            if w <= 0.0 {
                w = -w;
                sgn = -sgn;
            }
            // MAKE AN ERROR EXIT IF |X| >= XMAX1
            if w >= xmax1 {
                return 0.0; // L_err
            }
            let mut nq = w as i32;
            w -= f64::from(nq);
            nq = (w * 4.0) as i32;
            w = (w - f64::from(nq) * 0.25) * 4.0;
            // W IS NOW RELATED TO THE FRACTIONAL PART OF  4. * X. ADJUST ARGUMENT TO
            // CORRESPOND TO VALUES IN FIRST QUADRANT AND DETERMINE SIGN
            let mut n = nq / 2;
            if n + n != nq {
                w = 1.0 - w;
            }
            let z = PIOV4 * w;
            let mut m = n / 2;
            if m + m != n {
                sgn = -sgn;
            }
            // DETERMINE FINAL VALUE FOR  -PI*COTAN(PI*X)
            n = (nq + 1) / 2;
            m = n / 2;
            m += m;
            if m == n {
                // CHECK FOR SINGULARITY
                if z == 0.0 {
                    return 0.0; // L_err
                }
                // USE COS/SIN AS A SUBSTITUTE FOR COTAN, AND SIN/COS AS A SUBSTITUTE FOR TAN
                aug = sgn * (z.c_cos() / z.c_sin() * 4.0);
            } else {
                // L140:
                aug = sgn * (z.c_sin() / z.c_cos() * 4.0);
            }
        }
        x = 1.0 - x;
    }
    // L200:
    if x <= 3.0 {
        // 0.5 <= X <= 3.
        let mut den = x;
        let mut upper = P1[0] * x;
        for i in 1..=5 {
            den = (den + Q1[i - 1]) * x;
            upper = (upper + P1[i]) * x;
        }
        den = (upper + P1[6]) / (den + Q1[5]);
        let xmx0 = x - DX0;
        return den * xmx0 + aug;
    }

    // IF X >= XMAX1, PSI = LN(X)
    if x < xmax1 {
        // 3. < X < XMAX1
        let w = 1.0 / (x * x);
        let mut den = w;
        let mut upper = P2[0] * w;
        for i in 1..=3 {
            den = (den + Q2[i - 1]) * w;
            upper = (upper + P2[i]) * w;
        }
        aug = upper / (den + Q2[3]) - 0.5 / x + aug;
    }
    aug + x.c_log()
}

/// `betaln(a0, b0)`: `ln(beta(a0, b0))`.
fn betaln(a0: f64, b0: f64) -> f64 {
    // e == 0.5*LN(2*PI)
    const E: f64 = 0.918_938_533_204_673;
    let mut a = min(a0, b0);
    let b = max(a0, b0);

    if a < 8.0 {
        if a < 1.0 {
            //                    		A < 1
            if b < 8.0 {
                return gamln(a) + (gamln(b) - gamln(a + b));
            }
            return gamln(a) + algdiv(a, b);
        }
        //				1 <= A < 8
        let mut w;
        if a < 2.0 {
            if b <= 2.0 {
                return gamln(a) + gamln(b) - gsumln(a, b);
            }
            if b < 8.0 {
                w = 0.0;
                // goto L40
                return betaln_l40(a, b, w);
            }
            return gamln(a) + algdiv(a, b);
        }
        // else L30:    REDUCTION OF A WHEN B <= 1000
        if b <= 1e3 {
            let n = (a - 1.0) as i32;
            w = 1.0;
            for _ in 1..=n {
                a += -1.0;
                let h = a / b;
                w *= h / (h + 1.0);
            }
            w = w.c_log();

            if b >= 8.0 {
                return w + gamln(a) + algdiv(a, b);
            }
            // else
            return betaln_l40(a, b, w);
        }
        // L50:	reduction of A when  B > 1000
        let n = (a - 1.0) as i32;
        w = 1.0;
        for _ in 1..=n {
            a += -1.0;
            w *= a / (a / b + 1.0);
        }
        return w.c_log() - f64::from(n) * b.c_log() + (gamln(a) + algdiv(a, b));
    }
    // L60:			A >= 8
    let w = bcorr(a, b);
    let h = a / b;
    let u = -(a - 0.5) * (h / (h + 1.0)).c_log();
    let v = b * alnrel(h);
    if u > v {
        b.c_log() * -0.5 + E + w - v - u
    } else {
        b.c_log() * -0.5 + E + w - u - v
    }
}

/// `betaln`'s `L40`: `1 < a <= b < 8`, the reduction of `b`.
fn betaln_l40(a: f64, b: f64, w: f64) -> f64 {
    let mut b = b;
    let n = (b - 1.0) as i32;
    let mut z = 1.0;
    for _ in 1..=n {
        b += -1.0;
        z *= b / (a + b);
    }
    w + z.c_log() + (gamln(a) + (gamln(b) - gsumln(a, b)))
}

/// `gsumln(a, b)`: `ln(gamma(a + b))` for `1 <= a, b <= 2`.
fn gsumln(a: f64, b: f64) -> f64 {
    let x = a + b - 2.0; // in [0, 2]
    if x <= 0.25 {
        return gamln1(x + 1.0);
    }
    if x <= 1.25 {
        return gamln1(x) + alnrel(x);
    }
    // else x > 1.25 :
    gamln1(x - 1.0) + (x * (x + 1.0)).c_log()
}

/// The coefficients of `bcorr`, `algdiv` and `gamln`.
const DEL_C0: f64 = 0.083_333_333_333_333_3;
const DEL_C1: f64 = -0.002_777_777_777_609_91;
const DEL_C2: f64 = 7.936_506_668_253_9e-4;
const DEL_C3: f64 = -5.952_029_313_518_7e-4;
const DEL_C4: f64 = 8.373_080_340_312_15e-4;
const DEL_C5: f64 = -0.001_653_229_627_807_13;

/// `bcorr(a0, b0)`: `del(a0) + del(b0) - del(a0 + b0)`, where
/// `ln(gamma(a)) = (a - 0.5) ln(a) - a + 0.5 ln(2 pi) + del(a)`, for `a0, b0 >= 8`.
fn bcorr(a0: f64, b0: f64) -> f64 {
    let (c0, c1, c2, c3, c4, c5) = (DEL_C0, DEL_C1, DEL_C2, DEL_C3, DEL_C4, DEL_C5);
    let a = min(a0, b0);
    let b = max(a0, b0);

    let h = a / b;
    let c = h / (h + 1.0);
    let x = 1.0 / (h + 1.0);
    let x2 = x * x;

    // SET s<n> := (1 - x^n)/(1 - x)
    let s3 = x + x2 + 1.0;
    let s5 = x + x2 * s3 + 1.0;
    let s7 = x + x2 * s5 + 1.0;
    let s9 = x + x2 * s7 + 1.0;
    let s11 = x + x2 * s9 + 1.0;

    // SET W = DEL(B) - DEL(A + B)
    let mut t = 1.0 / b;
    t *= t; // t := 1 / b^2
    let mut w = ((((c5 * s11 * t + c4 * s9) * t + c3 * s7) * t + c2 * s5) * t + c1 * s3) * t + c0;
    w *= c / b;

    // COMPUTE  DEL(A) + W
    t = 1.0 / a;
    t *= t; // t:= 1 / a^2
    (((((c5 * t + c4) * t + c3) * t + c2) * t + c1) * t + c0) / a + w
}

/// `algdiv(a, b)`: `ln(gamma(b) / gamma(a + b))` for `b >= 8`.
fn algdiv(a: f64, b: f64) -> f64 {
    let (c0, c1, c2, c3, c4, c5) = (DEL_C0, DEL_C1, DEL_C2, DEL_C3, DEL_C4, DEL_C5);
    let (h, c, x, d);
    if a > b {
        h = b / a;
        c = 1.0 / (h + 1.0);
        x = h / (h + 1.0);
        d = a + (b - 0.5);
    } else {
        h = a / b;
        c = h / (h + 1.0);
        x = 1.0 / (h + 1.0);
        d = b + (a - 0.5);
    }

    // Set s<n> = (1 - x^n)/(1 - x) :
    let x2 = x * x;
    let s3 = x + x2 + 1.0;
    let s5 = x + x2 * s3 + 1.0;
    let s7 = x + x2 * s5 + 1.0;
    let s9 = x + x2 * s7 + 1.0;
    let s11 = x + x2 * s9 + 1.0;

    // w := Del(b) - Del(a + b)
    let t = 1.0 / (b * b);
    let mut w = ((((c5 * s11 * t + c4 * s9) * t + c3 * s7) * t + c2 * s5) * t + c1 * s3) * t + c0;
    w *= c / b;

    // COMBINE THE RESULTS
    let u = d * alnrel(a / b);
    let v = a * (b.c_log() - 1.0);
    if u > v { w - v - u } else { w - u - v }
}

/// `gamln(a)`: `ln(gamma(a))` for positive `a`.
fn gamln(a: f64) -> f64 {
    // d == 0.5*(LN(2*PI) - 1)
    const D: f64 = 0.418_938_533_204_673;
    let (c0, c1, c2, c3, c4, c5) = (DEL_C0, DEL_C1, DEL_C2, DEL_C3, DEL_C4, DEL_C5);

    if a <= 0.8 {
        gamln1(a) - a.c_log() // ln(G(a+1)) - ln(a) == ln(G(a+1)/a) = ln(G(a))
    } else if a <= 2.25 {
        gamln1(a - 0.5 - 0.5)
    } else if a < 10.0 {
        let n = (a - 1.25) as i32;
        let mut t = a;
        let mut w = 1.0;
        for _ in 1..=n {
            t += -1.0;
            w *= t;
        }
        gamln1(t - 1.0) + w.c_log()
    } else {
        // a >= 10
        let t = 1.0 / (a * a);
        let w = (((((c5 * t + c4) * t + c3) * t + c2) * t + c1) * t + c0) / a;
        D + w + (a - 0.5) * (a.c_log() - 1.0)
    }
}

#[cfg(test)]
#[allow(clippy::excessive_precision)] // R's values, digit for digit
mod tests {
    use super::*;

    /// Within `ulps` units in the last place of R's value (bit-identical on x86_64 Linux).
    fn assert_near(rust: f64, r: f64, ulps: u64, what: &str) {
        let d = rust.to_bits().abs_diff(r.to_bits());
        assert!(
            rust == r || d <= ulps,
            "{what}: {rust:e} vs R {r:e} ({d} ulp)"
        );
    }

    #[test]
    fn pbeta_takes_each_of_bratios_branches() {
        // R 4.6.1: sprintf("%.17g", pbeta(x, a, b)), with the branch of bratio() each takes
        let cases = [
            ((0.5, 1e-20, 1e-20), 0.5),                    // a and b below 1e-18
            ((0.3, 0.5, 1e-17), 1.2302440093121528e-17),   // fpser
            ((0.3, 1e-17, 0.5), 1.0),                      // apser
            ((0.9, 0.5, 0.5), 0.79516723530086664),        // bpser (swapped)
            ((0.2, 2.0, 1.5), 0.069795721360087506),       // bpser, a and b > 1
            ((0.99, 30.0, 0.1), 0.092335331310629196),     // bgrat (swapped, b0 > 15)
            ((0.01, 0.1, 10.0), 0.82448967090669867),      // bup, then bgrat, with grat_r's rexpm1
            ((0.5, 5.0, 10.0), 0.91021728515625),          // L140: bup and bpser
            ((0.3, 100.0, 150.0), 0.00040663180882550995), // bfrac
            ((0.499, 150.0, 150.0), 0.48619448842701746),  // basym
            ((0.5001, 1e4, 1e4), 0.51128214646860659),     // basym
        ];
        for ((x, a, b), r) in cases {
            assert_near(
                pbeta(x, a, b, true, false),
                r,
                4,
                &format!("pbeta({x}, {a}, {b})"),
            );
        }
    }

    #[test]
    fn pbeta_on_the_log_scale() {
        // R 4.6.1: sprintf("%.17g", pbeta(x, a, b, lower.tail = FALSE, log.p = TRUE))
        let cases = [
            ((1e-300, 1e-5, 10.0), -4.982652054675607), // bup and bgrat redone on the log scale
            ((0.3, 0.1, 1.0), -2.1765530679087632),
        ];
        for ((x, a, b), r) in cases {
            assert_near(
                pbeta(x, a, b, false, true),
                r,
                4,
                &format!("pbeta({x}, {a}, {b})"),
            );
        }
        assert_near(
            pbeta(0.499, 150.0, 150.0, false, true),
            -0.66591046728529468,
            4,
            "basym, log",
        );
        // bpser underflows to -Inf (R warns), so the upper tail is log(1) = -0
        let up = pbeta(0.7, 1e5, 30.0, false, true);
        assert!(up == 0.0 && up.is_sign_negative());
    }

    #[test]
    fn pbeta_limits() {
        assert!(pbeta(0.5, -1.0, 2.0, true, false).is_nan());
        assert!(pbeta(f64::NAN, 1.0, 2.0, true, false).is_nan());
        assert_eq!(pbeta(-1.0, 2.0, 3.0, true, false), 0.0);
        assert_eq!(pbeta(2.0, 2.0, 3.0, true, false), 1.0);
        assert_eq!(pbeta(0.3, 0.0, 0.0, true, false), 0.5); // point masses at 0 and 1
        assert_eq!(pbeta(0.3, 0.0, 2.0, true, false), 1.0); // point mass at 0
        assert_eq!(pbeta(0.3, 2.0, 0.0, true, false), 0.0); // point mass at 1
        assert_eq!(pbeta(0.3, f64::INFINITY, f64::INFINITY, true, false), 0.0); // at 1/2
        assert_eq!(pbeta(0.5, f64::INFINITY, f64::INFINITY, true, false), 1.0);
        assert_eq!(pbeta(0.3, 0.0, 0.0, true, true), -LN_2);
    }

    #[test]
    fn bratio_reports_invalid_input() {
        assert_eq!(bratio(1.0, 1.0, 0.3, 0.6, false).2, 5); // y != 1 - x
        assert_eq!(bratio(0.0, 0.0, 0.3, 0.7, false).2, 2);
        assert_eq!(bratio(-1.0, 1.0, 0.3, 0.7, false).2, 1);
        assert_eq!(bratio(1.0, 1.0, f64::NAN, 0.7, false).2, 9);
        assert_eq!(bratio(0.0, 1.0, 0.0, 1.0, false).2, 6);
        assert_eq!(bratio(2.0, 3.0, 0.0, 1.0, false), (0.0, 1.0, 0));
    }

    #[test]
    fn helpers_match_their_definitions() {
        // rexpm1 = exp(x) - 1, alnrel = log(1 + x), rlog1 = x - log(1 + x), to TOMS 708's ~14 digits
        for x in [-0.5, -0.1, 1e-5, 0.1, 0.14, 0.5] {
            assert!((rexpm1(x) - x.c_expm1()).abs() <= 1e-14 * x.abs());
            assert!((alnrel(x) - x.c_log1p()).abs() <= 1e-14 * x.abs());
            assert!(
                (rlog1(x) - (x - x.c_log1p())).abs() <= 1e-15 + 1e-12 * (x - x.c_log1p()).abs()
            );
        }
        // gam1(a) = 1/gamma(a + 1) - 1; gamln1(a) = ln(gamma(1 + a)); 1/gamma(1.5) = 2/sqrt(pi)
        assert_eq!(gam1(0.0), 0.0);
        assert!((gam1(0.5) - (2.0 / M_SQRT_PI - 1.0)).abs() < 1e-15);
        assert!((gamln1(0.5) - (M_SQRT_PI / 2.0).c_log()).abs() < 1e-15);
        // psi(1) = -Euler's constant
        assert!((psi(1.0) + 0.577_215_664_901_532_9).abs() < 1e-14);
        // exparg: 1024 and -1022 times 0.69314718055995 * 0.99999 (R's comment says
        // -709.0825 for exparg(1), but Rf_i1mach(15) is DBL_MIN_EXP = -1021, so the code gives
        // -708.3893)
        assert!((exparg(0) - 709.7756).abs() < 1e-4);
        assert!((exparg(1) + 708.3893).abs() < 1e-4);
    }
}

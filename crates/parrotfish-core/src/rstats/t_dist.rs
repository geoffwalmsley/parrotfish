//! Student's t distribution as R computes it (R 4.6.1, `src/nmath/`): the distribution
//! function [`pt`] (`pt.c`, on [`pbeta`]: TOMS 708's `bratio`) and the quantile [`qt`]
//! (`qt.c`: Hill's (1970) approximation, refined by Taylor steps on `pt` and the density `dt`,
//! `dt.c`), with every argument R's have.

#![allow(
    clippy::neg_cmp_op_on_partial_ord, // C's loop conditions, which stop on NaN
    clippy::assign_op_pattern,         // R's order of operations
)]

use crate::rnum::CMath;
use std::f64::consts::{FRAC_1_PI, FRAC_PI_2, LN_2, PI, SQRT_2};

use super::gamma::{bd0, lbeta, stirlerr};
use super::normal::{dt_qiv, pnorm, q_p01_boundaries, qnorm};
use super::toms708::pbeta;

/// `M_1_SQRT_2PI`: 1/sqrt(2 pi).
const M_1_SQRT_2PI: f64 = 0.398_942_280_401_432_677_939_946_059_934;

/// R's `pt(q, df, lower.tail, log.p)` (`pt.c`): `P(T <= x)` for Student's t with `n` degrees
/// of freedom (`P(T > x)` with `lower_tail = false`; its logarithm with `log_p`).
///
/// NaN if `x` or `n` is NaN (R returns `x + n`, so NA stays NA) and for `n <= 0` (R warns);
/// R's `pnorm` for infinite `n`. Otherwise `pbeta(x^2/(n + x^2), 1/2, n/2)` (upper tail) for
/// `x^2 < n`, else `pbeta(1/(1 + x^2/n), n/2, 1/2)`, halved; and, where `x^2 > 1e100 n`,
/// Abramowitz and Stegun 26.5.4 with `lbeta`. R 4.6.1 no longer takes the normal approximation
/// for `n > 4e5` (it is compiled out, `#ifdef R_version_le_260`).
#[allow(clippy::float_cmp)] // as in R's C
pub fn pt(x: f64, n: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x.is_nan() || n.is_nan() {
        return x + n;
    }
    if n <= 0.0 {
        return f64::NAN;
    }
    if !x.is_finite() {
        // (x < 0) ? R_DT_0 : R_DT_1
        let (d0, d1) = if log_p {
            (f64::NEG_INFINITY, 0.0)
        } else {
            (0.0, 1.0)
        };
        return if (x < 0.0) == lower_tail { d0 } else { d1 };
    }
    if !n.is_finite() {
        return pnorm(x, lower_tail, log_p);
    }

    let nx = 1.0 + (x / n) * x;
    let val = if nx > 1e100 {
        // <==>  x*x > 1e100 * n: danger of underflow. So use Abramowitz & Stegun 26.5.4
        // pbeta(z, a, b) ~ z^a(1-z)^b / aB(a,b) ~ z^a / aB(a,b), with z = 1/nx, a = n/2, b = 1/2
        let lval = -0.5 * n * (2.0 * x.abs().c_log() - n.c_log())
            - lbeta(0.5 * n, 0.5)
            - (0.5 * n).c_log();
        if log_p { lval } else { lval.c_exp() }
    } else if n > x * x {
        pbeta(x * x / (n + x * x), 0.5, n / 2.0, false, log_p)
    } else {
        pbeta(1.0 / nx, n / 2.0, 0.5, true, log_p)
    };

    // Use "1 - v"  if	lower_tail  and	 x > 0 (but not both):
    let lower_tail = if x <= 0.0 { !lower_tail } else { lower_tail };

    if log_p {
        if lower_tail {
            (-0.5 * val.c_exp()).c_log1p()
        } else {
            val - LN_2 // = log(.5* pbeta(....))
        }
    } else {
        let val = val / 2.0;
        // R_D_Cval(val)
        if lower_tail { 0.5 - val + 0.5 } else { val }
    }
}

/// R's `qt(p, df, lower.tail, log.p)` (`qt.c`): the quantile of Student's t with `ndf` degrees
/// of freedom.
///
/// NaN for NaN arguments (R returns `p + ndf`), for `p` outside `[0, 1]` (`(-Inf, 0]` with
/// `log_p`) and for `ndf <= 0` (R warns); the infinities at the ends. For `ndf < 1`, R inverts
/// [`pt`] by bisection; above `1e20` it takes `qnorm`; at `ndf` within `1e-12` of 2 and below
/// `1 + 1e-12` closed forms (the latter through `tanpi`); otherwise Hill's (1970)
/// approximation, refined by up to 10 Taylor steps of order 2 on `pt` and `dt`, which stop
/// once a step is below `1e-14 * |q|`.
#[allow(clippy::float_cmp, clippy::too_many_lines)] // as in R's C
pub fn qt(p: f64, ndf: f64, lower_tail: bool, log_p: bool) -> f64 {
    const EPS: f64 = 1.0e-12;

    if p.is_nan() || ndf.is_nan() {
        return p + ndf;
    }
    if let Some(boundary) = q_p01_boundaries(p, lower_tail, log_p, f64::NEG_INFINITY, f64::INFINITY)
    {
        return boundary;
    }
    if ndf <= 0.0 {
        return f64::NAN;
    }

    if ndf < 1.0 {
        return qt_bisect(p, ndf, lower_tail, log_p);
    }

    if ndf > 1e20 {
        return qnorm(p, lower_tail, log_p);
    }

    let mut big_p = if log_p { p.c_exp() } else { p }; // R_D_qIv(p): if exp(p) underflows, we fix below

    let neg = (!lower_tail || big_p < 0.5) && (lower_tail || big_p > 0.5);
    let is_neg_lower = lower_tail == neg; // both TRUE or FALSE == !xor
    big_p = if neg {
        2.0 * if log_p {
            if lower_tail { big_p } else { -p.c_expm1() }
        } else if lower_tail {
            p // R_D_Lval(p)
        } else {
            0.5 - p + 0.5
        }
    } else {
        2.0 * if log_p {
            if lower_tail { -p.c_expm1() } else { big_p }
        } else if lower_tail {
            0.5 - p + 0.5 // R_D_Cval(p)
        } else {
            p
        }
    };
    // 0 <= P <= 1 ; P = 2*min(P', 1 - P')  in all cases

    let q;
    if (ndf - 2.0).abs() < EPS {
        // df ~= 2
        q = if big_p > f64::MIN_POSITIVE {
            if 3.0 * big_p < f64::EPSILON {
                // P ~= 0
                1.0 / big_p.sqrt()
            } else if big_p > 0.9 {
                // P ~= 1
                (1.0 - big_p) * (2.0 / (big_p * (2.0 - big_p))).sqrt()
            } else {
                // eps/3 <= P <= 0.9
                (2.0 / (big_p * (2.0 - big_p)) - 2.0).sqrt()
            }
        } else if log_p {
            // P << 1, q = 1/sqrt(P) = ...
            if is_neg_lower {
                (-p / 2.0).c_exp() / SQRT_2
            } else {
                1.0 / (-p.c_expm1()).sqrt()
            }
        } else {
            f64::INFINITY
        };
    } else if ndf < 1.0 + EPS {
        // df ~= 1  (df < 1 excluded above): Cauchy
        q = if big_p == 1.0 {
            0.0 // some versions of tanpi give Inf, some NaN
        } else if big_p > 0.0 {
            1.0 / tanpi(big_p / 2.0) // == - tan((P+1) * M_PI_2) -- suffers for P ~= 0
        } else if log_p {
            // P = 0, but maybe = 2*exp(p) !  1/tan(e) ~ 1/e
            if is_neg_lower {
                FRAC_1_PI * (-p).c_exp()
            } else {
                -1.0 / (PI * p.c_expm1())
            }
        } else {
            f64::INFINITY
        };
    } else {
        // usual case;  including, e.g.,  df = 1.1
        q = qt_hill(p, ndf, big_p, lower_tail, log_p, is_neg_lower);
    }
    if neg { -q } else { q }
}

/// `qt.c`'s inversion of `pt` for `0 < ndf < 1` ("based on qnt"): bounds by doubling, then
/// interval halving.
fn qt_bisect(p: f64, ndf: f64, lower_tail: bool, log_p: bool) -> f64 {
    const ACCU: f64 = 1e-13;
    const EPS: f64 = 1e-11; // must be > accu

    let p = dt_qiv(p, lower_tail, log_p);

    // Invert pt(.) : 1. finding an upper and lower bound
    if p > 1.0 - f64::EPSILON {
        return f64::INFINITY;
    }
    let mut pp = fmin2(1.0 - f64::EPSILON, p * (1.0 + EPS));
    let mut ux = 1.0;
    while ux < f64::MAX && pt(ux, ndf, true, false) < pp {
        ux *= 2.0;
    }
    pp = p * (1.0 - EPS);
    let mut lx = -1.0;
    while lx > -f64::MAX && pt(lx, ndf, true, false) > pp {
        lx *= 2.0;
    }

    // 2. interval (lx,ux)  halving; regula falsi failed on qt(0.1, 0.1)
    let mut iter = 0;
    loop {
        let nx = 0.5 * (lx + ux);
        if pt(nx, ndf, true, false) > p {
            ux = nx;
        } else {
            lx = nx;
        }
        // while ((ux - lx) / fabs(nx) > accu && ++iter < 1000)
        if !((ux - lx) / nx.abs() > ACCU) {
            break;
        }
        iter += 1;
        if iter >= 1000 {
            break; // (R warns: full precision may not have been achieved)
        }
    }
    0.5 * (lx + ux)
}

/// R's `fmin2(x, y)` (`fmin2.c`): NaN if either is, else the smaller.
fn fmin2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if x < y { x } else { y }
}

/// The usual case of `qt.c` (`df > 1`, not 2): Hill's approximation and the Taylor steps.
#[allow(clippy::many_single_char_names)] // R's names
fn qt_hill(p: f64, ndf: f64, big_p: f64, lower_tail: bool, log_p: bool, is_neg_lower: bool) -> f64 {
    let mut x = 0.0;
    let mut y = 0.0;
    let mut log_p2 = 0.0;
    let a = 1.0 / (ndf - 0.5);
    let b = 48.0 / (a * a);
    let mut c = ((20700.0 * a / b - 98.0) * a - 16.0) * a + 96.36;
    let d = ((94.5 / (b + c) - 3.0) / b + 1.0) * (a * FRAC_PI_2).sqrt() * ndf;

    let p_ok1 = big_p > f64::MIN_POSITIVE || !log_p;
    let mut p_ok = p_ok1; // when true (after check below), use "normal scale": log_p=FALSE
    if p_ok1 {
        y = (d * big_p).c_pow(2.0 / ndf);
        p_ok = y >= f64::EPSILON;
    }
    if !p_ok {
        // log.p && P very.small  ||  (d*P)^(2/df) =: y < eps_c
        // log_P2 = is_neg_lower ? R_D_log(p) : R_D_LExp(p) == log(P / 2)
        log_p2 = if is_neg_lower {
            if log_p { p } else { p.c_log() }
        } else if log_p {
            r_log1_exp(p)
        } else {
            (-p).c_log1p()
        };
        x = (d.c_log() + LN_2 + log_p2) / ndf;
        y = (2.0 * x).c_exp();
    }

    let mut q;
    if (ndf < 2.1 && big_p > 0.5) || y > 0.05 + a {
        // P > P0(df): Asymptotic inverse expansion about normal
        x = if p_ok {
            qnorm(0.5 * big_p, true, false)
        } else {
            // log_p && P underflowed
            qnorm(log_p2, lower_tail, true)
        };
        y = x * x;
        if ndf < 5.0 {
            c += 0.3 * (ndf - 4.5) * (x + 0.6);
        }
        c = (((0.05 * d * x - 5.0) * x - 7.0) * x - 2.0) * x + b + c;
        y = (((((0.4 * y + 6.3) * y + 36.0) * y + 94.5) / c - y - 3.0) / b + 1.0) * x;
        y = (a * y * y).c_expm1();
        q = (ndf * y).sqrt();
    } else if !p_ok && x < -LN_2 * f64::from(f64::MANTISSA_DIGITS) {
        // 0.5* log(DBL_EPSILON): y above might have underflown
        q = ndf.sqrt() * (-x).c_exp();
    } else {
        // re-use 'y' from above
        y = ((1.0 / (((ndf + 6.0) / (ndf * y) - 0.089 * d - 0.822) * (ndf + 2.0) * 3.0)
            + 0.5 / (ndf + 4.0))
            * y
            - 1.0)
            * (ndf + 1.0)
            / (ndf + 2.0)
            + 1.0 / y;
        q = (ndf * y).sqrt();
    }

    // Now apply 2-term Taylor expansion improvement (1-term = Newton): as by Hill (1981)
    if p_ok1 {
        let m = ((f64::MAX / 2.0).sqrt() - ndf).abs();
        let mut it = 0;
        loop {
            // while(it++ < 10 && (y = dt(q, ndf, FALSE)) > 0 &&
            //       R_FINITE(x = (pt(q, ndf, FALSE, FALSE) - P/2) / y) && fabs(x) > 1e-14*fabs(q))
            let go = it < 10;
            it += 1;
            if !go {
                break;
            }
            y = dt(q, ndf);
            if !(y > 0.0) {
                break;
            }
            x = (pt(q, ndf, false, false) - big_p / 2.0) / y;
            if !x.is_finite() || !(x.abs() > 1e-14 * q.abs()) {
                break;
            }
            // Newton (=Taylor 1 term):  q += x;  Taylor 2-term :
            let f = if q.abs() < m {
                q * (ndf + 1.0) / (2.0 * (q * q + ndf))
            } else {
                (ndf + 1.0) / (2.0 * (q + ndf / q))
            };
            let del_q = x * (1.0 + x * f);
            if del_q.is_finite() && (q + del_q).is_finite() {
                q += del_q;
            } else if x.is_finite() && (q + x).is_finite() {
                q += x;
            } else {
                break; // cannot improve  q  with a Newton/Taylor step
            }
        }
    }
    q
}

/// `dpq.h`'s `R_Log1_Exp(x)`: `log(1 - exp(x))`.
fn r_log1_exp(x: f64) -> f64 {
    if x > -LN_2 {
        (-x.c_expm1()).c_log()
    } else {
        (-x.c_exp()).c_log1p()
    }
}

/// R's `dt(x, n, give_log = FALSE)` (`dt.c`): the density of Student's t, for finite `n`
/// (R's `dnorm` for infinite `n` is not ported: `qt` returns `qnorm` above `1e20` and so never
/// asks for it; NaN here).
fn dt(x: f64, n: f64) -> f64 {
    if x.is_nan() || n.is_nan() {
        return x + n;
    }
    if n <= 0.0 || !n.is_finite() {
        return f64::NAN;
    }
    if !x.is_finite() {
        return 0.0;
    }
    let t = -bd0(n / 2.0, (n + 1.0) / 2.0) + stirlerr((n + 1.0) / 2.0) - stirlerr(n / 2.0);
    let x2n = x * x / n; // in  [0, Inf]
    let lrg_x2n = x2n > 1.0 / f64::EPSILON;
    let (u, l_x2n);
    let mut ax = 0.0;
    if lrg_x2n {
        // large x^2/n :
        ax = x.abs();
        l_x2n = ax.c_log() - n.c_log() / 2.0; // = log(x2n)/2 = 1/2 * log(x^2 / n)
        u = n * l_x2n; //  log(1 + x2n) * n/2 =  n * log(1 + x2n)/2
    } else if x2n > 0.2 {
        l_x2n = (1.0 + x2n).c_log() / 2.0;
        u = n * l_x2n;
    } else {
        l_x2n = x2n.c_log1p() / 2.0;
        u = -bd0(n / 2.0, (n + x * x) / 2.0) + x * x / 2.0;
    }
    // else :  if(lrg_x2n) : sqrt(1 + 1/x2n) ='= sqrt(1) = 1
    let i_sqrt = if lrg_x2n {
        n.sqrt() / ax
    } else {
        (-l_x2n).c_exp()
    };
    (t - u).c_exp() * M_1_SQRT_2PI * i_sqrt
}

/// R's `Rtanpi(x)` (`cospi.c`): `tan(pi x)`, exact at multiples of 1/4. glibc 2.39, in the R
/// reference image, has no `tanpi`, so R takes this one.
#[allow(clippy::float_cmp)] // as in R's C
fn tanpi(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    if !x.is_finite() {
        return f64::NAN;
    }
    let mut x = x % 1.0; // fmod(x, 1.)
    if x <= -0.5 {
        x += 1.0;
    } else if x > 0.5 {
        x -= 1.0;
    }
    if x == 0.0 {
        0.0
    } else if x == 0.5 {
        f64::NAN
    } else if x == 0.25 {
        1.0
    } else if x == -0.25 {
        -1.0
    } else {
        (PI * x).c_tan()
    }
}

#[cfg(test)]
#[allow(clippy::float_cmp, clippy::excessive_precision)] // R's values, digit for digit
mod tests {
    use super::*;

    /// Within `ulps` units in the last place of R's value: bit-identical on x86_64 Linux (the
    /// `tdist` parity cases), a few ulp off where Apple's or musl's `exp`, `log` and `tan`
    /// round otherwise.
    fn assert_near(rust: f64, r: f64, ulps: u64, what: &str) {
        let d = rust.to_bits().abs_diff(r.to_bits());
        assert!(
            rust == r || (rust.signum() == r.signum() && d <= ulps),
            "{what}: {rust:e} vs R {r:e} ({d} ulp)"
        );
    }

    #[test]
    fn qt_boundaries_and_closed_forms() {
        assert!(qt(0.975, 0.0, true, false).is_nan());
        assert!(qt(0.975, -1.0, true, false).is_nan());
        assert!(qt(f64::NAN, 3.0, true, false).is_nan());
        assert!(qt(0.5, f64::NAN, true, false).is_nan());
        assert!(qt(1.5, 3.0, true, false).is_nan());
        assert!(qt(0.1, 3.0, true, true).is_nan()); // log.p: p > 0
        assert_eq!(qt(0.0, 3.0, true, false), f64::NEG_INFINITY);
        assert_eq!(qt(1.0, 3.0, true, false), f64::INFINITY);
        assert_eq!(qt(0.0, 3.0, false, false), f64::INFINITY);
        assert_eq!(qt(0.0, 3.0, true, true), f64::INFINITY); // log(1)
        // df = 2: sqrt(2/(P(2-P)) - 2), P = 0.05
        let big_p: f64 = 2.0 * (0.5 - 0.975 + 0.5);
        assert_eq!(
            qt(0.975, 2.0, true, false),
            (2.0 / (big_p * (2.0 - big_p)) - 2.0).sqrt()
        );
        assert_eq!(qt(0.5, 2.0, true, false), 0.0);
        // not symmetric, as in R: P is 2 p below 1/2 and 2 (1 - p) above
        // (R 4.6.1: qt(0.025, 2) is -4.3026527297494637, qt(0.975, 2) 4.3026527297494619)
        let big_p: f64 = 2.0 * 0.025;
        assert_eq!(
            qt(0.025, 2.0, true, false),
            -(2.0 / (big_p * (2.0 - big_p)) - 2.0).sqrt()
        );
        assert_eq!(qt(0.975, 2.0, true, false), 4.3026527297494619);
    }

    #[test]
    fn qt_975_matches_r() {
        // R 4.6.1: sprintf("%.17g", qt(0.975, df)), catchCurve's quantile
        let r = [
            (1.0, 12.706204736174694),
            (3.0, 3.1824463052837078),
            (4.0, 2.7764451051977934),
            (5.0, 2.5705818356363137),
            (10.0, 2.2281388519862739),
            (11.0, 2.2009851600916388),
            (30.0, 2.0422724563012378),
            (100.0, 1.9839715185235516),
            (1000.0, 1.9623390808264076),
        ];
        for (df, expected) in r {
            assert_near(
                qt(0.975, df, true, false),
                expected,
                2,
                &format!("qt(0.975, {df})"),
            );
        }
    }

    #[test]
    fn qt_takes_each_of_rs_branches() {
        // R 4.6.1, sprintf("%.17g", ...)
        let cases = [
            // Hill's approximation with fractional df, near 1 (P > 0.5: about the normal)
            (
                qt(0.025, 2.5, true, false),
                -3.5746548420036932,
                "qt(0.025, 2.5)",
            ),
            (
                qt(0.4, 1.5, true, false),
                -0.30074539256979543,
                "qt(0.4, 1.5)",
            ),
            // far in the tail: (d P)^(2/df) still above DBL_EPSILON
            (
                qt(1e-300, 3.0, true, false),
                -1.0331108439132092e+100,
                "qt(1e-300, 3)",
            ),
            // df > 1e20: qnorm
            (
                qt(0.975, 1e21, true, false),
                1.9599639845400536,
                "qt(0.975, 1e21)",
            ),
            // df < 1: bisection on pt
            (
                qt(0.05, 0.1, true, false),
                -1642931922.6025133,
                "qt(0.05, 0.1)",
            ),
            (
                qt(0.999, 0.5, true, false),
                102849.11563018258,
                "qt(0.999, 0.5)",
            ),
            // log.p, P underflowed: log_P2, qnorm on the log scale, q = sqrt(df) exp(-x)
            (
                qt(-1000.0, 3.0, true, true),
                -6.0113805409945778e+144,
                "qt(-1000, 3, log.p)",
            ),
            (
                qt(-745.0, 2.0, true, true),
                -4.2090056732738379e+161,
                "qt(-745, 2, log.p)",
            ),
            (
                qt(-100.0, 1.0, true, true),
                -8.5565426146019082e+42,
                "qt(-100, 1, log.p)",
            ),
            (
                qt(-10.0, 1e25, true, true),
                -3.9139462405318932,
                "qt(-10, 1e25, log.p)",
            ),
        ];
        for (rust, r, what) in cases {
            assert_near(rust, r, 4, what);
        }
        assert_eq!(qt(-1e5, 1.5, true, true), f64::NEG_INFINITY);
    }

    #[test]
    fn pt_matches_r() {
        // R 4.6.1, sprintf("%.17g", ...)
        let cases = [
            (pt(1.0, 2.0, true, false), 0.78867513459481287, "pt(1, 2)"),
            (pt(-3.0, 1.0, true, false), 0.10241638234956672, "pt(-3, 1)"),
            (pt(40.0, 5.0, true, false), 0.99999990794018911, "pt(40, 5)"),
            (
                pt(-1000.0, 30.0, true, false),
                1.0360017415558858e-69,
                "pt(-1000, 30)",
            ),
            // summary.lm's tail, pt(|t|, rdf, lower.tail = FALSE)
            (
                pt(2.2281388519649385, 10.0, false, false),
                0.025000000000904309,
                "pt(2.228, 10, upper)",
            ),
            (
                pt(1e10, 3.0, false, false),
                1.1026577908435765e-30,
                "pt(1e10, 3, upper)",
            ),
            // fractional n (pbeta's bgrat and grat_r)
            (
                pt(30.0, 0.01, true, false),
                0.53096396502040444,
                "pt(30, 0.01)",
            ),
            (
                pt(-2.0, 3.7, true, false),
                0.060908600952616979,
                "pt(-2, 3.7)",
            ),
            // x^2 > 1e100 n: A&S 26.5.4 with lbeta
            (
                pt(1e100, 3.0, false, false),
                1.102657790843628e-300,
                "pt(1e100, 3, upper)",
            ),
            (
                pt(1e300, 0.1, false, false),
                4.1738031371732181e-31,
                "pt(1e300, 0.1, upper)",
            ),
            // log.p
            (
                pt(-1e200, 5.0, true, true),
                -2300.3348367582325,
                "pt(-1e200, 5, log)",
            ),
            (
                pt(-40.0, 10.0, true, true),
                -27.499616721161008,
                "pt(-40, 10, log)",
            ),
            (
                pt(40.0, 1e6, false, true),
                -803.96832475034205,
                "pt(40, 1e6, upper, log)",
            ),
            // infinite n: pnorm
            (
                pt(3.0, f64::INFINITY, true, false),
                0.9986501019683699,
                "pt(3, Inf)",
            ),
        ];
        for (rust, r, what) in cases {
            assert_near(rust, r, 4, what);
        }
    }

    #[test]
    fn pt_edges() {
        assert_eq!(pt(0.0, 5.0, false, false), 0.5);
        assert_eq!(pt(f64::INFINITY, 4.0, false, false), 0.0);
        assert_eq!(pt(f64::NEG_INFINITY, 4.0, true, false), 0.0);
        assert_eq!(pt(f64::NEG_INFINITY, 4.0, true, true), f64::NEG_INFINITY);
        assert_eq!(pt(f64::INFINITY, 4.0, true, true), 0.0);
        assert!(pt(1.0, 0.0, false, false).is_nan());
        assert!(pt(1.0, -1.0, false, false).is_nan());
        assert!(pt(f64::NAN, 3.0, false, false).is_nan());
        assert!(pt(1.0, f64::NAN, false, false).is_nan());
        // symmetric
        assert_eq!(pt(-1.3, 7.0, false, false), pt(1.3, 7.0, true, false));
    }

    #[test]
    fn pt_takes_no_normal_approximation_above_4e5() {
        // R 4.6.1 compiles A&S 26.7.8 out (#ifdef R_version_le_260): pt(3, 4e5) and
        // pt(3, 400001) both come from pbeta, and differ from pnorm(3)
        assert_near(
            pt(3.0, 4e5, true, false),
            0.9986500188698515,
            4,
            "pt(3, 4e5)",
        );
        assert_near(
            pt(3.0, 400001.0, true, false),
            0.99865001887005922,
            4,
            "pt(3, 400001)",
        );
        let n: f64 = 400001.0;
        let val = 1.0 / (4.0 * n);
        let approx = pnorm(
            3.0 * (1.0 - val) / (1.0 + 3.0 * 3.0 * 2.0 * val).sqrt(),
            true,
            false,
        );
        assert_ne!(pt(3.0, n, true, false), approx);
    }
}

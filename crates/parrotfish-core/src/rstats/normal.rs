//! R's normal distribution (R 4.6.1, `src/nmath/`): the distribution function and quantile,
//! `pnorm` (`pnorm.c`, Cody's algorithm, `pnorm_both`) and `qnorm` (`qnorm.c`, Wichura's AS 241
//! with R's asymptotic tail), for mean 0 and standard deviation 1, which is how Student's t
//! calls them; and the density `dnorm` (`dnorm.c`), which the kernel densities call.

#![allow(
    clippy::excessive_precision, // R's coefficients, digit for digit
    clippy::unreadable_literal,
    clippy::float_cmp,           // as in R's C
)]

use crate::rnum::CMath;
use std::f64::consts::SQRT_2;

/// `M_1_SQRT_2PI`: 1/sqrt(2 pi).
const M_1_SQRT_2PI: f64 = 0.398_942_280_401_432_677_939_946_059_934;
/// `M_SQRT_32`: sqrt(32).
const M_SQRT_32: f64 = 5.656_854_249_492_380_195_206_754_896_838;
/// `M_2PI`: 2 pi.
const M_2PI: f64 = std::f64::consts::TAU;

/// R's `pnorm(x, 0, 1, lower.tail, log.p)` (`pnorm5`).
pub(crate) fn pnorm(x: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x.is_nan() {
        return x;
    }
    // (x - mu) / sigma with mu = 0, sigma = 1
    let p = x;
    if !p.is_finite() {
        // (x < mu) ? R_DT_0 : R_DT_1
        let (d0, d1) = if log_p {
            (f64::NEG_INFINITY, 0.0)
        } else {
            (0.0, 1.0)
        };
        let lower = x < 0.0;
        return if lower == lower_tail { d0 } else { d1 };
    }
    let (cum, ccum) = pnorm_both(p, if lower_tail { 0 } else { 1 }, log_p);
    if lower_tail { cum } else { ccum }
}

/// R's `pnorm_both(x, &cum, &ccum, i_tail, log_p)`: `i_tail` 0, 1 or 2 asks for the lower,
/// the upper or both tails; the tail not asked for may be left at 0.
#[allow(clippy::too_many_lines)]
fn pnorm_both(x: f64, i_tail: i32, log_p: bool) -> (f64, f64) {
    const A: [f64; 5] = [
        2.2352520354606839287,
        161.02823106855587881,
        1067.6894854603709582,
        18154.981253343561249,
        0.065682337918207449113,
    ];
    const B: [f64; 4] = [
        47.20258190468824187,
        976.09855173777669322,
        10260.932208618978205,
        45507.789335026729956,
    ];
    const C: [f64; 9] = [
        0.39894151208813466764,
        8.8831497943883759412,
        93.506656132177855979,
        597.27027639480026226,
        2494.5375852903726711,
        6848.1904505362823326,
        11602.651437647350124,
        9842.7148383839780218,
        1.0765576773720192317e-8,
    ];
    const D: [f64; 8] = [
        22.266688044328115691,
        235.38790178262499861,
        1519.377599407554805,
        6485.558298266760755,
        18615.571640885098091,
        34900.952721145977266,
        38912.003286093271411,
        19685.429676859990727,
    ];
    const P: [f64; 6] = [
        0.21589853405795699,
        0.1274011611602473639,
        0.022235277870649807,
        0.001421619193227893466,
        2.9112874951168792e-5,
        0.02307344176494017303,
    ];
    const Q: [f64; 5] = [
        1.28426009614491121,
        0.468238212480865118,
        0.0659881378689285515,
        0.00378239633202758244,
        7.29751555083966205e-5,
    ];

    let mut cum = 0.0;
    let mut ccum = 0.0;
    if x.is_nan() {
        return (x, x);
    }
    let eps = f64::EPSILON * 0.5;
    // i_tail in {0,1,2} =^= {lower, upper, both}
    let lower = i_tail != 1;
    let upper = i_tail != 0;

    // d_2(x) = ldexp(x, -1) == x / 2 "perfectly"
    let d_2 = |v: f64| v / 2.0;
    // do_del(X): the tail from temp, in two exact-ish pieces
    let do_del = |xx: f64, temp: f64, cum: &mut f64, ccum: &mut f64| {
        // xsq = ldexp(trunc(ldexp(X, 4)), -4)
        let xsq = (xx * 16.0).trunc() / 16.0;
        let del = (xx - xsq) * (xx + xsq);
        if log_p {
            *cum = (-xsq * d_2(xsq)) - d_2(del) + temp.c_log();
            if (lower && x > 0.0) || (upper && x <= 0.0) {
                *ccum = (-(-xsq * d_2(xsq)).c_exp() * (-d_2(del)).c_exp() * temp).c_log1p();
            }
        } else {
            *cum = (-xsq * d_2(xsq)).c_exp() * (-d_2(del)).c_exp() * temp;
            *ccum = 1.0 - *cum;
        }
    };
    // swap_tail: if (x > 0.) swap  ccum <--> cum
    let swap_tail = |cum: &mut f64, ccum: &mut f64| {
        if x > 0.0 {
            let temp = *cum;
            if lower {
                *cum = *ccum;
            }
            *ccum = temp;
        }
    };

    let y = x.abs();
    if y <= 0.67448975 {
        // qnorm(3/4) = .6744.... -- earlier had 0.66291
        let (xnum, xden);
        if y > eps {
            let xsq = x * x;
            let mut n = A[4] * xsq;
            let mut d = xsq;
            for i in 0..3 {
                n = (n + A[i]) * xsq;
                d = (d + B[i]) * xsq;
            }
            (xnum, xden) = (n, d);
        } else {
            (xnum, xden) = (0.0, 0.0);
        }
        let temp = x * (xnum + A[3]) / (xden + B[3]);
        if lower {
            cum = 0.5 + temp;
        }
        if upper {
            ccum = 0.5 - temp;
        }
        if log_p {
            if lower {
                cum = cum.c_log();
            }
            if upper {
                ccum = ccum.c_log();
            }
        }
    } else if y <= M_SQRT_32 {
        // Evaluate pnorm for 0.674.. = qnorm(3/4) < |x| <= sqrt(32) ~= 5.657
        let mut xnum = C[8] * y;
        let mut xden = y;
        for i in 0..7 {
            xnum = (xnum + C[i]) * y;
            xden = (xden + D[i]) * y;
        }
        let temp = (xnum + C[7]) / (xden + D[7]);
        do_del(y, temp, &mut cum, &mut ccum);
        swap_tail(&mut cum, &mut ccum);
    } else if (log_p && y < 1e170)
        || (lower && -38.4674 < x && x < 8.2924)
        || (upper && -8.2924 < x && x < 38.4674)
    {
        // Evaluate pnorm for x in (-37.5, -5.657) union (5.657, 37.5)
        let xsq = 1.0 / (x * x); // (1./x)*(1./x) might be better
        let mut xnum = P[5] * xsq;
        let mut xden = xsq;
        for i in 0..4 {
            xnum = (xnum + P[i]) * xsq;
            xden = (xden + Q[i]) * xsq;
        }
        let mut temp = xsq * (xnum + P[4]) / (xden + Q[4]);
        temp = (M_1_SQRT_2PI - temp) / y;
        do_del(x, temp, &mut cum, &mut ccum);
        swap_tail(&mut cum, &mut ccum);
    } else {
        // large |x| such that probs are 0 or 1
        let (d0, d1) = if log_p {
            (f64::NEG_INFINITY, 0.0)
        } else {
            (0.0, 1.0)
        };
        if x > 0.0 {
            cum = d1;
            ccum = d0;
        } else {
            cum = d0;
            ccum = d1;
        }
    }
    (cum, ccum)
}

/// R's `qnorm(p, 0, 1, lower.tail, log.p)` (`qnorm5`, AS 241).
#[allow(clippy::too_many_lines)]
pub(crate) fn qnorm(p: f64, lower_tail: bool, log_p: bool) -> f64 {
    if p.is_nan() {
        return p;
    }
    // R_Q_P01_boundaries(p, ML_NEGINF, ML_POSINF)
    if let Some(boundary) = q_p01_boundaries(p, lower_tail, log_p, f64::NEG_INFINITY, f64::INFINITY)
    {
        return boundary;
    }
    let p_ = dt_qiv(p, lower_tail, log_p); // real lower_tail prob. p
    let q = p_ - 0.5;

    let mut val;
    if q.abs() <= 0.425 {
        // |p~ - 0.5| <= .425  <==> 0.075 <= p~ <= 0.925
        let r = 0.180625 - q * q; // = .425^2 - q^2  >= 0
        val = q
            * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r
                + 67265.770927008700853)
                * r
                + 45921.953931549871457)
                * r
                + 13731.693765509461125)
                * r
                + 1971.5909503065514427)
                * r
                + 133.14166789178437745)
                * r
                + 3.387132872796366608)
            / (((((((r * 5226.495278852854561 + 28729.085735721942674) * r
                + 39307.89580009271061)
                * r
                + 21213.794301586595867)
                * r
                + 5394.1960214247511077)
                * r
                + 687.1870074920579083)
                * r
                + 42.313330701600911252)
                * r
                + 1.0);
    } else {
        // closer than 0.075 from {0,1} boundary : r := log(p~);  p~ = min(p, 1-p) < 0.075
        let lp = if log_p && ((lower_tail && q <= 0.0) || (!lower_tail && q > 0.0)) {
            p
        } else if q > 0.0 {
            dt_civ(p, lower_tail, log_p).c_log() // 1-p
        } else {
            p_.c_log() // = R_DT_Iv(p) ^=  p
        };
        // r = sqrt( - log(min(p,1-p)) )  <==>  min(p, 1-p) = exp( - r^2 ) :
        let mut r = (-lp).sqrt();
        if r <= 5.0 {
            // <==> min(p,1-p) >= exp(-25) ~= 1.3888e-11
            r += -1.6;
            val = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r
                + 0.24178072517745061177)
                * r
                + 1.27045825245236838258)
                * r
                + 3.64784832476320460504)
                * r
                + 5.7694972214606914055)
                * r
                + 4.6303378461565452959)
                * r
                + 1.42343711074968357734)
                / (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r
                    + 0.0151986665636164571966)
                    * r
                    + 0.14810397642748007459)
                    * r
                    + 0.68976733498510000455)
                    * r
                    + 1.6763848301838038494)
                    * r
                    + 2.05319162663775882187)
                    * r
                    + 1.0);
        } else if r <= 27.0 {
            // p is very close to  0 or 1: r in (5, 27]
            r += -5.0;
            val = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r
                + 0.0012426609473880784386)
                * r
                + 0.026532189526576123093)
                * r
                + 0.29656057182850489123)
                * r
                + 1.7848265399172913358)
                * r
                + 5.4637849111641143699)
                * r
                + 6.6579046435011037772)
                / (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r
                    + 1.8463183175100546818e-5)
                    * r
                    + 7.868691311456132591e-4)
                    * r
                    + 0.0148753612908506148525)
                    * r
                    + 0.13692988092273580531)
                    * r
                    + 0.59983220655588793769)
                    * r
                    + 1.0);
        } else if r >= 6.4e8 {
            // r > 27: p is *really* close to 0 or 1 .. practically only when log_p =TRUE
            // p is *very extremely* close to 0 or 1: the asymptotic formula qn = sqrt(2*s)
            val = r * SQRT_2;
        } else {
            let s2 = -(lp * 2.0); // -ldexp(lp, 1) = -2*lp = 2s
            let mut x2 = s2 - (M_2PI * s2).c_log(); // = xs_1
            if r < 36000.0 {
                x2 = s2 - (M_2PI * x2).c_log() - 2.0 / (2.0 + x2); // == xs_2
                if r < 840.0 {
                    // 27 < r < 840
                    x2 = s2 - (M_2PI * x2).c_log()
                        + 2.0 * (-(1.0 - 1.0 / (4.0 + x2)) / (2.0 + x2)).c_log1p(); // == xs_3
                    if r < 109.0 {
                        // 27 < r < 109
                        x2 = s2 - (M_2PI * x2).c_log()
                            + 2.0
                                * (-(1.0 - (1.0 - 5.0 / (6.0 + x2)) / (4.0 + x2)) / (2.0 + x2))
                                    .c_log1p(); // == xs_4
                        if r < 55.0 {
                            // 27 < r < 55
                            x2 = s2 - (M_2PI * x2).c_log()
                                + 2.0
                                    * (-(1.0
                                        - (1.0 - (5.0 - 9.0 / (8.0 + x2)) / (6.0 + x2))
                                            / (4.0 + x2))
                                        / (2.0 + x2))
                                        .c_log1p(); // == xs_5
                        }
                    }
                }
            }
            val = x2.sqrt();
        }
        if q < 0.0 {
            val = -val;
        }
    }
    val // mu + sigma * val, with mu = 0 and sigma = 1
}

/// `R_Q_P01_boundaries(p, left, right)` (`dpq.h`): `Some` of the result for `p` outside
/// `(0, 1)` (or `(-Inf, 0)` on the log scale): NaN outside `[0, 1]` (R warns), `left` or `right`
/// at the ends.
pub(crate) fn q_p01_boundaries(
    p: f64,
    lower_tail: bool,
    log_p: bool,
    left: f64,
    right: f64,
) -> Option<f64> {
    if log_p {
        if p > 0.0 {
            return Some(f64::NAN);
        }
        if p == 0.0 {
            // upper bound
            return Some(if lower_tail { right } else { left });
        }
        if p == f64::NEG_INFINITY {
            return Some(if lower_tail { left } else { right });
        }
    } else {
        if !(0.0..=1.0).contains(&p) {
            return Some(f64::NAN);
        }
        if p == 0.0 {
            return Some(if lower_tail { left } else { right });
        }
        if p == 1.0 {
            return Some(if lower_tail { right } else { left });
        }
    }
    None
}

/// `R_DT_qIv(p)` (`dpq.h`): the lower tail probability `p` stands for.
pub(crate) fn dt_qiv(p: f64, lower_tail: bool, log_p: bool) -> f64 {
    if log_p {
        if lower_tail { p.c_exp() } else { -p.c_expm1() }
    } else if lower_tail {
        p
    } else {
        0.5 - p + 0.5
    }
}

/// `R_DT_CIv(p)` (`dpq.h`): one minus the lower tail probability `p` stands for.
fn dt_civ(p: f64, lower_tail: bool, log_p: bool) -> f64 {
    if log_p {
        if lower_tail { -p.c_expm1() } else { p.c_exp() }
    } else if lower_tail {
        0.5 - p + 0.5
    } else {
        p
    }
}

/// R's `dnorm(x, mean = mu, sd = sigma)` (`dnorm4` in `dnorm.c`, not on the log scale).
///
/// `exp(-x^2/2) / sqrt(2 pi) / sigma` of the standardised `|x|` below 5; above 5 (up to the
/// underflow boundary, 38.6) `x` is split as `x1 + x2` with `x1` a multiple of 2^-16, and the
/// density is `exp(-x1^2/2) exp((-x2/2 - x1) x2)`, as R does for accuracy.
pub(crate) fn dnorm(x: f64, mu: f64, sigma: f64) -> f64 {
    if x.is_nan() || mu.is_nan() || sigma.is_nan() {
        return x + mu + sigma;
    }
    if sigma < 0.0 {
        return f64::NAN;
    }
    if !sigma.is_finite() {
        return 0.0;
    }
    if !x.is_finite() && mu == x {
        return f64::NAN; // x-mu is NaN
    }
    if sigma == 0.0 {
        return if x == mu { f64::INFINITY } else { 0.0 };
    }
    let x = (x - mu) / sigma;
    if !x.is_finite() {
        return 0.0;
    }
    let x = x.abs();
    if x >= 2.0 * f64::MAX.sqrt() {
        return 0.0;
    }
    if x < 5.0 {
        return M_1_SQRT_2PI * (-0.5 * x * x).c_exp() / sigma;
    }
    // underflow boundary: sqrt(-2*M_LN2*(DBL_MIN_EXP + 1-DBL_MANT_DIG))
    if x > (-2.0 * std::f64::consts::LN_2 * f64::from(f64::MIN_EXP + 1 - 53)).sqrt() {
        return 0.0;
    }
    // x1 = ldexp(R_forceint(ldexp(x, 16)), -16): R_forceint is nearbyint
    let x1 = (x * 65536.0).round_ties_even() / 65536.0;
    let x2 = x - x1;
    M_1_SQRT_2PI / sigma * ((-0.5 * x1 * x1).c_exp() * ((-0.5 * x2 - x1) * x2).c_exp())
}

#[cfg(test)]
#[allow(clippy::excessive_precision)] // R's values, digit for digit
mod tests {
    use super::*;

    #[test]
    fn qnorm_follows_as241() {
        assert_eq!(qnorm(0.5, true, false), 0.0);
        // R 4.6.1: sprintf("%.17g", qnorm(c(0.025, 0.9, 1e-20)))
        assert_eq!(qnorm(0.025, true, false), -1.9599639845400538);
        assert_eq!(qnorm(0.9, true, false), 1.2815515655446008);
        assert!((qnorm(1e-20, true, false) + 9.2623400897984052).abs() <= 4.0 * f64::EPSILON * 9.3);
        assert_eq!(qnorm(0.025, false, false), -qnorm(0.025, true, false));
        assert_eq!(qnorm(0.0, true, false), f64::NEG_INFINITY);
        assert!(qnorm(1.5, true, false).is_nan());
        // log.p far in the tail (r > 27): R 4.6.1, sprintf("%.17g", qnorm(-1e5, log.p = TRUE))
        assert_eq!(qnorm(-1e5, true, true), -447.19789367852508);
        assert_eq!(qnorm(-1e5, false, true), 447.19789367852508);
    }

    #[test]
    fn pnorm_follows_cody() {
        // pnorm(0) = 1/2; symmetric; R 4.6.1: pnorm(3) = 0.9986501019683699
        assert_eq!(pnorm(0.0, true, false), 0.5);
        assert_eq!(pnorm(3.0, true, false), 0.9986501019683699);
        assert_eq!(pnorm(-3.0, false, false), pnorm(3.0, true, false));
        assert_eq!(pnorm(f64::INFINITY, true, false), 1.0);
        assert_eq!(pnorm(f64::NEG_INFINITY, true, true), f64::NEG_INFINITY);
        assert_eq!(pnorm(40.0, true, false), 1.0);
        // R 4.6.1: sprintf("%.17g", pnorm(-40, log.p = TRUE)); log() from the maths library
        assert!((pnorm(-40.0, true, true) + 804.6084420137538).abs() <= 4.0 * f64::EPSILON * 805.0);
    }
}

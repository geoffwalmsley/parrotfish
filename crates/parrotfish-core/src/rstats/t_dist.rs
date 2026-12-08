//! Student's t distribution as R computes it (R 4.6.1, `src/nmath/`): the quantile `qt` (its
//! algorithm ported from `qt.c`, with `qnorm.c`, `dt.c`, `stirlerr.c` and `bd0.c`), and the
//! upper tail probability `pt`, for whole degrees of freedom.
//!
//! R's `pt` calls `pbeta`, that is TOMS 708's `bratio` (`toms708.c`, 2300 lines), which is not
//! ported: [`pt`] sums the closed-form series of Abramowitz and Stegun (26.7.3, 26.7.4) for
//! whole degrees of freedom instead. Both are accurate to about 1e-15, so `qt`'s Newton steps,
//! which call `pt`, end within a few units in the last place of R's quantile (TECHNICAL.md,
//! "Differences between Rust and R").

use std::f64::consts::{FRAC_PI_2, LN_2, PI};

/// `M_1_SQRT_2PI`: 1/sqrt(2 pi).
const M_1_SQRT_2PI: f64 = 0.398_942_280_401_432_677_939_946_059_934;

/// R's `qt(p, df)` with `lower.tail = TRUE` (`qt.c`), for whole degrees of freedom: NaN for
/// `df = 0` (R also warns), `-Inf` at `p = 0`, `Inf` at `p = 1`, NaN outside 0 to 1.
///
/// One degree of freedom takes the Cauchy quantile, two their closed form, more Hill's (1970)
/// approximation, refined by up to 10 Taylor steps on [`pt`] as R does.
#[allow(clippy::float_cmp, clippy::many_single_char_names)] // as in R's C
pub fn qt(p: f64, df: u32) -> f64 {
    let ndf = f64::from(df);
    if p.is_nan() {
        return p;
    }
    // R_Q_P01_boundaries(p, ML_NEGINF, ML_POSINF)
    if !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    if p == 0.0 {
        return f64::NEG_INFINITY;
    }
    if p == 1.0 {
        return f64::INFINITY;
    }
    // if (ndf <= 0) ML_WARN_return_NAN; (ndf < 1: only 0 here)
    if df == 0 {
        return f64::NAN;
    }
    let eps = 1e-12;
    // neg = P < 0.5 for the lower tail; P = 2 * min(p, 1 - p)
    let neg = p < 0.5;
    let big_p = if neg { 2.0 * p } else { 2.0 * (0.5 - p + 0.5) };
    let q;
    if (ndf - 2.0).abs() < eps {
        // df ~= 2
        q = if big_p > f64::MIN_POSITIVE {
            if 3.0 * big_p < f64::EPSILON {
                1.0 / big_p.sqrt()
            } else if big_p > 0.9 {
                (1.0 - big_p) * (2.0 / (big_p * (2.0 - big_p))).sqrt()
            } else {
                (2.0 / (big_p * (2.0 - big_p)) - 2.0).sqrt()
            }
        } else {
            f64::INFINITY
        };
    } else if ndf < 1.0 + eps {
        // df ~= 1: Cauchy
        q = if big_p == 1.0 {
            0.0
        } else if big_p > 0.0 {
            1.0 / tanpi(big_p / 2.0)
        } else {
            f64::INFINITY
        };
    } else {
        q = qt_hill(p, ndf, big_p, neg);
    }
    if neg { -q } else { q }
}

/// The usual case of `qt.c` (`df > 1`, not 2): Hill's approximation and the Taylor steps.
#[allow(clippy::many_single_char_names)] // R's names
fn qt_hill(p: f64, ndf: f64, big_p: f64, is_neg_lower: bool) -> f64 {
    let mut x;
    let mut y;
    let mut log_p2 = 0.0;
    let a = 1.0 / (ndf - 0.5);
    let b = 48.0 / (a * a);
    let mut c = ((20700.0 * a / b - 98.0) * a - 16.0) * a + 96.36;
    let d = ((94.5 / (b + c) - 3.0) / b + 1.0) * (a * FRAC_PI_2).sqrt() * ndf;
    // P_ok1 = P > DBL_MIN || !log_p: TRUE without log_p
    y = (d * big_p).powf(2.0 / ndf);
    let p_ok = y >= f64::EPSILON;
    if !p_ok {
        // log_P2 = is_neg_lower ? R_D_log(p) : R_D_LExp(p) == log(P / 2)
        log_p2 = if is_neg_lower { p.ln() } else { (-p).ln_1p() };
        x = (d.ln() + LN_2 + log_p2) / ndf;
        y = (2.0 * x).exp();
    } else {
        x = 0.0;
    }
    let mut q;
    if (ndf < 2.1 && big_p > 0.5) || y > 0.05 + a {
        // Asymptotic inverse expansion about the normal
        x = if p_ok {
            qnorm(0.5 * big_p)
        } else {
            qnorm_log(log_p2)
        };
        y = x * x;
        if ndf < 5.0 {
            c += 0.3 * (ndf - 4.5) * (x + 0.6);
        }
        c += (((0.05 * d * x - 5.0) * x - 7.0) * x - 2.0) * x + b; // c = (...) * x + b + c
        y = (((((0.4 * y + 6.3) * y + 36.0) * y + 94.5) / c - y - 3.0) / b + 1.0) * x;
        y = (a * y * y).exp_m1();
        q = (ndf * y).sqrt();
    } else if !p_ok && x < -LN_2 * f64::from(f64::MANTISSA_DIGITS) {
        q = ndf.sqrt() * (-x).exp();
    } else {
        y = ((1.0 / (((ndf + 6.0) / (ndf * y) - 0.089 * d - 0.822) * (ndf + 2.0) * 3.0)
            + 0.5 / (ndf + 4.0))
            * y
            - 1.0)
            * (ndf + 1.0)
            / (ndf + 2.0)
            + 1.0 / y;
        q = (ndf * y).sqrt();
    }

    // 2-term Taylor expansion improvement (1-term = Newton), as Hill (1981)
    let m = ((f64::MAX / 2.0).sqrt() - ndf).abs();
    let mut it = 0;
    loop {
        it += 1;
        if it > 10 {
            break;
        }
        let dy = dt(q, ndf);
        if dy <= 0.0 || dy.is_nan() {
            break;
        }
        let x = (pt(q, ndf, false) - big_p / 2.0) / dy;
        if !x.is_finite() || x.abs() <= 1e-14 * q.abs() {
            break;
        }
        let f = if q.abs() < m {
            q * (ndf + 1.0) / (2.0 * (q * q + ndf))
        } else {
            (ndf + 1.0) / (2.0 * (q + ndf / q))
        };
        let del_q = x * (1.0 + x * f);
        if del_q.is_finite() && (q + del_q).is_finite() {
            q += del_q;
        } else if (q + x).is_finite() {
            q += x;
        } else {
            break;
        }
    }
    q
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
        (PI * x).tan()
    }
}

/// R's `qnorm(p, 0, 1)` (`qnorm.c`, Wichura's AS 241) for `0 < p < 1`, lower tail.
#[allow(clippy::excessive_precision, clippy::unreadable_literal)] // R's coefficients
fn qnorm(p: f64) -> f64 {
    let q = p - 0.5;
    if q.abs() <= 0.425 {
        let r = 0.180625 - q * q;
        return q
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
    }
    // r = sqrt(-log(min(p, 1 - p)))
    let lp = if q > 0.0 {
        (0.5 - p + 0.5).ln()
    } else {
        p.ln()
    };
    let val = qnorm_tail(lp);
    if q < 0.0 { -val } else { val }
}

/// R's `qnorm(lp, 0, 1, lower.tail = TRUE, log.p = TRUE)` for `lp = log(p)`, `p` below 0.075:
/// `qt`'s fallback when `(d P)^(2/df)` underflows, beyond any `p` the ported methods pass.
fn qnorm_log(lp: f64) -> f64 {
    -qnorm_tail(lp)
}

/// The tail branches of AS 241 (`qnorm.c`) for `lp = log(min(p, 1 - p))`: the deviate's
/// magnitude.
#[allow(clippy::excessive_precision, clippy::unreadable_literal)] // R's coefficients
fn qnorm_tail(lp: f64) -> f64 {
    let mut r = (-lp).sqrt();
    if r <= 5.0 {
        r += -1.6;
        (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r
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
                + 1.0)
    } else if r <= 27.0 {
        r += -5.0;
        (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r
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
                + 1.0)
    } else if r >= 6.4e8 {
        r * std::f64::consts::SQRT_2
    } else {
        let two_pi = 2.0 * PI;
        let s2 = -2.0 * lp;
        let mut x2 = s2 - (two_pi * s2).ln();
        if r < 36000.0 {
            x2 = s2 - (two_pi * x2).ln() - 2.0 / (2.0 + x2);
            if r < 840.0 {
                x2 = s2 - (two_pi * x2).ln()
                    + 2.0 * (-(1.0 - 1.0 / (4.0 + x2)) / (2.0 + x2)).ln_1p();
                if r < 109.0 {
                    x2 = s2 - (two_pi * x2).ln()
                        + 2.0
                            * (-(1.0 - (1.0 - 5.0 / (6.0 + x2)) / (4.0 + x2)) / (2.0 + x2)).ln_1p();
                    if r < 55.0 {
                        x2 = s2 - (two_pi * x2).ln()
                            + 2.0
                                * (-(1.0
                                    - (1.0 - (5.0 - 9.0 / (8.0 + x2)) / (6.0 + x2)) / (4.0 + x2))
                                    / (2.0 + x2))
                                    .ln_1p();
                    }
                }
            }
        }
        x2.sqrt()
    }
}

/// The upper tail probability `P(T > x)` of Student's t with `n` degrees of freedom, R's
/// `pt(x, n, lower.tail = FALSE)`; the lower tail with `lower_tail`. NaN for `n` that is not a
/// whole number of at least 1 (R: NaN for `n <= 0`; `pbeta` for the rest, not ported).
///
/// For `0 <= x <= sqrt(n)`, with `theta = atan(x / sqrt(n))` (Abramowitz and Stegun 26.7.3 and
/// 26.7.4): for even `n`, `(1 - sin(theta) (1 + cos^2/2 + 1*3/(2*4) cos^4 + ...)) / 2`; for odd
/// `n`, `(pi/2 - theta - sin(theta) cos(theta) (1 + 2/3 cos^2 + 2*4/(3*5) cos^4 + ...)) / pi`.
/// Further out these subtract nearly equal numbers, so there the upper tail is
/// `I_z(n/2, 1/2) / 2` with `z = n / (n + x^2) < 1/2`, by the hypergeometric series of the
/// incomplete beta, whose terms are all positive: `dt(x, n) sqrt(n + x^2) / n` times
/// `sum_k (1/2)_k / k! * (n/2) / (n/2 + k) * z^k`.
#[allow(clippy::float_cmp)] // whole numbers are meant
pub fn pt(x: f64, n: f64, lower_tail: bool) -> f64 {
    if x.is_nan() || n.is_nan() {
        return x + n;
    }
    if n <= 0.0 || n != n.floor() || n.is_infinite() {
        return f64::NAN;
    }
    if x < 0.0 {
        return pt(-x, n, !lower_tail);
    }
    let upper = if x.is_infinite() {
        0.0
    } else {
        upper_tail(x, n)
    };
    if lower_tail { 0.5 - upper + 0.5 } else { upper }
}

/// `P(T > x)` for `x >= 0` and whole `n >= 1`.
fn upper_tail(x: f64, n: f64) -> f64 {
    if x * x > n {
        return far_upper_tail(x, n);
    }
    let sqrt_n = n.sqrt();
    let r = x.hypot(sqrt_n);
    let (sin, cos) = (x / r, sqrt_n / r);
    let cos2 = cos * cos;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // whole, positive n
    let n_int = n as u64;
    if n_int.is_multiple_of(2) {
        // 1 + 1/2 cos^2 + 1*3/(2*4) cos^4 + ... (n/2 terms)
        let (mut term, mut sum) = (1.0_f64, 1.0_f64);
        for k in 1..(n_int / 2) {
            #[allow(clippy::cast_precision_loss)]
            let k = k as f64;
            term *= cos2 * (2.0 * k - 1.0) / (2.0 * k);
            sum += term;
        }
        0.5 * (1.0 - sin * sum)
    } else {
        // 1 + 2/3 cos^2 + 2*4/(3*5) cos^4 + ... ((n - 1)/2 terms)
        let (mut term, mut sum) = (1.0_f64, if n_int == 1 { 0.0 } else { 1.0 });
        for k in 1..(n_int.saturating_sub(1) / 2) {
            #[allow(clippy::cast_precision_loss)]
            let k = k as f64;
            term *= cos2 * (2.0 * k) / (2.0 * k + 1.0);
            sum += term;
        }
        // pi/2 - theta = atan2(sqrt(n), x)
        (sqrt_n.atan2(x) - sin * cos * sum) / PI
    }
}

/// `P(T > x)` for `x^2 > n`: `I_z(a, 1/2) / 2` with `a = n/2`, `z = n / (n + x^2)`, as
/// `z^a / (a B(a, 1/2)) * sum_k (1/2)_k / k! * a / (a + k) * z^k`, whose factor in front is
/// `2 dt(x, n) sqrt(n + x^2) / n`.
fn far_upper_tail(x: f64, n: f64) -> f64 {
    let a = n / 2.0;
    let r = x.hypot(n.sqrt());
    let z = n / (r * r);
    let (mut term, mut sum) = (1.0_f64, 1.0_f64);
    let mut k = 1.0_f64;
    loop {
        term *= (k - 0.5) / k * z;
        let add = term * a / (a + k);
        if add <= sum * f64::EPSILON / 4.0 {
            break;
        }
        sum += add;
        k += 1.0;
    }
    dt(x, n) * r / n * sum
}

/// R's `dt(x, n)` (`dt.c`): the density of Student's t, for `n` a whole number of at least 1.
fn dt(x: f64, n: f64) -> f64 {
    if x.is_nan() || n.is_nan() {
        return x + n;
    }
    if n <= 0.0 {
        return f64::NAN;
    }
    if !x.is_finite() {
        return 0.0;
    }
    let t = -bd0(n / 2.0, (n + 1.0) / 2.0) + stirlerr((n + 1.0) / 2.0) - stirlerr(n / 2.0);
    let x2n = x * x / n;
    let lrg_x2n = x2n > 1.0 / f64::EPSILON;
    let (u, l_x2n, ax);
    if lrg_x2n {
        ax = x.abs();
        l_x2n = ax.ln() - n.ln() / 2.0;
        u = n * l_x2n;
    } else if x2n > 0.2 {
        ax = 0.0;
        l_x2n = (1.0 + x2n).ln() / 2.0;
        u = n * l_x2n;
    } else {
        ax = 0.0;
        l_x2n = x2n.ln_1p() / 2.0;
        u = -bd0(n / 2.0, (n + x * x) / 2.0) + x * x / 2.0;
    }
    let i_sqrt = if lrg_x2n {
        n.sqrt() / ax
    } else {
        (-l_x2n).exp()
    };
    (t - u).exp() * M_1_SQRT_2PI * i_sqrt
}

/// R's `bd0(x, np)` (`bd0.c`, Loader's): `x log(x/np) + np - x`, by a series when `x` is near
/// `np`.
#[allow(clippy::float_cmp)] // as in R's C
fn bd0(x: f64, np: f64) -> f64 {
    if !x.is_finite() || !np.is_finite() || np == 0.0 {
        return f64::NAN;
    }
    if (x - np).abs() < 0.1 * (x + np) {
        let d = x - np;
        let mut v = d / (x + np);
        if d != 0.0 && v == 0.0 {
            let x_ = x / 4.0;
            let n_ = np / 4.0;
            v = (x_ - n_) / (x_ + n_);
        }
        let mut s = d / 2.0 * v; // ldexp(d, -1) * v
        if (2.0 * s).abs() < f64::MIN_POSITIVE {
            return 2.0 * s;
        }
        let mut ej = x * v;
        v *= v;
        for j in 1..1000 {
            ej *= v;
            let s_ = s;
            s += ej / f64::from((j << 1) + 1);
            if s == s_ {
                return 2.0 * s;
            }
        }
    }
    let lg_x_n = if (x / np).is_finite() {
        (x / np).ln()
    } else {
        x.ln() - np.ln()
    };
    if x > np {
        x * (lg_x_n - 1.0) + np
    } else {
        x * lg_x_n + np - x
    }
}

/// R's `stirlerr(n)` (`stirlerr.c`): `log(n!) - log(sqrt(2 pi n) (n/e)^n)`, for `n` a
/// multiple of 1/2 (as `dt` of whole degrees of freedom calls it): a table up to 15, a series
/// above.
#[allow(
    clippy::float_cmp,
    clippy::excessive_precision,
    clippy::unreadable_literal,
    clippy::too_many_lines
)] // as in R's C
fn stirlerr(n: f64) -> f64 {
    const S0: f64 = 0.083333333333333333333; // 1/12
    const S1: f64 = 0.00277777777777777777778; // 1/360
    const S2: f64 = 0.00079365079365079365079365; // 1/1260
    const S3: f64 = 0.000595238095238095238095238; // 1/1680
    const S4: f64 = 0.0008417508417508417508417508; // 1/1188
    const S5: f64 = 0.0019175269175269175269175262; // 691/360360
    const S6: f64 = 0.0064102564102564102564102561; // 1/156
    const S7: f64 = 0.029550653594771241830065352; // 3617/122400
    const S8: f64 = 0.17964437236883057316493850; // 43867/244188
    const S9: f64 = 1.3924322169059011164274315; // 174611/125400
    const S10: f64 = 13.402864044168391994478957; // 77683/5796
    const S11: f64 = 156.84828462600201730636509; // 236364091/1506960
    const S12: f64 = 2193.1033333333333333333333; // 657931/300
    const S13: f64 = 36108.771253724989357173269; // 3392780147/93960
    const S14: f64 = 691472.26885131306710839498; // 1723168255201/2492028
    const S15: f64 = 15238221.539407416192283370; // 7709321041217/505920
    const S16: f64 = 382900751.39141414141414141; // 151628697551/396
    const SFERR_HALVES: [f64; 31] = [
        0.0,
        0.1534264097200273452913848,
        0.0810614667953272582196702,
        0.0548141210519176538961390,
        0.0413406959554092940938221,
        0.03316287351993628748511048,
        0.02767792568499833914878929,
        0.02374616365629749597132920,
        0.02079067210376509311152277,
        0.01848845053267318523077934,
        0.01664469118982119216319487,
        0.01513497322191737887351255,
        0.01387612882307074799874573,
        0.01281046524292022692424986,
        0.01189670994589177009505572,
        0.01110455975820691732662991,
        0.010411265261972096497478567,
        0.009799416126158803298389475,
        0.009255462182712732917728637,
        0.008768700134139385462952823,
        0.008330563433362871256469318,
        0.007934114564314020547248100,
        0.007573675487951840794972024,
        0.007244554301320383179543912,
        0.006942840107209529865664152,
        0.006665247032707682442354394,
        0.006408994188004207068439631,
        0.006171712263039457647532867,
        0.005951370112758847735624416,
        0.005746216513010115682023589,
        0.005554733551962801371038690,
    ];
    if n <= 23.5 {
        let nn = n + n;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 0 <= nn <= 30
        if n <= 15.0 && nn == nn.trunc() {
            return SFERR_HALVES[nn as usize];
        }
        // n <= 5.25 calls lgamma in R: not reached for multiples of 1/2
        let nn = n * n;
        if n > 12.8 {
            return (S0 - (S1 - (S2 - (S3 - (S4 - (S5 - S6 / nn) / nn) / nn) / nn) / nn) / nn) / n;
        }
        if n > 12.3 {
            return (S0
                - (S1 - (S2 - (S3 - (S4 - (S5 - (S6 - S7 / nn) / nn) / nn) / nn) / nn) / nn) / nn)
                / n;
        }
        if n > 8.9 {
            return (S0
                - (S1
                    - (S2 - (S3 - (S4 - (S5 - (S6 - (S7 - S8 / nn) / nn) / nn) / nn) / nn) / nn)
                        / nn)
                    / nn)
                / n;
        }
        if n > 7.3 {
            return (S0
                - (S1
                    - (S2
                        - (S3
                            - (S4
                                - (S5
                                    - (S6 - (S7 - (S8 - (S9 - S10 / nn) / nn) / nn) / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / n;
        }
        if n > 6.6 {
            return (S0
                - (S1
                    - (S2
                        - (S3
                            - (S4
                                - (S5
                                    - (S6
                                        - (S7
                                            - (S8
                                                - (S9
                                                    - (S10 - (S11 - S12 / nn) / nn) / nn)
                                                    / nn)
                                                / nn)
                                            / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / n;
        }
        if n > 6.1 {
            return (S0
                - (S1
                    - (S2
                        - (S3
                            - (S4
                                - (S5
                                    - (S6
                                        - (S7
                                            - (S8
                                                - (S9
                                                    - (S10
                                                        - (S11
                                                            - (S12
                                                                - (S13 - S14 / nn)
                                                                    / nn)
                                                                / nn)
                                                            / nn)
                                                        / nn)
                                                    / nn)
                                                / nn)
                                            / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / n;
        }
        return (S0
            - (S1
                - (S2
                    - (S3
                        - (S4
                            - (S5
                                - (S6
                                    - (S7
                                        - (S8
                                            - (S9
                                                - (S10
                                                    - (S11
                                                        - (S12
                                                            - (S13
                                                                - (S14
                                                                    - (S15
                                                                        - S16 / nn)
                                                                        / nn)
                                                                    / nn)
                                                                / nn)
                                                            / nn)
                                                        / nn)
                                                    / nn)
                                                / nn)
                                            / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / nn)
            / n;
    }
    let nn = n * n;
    if n > 15.7e6 {
        return S0 / n;
    }
    if n > 6180.0 {
        return (S0 - S1 / nn) / n;
    }
    if n > 205.0 {
        return (S0 - (S1 - S2 / nn) / nn) / n;
    }
    if n > 86.0 {
        return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n;
    }
    if n > 27.0 {
        return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n;
    }
    (S0 - (S1 - (S2 - (S3 - (S4 - S5 / nn) / nn) / nn) / nn) / nn) / n
}

#[cfg(test)]
#[allow(clippy::float_cmp, clippy::excessive_precision)] // R's values, digit for digit
mod tests {
    use super::*;

    #[test]
    fn qt_boundaries_and_closed_forms() {
        assert!(qt(0.975, 0).is_nan());
        assert!(qt(f64::NAN, 3).is_nan());
        assert!(qt(1.5, 3).is_nan());
        assert_eq!(qt(0.0, 3), f64::NEG_INFINITY);
        assert_eq!(qt(1.0, 3), f64::INFINITY);
        // df = 2: sqrt(2/(P(2-P)) - 2), P = 0.05
        let big_p: f64 = 2.0 * (0.5 - 0.975 + 0.5);
        assert_eq!(qt(0.975, 2), (2.0 / (big_p * (2.0 - big_p)) - 2.0).sqrt());
        assert_eq!(qt(0.5, 2), 0.0);
        // not symmetric, as in R: P is 2 p below 1/2 and 2 (1 - p) above
        // (R 4.6.1: qt(0.025, 2) is -4.3026527297494637, qt(0.975, 2) 4.3026527297494619)
        let big_p: f64 = 2.0 * 0.025;
        assert_eq!(qt(0.025, 2), -(2.0 / (big_p * (2.0 - big_p)) - 2.0).sqrt());
    }

    #[test]
    fn qt_975_matches_r_within_close() {
        // R 4.6.1: sprintf("%.17g", qt(0.975, df)) for these df. R's Newton steps take pt from
        // pbeta, and stop once a step is below 1e-14 of q, so a pt a few ulp away from R's
        // moves q by up to ~20 ulp (TECHNICAL.md, "Student's t quantile").
        let r = [
            (1, 12.706204736174694),
            (2, 4.3026527297494619),
            (3, 3.1824463052837078),
            (4, 2.7764451051977934),
            (5, 2.5705818356363137),
            (10, 2.2281388519862739),
            (11, 2.2009851600916388),
            (30, 2.0422724563012378),
            (100, 1.9839715185235516),
            (1000, 1.9623390808264076),
        ];
        for (df, expected) in r {
            let q = qt(0.975, df);
            assert!(
                (q - expected).abs() <= 1e-13 * expected,
                "df = {df}: {q} vs R {expected}"
            );
        }
    }

    #[test]
    fn pt_is_the_t_distribution() {
        // pt(0) = 1/2; symmetric; Cauchy for n = 1: P(T > 1) = 1/4
        assert_eq!(pt(0.0, 5.0, false), 0.5);
        assert!((pt(1.0, 1.0, false) - 0.25).abs() < 1e-16);
        // n = 2: P(T > x) = (1 - x/sqrt(2 + x^2))/2; x = 1: (1 - 1/sqrt(3))/2
        assert!((pt(1.0, 2.0, false) - (1.0 - 1.0 / 3f64.sqrt()) / 2.0).abs() < 1e-16);
        assert!((pt(-1.3, 7.0, false) - pt(1.3, 7.0, true)).abs() < 1e-16);
        assert_eq!(pt(f64::INFINITY, 4.0, false), 0.0);
        assert!(pt(1.0, 0.0, false).is_nan());
        assert!(pt(1.0, 2.5, false).is_nan());
        // R 4.6.1: sprintf("%.17g", pt(c(1, 1.3, 2.2281388519649385), c(1, 7, 10), lower.tail = FALSE))
        for (x, n, r) in [
            (1.0, 1.0, 0.24999999999999978),
            (1.3, 7.0, 0.11738391769618854),
            (2.2281388519649385, 10.0, 0.025000000000904309),
        ] {
            assert!((pt(x, n, false) - r).abs() <= 1e-15 * r, "pt({x}, {n})");
        }
    }

    #[test]
    fn qnorm_follows_as241() {
        assert_eq!(qnorm(0.5), 0.0);
        // R 4.6.1: sprintf("%.17g", qnorm(c(0.025, 0.9, 1e-20)))
        assert_eq!(qnorm(0.025), -1.9599639845400538);
        assert_eq!(qnorm(0.9), 1.2815515655446008);
        assert!((qnorm(1e-20) + 9.2623400897984052).abs() <= 4.0 * f64::EPSILON * 9.3);
    }

    #[test]
    fn stirlerr_and_bd0() {
        // stirlerr(n) = lgamma(n + 1) - (n + 1/2) log(n) + n - log(2 pi)/2; n = 1: 1 - log(2 pi)/2
        assert_eq!(stirlerr(1.0), 0.0810614667953272582196702);
        let s = stirlerr(40.0);
        let exact =
            1.0 / (12.0 * 40.0) - 1.0 / (360.0 * 40f64.powi(3)) + 1.0 / (1260.0 * 40f64.powi(5));
        assert!((s - exact).abs() < 1e-14);
        // bd0(x, x) = 0; bd0(1, 2) = log(1/2) + 2 - 1
        assert_eq!(bd0(3.0, 3.0), 0.0);
        assert!((bd0(1.0, 2.0) - (0.5f64.ln() + 1.0)).abs() < 1e-15);
    }
}

//! R's floating-point arithmetic, where it differs from Rust's: reductions, `exp()`, `sin()`
//! and `^`.
//!
//! R accumulates `sum()` and `mean()` of doubles in `long double`: 80-bit on x86_64 Linux
//! and Windows, 128-bit on aarch64 Linux, plain double on macOS arm64. `mean()` then makes a
//! second pass to correct the rounding of the first (`real_mean` in R's `summary.c`). So R
//! itself gives slightly different results on different platforms, and a plain left-to-right
//! `f64` sum differs from all of them in the last bits.
//!
//! The reductions use compensated (double-double) arithmetic, which, like R's extended
//! accumulator, gives the double nearest to the exact result in almost every case.
//! TECHNICAL.md, "Summation", has the differences measured against R.
//!
//! R's `exp()` and `sin()` of a vector, and its `^`, special-case some arguments before they
//! call the C library ([`exp`], [`sin`], [`pow`]; R 4.6.1, `src/main/arithmetic.c`), so they
//! can differ from [`f64::exp`], [`f64::sin`] and [`f64::powf`] in the last bit. The C library
//! itself (glibc in the R reference image) can differ from Rust's maths library in the last
//! bit too; TECHNICAL.md, "Maths library", has the measured differences.

/// Neumaier's compensated summation: the rounded sum and the rounding error it lost.
fn compensated_sum(xs: impl IntoIterator<Item = f64>) -> (f64, f64) {
    let mut sum = 0.0_f64;
    let mut compensation = 0.0_f64;
    for x in xs {
        let t = sum + x;
        compensation += if sum.abs() >= x.abs() {
            (sum - t) + x
        } else {
            (x - t) + sum
        };
        sum = t;
    }
    (sum, compensation)
}

/// R's `sum(x)` of doubles. Infinite and NaN values propagate as in R.
pub(crate) fn sum(xs: impl IntoIterator<Item = f64>) -> f64 {
    let (s, c) = compensated_sum(xs);
    if s.is_finite() { s + c } else { s }
}

/// R's `mean(x)` of doubles; NaN for an empty slice, as in R.
pub(crate) fn mean(xs: &[f64]) -> f64 {
    #[allow(clippy::cast_precision_loss)] // exact below 2^53 elements
    let n = xs.len() as f64;
    let (s, c) = compensated_sum(xs.iter().copied());
    if !s.is_finite() {
        return s / n;
    }
    let q = s / n;
    // The remainder (s + c) - q n, with q n computed exactly by the fused multiply-add: the
    // correction R's second pass makes with its long double accumulator.
    let r = (-q).mul_add(n, s) + c;
    q + r / n
}

/// R's `exp(x)` for an element of a vector (R 4.6.1, `arithmetic.c`: `math1_ari` with `Rexp`):
/// 1 at 0, `1 + x` where `|x| <= sqrt(DBL_EPSILON)` (2^-26), and C's `exp(x)` elsewhere.
///
/// `1 + x` is not always the double nearest `exp(x)`: `exp(-2^-26)` is `1 - 2^-26 + 2^-53`,
/// one unit in the last place above `1 - 2^-26`. Byte-compiled R code (TropFishR's
/// functions) calls C's `exp` directly for a length-1 argument (`FastMath1` in R's `eval.c`),
/// without this shortcut: use [`f64::exp`] there.
pub(crate) fn exp(x: f64) -> f64 {
    // math1_ari: if (x == arg) y = res, with arg = 0, res = 1
    if x == 0.0 {
        return 1.0;
    }
    // Rexp: (fabs(x) <= sqrt(DBL_EPSILON)) ? 1. + x : exp(x)
    if x.abs() <= f64::EPSILON.sqrt() {
        1.0 + x
    } else {
        x.exp()
    }
}

/// R's `sin(x)` for an element of a vector (R 4.6.1, `arithmetic.c`: `math1_ari` with `Rsin`):
/// +0 at +0 and -0, `x` where `|x| <= sqrt(3 DBL_EPSILON)`, and C's `sin(x)` elsewhere.
///
/// Byte-compiled R code calls C's `sin` directly for a length-1 argument (`math1funs` in R's
/// `eval.c`), which keeps the sign of -0: use [`f64::sin`] there.
pub(crate) fn sin(x: f64) -> f64 {
    // math1_ari: if (x == arg) y = res, with arg = 0, res = 0 (so sin(-0) is +0)
    if x == 0.0 {
        return 0.0;
    }
    // Rsin: f_x_x(x, sin, sqrt(3. * DBL_EPSILON)), x itself where |x| <= that bound
    if x.abs() <= (3.0 * f64::EPSILON).sqrt() {
        x
    } else {
        x.sin()
    }
}

/// R's `x ^ y` for doubles (R 4.6.1: `R_POW` in `arithmetic.h`, `R_pow` in `arithmetic.c`),
/// for the vectorised operator and the byte-code one alike.
///
/// Small integer powers are multiplied out: `x * x` for `y = 2`, `x * x * x` for `y = 3` and
/// `x * x * x * x` for `y = 4` where `-11 <= x <= 11`, which can differ from C's `pow` in the
/// last bit. Otherwise C's `pow` for finite arguments ([`f64::powf`]; R uses `powl` only on
/// 64-bit Windows), and R's own rules for zero, NaN and infinite ones, which differ from IEEE
/// `pow` in places: `(-1) ^ Inf` is NaN (IEEE: 1), `(-Inf) ^ 0.5` is NaN (IEEE: Inf).
#[allow(clippy::float_cmp)] // R_pow compares its arguments exactly
pub(crate) fn pow(x: f64, y: f64) -> f64 {
    // R_POW: y == 2.0 ? x * x : R_pow(x, y); R_pow checks y == 2 first as well
    if y == 2.0 {
        return x * x;
    }
    if x == 1.0 || y == 0.0 {
        return 1.0;
    }
    if x == 0.0 {
        return if y > 0.0 {
            0.0
        } else if y < 0.0 {
            f64::INFINITY
        } else {
            y // NaN
        };
    }
    if (-11.0..=11.0).contains(&x) {
        if y == 4.0 {
            return x * x * x * x;
        }
        if y == 3.0 {
            return x * x * x;
        }
    }
    if x.is_finite() && y.is_finite() {
        return x.powf(y);
    }
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if !x.is_finite() {
        if x > 0.0 {
            // Inf ^ y
            return if y < 0.0 { 0.0 } else { f64::INFINITY };
        }
        // (-Inf) ^ n for an integer n; R's myfmod(y, 2.) is y % 2 for the integers here
        // (y > 0, since y == 0 and y < 0 returned above or below)
        if y.is_finite() && y == y.floor() {
            return if y < 0.0 {
                0.0
            } else if y % 2.0 != 0.0 {
                x
            } else {
                -x
            };
        }
    }
    if !y.is_finite() && x >= 0.0 {
        return if y > 0.0 {
            // y == +Inf
            if x >= 1.0 { f64::INFINITY } else { 0.0 }
        } else if x < 1.0 {
            // y == -Inf
            f64::INFINITY
        } else {
            0.0
        };
    }
    // all other cases: (-Inf) ^ {+-Inf, non-integer}; (negative) ^ {+-Inf}
    f64::NAN
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant: these check bit-for-bit results
mod tests {
    use super::*;

    #[test]
    fn sum_is_compensated() {
        // A naive left-to-right sum gives 0.
        assert_eq!(sum([1e16, 1.0, -1e16]), 1.0);
        assert_eq!(sum([0.1, 0.2, 0.3]), 0.6);
        assert_eq!(sum(std::iter::empty()), 0.0);
    }

    #[test]
    fn sum_propagates_non_finite_values_like_r() {
        assert_eq!(sum([1.0, f64::INFINITY]), f64::INFINITY);
        assert!(sum([f64::INFINITY, f64::NEG_INFINITY]).is_nan());
        assert!(sum([1.0, f64::NAN]).is_nan());
    }

    #[test]
    fn mean_is_correctly_rounded() {
        assert_eq!(mean(&[1.0, 2.0, 4.0]), 7.0 / 3.0);
        assert_eq!(mean(&[0.1, 0.2, 0.3]), 0.2);
        assert_eq!(mean(&[3.0]), 3.0);
        assert!(mean(&[]).is_nan());
    }

    const EPS_26: f64 = 1.0 / 67_108_864.0; // 2^-26 = sqrt(DBL_EPSILON)

    #[test]
    fn exp_takes_one_plus_x_for_tiny_arguments() {
        assert_eq!(exp(0.0), 1.0);
        assert_eq!(exp(-0.0), 1.0);
        // C's exp(-2^-26) is 1 - 2^-26 + 2^-53; R's exp() of a vector gives 1 - 2^-26.
        assert_eq!(exp(-EPS_26), 1.0 - EPS_26);
        assert_eq!((-EPS_26).exp(), 1.0 - EPS_26 + EPS_26 * EPS_26 / 2.0);
        assert_eq!(exp(EPS_26), 1.0 + EPS_26);
        // Beyond 2^-26, C's exp.
        let x = 1.5 * EPS_26;
        assert_eq!(exp(-x), (-x).exp());
        assert_eq!(exp(1.0), 1.0_f64.exp());
        assert_eq!(exp(f64::NEG_INFINITY), 0.0);
        assert!(exp(f64::NAN).is_nan());
    }

    #[test]
    fn sin_takes_x_for_tiny_arguments_and_drops_the_sign_of_zero() {
        assert!(sin(-0.0).is_sign_positive());
        assert!((-0.0_f64).sin().is_sign_negative());
        let bound = (3.0 * f64::EPSILON).sqrt();
        assert_eq!(sin(1e-9), 1e-9);
        assert_eq!(sin(-bound), -bound);
        assert_eq!(sin(1.0), 1.0_f64.sin());
        assert!(sin(f64::INFINITY).is_nan());
    }

    #[test]
    fn pow_multiplies_small_integer_powers() {
        let x = 1.1;
        assert_eq!(pow(x, 2.0), x * x);
        assert_eq!(pow(x, 3.0), x * x * x);
        assert_eq!(pow(x, 4.0), x * x * x * x);
        assert_eq!(pow(-11.0, 3.0), -1331.0);
        // Beyond |x| <= 11, C's pow.
        assert_eq!(pow(12.5, 3.0), 12.5_f64.powf(3.0));
        assert_eq!(pow(x, 1.0), x);
        assert_eq!(pow(x, 0.5), x.powf(0.5));
        assert!(pow(-0.5, 0.5).is_nan());
    }

    #[test]
    fn pow_follows_r_for_zero_nan_and_infinity() {
        assert_eq!(pow(1.0, f64::NAN), 1.0);
        assert_eq!(pow(f64::NAN, 0.0), 1.0);
        assert_eq!(pow(0.0, 0.5), 0.0);
        assert!(pow(-0.0, 1.0).is_sign_positive()); // IEEE pow gives -0
        assert_eq!(pow(0.0, -1.0), f64::INFINITY);
        assert!(pow(0.0, f64::NAN).is_nan());
        assert!(pow(2.0, f64::NAN).is_nan());
        assert_eq!(pow(f64::INFINITY, -1.0), 0.0);
        assert_eq!(pow(f64::INFINITY, 0.5), f64::INFINITY);
        assert_eq!(pow(f64::NEG_INFINITY, 3.0), f64::NEG_INFINITY);
        assert_eq!(pow(f64::NEG_INFINITY, 1.0), f64::NEG_INFINITY);
        assert_eq!(pow(f64::NEG_INFINITY, 2.0), f64::INFINITY);
        assert_eq!(pow(f64::NEG_INFINITY, -1.0), 0.0);
        assert!(pow(f64::NEG_INFINITY, 0.5).is_nan()); // IEEE: Inf
        assert_eq!(pow(2.0, f64::INFINITY), f64::INFINITY);
        assert_eq!(pow(0.5, f64::INFINITY), 0.0);
        assert_eq!(pow(0.5, f64::NEG_INFINITY), f64::INFINITY);
        assert_eq!(pow(2.0, f64::NEG_INFINITY), 0.0);
        assert!(pow(-1.0, f64::INFINITY).is_nan()); // IEEE: 1
        assert!(pow(-2.0, f64::NEG_INFINITY).is_nan());
    }
}

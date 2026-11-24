//! R's floating-point reductions.
//!
//! R accumulates `sum()` and `mean()` of doubles in `long double`: 80-bit on x86_64 Linux
//! and Windows, 128-bit on aarch64 Linux, plain double on macOS arm64. `mean()` then makes a
//! second pass to correct the rounding of the first (`real_mean` in R's `summary.c`). So R
//! itself gives slightly different results on different platforms, and a plain left-to-right
//! `f64` sum differs from all of them in the last bits.
//!
//! These helpers use compensated (double-double) arithmetic, which, like R's extended
//! accumulator, gives the double nearest to the exact result in almost every case.
//! TECHNICAL.md, "Summation", has the differences measured against R.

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
}

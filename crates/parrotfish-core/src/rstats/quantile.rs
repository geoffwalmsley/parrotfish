//! R's `median()` and `quantile()` (type 7, the default) of doubles without missing values
//! (R 4.6.1, `src/library/stats/R/median.R` and `quantile.R`).

use crate::rnum;

/// R's `median(x)`: the middle value of the sorted `x`, or for an even number the `mean()` of
/// the middle two ([`rnum::mean`]). NaN for an empty `x` (R's `NA`).
pub(crate) fn median(x: &[f64]) -> f64 {
    let n = x.len();
    if n == 0 {
        return f64::NAN;
    }
    let mut s = x.to_vec();
    s.sort_by(f64::total_cmp);
    // half <- (n + 1L) %/% 2L
    let half = n.div_ceil(2);
    if n % 2 == 1 {
        s[half - 1]
    } else {
        rnum::mean(&s[half - 1..=half])
    }
}

/// R's `quantile(x, probs, type = 7)` (`quantile.default`): for each `p`, `index <- 1 + (n -
/// 1) * p`, `lo <- floor(index * (1 + fuzz))` (R's `floorF`, `fuzz = 4 * .Machine$double.eps`),
/// `hi <- ceiling(index)`, the sorted `x[lo]`, and where `index
/// > lo` and `x[hi] != x[lo]`, `(1 - h) * x[lo] + h * x[hi]` with `h <- index - lo`. `probs`
/// are in `[0, 1]`; NaN for an empty `x`.
pub(crate) fn quantile7(x: &[f64], probs: &[f64]) -> Vec<f64> {
    let n = x.len();
    if n == 0 {
        return vec![f64::NAN; probs.len()];
    }
    let mut s = x.to_vec();
    s.sort_by(f64::total_cmp);
    #[allow(clippy::cast_precision_loss)] // a count of values
    let nm1 = (n - 1) as f64;
    probs
        .iter()
        .map(|&p| {
            // probs <- pmax(0, pmin(1, probs)); index <- 1 + max(n - 1, 0) * probs
            let p = p.clamp(0.0, 1.0);
            let index = 1.0 + nm1 * p;
            // lo <- floorF(index): floor(index * (1 + fuzz)), fuzz = 4 * .Machine$double.eps
            let lo = (index * (1.0 + 4.0 * f64::EPSILON)).floor();
            let hi = index.ceil();
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 1 <= lo, hi <= n
            let (qs, xhi) = (s[lo as usize - 1], s[hi as usize - 1]);
            #[allow(clippy::float_cmp)] // quantile.default: x[hi] != qs, exactly
            if index > lo && xhi != qs {
                let h = index - lo;
                (1.0 - h) * qs + h * xhi
            } else {
                qs
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]

    use super::*;

    #[test]
    fn median_and_quantile_by_hand() {
        assert_eq!(median(&[3.0, 1.0, 2.0]), 2.0);
        assert_eq!(median(&[4.0, 1.0, 2.0, 3.0]), 2.5);
        assert!(median(&[]).is_nan());
        // quantile(c(1, 2, 3, 4), c(0.025, 0.975)): index 1.075 and 3.925
        let q = quantile7(&[4.0, 1.0, 3.0, 2.0], &[0.025, 0.975, 0.0, 1.0]);
        let h = (1.0 + 3.0 * 0.025) - 1.0;
        assert_eq!(q[0], (1.0 - h) * 1.0 + h * 2.0);
        assert!((q[1] - 3.925).abs() < 1e-15);
        assert_eq!((q[2], q[3]), (1.0, 4.0));
        // equal neighbours: no interpolation
        assert_eq!(quantile7(&[1.0, 1.0, 5.0], &[0.25]), [1.0]);
        // floorF's fuzz: quantile(1:51, 0.58) has index 29.999999999999996, which R takes as
        // 30, so x[30] = 30 (floor() alone would interpolate between 29 and 30)
        let x: Vec<f64> = (1..=51).map(f64::from).collect();
        assert_eq!(quantile7(&x, &[0.58]), [30.0]);
    }
}

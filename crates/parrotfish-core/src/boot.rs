//! TropFishR's univariate summary of bootstrapped estimates, `bootUniSummary(x, CI)`
//! (`R/lfqBoot_internal.R`, lines 264-284 at the pinned commit), which `bootAddPars` calls for
//! every estimate it adds to an `lfqBoot` object: `catchCurve(boot = )` now, and
//! `M_empirical(boot = )`, `VPA(boot = )` and others when they are ported.
//!
//! Of the finite values: the median, the confidence interval (`quantile()`, type 7) and
//! `maxDen`, the mode of the kernel density `ks::kde(xx)` (ks 1.15.3, with KernSmooth
//! 2.23-26's plug-in bandwidth `dpik`), a point of its grid of 401 ([`kde_1d`]).

pub use crate::ks::Kde1d;
use crate::rstats::quantile::{median, quantile7};

/// `bootUniSummary(x, CI)`: the mode, median and confidence interval of one estimate over the
/// resamples, from its finite values.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BootUniSummary {
    /// `maxDen`: the grid point where the kernel density of the finite values is highest
    /// ([`kde_1d`]), the value itself when they are all the same, and NaN (R's `NA`) when there
    /// are none or `ks::kde` stops.
    pub max_den: f64,
    /// `median`: `median()` of the finite values; NaN if there are none.
    pub median: f64,
    /// `CI`: `quantile()` (type 7) of the finite values at `(100 - CI)/200` and `1 - (100 -
    /// CI)/200`.
    pub ci: [f64; 2],
}

/// `bootUniSummary(x, CI)` (`R/lfqBoot_internal.R`, lines 264-284): of the finite values `xx`,
/// the median, the `quantile()` at `(100 - CI)/2/100` and `1 - (100 - CI)/2/100`, and `maxDen`:
/// `xx[1]` if every value is the same, otherwise `k$eval.points[which.max(k$estimate)]` of `k
/// <- ks::kde(xx)` ([`kde_1d`]), or NA if `kde` stops (`try()`).
#[must_use]
pub fn boot_uni_summary(x: &[f64], ci: f64) -> BootUniSummary {
    // xx <- x[is.finite(x)]; citmp <- (100-CI)/2/100
    let xx: Vec<f64> = x.iter().copied().filter(|v| v.is_finite()).collect();
    let citmp = (100.0 - ci) / 2.0 / 100.0;
    if xx.is_empty() {
        return BootUniSummary {
            max_den: f64::NAN,
            median: f64::NAN,
            ci: [f64::NAN; 2],
        };
    }
    let med = median(&xx);
    let q = quantile7(&xx, &[citmp, 1.0 - citmp]);
    // if(length(unique(xx)) == 1) maxDen <- xx[1]; unique() compares doubles with ==, so -0 and
    // 0 are one value
    #[allow(clippy::float_cmp)]
    let max_den = if xx.iter().all(|&v| v == xx[0]) {
        xx[0]
    } else {
        // k <- try(ks::kde(xx), silent = TRUE); NA on a try-error
        match kde_1d(&xx) {
            // k$eval.points[which.max(k$estimate)]
            Ok(k) => which_max(&k.estimate).map_or(f64::NAN, |i| k.eval_points[i]),
            Err(_) => f64::NAN,
        }
    };
    BootUniSummary {
        max_den,
        median: med,
        ci: [q[0], q[1]],
    }
}

/// `ks::kde(x)` of a vector with ks's defaults (ks 1.15.3, `R/kde.R`), as `bootUniSummary`
/// calls it: the binned estimator on a grid of 401 points from `min(x) - 3.7 h` to `max(x) +
/// 3.7 h`, with KernSmooth's plug-in bandwidth `h = dpik(x, level = 2, gridsize = 401)` (`ks::hpi`).
///
/// R's `round()` places the counts one grid point off in ks's convolution (`symconv.1d`)
/// when the kernel spans an even number `L` of grid steps each side, so R's density is then
/// shifted one point up the grid; that is kept, so `maxDen` is R's.
///
/// # Errors
/// R's message (`conditionMessage`) where `kde` stops: `"scale estimate is zero for input
/// data"` when more than half the values are the same (the interquartile range, `dpik`'s scale,
/// is 0); `"missing value where TRUE/FALSE needed"` for a single value (`var()` is NA) or a
/// bandwidth that is NaN in KernSmooth's `bkfe`; R's `seq()` on grid ends that are not finite
/// (no value, or a bandwidth that is not finite).
pub fn kde_1d(x: &[f64]) -> Result<Kde1d, String> {
    crate::ks::kde_1d(x)
}

/// `which.max(v)`: the index of the first largest value, NaN skipped; `None` if every value is
/// NaN.
fn which_max(v: &[f64]) -> Option<usize> {
    let mut best: Option<usize> = None;
    for (i, &x) in v.iter().enumerate() {
        if !x.is_nan() && best.is_none_or(|b| x > v[b]) {
            best = Some(i);
        }
    }
    best
}

#[cfg(test)]
#[allow(clippy::float_cmp)]
mod tests {
    use super::*;

    #[test]
    fn constant_values_give_the_value() {
        let s = boot_uni_summary(&[f64::NAN, 7.0, f64::INFINITY, 7.0, 7.0], 95.0);
        assert_eq!(s.max_den, 7.0);
        assert_eq!(s.median, 7.0);
        assert_eq!(s.ci, [7.0, 7.0]);
    }

    #[test]
    fn no_finite_value_gives_na() {
        let s = boot_uni_summary(&[f64::NAN, f64::NEG_INFINITY], 95.0);
        assert!(s.max_den.is_nan() && s.median.is_nan());
        assert!(s.ci.iter().all(|v| v.is_nan()));
    }

    #[test]
    fn kde_stop_gives_na() {
        // more than half the values the same: dpik's scale estimate is 0 and kde stops
        let x = [1.0, 1.0, 1.0, 1.0, 2.0];
        assert_eq!(
            kde_1d(&x),
            Err("scale estimate is zero for input data".to_string())
        );
        let s = boot_uni_summary(&x, 95.0);
        assert!(s.max_den.is_nan());
        assert_eq!(s.median, 1.0);
    }

    #[test]
    fn mode_is_a_grid_point_near_the_data() {
        let x: Vec<f64> = (0..40).map(|i| 10.0 + f64::from(i % 7) * 0.3).collect();
        let k = kde_1d(&x).unwrap();
        assert_eq!(k.eval_points.len(), 401);
        assert_eq!(k.estimate.len(), 401);
        let s = boot_uni_summary(&x, 95.0);
        assert!(k.eval_points.contains(&s.max_den));
        assert!((10.0..=11.8).contains(&s.max_den));
    }
}

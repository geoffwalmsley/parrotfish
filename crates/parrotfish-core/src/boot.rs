//! What the bootstrapped assessment shares: TropFishR's internal helpers of
//! `R/lfqBoot_internal.R` at the pinned commit, which `catchCurve(boot = )`
//! ([`crate::mortality::catch_curve_boot()`]) and `VPA(boot = )`
//! ([`crate::vpa::vpa_boot()`]) call for each resample of an `lfqBoot` object, and
//! `M_empirical(boot = )` and `predict_mod(boot = )` when they are ported.
//!
//! - [`check_boot`]: `checkBoot(boot, required)` (lines 181-191), R's message for the columns of
//!   `boot$bootRaw` a function needs and the boot object lacks.
//! - [`BootResample`]: a row of `boot$bootRaw` with its seed (`bootGrowthPar`, lines 251-259).
//! - `bootLfq` (lines 198-247, `boot_lfq`, crate-private): the resampled data set of a resample,
//!   made again from its seed and prepared for the analysis of one year.
//! - [`boot_uni_summary`]: `bootUniSummary(x, CI)` (lines 264-284), which `bootAddPars` calls
//!   for every estimate it adds. Of the finite values: the median, the confidence interval
//!   (`quantile()`, type 7) and `maxDen`, the mode of the kernel density `ks::kde(xx)` (ks
//!   1.15.3, with KernSmooth 2.23-26's plug-in bandwidth `dpik`), a point of its grid of 401
//!   ([`kde_1d`]).

use ndarray::Axis;

use crate::error::{Error, Result};
pub use crate::ks::Kde1d;
use crate::lfq::{Aggregate, LfqData, ModifyOptions, lfq_modify, lfq_resample};
use crate::mortality::Catch;
use crate::rnum;
use crate::rrandom::RRng;
use crate::rstats::quantile::{median, quantile7};
use crate::vpa::{RaiseOptions, RaisedCatch, lfq_raise};

/// `checkBoot(boot, required)` (`R/lfqBoot_internal.R`, lines 181-191): that `boot$bootRaw`,
/// whose column names are `columns`, has every column `required` names.
///
/// R also stops for a `boot` that is not of class `lfqBoot`, which Rust's types rule out.
///
/// # Errors
/// [`Error::BootMissingColumns`], with R's message: `setdiff(required, names(boot$bootRaw))`,
/// the missing columns in the order of `required`, each once.
pub fn check_boot(columns: &[&str], required: &[&str]) -> Result<()> {
    // missing <- setdiff(required, names(boot$bootRaw))
    let mut missing: Vec<String> = Vec::new();
    for &name in required {
        if !columns.contains(&name) && !missing.iter().any(|m| m == name) {
            missing.push(name.to_owned());
        }
    }
    if missing.is_empty() {
        Ok(())
    } else {
        Err(Error::BootMissingColumns(missing))
    }
}

/// One resample of a bootstrapped growth analysis: a row of an `lfqBoot` object's `bootRaw`,
/// with its `seed`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BootResample {
    /// `boot$seed[x]`: `bootLfq` makes the resampled data again after `set.seed(seed)`.
    pub seed: i32,
    /// `bootRaw$Linf[x]`. NaN (R's NA) makes the resample's catch curve fail, and stops
    /// `VPA(boot = )`.
    pub linf: f64,
    /// `bootRaw$K[x]`.
    pub k: f64,
    /// `bootRaw$C[x]`, when `bootRaw` has both `C` and ts (`bootGrowthPar`); 0 otherwise,
    /// which is `catchCurve`'s default. `VPA(boot = )` does not use it.
    pub c: f64,
    /// `bootRaw$ts[x]`, as `c`.
    pub ts: f64,
}

impl BootResample {
    /// A resample without seasonal growth (`C = 0`, `ts = 0`).
    pub fn new(seed: i32, linf: f64, k: f64) -> Self {
        Self {
            seed,
            linf,
            k,
            c: 0.0,
            ts: 0.0,
        }
    }

    /// The resamples of an `ELEFAN_GA_boot` run, with `C` and `ts` when it was seasonalised
    /// (0 otherwise, as [`crate::elefan::BootFit::par`] has them).
    pub fn from_elefan_ga_boot(boot: &crate::elefan::ElefanGaBoot) -> Vec<Self> {
        boot.fits
            .iter()
            .map(|f| Self {
                seed: f.seed,
                linf: f.par.linf,
                k: f.par.k,
                c: f.par.c,
                ts: f.par.ts,
            })
            .collect()
    }
}

/// `bootLfq`'s arguments besides the data and the resample, with R's defaults ([`Default`]).
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct BootLfqOptions<'a> {
    /// `yearSel`: the years of the samples to use. Empty is R's `NA`: every sample.
    pub year_sel: &'a [i32],
    /// `yearCombine`: sum the catches of several years; `FALSE` stops for several years.
    pub year_combine: bool,
    /// `binSize`: re-bin with `lfqModify(bin_size = binSize)`. `None` or NaN is R's `NA`.
    pub bin_size: Option<f64>,
    /// `catch_corFac`: a raising factor for every sample, or one per sample (of the selected
    /// years). Empty, or a first value of NaN, is R's `NA`: none.
    pub catch_cor_fac: &'a [f64],
    /// `raise`: the arguments of the `lfqRaise` of the resample (`landings`, `sampleWeight`,
    /// `by`, `a`, `b`, `LW_unit`). `None` is R's `NULL`: the resample is not raised.
    pub raise: Option<&'a RaiseOptions>,
}

/// The length classes and catch vector of one resample: TropFishR's `bootLfq(lfq, boot, x,
/// yearSel, yearCombine, binSize, catch_corFac, raise)` (`R/lfqBoot_internal.R`, lines 198-247).
///
/// In R's order: `set.seed(boot$seed[x])` and `lfqResample(lfq)`; with `raise`, `lfqRaise` of
/// every sample of the resample (its sample weights estimated again, unless measured); the
/// samples of `yearSel`; `catch_corFac`; `lfqModify(vectorise_catch = TRUE, bin_size =
/// binSize)`, which re-bins and sums per year; and one year as it is, or several summed
/// (`rowSums`) with `yearCombine`.
///
/// # Errors
/// As R stops: [`lfq_resample`]'s, [`lfq_raise`]'s and [`lfq_modify`]'s errors,
/// [`Error::YearsNotInData`], [`Error::CatchCorFacLength`], [`Error::VectoriseCatchNotMatrix`]
/// and [`Error::SeveralYears`]. A raised or corrected count that is negative or infinite is
/// [`Error::InvalidCount`] ([`LfqData::new`]; R computes with it).
pub(crate) fn boot_lfq(
    lfq: &LfqData,
    seed: i32,
    options: &BootLfqOptions<'_>,
) -> Result<(Vec<f64>, Vec<f64>)> {
    // set.seed(boot$seed[x]); lfqb <- lfqResample(lfq)
    let mut rng = RRng::set_seed(seed)?;
    let mut lfqb = lfq_resample(lfq, None, &mut rng)?;

    // if(!is.null(raise)) lfqb <- lfqRaise(lfqb, landings = raise$landings, sampleWeight =
    // raise$sampleWeight, by = raise$by, a = raise$a, b = raise$b, LW_unit = raise$LW_unit)
    if let Some(raise) = options.raise {
        let raised = lfq_raise(
            lfqb.mid_lengths(),
            Some(lfqb.dates()),
            Catch::Matrix(lfqb.catch()),
            raise,
        )?;
        let RaisedCatch::Matrix(catch) = raised.catch else {
            unreachable!("lfqRaise of a catch matrix gives a matrix")
        };
        lfqb = LfqData::new(lfqb.mid_lengths().to_vec(), lfqb.dates().to_vec(), catch)?;
    }

    // if(!is.na(yearSel[1])): sel <- format(lfqb$dates, "%Y") %in% as.character(yearSel);
    // lfqb$catch <- lfqb$catch[, sel, drop = FALSE]
    if !options.year_sel.is_empty() {
        let sel: Vec<usize> = (0..lfqb.n_samples())
            .filter(|&j| {
                let year = chrono::Datelike::year(&lfqb.dates()[j]);
                options.year_sel.contains(&year)
            })
            .collect();
        if sel.is_empty() {
            return Err(Error::YearsNotInData(options.year_sel.to_vec()));
        }
        let dates = sel.iter().map(|&j| lfqb.dates()[j]).collect();
        let catch = lfqb.catch().select(Axis(1), &sel);
        lfqb = LfqData::new(lfqb.mid_lengths().to_vec(), dates, catch)?;
    }

    // if(!is.na(catch_corFac[1])): one value, or one per sample; lfqb$catch <-
    // sweep(lfqb$catch, 2, rep_len(catch_corFac, ncol(lfqb$catch)), "*")
    let cor_fac = options.catch_cor_fac;
    if cor_fac.first().is_some_and(|f| !f.is_nan()) {
        let ncol = lfqb.n_samples();
        if cor_fac.len() != 1 && cor_fac.len() != ncol {
            return Err(Error::CatchCorFacLength {
                samples: ncol,
                got: cor_fac.len(),
            });
        }
        let mut catch = lfqb.catch().to_owned();
        for (j, mut column) in catch.columns_mut().into_iter().enumerate() {
            let fac = cor_fac[j % cor_fac.len()];
            column.mapv_inplace(|c| c * fac);
        }
        lfqb = LfqData::new(lfqb.mid_lengths().to_vec(), lfqb.dates().to_vec(), catch)?;
    }

    // lfqb <- lfqModify(lfqb, vectorise_catch = TRUE, bin_size = binSize): re-bin, then stop
    // unless the catch is still a matrix (ismat), then sum per year (aggregate = "year")
    if let Some(bin_size) = options.bin_size.filter(|b| !b.is_nan()) {
        lfqb = lfq_modify(
            &lfqb,
            &ModifyOptions {
                bin_size: Some(bin_size),
                ..ModifyOptions::default()
            },
        )?;
        // catch[lowRow:upRow, ] drops to a vector for one sample or one class, unless every
        // count is 0 (then nothing is cut, and the catch stays a matrix)
        let dropped = lfqb.n_samples() == 1 || lfqb.n_lengths() == 1;
        if dropped && lfqb.catch().iter().any(|&c| c != 0.0) {
            return Err(Error::VectoriseCatchNotMatrix);
        }
    }
    let lfqb = lfq_modify(
        &lfqb,
        &ModifyOptions {
            aggregate: Some(Aggregate::Year),
            ..ModifyOptions::default()
        },
    )?;

    // if(is.matrix(lfqb$catch)): one column as.numeric(), several rowSums() with yearCombine
    let catch = lfqb.catch();
    let catch: Vec<f64> = if catch.ncols() == 1 {
        catch.column(0).to_vec()
    } else if options.year_combine {
        catch
            .rows()
            .into_iter()
            .map(|r| rnum::sum(r.iter().copied()))
            .collect()
    } else {
        return Err(Error::SeveralYears);
    };
    Ok((lfqb.mid_lengths().to_vec(), catch))
}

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
pub fn kde_1d(x: &[f64]) -> std::result::Result<Kde1d, String> {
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
    fn check_boot_names_the_missing_columns_as_r() {
        assert_eq!(check_boot(&["K", "phiL", "Linf"], &["Linf", "K"]), Ok(()));
        let error = check_boot(&["phiL"], &["Linf", "K", "Linf"]).unwrap_err();
        assert_eq!(
            error,
            Error::BootMissingColumns(vec!["Linf".into(), "K".into()])
        );
        assert_eq!(
            error.to_string(),
            "The boot object requires the column(s) Linf, K (in boot$bootRaw). Please run the \
             corresponding step of the assessment first."
        );
    }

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

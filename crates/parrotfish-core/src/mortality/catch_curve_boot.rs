//! The catch curve with bootstrapped growth parameters: TropFishR's `catchCurve(param, boot =
//! boot, ...)`, which calls `catchCurve_boot` and `ccAutoRegInt` (`R/catchCurve_boot.R`) with
//! the helpers `bootLfq`, `bootGrowthPar`, `bootUniSummary` and `bootAddPars`
//! (`R/lfqBoot_internal.R`) at the pinned commit.
//!
//! For each resample of a bootstrapped growth analysis (an `lfqBoot` object, such as
//! `ELEFAN_GA_boot`'s, [`crate::elefan::elefan_ga_boot`]), the resampled data set is made again
//! from the resample's seed ([`crate::lfq::lfq_resample`]), summed per year, and the
//! length-converted catch curve ([`catch_curve`]) is fitted to it with the resample's `Linf`
//! and `K` (and `C` and `ts`): first with `auto = TRUE` for its points, then through the
//! points [`cc_auto_reg_int`] chooses (or `reg_int`), with the selection ogive if asked for.
//! Every draw is R's, so each resample's Z, `L50` and `L75` are TropFishR's.
//!
//! The summary `bootAddPars` adds (`bootUniSummary`) is ported without its `maxDen`, the mode
//! of `ks::kde()`: the medians and the confidence intervals of Z, FM, `L50` and `L75`.

use ndarray::Axis;

use crate::error::{Error, Result};
use crate::lfq::{Aggregate, LfqData, ModifyOptions, lfq_modify, lfq_resample};
use crate::mortality::catch_curve::{
    Catch, CatchCurve, CatchCurveGrowth, CatchCurveOptions, RegressionPoints, catch_curve,
};
use crate::rrandom::RRng;
use crate::rstats::lm_line;
use crate::rstats::quantile::{median, quantile7};
use crate::{rformat, rnum};

/// One resample of a bootstrapped growth analysis: a row of an `lfqBoot` object's `bootRaw`,
/// with its `seed`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BootResample {
    /// `boot$seed[x]`: `bootLfq` makes the resampled data again after `set.seed(seed)`.
    pub seed: i32,
    /// `bootRaw$Linf[x]`. NaN (R's NA) makes the resample's catch curve fail.
    pub linf: f64,
    /// `bootRaw$K[x]`.
    pub k: f64,
    /// `bootRaw$C[x]`, when `bootRaw` has both `C` and ts (`bootGrowthPar`); 0 otherwise,
    /// which is `catchCurve`'s default.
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

/// The arguments of `catchCurve` that `catchCurve_boot` takes, with R's defaults.
#[derive(Debug, Clone, PartialEq)]
pub struct CatchCurveBootOptions {
    /// `cumulative`: the cumulative catch curve. R's default `FALSE`.
    pub cumulative: bool,
    /// `calc_ogive`: also estimate `L50` and `L75`. R's default `FALSE`.
    pub calc_ogive: bool,
    /// `reg_int`: the first and last point of every resample's regression, 0-based, in either
    /// order. `None` (R's default `NULL`) chooses them per resample with [`cc_auto_reg_int`].
    pub reg_int: Option<(usize, usize)>,
    /// `agerange`: limit the automatic regression to the points nearest these two x values.
    /// R's default `NULL`.
    pub agerange: Option<[f64; 2]>,
    /// The natural mortality of each resample (the `bootRaw` column R's `natMort` names), for
    /// `FM = Z - M`; NaN is R's NA. R's default `NULL`: no FM.
    pub nat_mort: Option<Vec<f64>>,
    /// `robustReg`: drop the last point of the automatic regression when the last three
    /// points are much flatter than the rest. R's default `FALSE`.
    pub robust_reg: bool,
    /// `yearSel`: the years of the samples to use. Empty is R's default `NA`: every sample.
    pub year_sel: Vec<i32>,
    /// `yearCombine`: sum the catches of several years. R's default `FALSE`, which stops for
    /// data of several years.
    pub year_combine: bool,
    /// `binSize`: re-bin each resample with `lfqModify(bin_size = binSize)`. `None` or NaN
    /// is R's default `NA`.
    pub bin_size: Option<f64>,
    /// `CI`: the percentage of the confidence intervals. R's default 95.
    pub ci: f64,
}

impl Default for CatchCurveBootOptions {
    fn default() -> Self {
        Self {
            cumulative: false,
            calc_ogive: false,
            reg_int: None,
            agerange: None,
            nat_mort: None,
            robust_reg: false,
            year_sel: Vec::new(),
            year_combine: false,
            bin_size: None,
            ci: 95.0,
        }
    }
}

/// Why `catchCurve_boot` skipped a resample (R's `skip`), whose estimates are then NaN.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SkipReason {
    /// The catch curve with `auto = TRUE` stopped: R's `"catch curve failed"`.
    CatchCurveFailed,
    /// [`cc_auto_reg_int`] found no regression line: R's `"no descending limb found"`.
    NoDescendingLimb,
    /// The catch curve through the chosen points stopped: R's `"regression failed"`.
    RegressionFailed,
    /// The regression's slope is positive or missing: R's `"positive slope"`.
    PositiveSlope,
}

impl SkipReason {
    /// R's text for the reason.
    pub fn r_name(self) -> &'static str {
        match self {
            Self::CatchCurveFailed => "catch curve failed",
            Self::NoDescendingLimb => "no descending limb found",
            Self::RegressionFailed => "regression failed",
            Self::PositiveSlope => "positive slope",
        }
    }
}

/// The catch curve of one resample.
#[derive(Debug, Clone, PartialEq)]
pub struct CatchCurveResample {
    /// `Z`: the total mortality (`bootRaw$Z`); NaN when skipped.
    pub z: f64,
    /// `FM`: `Z - M` (`bootRaw$FM`), with natural mortality; NaN when either is missing.
    pub fm: Option<f64>,
    /// `L50` (`bootRaw$L50`), with `calc_ogive`; NaN when skipped or when the ogive could not
    /// be estimated.
    pub l50: Option<f64>,
    /// `L75` (`bootRaw$L75`), as `l50`.
    pub l75: Option<f64>,
    /// The regression's intercept (`misc$intsCC`); NaN when skipped.
    pub intercept: f64,
    /// The first and last point of the regression, 0-based, as given (`reg_int`) or as
    /// [`cc_auto_reg_int`] chose them; `None` when the resample was skipped before.
    pub reg_int: Option<(usize, usize)>,
    /// The points of the regression with a finite x and y (`misc$datcc`): x and y.
    pub points: Vec<(f64, f64)>,
    /// Knife-edge selection (`misc$knifeEdge`): the ogive could not be estimated and fewer
    /// than two length classes below the regression have catch, so `L50` and `L75` are the
    /// lower limit of the regression's first length class.
    pub knife_edge: bool,
    /// Why the resample was skipped; `None` if it was not.
    pub skip: Option<SkipReason>,
}

/// `bootUniSummary` without `maxDen`: the median and confidence interval of one estimate over
/// the resamples, from its finite values.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BootUniSummary {
    /// `median`: `median()` of the finite values; NaN if there are none.
    pub median: f64,
    /// `CI`: `quantile()` (type 7) of the finite values at `(100 - CI)/200` and `1 - (100 -
    /// CI)/200`.
    pub ci: [f64; 2],
}

/// What `catchCurve(param, boot = boot)` adds to the `lfqBoot` object.
#[derive(Debug, Clone, PartialEq)]
pub struct CatchCurveBoot {
    /// The catch curve of each resample, in order.
    pub resamples: Vec<CatchCurveResample>,
    /// The summary of Z.
    pub z: BootUniSummary,
    /// The summary of FM, with natural mortality.
    pub fm: Option<BootUniSummary>,
    /// The summary of `L50`, with `calc_ogive`.
    pub l50: Option<BootUniSummary>,
    /// The summary of `L75`, with `calc_ogive`.
    pub l75: Option<BootUniSummary>,
    /// `misc$regint`: the range of the x of every resample's regression points; NaN without
    /// any.
    pub regint: [f64; 2],
    /// The resamples whose ogive could not be estimated and which were not knife-edge (R
    /// warns: "the selection ogive could not be estimated for ...").
    pub no_ogive: usize,
    /// Whether the catch has counts that are not whole numbers (R's `checkSampledLfq` warns:
    /// the catch should be numbers of fish, not raised catches or weights).
    pub non_integer_catch: bool,
}

/// TropFishR's `catchCurve(param, boot = boot, cumulative, calc_ogive, reg_int, agerange,
/// natMort, robustReg, yearSel, yearCombine, binSize, CI)`: `catchCurve_boot`
/// (`R/catchCurve_boot.R`, lines 60-183), without the plot and `maxDen`.
///
/// For each resample `x` (lines 81-152):
/// 1. `lfqx <- bootLfq(param, boot, x, yearSel, yearCombine, binSize)`: `set.seed(seed)`,
///    `lfqResample`, the samples of `yearSel`, `lfqModify(vectorise_catch = TRUE, bin_size =
///    binSize)` and, for several years with `yearCombine`, `rowSums()`.
/// 2. `catchCurve(lfqx, cumulative, auto = TRUE)` with the resample's `Linf`, `K`, `t0 = 0`
///    (and `C`, `ts`); if it stops, the resample is skipped.
/// 3. The points of the regression: `reg_int`, or [`cc_auto_reg_int`] of the catch curve's x
///    and y.
/// 4. `catchCurve(lfqx, cumulative, calc_ogive, reg_int = ri)`, again without the ogive if it
///    stops with it.
/// 5. A positive or missing slope (`coef(lm)[2]`) skips the resample. Otherwise Z, the
///    intercept, the points, and with `calc_ogive` `L50` and `L75`: R's `cc$L50` and `cc$L75`,
///    or knife-edge selection at the lower limit of the regression's first length class when
///    the ogive has no finite `L50` and fewer than two classes below the regression have catch.
///
/// Then `FM = Z - M` and the summaries (`bootAddPars`).
///
/// Every resample's data comes from its own seed, so resamples are independent of each other.
///
/// # Errors
/// As R stops: [`Error::OgiveWithCumulative`] for `calc_ogive` with `cumulative` (before any
/// resample); at the first resample that has them, [`lfq_resample`]'s and [`lfq_modify`]'s
/// errors, [`Error::YearsNotInData`], [`Error::VectoriseCatchNotMatrix`],
/// [`Error::SeveralYears`], [`Error::RobustRegressionNoPoints`] and
/// [`Error::OgiveL75Missing`]. Rust also rejects natural mortality of another length than the
/// resamples ([`Error::NatMortLength`]).
pub fn catch_curve_boot(
    lfq: &LfqData,
    boot: &[BootResample],
    options: &CatchCurveBootOptions,
) -> Result<CatchCurveBoot> {
    let n = boot.len();
    if let Some(m) = &options.nat_mort
        && m.len() != n
    {
        return Err(Error::NatMortLength {
            resamples: n,
            got: m.len(),
        });
    }
    // checkSampledLfq: warns if any(abs(cc - round(cc)) > 1e-8, na.rm = TRUE)
    let non_integer_catch = lfq
        .catch()
        .iter()
        .any(|c| (c - c.round_ties_even()).abs() > 1e-8);
    // if(calc_ogive && cumulative) stop(...)
    if options.calc_ogive && options.cumulative {
        return Err(Error::OgiveWithCumulative);
    }

    let mut resamples = Vec::with_capacity(n);
    for (x, b) in boot.iter().enumerate() {
        resamples.push(catch_curve_resample(lfq, x, b, options)?);
    }

    // new$FM <- Z - boot$bootRaw[[natMort]]
    if let Some(m) = &options.nat_mort {
        for (r, &m) in resamples.iter_mut().zip(m) {
            r.fm = Some(r.z - m);
        }
    }
    let no_ogive = resamples
        .iter()
        .filter(|r| {
            options.calc_ogive
                && r.skip.is_none()
                && !r.knife_edge
                && r.l50.is_some_and(f64::is_nan)
        })
        .count();

    // regx <- unlist(lapply(datcc, function(d) range(d$x))); regint <- range(regx), or NA
    let xs = resamples.iter().flat_map(|r| r.points.iter().map(|p| p.0));
    let regint = xs.fold(None, |acc: Option<[f64; 2]>, v| {
        Some(acc.map_or([v, v], |[lo, hi]| [lo.min(v), hi.max(v)]))
    });

    let summary = |values: Vec<f64>| boot_uni_summary(&values, options.ci);
    let z = summary(resamples.iter().map(|r| r.z).collect());
    let fm = options
        .nat_mort
        .is_some()
        .then(|| summary(resamples.iter().map(|r| r.fm.unwrap_or(f64::NAN)).collect()));
    let ogive = |f: fn(&CatchCurveResample) -> Option<f64>| {
        options
            .calc_ogive
            .then(|| summary(resamples.iter().map(|r| f(r).unwrap_or(f64::NAN)).collect()))
    };
    let l50 = ogive(|r| r.l50);
    let l75 = ogive(|r| r.l75);
    Ok(CatchCurveBoot {
        resamples,
        z,
        fm,
        l50,
        l75,
        regint: regint.unwrap_or([f64::NAN; 2]),
        no_ogive,
        non_integer_catch,
    })
}

/// Resample `x` (0-based) of [`catch_curve_boot`]: the loop body of `catchCurve_boot` (lines
/// 83-151), without `FM`.
fn catch_curve_resample(
    lfq: &LfqData,
    x: usize,
    b: &BootResample,
    options: &CatchCurveBootOptions,
) -> Result<CatchCurveResample> {
    let (mid_lengths, catch) = boot_lfq(lfq, b.seed, options)?;
    // lfqx <- c(lfqx, bootGrowthPar(boot, x)): Linf, K, t0 = 0, and C and ts
    let growth = CatchCurveGrowth {
        c: b.c,
        ts: b.ts,
        ..CatchCurveGrowth::new(b.linf, b.k)
    };
    let mut res = CatchCurveResample {
        z: f64::NAN,
        fm: None,
        l50: options.calc_ogive.then_some(f64::NAN),
        l75: options.calc_ogive.then_some(f64::NAN),
        intercept: f64::NAN,
        reg_int: None,
        points: Vec::new(),
        knife_edge: false,
        skip: None,
    };
    let run = |points: RegressionPoints, calc_ogive: bool| {
        catch_curve(
            &mid_lengths,
            Catch::Vector(&catch),
            &growth,
            &CatchCurveOptions {
                cumulative: options.cumulative,
                calc_ogive,
                ..CatchCurveOptions::new(points)
            },
        )
    };

    // cc0 <- try(catchCurve(lfqx, cumulative = cumulative, auto = TRUE, plot = FALSE))
    let Ok(cc0) = run(RegressionPoints::Auto, false) else {
        res.skip = Some(SkipReason::CatchCurveFailed);
        return Ok(res);
    };
    // ri <- reg_int, or ccAutoRegInt(cc0[[xname]], cc0[[yname]], agerange, robustReg)
    let ri = match options.reg_int {
        Some(ri) => Some(ri),
        None => cc_auto_reg_int(&cc0.x, &cc0.y, options.agerange, options.robust_reg)?,
    };
    let Some(ri) = ri else {
        res.skip = Some(SkipReason::NoDescendingLimb);
        return Ok(res);
    };
    res.reg_int = Some(ri);

    // cc <- try(catchCurve(lfqx, cumulative, calc_ogive, reg_int = ri)), and without the
    // ogive if that stops
    let lines = RegressionPoints::Lines(vec![ri]);
    let cc = match run(lines.clone(), options.calc_ogive) {
        Err(_) if options.calc_ogive => run(lines, false),
        cc => cc,
    };
    let Ok(cc) = cc else {
        res.skip = Some(SkipReason::RegressionFailed);
        return Ok(res);
    };

    // slope <- coef(cc$linear_mod)[2]; if(!is.finite(slope) || slope > 0) skip
    let line = &cc.lines[0];
    let [intercept, slope] = line.fit.coefficients;
    if !slope.is_finite() || slope > 0.0 {
        res.skip = Some(SkipReason::PositiveSlope);
        return Ok(res);
    }
    res.z = line.z;
    res.intercept = intercept;
    // sel <- ri[1]:ri[2]; datcc: the finite x and y at sel
    let sel: Vec<usize> = if ri.0 <= ri.1 {
        (ri.0..=ri.1).collect()
    } else {
        (ri.1..=ri.0).rev().collect()
    };
    res.points = sel
        .iter()
        .map(|&i| (cc.x[i], cc.y[i]))
        .filter(|(px, py)| px.is_finite() && py.is_finite())
        .collect();

    if options.calc_ogive {
        let (l50, l75) = ogive_lengths(&cc);
        match l50.filter(|l| l.is_finite()) {
            Some(l50) => {
                // L50[x] <- cc$L50; L75[x] <- cc$L75: no element named L75 stops R
                res.l50 = Some(l50);
                res.l75 = Some(l75.ok_or(Error::OgiveL75Missing { resample: x })?);
            }
            None => {
                // before <- seq_len(ri[1] - 1); knife-edge if sum(catch[before] > 0) < 2
                let before = &catch[..ri.0.min(catch.len())];
                if before.iter().filter(|&&c| c > 0.0).count() < 2 {
                    // interval <- midLengths[2] - midLengths[1]
                    let interval = mid_lengths.get(1).map_or(f64::NAN, |m| m - mid_lengths[0]);
                    let lower = mid_lengths[ri.0] - interval / 2.0;
                    res.l50 = Some(lower);
                    res.l75 = Some(lower);
                    res.knife_edge = true;
                }
            }
        }
    }
    Ok(res)
}

/// R's `cc$L50` and `cc$L75` of a catch curve with the selection ogive: `None` where R's
/// result has no element of that name.
///
/// `catchCurve` names every element of its result equal to `L50` "L50", then every one equal to
/// `L75` "L75", then to `L95` "L95" (`R/catchCurve.R`, lines 672-674, with `%in%`, which
/// compares lists as text: to 15 significant digits). So when `L75` (or `L95`) equals `L50`
/// to 15 digits, the elements named "L50" are renamed, and `cc$L50` is `NULL`; the same for
/// `L75` and `L95`. Another element of the result equal to `L50` to 15 digits before it would
/// be returned in its place; it differs from `L50` in the last digits at most, which is not
/// reproduced.
fn ogive_lengths(cc: &CatchCurve) -> (Option<f64>, Option<f64>) {
    let Some(o) = &cc.ogive else {
        // the catch curve without the ogive (after it stopped with it): cc$L50 is NULL
        return (None, None);
    };
    let text = |v: f64| rformat::as_character(v);
    let (l50, l75, l95) = (text(o.l50), text(o.l75), text(o.l95));
    let l50_named = l50 != l75 && l50 != l95;
    let l75_named = l75 != l95;
    (l50_named.then_some(o.l50), l75_named.then_some(o.l75))
}

/// The length classes and catch vector of one resample: TropFishR's `bootLfq(lfq, boot, x,
/// yearSel, yearCombine, binSize)` (`R/lfqBoot_internal.R`, lines 198-247), without
/// `catch_corFac` and `raise`, which `catchCurve_boot` does not pass.
fn boot_lfq(
    lfq: &LfqData,
    seed: i32,
    options: &CatchCurveBootOptions,
) -> Result<(Vec<f64>, Vec<f64>)> {
    // set.seed(boot$seed[x]); lfqb <- lfqResample(lfq)
    let mut rng = RRng::set_seed(seed)?;
    let mut lfqb = lfq_resample(lfq, None, &mut rng)?;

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
            return Err(Error::YearsNotInData(options.year_sel.clone()));
        }
        let dates = sel.iter().map(|&j| lfqb.dates()[j]).collect();
        let catch = lfqb.catch().select(Axis(1), &sel);
        lfqb = LfqData::new(lfqb.mid_lengths().to_vec(), dates, catch)?;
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

/// `bootUniSummary(x, CI)` (`R/lfqBoot_internal.R`, lines 264-284) without `maxDen`: the
/// median and the `quantile()` at `(100 - CI)/2/100` and `1 - (100 - CI)/2/100` of the finite
/// values.
fn boot_uni_summary(x: &[f64], ci: f64) -> BootUniSummary {
    // xx <- x[is.finite(x)]; citmp <- (100-CI)/2/100
    let xx: Vec<f64> = x.iter().copied().filter(|v| v.is_finite()).collect();
    let citmp = (100.0 - ci) / 2.0 / 100.0;
    if xx.is_empty() {
        return BootUniSummary {
            median: f64::NAN,
            ci: [f64::NAN; 2],
        };
    }
    let q = quantile7(&xx, &[citmp, 1.0 - citmp]);
    BootUniSummary {
        median: median(&xx),
        ci: [q[0], q[1]],
    }
}

/// The index of the largest finite value, the first of ties: R's `which.max()`, which skips
/// missing values.
fn which_max(v: &[f64]) -> Option<usize> {
    let mut best: Option<usize> = None;
    for (i, &x) in v.iter().enumerate() {
        if !x.is_nan() && best.is_none_or(|b| x > v[b]) {
            best = Some(i);
        }
    }
    best
}

/// The index of the smallest value, the first of ties: R's `which.min()`.
fn which_min(v: &[f64]) -> Option<usize> {
    let mut best: Option<usize> = None;
    for (i, &x) in v.iter().enumerate() {
        if !x.is_nan() && best.is_none_or(|b| x < v[b]) {
            best = Some(i);
        }
    }
    best
}

/// The slope of `lm(y ~ x)`: `coef(lm)[2]`, NaN (R's NA) when it cannot be estimated.
fn lm_slope(x: &[f64], y: &[f64]) -> f64 {
    lm_line(x, y).map_or(f64::NAN, |f| f.coefficients[1])
}

/// TropFishR's `ccAutoRegInt(x, y, agerange, robustReg)` (`R/catchCurve_boot.R`, lines 11-57):
/// the first and last point (0-based, in `x` and `y`) of a catch curve's regression line,
/// chosen automatically; `None` (R's `c(NA, NA)`) when there is none.
///
/// Of the points with a finite `x` and `y`: from the point after the highest to the point with
/// the largest x among those after it with y above 0.5 (or with the largest x of all, if there
/// are none). With `robust_reg`, first the last point (largest x, among those with y above 0.2)
/// is dropped when the slope through the last three is less than 0.8 of the slope from the
/// point after the highest (among those above 0.2). With `agerange`, the line is cut to the
/// points nearest its two x values. Needs at least three finite points, and a line of at least
/// three points.
///
/// # Errors
/// [`Error::RobustRegressionNoPoints`] with `robust_reg` and no finite point above 0.2 (R
/// stops: "missing value where TRUE/FALSE needed").
#[allow(clippy::float_cmp)] // R compares exactly
pub fn cc_auto_reg_int(
    x: &[f64],
    y: &[f64],
    agerange: Option<[f64; 2]>,
    robust_reg: bool,
) -> Result<Option<(usize, usize)>> {
    // fin <- which(is.finite(x) & is.finite(y)); if(length(fin) < 3) return(c(NA, NA))
    let mut fin: Vec<usize> = (0..x.len().min(y.len()))
        .filter(|&i| x[i].is_finite() && y[i].is_finite())
        .collect();
    if fin.len() < 3 {
        return Ok(None);
    }
    let mut xv: Vec<f64> = fin.iter().map(|&i| x[i]).collect();
    let mut yv: Vec<f64> = fin.iter().map(|&i| y[i]).collect();

    if robust_reg {
        // keep <- which(yv > 0.2)
        let keep: Vec<usize> = (0..yv.len()).filter(|&i| yv[i] > 0.2).collect();
        let xk: Vec<f64> = keep.iter().map(|&i| xv[i]).collect();
        let yk: Vec<f64> = keep.iter().map(|&i| yv[i]).collect();
        // last <- which.max(xk); first <- which.max(yk) + 1 (1-based); with no point, last is
        // integer(0) and if(last >= 3 && ...) is if(NA)
        let (Some(last), Some(max_y)) = (which_max(&xk), which_max(&yk)) else {
            return Err(Error::RobustRegressionNoPoints);
        };
        let (last1, first1) = (last + 1, max_y + 2);
        // if(last >= 3 && last - first >= 2)
        if last1 >= 3 && last1 >= first1 + 2 {
            // ind3 <- (last-2):last; sx <- abs(coef(lm(yk[ind3] ~ xk[ind3]))[2])
            let ind3 = last - 2..=last;
            let sx = lm_slope(&xk[ind3.clone()], &yk[ind3]).abs();
            // indAll <- first:last; sxx <- abs(coef(lm(yk[indAll] ~ xk[indAll]))[2])
            let ind_all = first1 - 1..=last;
            let sxx = lm_slope(&xk[ind_all.clone()], &yk[ind_all]).abs();
            if sx.is_finite() && sxx.is_finite() && sx / sxx < 0.8 {
                // drop <- keep[last]; xv <- xv[-drop]; yv <- yv[-drop]; fin <- fin[-drop]
                let drop = keep[last];
                xv.remove(drop);
                yv.remove(drop);
                fin.remove(drop);
            }
        }
    }

    // maxY <- which.max(yv); after <- which(xv > xv[maxY] & yv > 0.5)
    let max_y = which_max(&yv).expect("at least two finite points are left");
    let after: Vec<usize> = (0..xv.len())
        .filter(|&i| xv[i] > xv[max_y] && yv[i] > 0.5)
        .collect();
    // last <- which.max(xv), or after[which.max(xv[after])]
    let last = if after.is_empty() {
        which_max(&xv).expect("finite points")
    } else {
        let xa: Vec<f64> = after.iter().map(|&i| xv[i]).collect();
        after[which_max(&xa).expect("finite points")]
    };
    // cutter <- c(maxY + 1, last), 1-based
    let (mut c1, mut c2) = (Some(max_y + 2), Some(last + 1));

    // agecut <- c(which.min(abs(xv - agerange[1])), which.min(abs(xv - agerange[2]))):
    // which.min of NaNs is integer(0), so c() is shorter and agecut[2] NA
    if let Some([a1, a2]) = agerange {
        let near = |a: f64| which_min(&xv.iter().map(|v| (v - a).abs()).collect::<Vec<_>>());
        let agecut: Vec<usize> = [near(a1), near(a2)].into_iter().flatten().collect();
        let (g1, g2) = (agecut.first().map(|g| g + 1), agecut.get(1).map(|g| g + 1));
        // cutter <- c(max(agecut[1], cutter[1]), min(agecut[2], cutter[2]))
        c1 = g1.zip(c1).map(|(a, b)| a.max(b));
        c2 = g2.zip(c2).map(|(a, b)| a.min(b));
    }

    // if(any(is.na(cutter)) || cutter[1] > length(fin) || cutter[2] - cutter[1] < 2) NA
    let (Some(c1), Some(c2)) = (c1, c2) else {
        return Ok(None);
    };
    if c1 > fin.len() || c2 < c1 + 2 {
        return Ok(None);
    }
    // fin[cutter]
    Ok(Some((fin[c1 - 1], fin[c2 - 1])))
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;

    /// 1-based, as R's tests give them.
    fn r_points(p: Option<(usize, usize)>) -> Option<(usize, usize)> {
        p.map(|(a, b)| (a + 1, b + 1))
    }

    #[test]
    fn cc_auto_reg_int_as_test_bootstrap_assessment() {
        // test-bootstrap-assessment.R, "ccAutoRegInt chooses the descending limb"
        let x: Vec<f64> = (1..=12).map(f64::from).collect();
        let y = [
            1.0,
            4.0,
            6.0,
            5.0,
            4.2,
            3.3,
            2.5,
            1.6,
            0.9,
            0.6,
            0.3,
            f64::NAN,
        ];
        let ri = |agerange, robust, y: &[f64]| cc_auto_reg_int(&x, y, agerange, robust).unwrap();
        assert_eq!(r_points(ri(None, false, &y)), Some((4, 10)));
        assert_eq!(r_points(ri(Some([5.0, 8.0]), false, &y)), Some((5, 8)));
        let y2 = [
            1.0,
            4.0,
            6.0,
            5.0,
            4.0,
            3.0,
            2.0,
            1.95,
            1.9,
            f64::NAN,
            f64::NAN,
            f64::NAN,
        ];
        assert_eq!(r_points(ri(None, false, &y2)), Some((4, 9)));
        assert_eq!(r_points(ri(None, true, &y2)), Some((4, 8)));
        // not enough points
        assert_eq!(
            cc_auto_reg_int(&[1.0, 2.0], &[3.0, 2.0], None, false),
            Ok(None)
        );
    }

    #[test]
    fn cc_auto_reg_int_edges() {
        let x: Vec<f64> = (1..=6).map(f64::from).collect();
        let y = [1.0, 5.0, 4.0, 3.0, 2.0, 1.0];
        // a missing agerange value: agecut is shorter, and cutter NA
        assert_eq!(
            cc_auto_reg_int(&x, &y, Some([f64::NAN, 5.0]), false),
            Ok(None)
        );
        assert_eq!(
            cc_auto_reg_int(&x, &y, Some([2.0, f64::NAN]), false),
            Ok(None)
        );
        // too short a line after agerange
        assert_eq!(cc_auto_reg_int(&x, &y, Some([3.0, 4.0]), false), Ok(None));
        // robustReg with no point above 0.2: R's if(NA)
        let low = [0.1, 0.0, -1.0, -2.0];
        assert_eq!(
            cc_auto_reg_int(&x[..4], &low, None, true),
            Err(Error::RobustRegressionNoPoints)
        );
        // without robustReg, the same points give a line from the point after the highest to
        // the last (none after it is above 0.5): R's c(2, 4)
        assert_eq!(
            r_points(cc_auto_reg_int(&x[..4], &low, None, false).unwrap()),
            Some((2, 4))
        );
    }

    #[test]
    fn boot_uni_summary_drops_non_finite_values() {
        let s = boot_uni_summary(&[3.0, f64::NAN, 1.0, f64::INFINITY, 2.0], 95.0);
        assert_eq!(s.median, 2.0);
        assert_eq!(s.ci, quantile7(&[1.0, 2.0, 3.0], &[0.025, 0.975])[..]);
        let s = boot_uni_summary(&[f64::NAN], 95.0);
        assert!(s.median.is_nan() && s.ci[0].is_nan() && s.ci[1].is_nan());
    }

    #[test]
    fn ogive_with_cumulative_stops_before_any_resample() {
        let lfq = LfqData::from_csv_str("length,2020-01-01\n1.5,3\n2.5,5\n3.5,2\n").unwrap();
        let options = CatchCurveBootOptions {
            cumulative: true,
            calc_ogive: true,
            ..CatchCurveBootOptions::default()
        };
        let boot = [BootResample::new(1, 10.0, 0.5)];
        assert_eq!(
            catch_curve_boot(&lfq, &boot, &options),
            Err(Error::OgiveWithCumulative)
        );
        let options = CatchCurveBootOptions {
            nat_mort: Some(vec![0.2, 0.3]),
            ..CatchCurveBootOptions::default()
        };
        assert_eq!(
            catch_curve_boot(&lfq, &boot, &options),
            Err(Error::NatMortLength {
                resamples: 1,
                got: 2
            })
        );
    }
}

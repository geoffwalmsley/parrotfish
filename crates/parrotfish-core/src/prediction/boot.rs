//! The prediction models with bootstrapped estimates: TropFishR's `predict_mod(param, boot =
//! boot, ...)`, which calls `predict_mod_boot` (`R/predict_mod_boot.R` at the pinned commit)
//! with the helpers `bootGrowthPar`, `bootSkipWarning` and `bootAddPars`
//! (`R/lfqBoot_internal.R`, in [`crate::boot`]).
//!
//! For each resample of an `lfqBoot` object, the yield per recruit ([`predict_mod_ypr`]) or
//! Thompson and Bell's model with changes of the fishing mortality only
//! ([`predict_mod_thomp_bell`]) is run with the resample's `Linf` and `K` (`t0 = 0`), its
//! natural mortality, and its selection: the selection ogive of its `L50` and `L75` with its
//! `FM` (from `catchCurve(boot = , calc_ogive = TRUE, natMort = )`), or the fishing mortality
//! at length of `VPA(boot = )`. Then the reference points `F01`, `Fmax`, `F05` and `F04`, the
//! spawning potential ratio at the current fishing mortality (`approx()`), the current fishing
//! mortality over each reference point, and their summaries (`bootUniSummary`). Nothing is
//! drawn at random: each resample's estimates are R's.

use crate::boot::{BootResample, BootUniSummary, boot_uni_summary};
use crate::error::{Error, Result};
use crate::lfq::{LfqData, ModifyOptions, lfq_modify};
use crate::prediction::{
    AgeUnit, StockClasses, StockParams, ThompBell, ThompBellOptions, YprOptions, YprParams,
    predict_mod_thomp_bell, predict_mod_ypr,
};
use crate::rstats::approx;
use crate::selectivity::{SelectionCurve, SelectivityParams};
use crate::vpa::{LwUnit, VpaFmVec};

/// `type`: the prediction model of each resample.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BootModel {
    /// `"ypr"`: Beverton and Holt's yield per recruit.
    Ypr,
    /// `"ThompBell"`: Thompson and Bell's model, with changes of the fishing mortality only.
    ThompBell,
}

impl BootModel {
    /// R's name of the model (`misc$predType`).
    pub fn r_name(self) -> &'static str {
        match self {
            Self::Ypr => "ypr",
            Self::ThompBell => "ThompBell",
        }
    }
}

/// `bootSel`: where each resample's selection comes from. R reads them from `boot$bootRaw` and
/// `boot$misc`; Rust takes the values, one per resample.
#[derive(Debug, Clone, PartialEq)]
pub enum BootSelection {
    /// `"catchCurve"` (R's default): the selection ogive of `bootRaw$L50` and `bootRaw$L75`,
    /// a knife edge where they are equal, with the fishing mortality `bootRaw$FM`, which is
    /// the current fishing mortality. NaN is R's NA.
    CatchCurve {
        /// `bootRaw$FM`.
        fm: Vec<f64>,
        /// `bootRaw$L50`.
        l50: Vec<f64>,
        /// `bootRaw$L75`.
        l75: Vec<f64>,
    },
    /// `"VPA"`, for Thompson and Bell only: the fishing mortality at length of each resample's
    /// VPA (`misc$FMvecVPA`, [`crate::vpa::vpa_boot`]), on its own length classes; the current
    /// fishing mortality is the largest finite one. `None` is R's `NULL` (a resample `VPA`
    /// skipped).
    Vpa(Vec<Option<VpaFmVec>>),
}

/// The elements of `param` that `predict_mod_boot` reads besides `midLengths` (`getPar`:
/// `param$par`'s, else `param`'s). `None` is R's `NULL`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct BootPredictParams {
    /// `a` of the length-weight relationship, in the unit of [`BootPredictOptions::lw_unit`].
    /// Thompson and Bell needs it.
    pub a: Option<f64>,
    /// `b` of the length-weight relationship.
    pub b: Option<f64>,
    /// `Lmat`: with `wmat`, Thompson and Bell's spawning stock biomass, the SPR and `F04`.
    pub lmat: Option<f64>,
    /// `wmat`: the width of the maturity ogive.
    pub wmat: Option<f64>,
    /// `Lr`: the length at recruitment, for ypr (it or `tr`).
    pub lr: Option<f64>,
    /// `tr`: the age at recruitment, for ypr.
    pub tr: Option<f64>,
}

/// The other arguments of `predict_mod(param, boot = boot, ...)`, with R's defaults
/// ([`BootPredictOptions::new`]).
#[derive(Debug, Clone, PartialEq)]
pub struct BootPredictOptions {
    /// `type`.
    pub model: BootModel,
    /// `FM_change`: the fishing mortalities. A single NaN (R's default NA) is
    /// [`Error::PredictModBootNoFmChange`]. An empty vector passes R's check (`length(FM_change)
    /// == 1 && is.na(FM_change[1])`), and every resample's model then fails.
    pub fm_change: Vec<f64>,
    /// The natural mortality of each resample (the `bootRaw` column R's `natMort` names); NaN
    /// is R's NA. A resample without a finite one is skipped.
    pub nat_mort: Vec<f64>,
    /// `bootSel` with its values.
    pub selection: BootSelection,
    /// `stock_size_1`, for Thompson and Bell's `stock_sim`.
    pub stock_size_1: Option<f64>,
    /// `age_unit`, for `stock_sim`.
    pub age_unit: AgeUnit,
    /// `plus_group`, for `stock_sim`: counted from 0 (R's row index less 1).
    pub plus_group: Option<usize>,
    /// `LW_unit`.
    pub lw_unit: LwUnit,
    /// `binSize`: the mid-lengths of `lfqModify(param, bin_size = binSize)` instead of
    /// `param`'s (not with `"VPA"`, whose resamples have their own). `None` or NaN is R's `NA`.
    pub bin_size: Option<f64>,
    /// `CI`: the percentage of the confidence intervals. R's default 95.
    pub ci: f64,
}

impl BootPredictOptions {
    /// R's defaults (`stock_size_1 = NA`, `age_unit = "year"`, `plus_group = NA`, `LW_unit =
    /// "kg"`, `binSize = NA`, `CI = 95`) for the model, fishing mortalities, natural mortality
    /// and selection.
    pub fn new(
        model: BootModel,
        fm_change: Vec<f64>,
        nat_mort: Vec<f64>,
        selection: BootSelection,
    ) -> Self {
        Self {
            model,
            fm_change,
            nat_mort,
            selection,
            stock_size_1: None,
            age_unit: AgeUnit::Year,
            plus_group: None,
            lw_unit: LwUnit::Kg,
            bin_size: None,
            ci: 95.0,
        }
    }
}

/// Why `predict_mod_boot` skipped a resample (R's `skip`), whose estimates are then NaN. The
/// variants are in the order R's `table()` sorts their texts (`en_US.UTF-8`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum BootPredictSkip {
    /// `FM` is missing, infinite, 0 or negative (`"catchCurve"`): R's `"FM not available or <=
    /// 0"`.
    FmNotAvailable,
    /// The natural mortality is missing or infinite: R's `"M not available"`.
    MNotAvailable,
    /// The prediction model stopped (`try()`): R's `"prediction model failed"`.
    PredictionFailed,
    /// `L50` or `L75` is missing or infinite, `L50` is negative, `L75` is below `L50` or not
    /// below `Linf`: R's `"selectivity not available or invalid"`.
    SelectivityInvalid,
    /// The resample has no VPA (`NULL`), or none of its fishing mortalities at length is
    /// finite: R's `"VPA estimates not available"`.
    VpaNotAvailable,
}

impl BootPredictSkip {
    /// R's text for the reason.
    pub fn r_name(self) -> &'static str {
        match self {
            Self::FmNotAvailable => "FM not available or <= 0",
            Self::MNotAvailable => "M not available",
            Self::PredictionFailed => "prediction model failed",
            Self::SelectivityInvalid => "selectivity not available or invalid",
            Self::VpaNotAvailable => "VPA estimates not available",
        }
    }
}

/// The prediction model of one resample.
#[derive(Debug, Clone, PartialEq)]
pub struct BootPredictResample {
    /// `FMcurr`: the current fishing mortality (`FM`, or the largest finite fishing mortality
    /// at length of the VPA); NaN when skipped before it was set. It is set before the model
    /// runs, so a resample whose model failed keeps it.
    pub fm_curr: f64,
    /// `SPR`: the spawning potential ratio at `fm_curr`, `approx()` on the model's SPR per
    /// fishing mortality; NaN outside `FM_change`, without a finite SPR, or for ypr.
    pub spr: f64,
    /// `F01`; NaN when skipped (or R's `NA`).
    pub f01: f64,
    /// `Fmax`.
    pub fmax: f64,
    /// `F05`; NaN for ypr without `a` and `b` (no biomass in percent).
    pub f05: f64,
    /// `F04`; NaN for ypr.
    pub f04: f64,
    /// `misc$totY[[x]]`: the yield at each fishing mortality (Thompson and Bell's `totY`,
    /// ypr's `Y_R`, or `Y_R.rel` without `a` and `b`: R's `run$Y_R` partially matches it).
    /// `None` when skipped.
    pub tot_y: Option<Vec<f64>>,
    /// `misc$meanB[[x]]`: the biomass (`meanB`, `B_R`, or `B_R.rel`). `None` when skipped.
    pub mean_b: Option<Vec<f64>>,
    /// Whether `approx()` collapsed equal fishing mortalities (R warns "collapsing to unique
    /// 'x' values").
    pub approx_collapsed: bool,
    /// Why the resample was skipped; `None` if it was not.
    pub skip: Option<BootPredictSkip>,
}

/// An estimate `predict_mod_boot` adds to `bootRaw`, with its summary.
#[derive(Debug, Clone, PartialEq)]
pub struct BootPredictEstimate {
    /// R's column name: `SPR`, `F01`, `Fmax`, `F05`, `F04`, `FF01`, `FFmax`, `FF05` or `FF04`.
    pub name: &'static str,
    /// The value of each resample.
    pub values: Vec<f64>,
    /// `bootUniSummary` of the values: `maxDen`, `median` and `CI`.
    pub summary: BootUniSummary,
}

/// What `predict_mod(param, boot = boot)` adds to the `lfqBoot` object.
#[derive(Debug, Clone, PartialEq)]
pub struct BootPredict {
    /// Each resample, in order.
    pub resamples: Vec<BootPredictResample>,
    /// The columns added to `bootRaw`, in R's order: `SPR` (Thompson and Bell with `Lmat` and
    /// `wmat` only), `F01`, `Fmax`, `F05`, `F04` (as `SPR`), then the current fishing mortality
    /// over each, `FF01`, `FFmax`, `FF05` and `FF04` (as `SPR`).
    pub estimates: Vec<BootPredictEstimate>,
    /// `misc$FM_change`: the fishing mortalities of the last resample that was not skipped;
    /// `None` (R's `NULL`) when every resample was.
    pub fm_change: Option<Vec<f64>>,
    /// `misc$predType`.
    pub model: BootModel,
}

impl BootPredict {
    /// The estimate R names `name`, if it was added.
    pub fn estimate(&self, name: &str) -> Option<&BootPredictEstimate> {
        self.estimates.iter().find(|e| e.name == name)
    }

    /// R's warning for the skipped resamples (`bootSkipWarning(skip, "predict_mod")`): how many
    /// were skipped, and how many for each reason, sorted by R's text of the reason
    /// (`table()`). `None` when no resample was skipped.
    pub fn skip_warning(&self) -> Option<String> {
        // r <- reason[!is.na(reason)]; tab <- table(r)
        let mut r: Vec<BootPredictSkip> = self.resamples.iter().filter_map(|r| r.skip).collect();
        if r.is_empty() {
            return None;
        }
        r.sort_unstable();
        let tab: Vec<String> = r
            .chunk_by(|a, b| a == b)
            .map(|same| format!("{} ({})", same[0].r_name(), same.len()))
            .collect();
        Some(format!(
            "predict_mod: {} of {} resamples were skipped (estimates are NA): {}.",
            r.len(),
            self.resamples.len(),
            tab.join(", ")
        ))
    }

    /// R's warnings, in R's order: `approx()`'s for each resample whose fishing mortalities it
    /// collapsed, then the skipped resamples ([`Self::skip_warning`]). The prediction models'
    /// own are muffled (`suppressWarnings`).
    pub fn r_warnings(&self) -> Vec<String> {
        let mut warnings: Vec<String> = self
            .resamples
            .iter()
            .filter(|r| r.approx_collapsed)
            .map(|_| "collapsing to unique 'x' values".to_owned())
            .collect();
        warnings.extend(self.skip_warning());
        warnings
    }
}

/// Rust's check that a column has a value per resample.
fn check_len(column: &'static str, len: usize, n: usize) -> Result<()> {
    if len == n {
        Ok(())
    } else {
        Err(Error::PredictModBootColumnLength {
            column,
            resamples: n,
            got: len,
        })
    }
}

/// A resample skipped before its model ran.
fn skipped(reason: BootPredictSkip, fm_curr: f64) -> BootPredictResample {
    BootPredictResample {
        fm_curr,
        spr: f64::NAN,
        f01: f64::NAN,
        fmax: f64::NAN,
        f05: f64::NAN,
        f04: f64::NAN,
        tot_y: None,
        mean_b: None,
        approx_collapsed: false,
        skip: Some(reason),
    }
}

/// TropFishR's `predict_mod(param, boot = boot, type, FM_change, stock_size_1, age_unit,
/// plus_group, natMort, bootSel, LW_unit, binSize, CI)`: `predict_mod_boot`
/// (`R/predict_mod_boot.R`, lines 3-159), the prediction model of every resample. `lfq` is
/// `param`, the length-frequency data (only its mid-lengths are used, re-binned with
/// `binSize`).
///
/// For each resample `x` (lines 56-141), in R's order:
/// 1. A natural mortality that is not finite skips the resample.
/// 2. With `"catchCurve"`: an `FM` that is not finite or not above 0, then an `L50` or `L75`
///    that is not finite, `L50 < 0`, `L75 < L50` or `L75 >= Linf`, skips it. The selection is
///    `list(selecType = "knife_edge", L50)` when `L50 == L75`, else the trawl ogive; the
///    model's `FM` is `FM`, and ypr's `Lc` is `L50`. With `"VPA"`: no VPA, or no finite
///    fishing mortality at length, skips it; the model runs on the VPA's length classes with
///    its fishing mortality at length, and no selection.
/// 3. `predict_mod(list(midLengths, Linf, K, t0 = 0, M, a, b, Lmat, wmat, FM, Lc, Lr, tr),
///    type, FM_change, s_list, stock_size_1, age_unit, plus_group, LW_unit)`; if it stops, the
///    resample is skipped (`"prediction model failed"`).
/// 4. `F01`, `Fmax`, `F05` and `F04` of the first row of `df_Es`; for Thompson and Bell, the
///    SPR at the current fishing mortality: `approx(FM_change, SPR, xout = FMcurr)`.
///
/// Then the current fishing mortality over each reference point (`FF01`, ...); `SPR`, `F04`
/// and `FF04` are dropped for ypr and without `Lmat` or `wmat`; and `bootUniSummary` of each.
///
/// ```
/// use parrotfish_core::boot::BootResample;
/// use parrotfish_core::prediction::{
///     BootModel, BootPredictOptions, BootPredictParams, BootSelection, predict_mod_boot,
/// };
/// use parrotfish_core::LfqData;
///
/// let lfq = LfqData::from_csv_str("length,2020-01-01\n1.5,1\n2.5,4\n3.5,9\n4.5,7\n5.5,4\n6.5,2\n7.5,1\n")?;
/// let boot = [BootResample::new(1, 10.0, 2.0), BootResample::new(2, 10.5, 1.8)];
/// let selection = BootSelection::CatchCurve {
///     fm: vec![1.2, 0.9],
///     l50: vec![4.0, 4.2],
///     l75: vec![5.0, 5.1],
/// };
/// let fm_change = (0..=80).map(|i| f64::from(i) * 0.05).collect();
/// let options = BootPredictOptions::new(BootModel::Ypr, fm_change, vec![0.8, 0.9], selection);
/// let param = BootPredictParams { a: Some(0.0001), b: Some(3.0), lr: Some(2.0), ..Default::default() };
/// let res = predict_mod_boot(&lfq, &param, &boot, &options)?;
/// assert_eq!(res.estimates.iter().map(|e| e.name).collect::<Vec<_>>(),
///            ["F01", "Fmax", "F05", "FF01", "FFmax", "FF05"]);
/// # Ok::<(), parrotfish_core::Error>(())
/// ```
///
/// # Errors
/// As R stops, before any resample: [`Error::PredictModBootNoFmChange`],
/// [`Error::PredictModBootMissingLengthWeight`] (Thompson and Bell without `a` or `b`),
/// [`Error::PredictModBootMissingRecruitment`] (ypr without `Lr` and `tr`),
/// [`Error::PredictModBootVpaWithYpr`], and `lfqModify`'s errors with `binSize`; during them,
/// [`Error::PredictModBootMissingLinf`] (`if (NA)`) and [`Error::ApproxTooFewValues`]. Rust
/// also rejects columns of another length than the resamples
/// ([`Error::PredictModBootColumnLength`]).
#[allow(clippy::too_many_lines)] // R's order, step by step
pub fn predict_mod_boot(
    lfq: &LfqData,
    param: &BootPredictParams,
    boot: &[BootResample],
    options: &BootPredictOptions,
) -> Result<BootPredict> {
    let n = boot.len();
    let model = options.model;
    check_len("natMort", options.nat_mort.len(), n)?;
    match &options.selection {
        BootSelection::CatchCurve { fm, l50, l75 } => {
            check_len("FM", fm.len(), n)?;
            check_len("L50", l50.len(), n)?;
            check_len("L75", l75.len(), n)?;
        }
        BootSelection::Vpa(v) => check_len("FMvecVPA", v.len(), n)?,
    }
    let fm_change = &options.fm_change;
    // if(length(FM_change) == 1 && is.na(FM_change[1])) stop(...)
    if fm_change.len() == 1 && fm_change[0].is_nan() {
        return Err(Error::PredictModBootNoFmChange);
    }
    let BootPredictParams {
        a,
        b,
        lmat,
        wmat,
        lr,
        tr,
    } = *param;
    if model == BootModel::ThompBell && (a.is_none() || b.is_none()) {
        return Err(Error::PredictModBootMissingLengthWeight);
    }
    if model == BootModel::Ypr && lr.is_none() && tr.is_none() {
        return Err(Error::PredictModBootMissingRecruitment);
    }
    // if(!useSel){ if(type == "ypr") stop(...) }
    if matches!(options.selection, BootSelection::Vpa(_)) && model == BootModel::Ypr {
        return Err(Error::PredictModBootVpaWithYpr);
    }

    // midLengths <- param$midLengths
    // if(!is.na(binSize)) midLengths <- lfqModify(param, bin_size = binSize)$midLengths
    let mid_lengths = match options.bin_size.filter(|b| !b.is_nan()) {
        Some(bin_size) => lfq_modify(
            lfq,
            &ModifyOptions {
                bin_size: Some(bin_size),
                ..ModifyOptions::default()
            },
        )?
        .mid_lengths()
        .to_vec(),
        None => lfq.mid_lengths().to_vec(),
    };

    let mut resamples = Vec::with_capacity(n);
    let mut fm_grid: Option<Vec<f64>> = None;
    for (x, growth) in boot.iter().enumerate() {
        // M <- bootRaw[[natMort]][x]; growth <- bootGrowthPar(boot, x)
        let m = options.nat_mort[x];
        if !m.is_finite() {
            resamples.push(skipped(BootPredictSkip::MNotAvailable, f64::NAN));
            continue;
        }
        let (linf, k) = (growth.linf, growth.k);

        // selectivity: the selection ogive of the catch curve, or F at length of the VPA
        let (classes, fm, s_list, fm_curr) = match &options.selection {
            BootSelection::CatchCurve { fm, l50, l75 } => {
                let (fm, l50, l75) = (fm[x], l50[x], l75[x]);
                // if(!is.finite(FM) || FM <= 0)
                if !fm.is_finite() || fm <= 0.0 {
                    resamples.push(skipped(BootPredictSkip::FmNotAvailable, f64::NAN));
                    continue;
                }
                // if(!is.finite(L50) || !is.finite(L75) || L50 < 0 || L75 < L50 ||
                //    L75 >= growth$Linf): || stops at the first TRUE, and an NA there stops R
                if !l50.is_finite() || !l75.is_finite() || l50 < 0.0 || l75 < l50 {
                    resamples.push(skipped(BootPredictSkip::SelectivityInvalid, f64::NAN));
                    continue;
                }
                if linf.is_nan() {
                    return Err(Error::PredictModBootMissingLinf { index: x });
                }
                if l75 >= linf {
                    resamples.push(skipped(BootPredictSkip::SelectivityInvalid, f64::NAN));
                    continue;
                }
                #[allow(clippy::float_cmp)] // R's L50 == L75
                let s_list = if l50 == l75 {
                    SelectivityParams {
                        l50: Some(l50),
                        ..SelectivityParams::new(SelectionCurve::KnifeEdge)
                    }
                } else {
                    SelectivityParams {
                        l50: Some(l50),
                        l75: Some(l75),
                        ..SelectivityParams::new(SelectionCurve::TrawlOgive)
                    }
                };
                // p$FM <- FM; FMcurr[x] <- FM
                (mid_lengths.clone(), vec![fm], Some((s_list, l50)), fm)
            }
            BootSelection::Vpa(vpas) => {
                // if(is.null(vpa) || all(!is.finite(vpa$FM)))
                let Some(vpa) = vpas[x]
                    .as_ref()
                    .filter(|v| v.fm.iter().any(|f| f.is_finite()))
                else {
                    resamples.push(skipped(BootPredictSkip::VpaNotAvailable, f64::NAN));
                    continue;
                };
                // FMcurr[x] <- max(vpa$FM[is.finite(vpa$FM)])
                let fm_curr = vpa
                    .fm
                    .iter()
                    .copied()
                    .filter(|f| f.is_finite())
                    .fold(f64::NEG_INFINITY, f64::max);
                (vpa.mid_lengths.clone(), vpa.fm.clone(), None, fm_curr)
            }
        };

        // r <- try(suppressWarnings(predict_mod(p, ...)), silent = TRUE)
        let run = match model {
            BootModel::Ypr => {
                let (s_list, lc) = s_list.expect("ypr runs with the catch curve's selection");
                let p = YprParams {
                    linf: Some(linf),
                    winf: None,
                    k,
                    t0: Some(0.0),
                    m,
                    a,
                    b,
                    tr,
                    lr,
                    tc: None,
                    // if(type == "ypr") p$Lc <- L50
                    lc: Some(lc),
                    mid_lengths: Some(classes),
                };
                let o = YprOptions {
                    fm_change: Some(fm_change.clone()),
                    s_list: Some(s_list),
                    lw_unit: options.lw_unit,
                    ..YprOptions::default()
                };
                predict_mod_ypr(&p, &o).ok().and_then(|r| {
                    // Es[[ref]][1]: the first (only) run; FM_grid <- run$FM;
                    // totY[[x]] <- run$Y_R, which partially matches Y_R.rel without Y_R
                    let es = *r.ref_points.first()?;
                    let run = r.runs.into_iter().next()?;
                    Some(Run {
                        f01: es.f01,
                        fmax: es.fmax,
                        f05: es.f05.unwrap_or(f64::NAN),
                        f04: f64::NAN,
                        spr: None,
                        grid: run.fm,
                        tot_y: run.y_r.unwrap_or(run.y_r_rel),
                        mean_b: run.b_r.unwrap_or(run.b_r_rel),
                    })
                })
            }
            BootModel::ThompBell => {
                let p = StockParams {
                    fm: Some(fm),
                    m: Some(vec![m]),
                    linf: Some(linf),
                    k: Some(k),
                    t0: Some(0.0),
                    lmat,
                    wmat,
                    a,
                    b,
                    ..StockParams::new(StockClasses::MidLengths(classes))
                };
                let o = ThompBellOptions {
                    fm_change: Some(fm_change.clone()),
                    s_list: s_list.map(|(s, _)| s),
                    stock_size_1: options.stock_size_1,
                    age_unit: options.age_unit,
                    plus_group: options.plus_group,
                    lw_unit: options.lw_unit,
                    ..ThompBellOptions::default()
                };
                match predict_mod_thomp_bell(&p, &o) {
                    Ok(ThompBell::FmChange(r)) => Some(Run {
                        f01: r.ref_points.f01,
                        fmax: r.ref_points.fmax,
                        f05: r.ref_points.f05,
                        f04: r.ref_points.f04,
                        spr: r.spr,
                        grid: r.fm_change,
                        tot_y: r.tot_y,
                        mean_b: r.mean_b,
                    }),
                    // no Lc_change or tc_change: never the grid
                    Ok(_) | Err(_) => None,
                }
            }
        };
        let Some(run) = run else {
            resamples.push(skipped(BootPredictSkip::PredictionFailed, fm_curr));
            continue;
        };

        // SPR at the current fishing mortality:
        // if(!is.null(r$SPR) && any(is.finite(r$SPR)))
        //     res[x, "SPR"] <- stats::approx(r$FM_change, r$SPR, xout = FMcurr[x])$y
        let (spr, approx_collapsed) = match &run.spr {
            Some(spr) if spr.iter().any(|s| s.is_finite()) => approx(&run.grid, spr, fm_curr)?,
            _ => (f64::NAN, false),
        };
        fm_grid = Some(run.grid);
        resamples.push(BootPredictResample {
            fm_curr,
            spr,
            f01: run.f01,
            fmax: run.fmax,
            f05: run.f05,
            f04: run.f04,
            tot_y: Some(run.tot_y),
            mean_b: Some(run.mean_b),
            approx_collapsed,
            skip: None,
        });
    }

    // for(ref in refs) new[[paste0("F", ref)]] <- FMcurr / new[[ref]]
    // drop SPR, F04 and FF04 if(type == "ypr" || is.null(Lmat) || is.null(wmat))
    let keep_spr = model == BootModel::ThompBell && lmat.is_some() && wmat.is_some();
    type Column = (&'static str, fn(&BootPredictResample) -> f64);
    let columns: [Column; 9] = [
        ("SPR", |r| r.spr),
        ("F01", |r| r.f01),
        ("Fmax", |r| r.fmax),
        ("F05", |r| r.f05),
        ("F04", |r| r.f04),
        ("FF01", |r| r.fm_curr / r.f01),
        ("FFmax", |r| r.fm_curr / r.fmax),
        ("FF05", |r| r.fm_curr / r.f05),
        ("FF04", |r| r.fm_curr / r.f04),
    ];
    let estimates = columns
        .into_iter()
        .filter(|(name, _)| keep_spr || !matches!(*name, "SPR" | "F04" | "FF04"))
        .map(|(name, value)| {
            let values: Vec<f64> = resamples.iter().map(value).collect();
            let summary = boot_uni_summary(&values, options.ci);
            BootPredictEstimate {
                name,
                values,
                summary,
            }
        })
        .collect();

    Ok(BootPredict {
        resamples,
        estimates,
        fm_change: fm_grid,
        model,
    })
}

/// What `predict_mod_boot` keeps of one resample's model.
struct Run {
    f01: f64,
    fmax: f64,
    f05: f64,
    f04: f64,
    /// `r$SPR`: Thompson and Bell's spawning potential ratio per fishing mortality.
    spr: Option<Vec<f64>>,
    /// `FM_grid`: the fishing mortalities.
    grid: Vec<f64>,
    tot_y: Vec<f64>,
    mean_b: Vec<f64>,
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // the values are passed through, or R's same division
mod tests {
    use super::*;

    fn lfq() -> LfqData {
        LfqData::from_csv_str(
            "length,2020-01-01\n1.5,1\n2.5,4\n3.5,9\n4.5,7\n5.5,4\n6.5,2\n7.5,1\n8.5,1\n9.5,0\n",
        )
        .unwrap()
    }

    fn fm_change() -> Vec<f64> {
        (0..=40).map(|i| f64::from(i) * 0.1).collect()
    }

    fn params() -> BootPredictParams {
        BootPredictParams {
            a: Some(0.0001),
            b: Some(3.0),
            lmat: Some(6.0),
            wmat: Some(2.0),
            lr: Some(2.0),
            tr: None,
        }
    }

    fn catch_curve(n: usize) -> BootSelection {
        BootSelection::CatchCurve {
            fm: vec![1.2; n],
            l50: vec![4.0; n],
            l75: vec![5.0; n],
        }
    }

    fn boot(n: usize) -> Vec<BootResample> {
        (1..=n)
            .map(|s| BootResample::new(i32::try_from(s).unwrap(), 10.0, 2.0))
            .collect()
    }

    #[test]
    fn skips_resamples_in_r_order() {
        // as pmboot_skips_ypr: M missing or infinite (before FM), FM missing, 0, negative or
        // infinite, L50 missing or negative, L75 below L50 or at Linf; L50 == L75 is a knife edge
        let n = 12;
        let mut m = vec![0.8; n];
        (m[0], m[1]) = (f64::NAN, f64::INFINITY);
        let mut fm = vec![1.2; n];
        fm[..6].copy_from_slice(&[1.2, f64::NAN, f64::NAN, 0.0, -0.5, f64::INFINITY]);
        let mut l50 = vec![5.0; n];
        l50[6..9].copy_from_slice(&[f64::NAN, -1.0, 6.0]);
        let mut l75 = vec![6.0; n];
        l75[8..12].copy_from_slice(&[5.5, 10.0, 5.0, 6.5]);
        let options = BootPredictOptions::new(
            BootModel::Ypr,
            fm_change(),
            m,
            BootSelection::CatchCurve { fm, l50, l75 },
        );
        let res = predict_mod_boot(&lfq(), &params(), &boot(n), &options).unwrap();
        use BootPredictSkip::*;
        let skips: Vec<_> = res.resamples.iter().map(|r| r.skip).collect();
        assert_eq!(
            skips,
            [
                Some(MNotAvailable),
                Some(MNotAvailable),
                Some(FmNotAvailable),
                Some(FmNotAvailable),
                Some(FmNotAvailable),
                Some(FmNotAvailable),
                Some(SelectivityInvalid),
                Some(SelectivityInvalid),
                Some(SelectivityInvalid),
                Some(SelectivityInvalid),
                None,
                None,
            ]
        );
        for r in &res.resamples[..10] {
            assert!(r.fm_curr.is_nan() && r.f01.is_nan() && r.tot_y.is_none());
        }
        assert_eq!(res.resamples[10].fm_curr, 1.2);
        assert!(res.resamples[11].fmax.is_finite());
        assert_eq!(
            res.skip_warning().unwrap(),
            "predict_mod: 10 of 12 resamples were skipped (estimates are NA): FM not available or <= 0 (4), M not available (2), selectivity not available or invalid (4)."
        );
        // ypr: no SPR, F04 or FF04
        let names: Vec<_> = res.estimates.iter().map(|e| e.name).collect();
        assert_eq!(names, ["F01", "Fmax", "F05", "FF01", "FFmax", "FF05"]);
        let ff01 = &res.estimate("FF01").unwrap().values;
        assert_eq!(ff01[11], 1.2 / res.resamples[11].f01);
    }

    #[test]
    fn vpa_resamples_and_every_skipped() {
        let fmvec = |fm: Vec<f64>| VpaFmVec {
            mid_lengths: (0..9).map(|i| 1.5 + f64::from(i)).collect(),
            fm,
        };
        let vpas = vec![
            Some(fmvec((1..=9).map(|i| f64::from(i) * 0.1).collect())),
            None,
            Some(fmvec(vec![f64::NAN; 9])),
            Some(fmvec(Vec::new())),
        ];
        let options = BootPredictOptions::new(
            BootModel::ThompBell,
            fm_change(),
            vec![0.8; 4],
            BootSelection::Vpa(vpas),
        );
        let res = predict_mod_boot(&lfq(), &params(), &boot(4), &options).unwrap();
        assert_eq!(res.resamples[0].skip, None);
        assert_eq!(res.resamples[0].fm_curr, 0.9);
        assert!(res.resamples[0].spr.is_finite());
        for r in &res.resamples[1..] {
            assert_eq!(r.skip, Some(BootPredictSkip::VpaNotAvailable));
        }
        assert_eq!(res.estimates[0].name, "SPR");
        assert_eq!(res.fm_change.as_deref(), Some(&fm_change()[..]));

        // every resample skipped: misc$FM_change is NULL, every summary NA
        let options = BootPredictOptions::new(
            BootModel::ThompBell,
            fm_change(),
            vec![f64::NAN; 2],
            catch_curve(2),
        );
        let res = predict_mod_boot(&lfq(), &params(), &boot(2), &options).unwrap();
        assert_eq!(res.fm_change, None);
        assert!(res.estimates.iter().all(|e| e.summary.median.is_nan()));
    }

    #[test]
    fn a_model_that_fails_keeps_fm_curr() {
        // FM_change of length 0 passes R's check; every model then fails
        let options =
            BootPredictOptions::new(BootModel::ThompBell, Vec::new(), vec![0.8], catch_curve(1));
        let res = predict_mod_boot(&lfq(), &params(), &boot(1), &options).unwrap();
        assert_eq!(
            res.resamples[0].skip,
            Some(BootPredictSkip::PredictionFailed)
        );
        assert_eq!(res.resamples[0].fm_curr, 1.2);
        assert_eq!(res.fm_change, None);
    }

    #[test]
    fn ypr_without_weights_keeps_the_relative_yield() {
        // run$Y_R partially matches Y_R.rel without a and b
        let options =
            BootPredictOptions::new(BootModel::Ypr, fm_change(), vec![0.8], catch_curve(1));
        let param = BootPredictParams {
            a: None,
            b: None,
            ..params()
        };
        let res = predict_mod_boot(&lfq(), &param, &boot(1), &options).unwrap();
        let r = &res.resamples[0];
        assert!(r.f05.is_nan());
        let y = r.tot_y.as_ref().unwrap();
        assert_eq!(y.len(), 41);
        assert!(y.iter().all(|v| (0.0..=1.0).contains(v)));
    }

    #[test]
    fn stops_as_r_does() {
        let lfq = lfq();
        let run = |model, fm_change: Vec<f64>, param: BootPredictParams, sel, boot: &[_]| {
            let n = boot.len();
            let options = BootPredictOptions::new(model, fm_change, vec![0.8; n], sel);
            predict_mod_boot(&lfq, &param, boot, &options).map(|_| ())
        };
        let b = boot(2);
        assert_eq!(
            run(BootModel::Ypr, vec![f64::NAN], params(), catch_curve(2), &b),
            Err(Error::PredictModBootNoFmChange)
        );
        let no_b = BootPredictParams {
            b: None,
            ..params()
        };
        assert_eq!(
            run(BootModel::ThompBell, fm_change(), no_b, catch_curve(2), &b),
            Err(Error::PredictModBootMissingLengthWeight)
        );
        // ypr needs no a and b, but Lr or tr
        let no_r = BootPredictParams {
            lr: None,
            ..params()
        };
        assert!(run(BootModel::Ypr, fm_change(), no_b, catch_curve(2), &b).is_ok());
        assert_eq!(
            run(BootModel::Ypr, fm_change(), no_r, catch_curve(2), &b),
            Err(Error::PredictModBootMissingRecruitment)
        );
        assert_eq!(
            run(
                BootModel::Ypr,
                fm_change(),
                params(),
                BootSelection::Vpa(vec![None, None]),
                &b
            ),
            Err(Error::PredictModBootVpaWithYpr)
        );
        // L75 >= NA in if(): a missing Linf stops R, unless the resample is skipped before
        let mut b = boot(3);
        b[1].linf = f64::NAN;
        assert_eq!(
            run(BootModel::Ypr, fm_change(), params(), catch_curve(3), &b),
            Err(Error::PredictModBootMissingLinf { index: 1 })
        );
        let sel = BootSelection::CatchCurve {
            fm: vec![1.2, 0.0, 1.2],
            l50: vec![4.0; 3],
            l75: vec![5.0; 3],
        };
        assert!(run(BootModel::Ypr, fm_change(), params(), sel, &b).is_ok());
        // Rust only: a value per resample
        assert_eq!(
            run(BootModel::Ypr, fm_change(), params(), catch_curve(2), &b),
            Err(Error::PredictModBootColumnLength {
                column: "FM",
                resamples: 3,
                got: 2
            })
        );
    }
}

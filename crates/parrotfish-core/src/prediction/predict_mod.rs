//! TropFishR's prediction model, `predict_mod(param, type = "ypr", ...)` (`R/predict_mod.R`,
//! lines 335-605 at the pinned commit): Beverton and Holt's yield per recruit for a range of
//! fishing mortalities (or exploitation rates) and lengths or ages at first capture, with
//! knife-edge selection (`ypr`) or a selection ogive (`select_ogive`, `ypr_sel`), the reference
//! points `F0.1`, `Fmax` and `F0.5` of each, and the yield and biomass at the current
//! exploitation.

use super::ypr::{YprInput, YprOut, ypr, ypr_sel};
use crate::error::{Error, Result};
use crate::growth::{VbgfParams, age_at_length, length_at_age};
use crate::lfq::seq_by;
use crate::rnum;
use crate::selectivity::{SelectionCurve, SelectivityParams, select_ogive};
use crate::vpa::LwUnit;

/// The elements of `param` that `predict_mod(type = "ypr")` reads. `None` is an element
/// missing from the list (R's `NULL`), NaN one that is there but `NA`.
///
/// ```
/// use parrotfish_core::prediction::YprParams;
///
/// // TropFishR's threadfin example: age data
/// let threadfin = YprParams {
///     winf: Some(286.0),
///     t0: Some(-0.2),
///     tr: Some(0.4),
///     ..YprParams::new(0.37, 1.1)
/// };
/// assert_eq!(threadfin.linf, None);
/// ```
#[derive(Debug, Clone, PartialEq, Default)]
pub struct YprParams {
    /// `Linf`: the asymptotic length. Needed to convert between lengths and ages, for the
    /// selection ogive and for the mean length in the yield (`Ly`).
    pub linf: Option<f64>,
    /// `Winf`: the asymptotic weight. Replaced by `a * Linf^b` when `Linf`, `a` and `b` are all
    /// given. Without it there are only relative yields and biomasses.
    pub winf: Option<f64>,
    /// `K`: the growth coefficient, per year.
    pub k: f64,
    /// `t0`: default 0.
    pub t0: Option<f64>,
    /// `M`: the natural mortality.
    pub m: f64,
    /// `a` of the length-weight relationship, in the unit of [`YprOptions::lw_unit`].
    pub a: Option<f64>,
    /// `b` of the length-weight relationship.
    pub b: Option<f64>,
    /// `tr`: the age at recruitment (from `Lr` when missing and `Linf` is given).
    pub tr: Option<f64>,
    /// `Lr`: the length at recruitment.
    pub lr: Option<f64>,
    /// `tc`: an age at first capture, run before those of `tc_change`.
    pub tc: Option<f64>,
    /// `Lc`: a length at first capture, run before those of `Lc_change`.
    pub lc: Option<f64>,
    /// `midLengths`: the length classes of the selection ogive (else `seq(Lmin, Linf * 0.98,
    /// Lincr)`).
    pub mid_lengths: Option<Vec<f64>>,
}

impl YprParams {
    /// `K` and `M`, every other element missing.
    pub fn new(k: f64, m: f64) -> Self {
        Self {
            k,
            m,
            ..Self::default()
        }
    }
}

/// The other arguments of `predict_mod(param, type = "ypr", ...)`, with R's defaults
/// ([`YprOptions::default`]). `None` is R's default `NA` (or `NULL`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct YprOptions {
    /// `FM_change`: the fishing mortalities. Default (with `E_change` too): `seq(0, 10, 0.1)`.
    /// A single NA counts as the default.
    pub fm_change: Option<Vec<f64>>,
    /// `E_change`: exploitation rates, used when `FM_change` is not given and `E_change` has
    /// other than one element: those above 0.9 are dropped and the others turned into `FM =
    /// E M / (1 - E)`. A single exploitation rate is not used (R tests `length(E_change) !=
    /// 1`), which leaves `FM_change` NA and fails.
    pub e_change: Option<Vec<f64>>,
    /// `FM_relative`: R stops for `TRUE` ([`Error::YprRelativeFishingMortality`]).
    pub fm_relative: bool,
    /// `Lc_change`: lengths at first capture (converted to ages with `Linf`).
    pub lc_change: Option<Vec<f64>>,
    /// `tc_change`: ages at first capture (converted to lengths with `Linf`).
    pub tc_change: Option<Vec<f64>>,
    /// `s_list`: the selection ogive. `None` is R's `NA` or a list of a single element
    /// (`length(s_list) == 1`): knife-edge selection by `ypr`. Any `Some` selects with
    /// `select_ogive` and `ypr_sel`, a `"knife_edge"` curve too.
    pub s_list: Option<SelectivityParams>,
    /// `curr.E`: the current exploitation rate. With `curr_lc`, the result has
    /// [`Ypr::currents`].
    pub curr_e: Option<f64>,
    /// `curr.Lc`: the current length at first capture.
    pub curr_lc: Option<f64>,
    /// `Lmin`: the first length class of the ogive without `midLengths`. Default 1.
    pub lmin: Option<f64>,
    /// `Lincr`: the width of those length classes. Default 2.
    pub lincr: Option<f64>,
    /// `LW_unit`.
    pub lw_unit: LwUnit,
}

/// One run of the model, for one length or age at first capture: R's data frame in
/// `list_Lc_runs`, one row per fishing mortality. A column R leaves out is `None`.
#[derive(Debug, Clone, PartialEq)]
pub struct YprRun {
    /// `FM`: the fishing mortalities.
    pub fm: Vec<f64>,
    /// `E`: the exploitation rates `F / Z`.
    pub e: Vec<f64>,
    /// `Ty`: the mean age in the yield. `None` without an age at first capture.
    pub ty: Option<Vec<f64>>,
    /// `Ly`: the mean length in the yield. `None` without `Linf` or an age at first capture.
    pub ly: Option<Vec<f64>>,
    /// `Wy`: the mean weight in the yield. `None` without `Winf` or an age at first capture.
    pub wy: Option<Vec<f64>>,
    /// `Y_R.rel`: the relative yield per recruit.
    pub y_r_rel: Vec<f64>,
    /// `B_R.rel`: the relative biomass per recruit.
    pub b_r_rel: Vec<f64>,
    /// `Y_R`: the yield per recruit. `None` without `Winf` or `tr`.
    pub y_r: Option<Vec<f64>>,
    /// `B_R`: the biomass per recruit. `None` without `Winf` or `tr`.
    pub b_r: Option<Vec<f64>>,
    /// `B_R.percent`: the biomass per recruit in percent of the virgin biomass, rounded to one
    /// decimal. `None` with `B_R`.
    pub b_r_percent: Option<Vec<f64>>,
}

/// The reference points of a run: a row of R's `df_Es`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct YprRefPoints {
    /// `Lc`: the run's length at first capture (NaN for R's `NA`).
    pub lc: f64,
    /// `tc`: the run's age at first capture (NaN for R's `NA`).
    pub tc: f64,
    /// `F01`: the fishing mortality whose derivative of the relative yield is closest to a
    /// tenth of the first, up to `Fmax`.
    pub f01: f64,
    /// `Fmax`: the fishing mortality of the largest relative yield (the first).
    pub fmax: f64,
    /// `F05`: the fishing mortality of the biomass closest to 50 % of the virgin biomass.
    /// `None` with `B_R.percent`.
    pub f05: Option<f64>,
    /// `E01`.
    pub e01: f64,
    /// `Emax`.
    pub emax: f64,
    /// `E05`. `None` with `F05`.
    pub e05: Option<f64>,
}

/// The exploitation status at the current exploitation rate and length at first capture: R's
/// `currents`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct YprCurrents {
    /// `curr.Lc`.
    pub curr_lc: f64,
    /// `curr.tc`: `VBGF(L = curr.Lc)`.
    pub curr_tc: f64,
    /// `curr.E`.
    pub curr_e: f64,
    /// `curr.F`: `M curr.E / (1 - curr.E)`.
    pub curr_f: f64,
    /// `curr.YPR`: the yield per recruit.
    pub curr_ypr: f64,
    /// `curr.YPR.rel`: the relative yield per recruit.
    pub curr_ypr_rel: f64,
    /// `curr.BPR`: the biomass per recruit.
    pub curr_bpr: f64,
    /// `curr.BPR.rel`: the relative biomass per recruit.
    pub curr_bpr_rel: f64,
}

/// The result of `predict_mod(type = "ypr")`, besides its input.
#[derive(Debug, Clone, PartialEq)]
pub struct Ypr {
    /// `FM_change`: the fishing mortalities used (from `E_change`, or the default).
    pub fm_change: Vec<f64>,
    /// `Lc`: the lengths at first capture of the runs (`param$Lc`, then `Lc_change`); empty
    /// without `Linf` when they are given as ages.
    pub lc: Vec<f64>,
    /// `tc`: the ages at first capture (`param$tc`, then `tc_change`).
    pub tc: Vec<f64>,
    /// `list_Lc_runs`: a run per value of `Lc` (or of `tc` when `Lc` is empty).
    pub runs: Vec<YprRun>,
    /// `df_Es`: the reference points of each run.
    pub ref_points: Vec<YprRefPoints>,
    /// `currents`: with `curr.E` and `curr.Lc`.
    pub currents: Option<YprCurrents>,
}

/// R's `which.max(x)`: the first largest value, NaN skipped.
pub(super) fn which_max(xs: &[f64]) -> Option<usize> {
    let mut best: Option<usize> = None;
    for (i, &x) in xs.iter().enumerate() {
        if !x.is_nan() && best.is_none_or(|b| x > xs[b]) {
            best = Some(i);
        }
    }
    best
}

/// R's `which.min(x)`: the first smallest value, NaN skipped.
pub(super) fn which_min(xs: impl IntoIterator<Item = f64>) -> Option<usize> {
    let mut best: Option<(usize, f64)> = None;
    for (i, x) in xs.into_iter().enumerate() {
        if !x.is_nan() && best.is_none_or(|(_, b)| x < b) {
            best = Some((i, x));
        }
    }
    best.map(|(i, _)| i)
}

/// `FM_change[N]`, `E[N]` and the like: a value of a 0-based index.
fn pick(v: &[f64], i: usize) -> f64 {
    v[i]
}

/// Beverton and Holt's yield per recruit: TropFishR's `predict_mod(param, type = "ypr", ...)`
/// (`R/predict_mod.R`, lines 335-605).
///
/// For each length or age at first capture (`param`'s `Lc` or `tc`, then `Lc_change` or
/// `tc_change`, converted into each other by `VBGF` when `Linf` is given), the yield and
/// biomass per recruit of each fishing mortality, with knife-edge selection at that age
/// (`ypr`) or, given `s_list`, its selection ogive moved to that length (`select_ogive`,
/// `ypr_sel`) on `midLengths` (or `seq(Lmin, Linf * 0.98, Lincr)`). Then the reference points
/// of each, and with `curr.E` and `curr.Lc`, the yield and biomass at the current state.
///
/// ```
/// use parrotfish_core::prediction::{YprOptions, YprParams, predict_mod_ypr};
///
/// // TropFishR's example: threadfin, age data, knife-edge selection
/// let threadfin = YprParams {
///     winf: Some(286.0),
///     t0: Some(-0.2),
///     tr: Some(0.4),
///     ..YprParams::new(0.37, 1.1)
/// };
/// let options = YprOptions {
///     fm_change: Some((0..=60).map(|i| f64::from(i) * 0.1).collect()),
///     tc_change: Some(vec![0.2, 0.4, 0.6, 0.8, 1.0]),
///     ..YprOptions::default()
/// };
/// let ypr = predict_mod_ypr(&threadfin, &options)?;
/// assert_eq!(ypr.runs.len(), 5);
/// assert!((ypr.ref_points[0].fmax - 0.7).abs() < 1e-12);
/// # Ok::<(), parrotfish_core::Error>(())
/// ```
///
/// The R behaviours reproduced on purpose are listed in TECHNICAL.md, "predict_mod (ypr)":
/// `Lc` is never taken from `s_list` (R tests `"L50" %in% s_list`, the list's values); a
/// single `E_change` is not used; an `s_list` of `"knife_edge"` runs `ypr_sel`, but the
/// currents then use `ypr`; the virgin biomass is the biomass at each `FM` of 0 (or at the
/// smallest `FM`), recycled when there are several; NA fishing mortalities stay in.
///
/// Fails where R stops: [`Error::UnknownLwUnit`], [`Error::YprRelativeFishingMortality`],
/// [`Error::MissingRecruitment`], VBGF's errors, [`Error::MissingFirstCapture`] (no age at first
/// capture for a knife-edge run), [`Error::TooFewLengthClasses`],
/// [`Error::InvalidOgiveLengths`], [`Error::YprNoReferencePoint`] (as for an NA or empty
/// `FM_change`), [`Error::YprMissingParameter`] (the ogive and `curr.Lc` need `Linf`, the
/// currents `Winf` and `tr`), and `select_ogive`'s errors.
#[allow(clippy::too_many_lines)] // R's order, step by step
pub fn predict_mod_ypr(param: &YprParams, options: &YprOptions) -> Result<Ypr> {
    // param <- lwUnitA(param, LW_unit)
    let a = match options.lw_unit {
        LwUnit::Kg => param.a,
        LwUnit::G => param.a.map(|a| a / 1000.0),
    };
    // if(FM_relative) stop(...)
    if options.fm_relative {
        return Err(Error::YprRelativeFishingMortality);
    }
    let (m, k) = (param.m, param.k);
    // t0 <- ifelse(!is.null(res$t0),res$t0,0)
    let t0 = param.t0.unwrap_or(0.0);
    let linf = param.linf;
    // if("Linf" %in% names(res) & "a" %in% names(res) & "b" %in% names(res))
    //     Winf <- a * (Linf ^ b)
    let winf = match (linf, a, param.b) {
        (Some(linf), Some(a), Some(b)) => Some(a * rnum::pow(linf, b)),
        _ => param.winf,
    };

    // length(x) == 1 & is.na(x[1]): R's default NA
    let is_na_default =
        |x: &Option<Vec<f64>>| x.as_ref().is_none_or(|x| x.len() == 1 && x[0].is_nan());
    let mut fm_change = options.fm_change.clone().unwrap_or_else(|| vec![f64::NAN]);
    if is_na_default(&options.fm_change) && is_na_default(&options.e_change) {
        // FM_change <- seq(0,10,0.1)
        fm_change = seq_by(0.0, 10.0, 0.1)?;
    }
    // if(length(FM_change) == 1 & is.na(FM_change[1]) & length(E_change) != 1 &
    //    !is.na(E_change[1]))
    if let Some(e_change) = &options.e_change {
        let e1_na = e_change.first().is_none_or(|e| e.is_nan());
        if is_na_default(&options.fm_change) && e_change.len() != 1 && !e1_na {
            // E_change <- E_change[E_change <= 0.9]: an NA comparison keeps an NA
            // FM_change <- (E_change * M) / (1 - E_change)
            fm_change = e_change
                .iter()
                .filter(|&&e| e.is_nan() || e <= 0.9)
                .map(|&e| (e * m) / (1.0 - e))
                .collect();
        }
    }

    // Recruitment - knife edge
    let (mut tr, mut lr) = (param.tr, param.lr);
    if tr.is_none() && lr.is_none() {
        return Err(Error::MissingRecruitment);
    }
    let vbgf = linf.map(|linf| VbgfParams {
        t0,
        ..VbgfParams::new(linf, k)
    });
    if let Some(vbgf) = &vbgf {
        // if(is.null(tr)) tr <- VBGF(L=Lr, ...); if(is.null(Lr)) Lr <- VBGF(t=tr, ...)
        if let (None, Some(l)) = (tr, lr) {
            tr = Some(age_at_length(vbgf, &[l])?[0]);
        }
        if let (None, Some(t)) = (lr, tr) {
            lr = Some(length_at_age(vbgf, &[t])?[0]);
        }
    }
    let _ = lr; // computed as R does (and can fail as R does), but not used further

    // Selectivity: if("L50" %in% s_list) and if("Lc" %in% s_list) test the list's values, not
    // its names, so never take Lc from s_list
    let (mut tc_param, mut lc_param) = (param.tc, param.lc);
    let (mut tc_change, mut lc_change) = (options.tc_change.clone(), options.lc_change.clone());
    if let Some(vbgf) = &vbgf {
        if let (None, Some(l)) = (tc_param, lc_param) {
            tc_param = Some(age_at_length(vbgf, &[l])?[0]);
        }
        if let (None, Some(t)) = (lc_param, tc_param) {
            lc_param = Some(length_at_age(vbgf, &[t])?[0]);
        }
        if let (None, Some(l)) = (&tc_change, &lc_change) {
            tc_change = Some(age_at_length(vbgf, l)?);
        }
        if let (None, Some(t)) = (&lc_change, &tc_change) {
            lc_change = Some(length_at_age(vbgf, t)?);
        }
    }
    // tc <- c(tc,tc_change); Lc <- c(Lc,Lc_change)
    let tc: Vec<f64> = tc_param
        .into_iter()
        .chain(tc_change.unwrap_or_default())
        .collect();
    let lc: Vec<f64> = lc_param
        .into_iter()
        .chain(lc_change.unwrap_or_default())
        .collect();

    // if(is.null(Lc)) Lc_tc <- tc else Lc_tc <- Lc; for(i in 1:length(Lc_tc)): with neither, R
    // runs i = 1 with NULLs and stops
    let n_runs = if lc.is_empty() { tc.len() } else { lc.len() };
    if n_runs == 0 {
        return Err(Error::MissingFirstCapture { run: 0 });
    }

    // Z <- (M + FM_change); E <- FM_change/Z
    let z: Vec<f64> = fm_change.iter().map(|&f| m + f).collect();
    let e: Vec<f64> = fm_change.iter().zip(&z).map(|(&f, &z)| f / z).collect();

    // The ogive's length classes, the same for every run
    let lt = match &options.s_list {
        None => None,
        Some(_) => {
            let linf = linf.ok_or(Error::YprMissingParameter {
                parameter: "Linf",
                needed_for: "the selection ogive",
            })?;
            Some(ogive_lengths(param, options, linf)?)
        }
    };

    let mut runs = Vec::with_capacity(n_runs);
    let mut ref_points = Vec::with_capacity(n_runs);
    for i in 0..n_runs {
        // Lci <- Lc[i]; tci <- tc[i]: NULL[i] is NULL, but x[i] beyond a vector is NA
        let r_index = |v: &[f64]| (!v.is_empty()).then(|| v.get(i).copied().unwrap_or(f64::NAN));
        let lci = r_index(&lc);
        let tci = r_index(&tc);
        let input = YprInput {
            linf: linf.unwrap_or(f64::NAN),
            winf,
            k,
            m,
            t0,
            tr,
            tc: tci,
        };

        let (b_r, y_r, b_r_rel, y_r_rel, deri) = match (&options.s_list, &lt) {
            (Some(s_list), Some(lt)) => {
                // P <- select_ogive(s_list, Lt = Lt, Lc = Lci)
                let p = select_ogive(s_list, lt, lci)?;
                // input$Winf <- ifelse(length(Winf) > 0, Winf, NA)
                let input = YprInput {
                    winf: Some(winf.unwrap_or(f64::NAN)),
                    ..input
                };
                let out = ypr_sel(&input, &fm_change, lt, &p, i)?;
                // Y_R <- Y_R.rel * Winf * exp(M * (tr - t0)), from the left: numeric(0)
                // without Winf or tr
                let scale = match (winf, tr) {
                    (Some(winf), Some(tr)) => Some((winf, rnum::c_exp(m * (tr - t0)))),
                    _ => None,
                };
                let scaled = |v: &[f64]| {
                    scale.map(|(winf, ex)| v.iter().map(|&y| y * winf * ex).collect::<Vec<_>>())
                };
                let y_r = scaled(&out.ryr);
                let b_r = scaled(&out.rbr);
                (b_r, y_r, out.rbr, out.ryr, out.derivative)
            }
            _ => {
                // KNIFE EDGE: output <- ypr(input, FM_change); with a NULL tc R stops when it
                // adds the run's empty results to its data frame
                if tci.is_none() {
                    return Err(Error::MissingFirstCapture { run: i });
                }
                let YprOut {
                    yr,
                    br,
                    ryr,
                    rbr,
                    derivative,
                } = ypr(&input, &fm_change, None);
                (br, yr, rbr, ryr, derivative)
            }
        };

        // virgin biomass, and the biomass in percent of it
        let b_r_percent = b_r.as_ref().and_then(|b_r| {
            let bv_r = virgin_biomass(b_r, &fm_change);
            if b_r.is_empty() || bv_r.is_empty() {
                return None;
            }
            // B_R.percent <- round((B_R / Bv_R ) * 100, digits = 1), Bv_R recycled
            let percent: Vec<f64> = b_r
                .iter()
                .enumerate()
                .map(|(j, &b)| rnum::round((b / bv_r[j % bv_r.len()]) * 100.0, 1.0))
                .collect();
            Some(percent)
        });

        // Ty <- (1 / Z) + tci; S <- exp(-K * (tci - t0)); Ly <- Linf * (1 - ((Z*S)/(Z+K)));
        // Wy <- (Z) * Winf * ((1/Z) - ((3*S)/(Z+K)) + ((3*(S^2))/(Z+(2*K))) -
        //       ((S^3)/(Z + (3*K))))
        let ty = tci.map(|tci| z.iter().map(|&z| (1.0 / z) + tci).collect::<Vec<_>>());
        let s = tci.map(|tci| rnum::c_exp(-k * (tci - t0)));
        let ly = s.zip(linf).map(|(s, linf)| {
            z.iter()
                .map(|&z| linf * (1.0 - ((z * s) / (z + k))))
                .collect::<Vec<_>>()
        });
        let wy = s.zip(winf).map(|(s, winf)| {
            z.iter()
                .map(|&z| {
                    (z) * winf
                        * ((1.0 / z) - ((3.0 * s) / (z + k))
                            + ((3.0 * rnum::pow(s, 2.0)) / (z + (2.0 * k)))
                            - (rnum::pow(s, 3.0) / (z + (3.0 * k))))
                })
                .collect::<Vec<_>>()
        });
        // if(length(Ty) > 0) results.PBH$Ty <- Ty, and the like
        let nonempty = |v: Option<Vec<f64>>| v.filter(|v| !v.is_empty());

        // reference points
        // Nmax <- which.max(Y_R.rel); deri_pot <- deri[1:Nmax];
        // N01 <- which.min(abs(deri_pot - (deri[1] * 0.1)));
        // N05 <- which.min(abs(B_R.percent - 50))
        let no_point = |point| Error::YprNoReferencePoint { run: i, point };
        let nmax = which_max(&y_r_rel).ok_or_else(|| no_point("Fmax"))?;
        let deri1 = deri.first().copied().unwrap_or(f64::NAN);
        let n01 = which_min(deri[..=nmax].iter().map(|&d| (d - (deri1 * 0.1)).abs()))
            .ok_or_else(|| no_point("F01"))?;
        let n05 = match &b_r_percent {
            None => None,
            Some(percent) => Some(
                which_min(percent.iter().map(|&b| (b - 50.0).abs()))
                    .ok_or_else(|| no_point("F05"))?,
            ),
        };
        ref_points.push(YprRefPoints {
            lc: lci.unwrap_or(f64::NAN),
            tc: tci.unwrap_or(f64::NAN),
            f01: pick(&fm_change, n01),
            fmax: pick(&fm_change, nmax),
            f05: n05.map(|n| pick(&fm_change, n)),
            e01: pick(&e, n01),
            emax: pick(&e, nmax),
            e05: n05.map(|n| pick(&e, n)),
        });
        runs.push(YprRun {
            fm: fm_change.clone(),
            e: e.clone(),
            ty: nonempty(ty),
            ly: nonempty(ly),
            wy: nonempty(wy),
            y_r_rel,
            b_r_rel,
            y_r: nonempty(y_r),
            b_r: nonempty(b_r),
            b_r_percent,
        });
    }

    // if(!is.na(curr.E) & !is.na(curr.Lc))
    let currents = match (
        options.curr_e.filter(|x| !x.is_nan()),
        options.curr_lc.filter(|x| !x.is_nan()),
    ) {
        (Some(curr_e), Some(curr_lc)) => Some(currents(
            CurrentsInput {
                linf,
                winf,
                k,
                m,
                t0,
                tr,
            },
            options,
            lt.as_deref(),
            curr_e,
            curr_lc,
        )?),
        _ => None,
    };

    Ok(Ypr {
        fm_change,
        lc,
        tc,
        runs,
        ref_points,
        currents,
    })
}

/// The length classes of the selection ogive (lines 450-464): `as.numeric(as.character(
/// midLengths))` (the part before a `+`), else `seq(Lmin, Linf * 0.98, Lincr)`, `Lmin` 1 and
/// `Lincr` 2 by default.
fn ogive_lengths(param: &YprParams, options: &YprOptions, linf: f64) -> Result<Vec<f64>> {
    if let Some(mid_lengths) = &param.mid_lengths {
        // classes <- as.character(res$midLengths); strsplit(classes, split="\\+");
        // as.numeric(...): numbers have no "+"
        return Ok(mid_lengths
            .iter()
            .map(|&l| rnum::as_numeric_as_character(l))
            .collect());
    }
    // Lmin <- ifelse(is.na(Lmin), 1, Lmin); Lincr <- ifelse(is.na(Lincr), 2, Lincr)
    let lmin = options.lmin.filter(|x| !x.is_nan()).unwrap_or(1.0);
    let lincr = options.lincr.filter(|x| !x.is_nan()).unwrap_or(2.0);
    // Lt <- seq(Lmin,(Linf*0.98),Lincr)
    let to = linf * 0.98;
    let invalid = Error::InvalidOgiveLengths { lmin, to, lincr };
    if !(lmin.is_finite() && to.is_finite() && lincr.is_finite() && lincr > 0.0) {
        return Err(invalid);
    }
    seq_by(lmin, to, lincr).map_err(|_| invalid)
}

/// `Bv_R`: the biomass at each `FM` of 0, else at each `FM` equal to the smallest (lines
/// 496-501). An NA fishing mortality compares NA, which picks an NA biomass.
#[allow(clippy::float_cmp)] // R compares exactly
fn virgin_biomass(b_r: &[f64], fm_change: &[f64]) -> Vec<f64> {
    // if(0 %in% FM_change) Bv_R <- B_R[FM_change == 0]
    // else Bv_R <- B_R[FM_change == min(FM_change,na.rm = TRUE)] (Inf with no FM: none equal)
    let target = if fm_change.contains(&0.0) {
        0.0
    } else {
        fm_change
            .iter()
            .copied()
            .filter(|f| !f.is_nan())
            .fold(f64::INFINITY, f64::min)
    };
    // B_R[i] beyond B_R's length is NA (B_R has FM_change's length here)
    fm_change
        .iter()
        .enumerate()
        .filter(|&(_, &f)| f.is_nan() || f == target)
        .map(|(j, &f)| {
            if f.is_nan() {
                f64::NAN
            } else {
                b_r.get(j).copied().unwrap_or(f64::NAN)
            }
        })
        .collect()
}

/// The growth and mortality the currents need.
struct CurrentsInput {
    linf: Option<f64>,
    winf: Option<f64>,
    k: f64,
    m: f64,
    t0: f64,
    tr: Option<f64>,
}

/// `currents` (lines 574-604): the yield and biomass per recruit at `curr.F = M curr.E / (1 -
/// curr.E)`, with knife-edge selection at `curr.tc = VBGF(L = curr.Lc)` (`ypr`) when there is
/// no `s_list` or its curve is `"knife_edge"`, else with the ogive moved to `curr.Lc`
/// (`ypr_sel`).
fn currents(
    input: CurrentsInput,
    options: &YprOptions,
    lt: Option<&[f64]>,
    curr_e: f64,
    curr_lc: f64,
) -> Result<YprCurrents> {
    let CurrentsInput {
        linf,
        winf,
        k,
        m,
        t0,
        tr,
    } = input;
    // curr.tc <- VBGF(L=curr.Lc, param = list(Linf=Linf,K=K,t0=t0)): a NULL Linf stops R
    let linf = linf.ok_or(Error::YprMissingParameter {
        parameter: "Linf",
        needed_for: "curr.tc (VBGF of curr.Lc)",
    })?;
    let vbgf = VbgfParams {
        t0,
        ..VbgfParams::new(linf, k)
    };
    let curr_tc = age_at_length(&vbgf, &[curr_lc])?[0];
    // curr.F = (M * curr.E)/(1-curr.E)
    let curr_f = (m * curr_e) / (1.0 - curr_e);
    let tmp_list = YprInput {
        linf,
        winf,
        k,
        m,
        t0,
        tr,
        tc: Some(curr_tc),
    };
    // data.frame(curr.YPR = tmpRES$yr, ...) stops for a numeric(0) yr (no Winf or tr)
    let missing = || Error::YprMissingParameter {
        parameter: "Winf and tr",
        needed_for: "the currents",
    };
    let (yr, ryr, br, rbr) = match (&options.s_list, lt) {
        (Some(s_list), Some(lt)) if s_list.selec_type != SelectionCurve::KnifeEdge => {
            // P <- select_ogive(s_list, Lt = Lt, Lc = curr.Lc); tmpRES <- ypr_sel(...)
            let p = select_ogive(s_list, lt, Some(curr_lc))?;
            let out = ypr_sel(&tmp_list, &[curr_f], lt, &p, 0)?;
            // tmpRES$yr <- tmpRES$ryr * Winf * exp(M * (tr - t0)), and br
            let (winf, tr) = winf.zip(tr).ok_or_else(missing)?;
            let ex = rnum::c_exp(m * (tr - t0));
            (
                out.ryr[0] * winf * ex,
                out.ryr[0],
                out.rbr[0] * winf * ex,
                out.rbr[0],
            )
        }
        _ => {
            // tmpRES <- ypr(param = tmpList, FM_change = curr.F)
            let out = ypr(&tmp_list, &[curr_f], None);
            let yr = out
                .yr
                .and_then(|v| v.first().copied())
                .ok_or_else(missing)?;
            let br = out
                .br
                .and_then(|v| v.first().copied())
                .ok_or_else(missing)?;
            (yr, out.ryr[0], br, out.rbr[0])
        }
    };
    Ok(YprCurrents {
        curr_lc,
        curr_tc,
        curr_e,
        curr_f,
        curr_ypr: yr,
        curr_ypr_rel: ryr,
        curr_bpr: br,
        curr_bpr_rel: rbr,
    })
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;

    fn threadfin() -> YprParams {
        YprParams {
            winf: Some(286.0),
            t0: Some(-0.2),
            tr: Some(0.4),
            ..YprParams::new(0.37, 1.1)
        }
    }

    fn hake() -> YprParams {
        YprParams {
            linf: Some(130.0),
            a: Some(1e-5),
            b: Some(3.0),
            lr: Some(35.0),
            mid_lengths: Some((0..14).map(|i| 9.0 + 6.0 * f64::from(i)).collect()),
            ..YprParams::new(0.1, 0.28)
        }
    }

    fn tc_options(fm: &[f64], tc: &[f64]) -> YprOptions {
        YprOptions {
            fm_change: Some(fm.to_vec()),
            tc_change: Some(tc.to_vec()),
            ..YprOptions::default()
        }
    }

    #[test]
    fn lw_unit_parses_r_names_only() {
        assert_eq!("kg".parse::<LwUnit>(), Ok(LwUnit::Kg));
        assert_eq!("g".parse::<LwUnit>(), Ok(LwUnit::G));
        assert_eq!(
            "lb".parse::<LwUnit>(),
            Err(Error::UnknownLwUnit("lb".to_owned()))
        );
        assert_eq!(LwUnit::default(), LwUnit::Kg);
    }

    #[test]
    fn default_fm_change_is_seq_0_10_by_0_1() {
        let options = YprOptions {
            tc_change: Some(vec![0.4]),
            ..YprOptions::default()
        };
        let ypr = predict_mod_ypr(&threadfin(), &options).unwrap();
        assert_eq!(ypr.fm_change.len(), 101);
        assert_eq!(ypr.fm_change[100], 10.0);
        // a single NA counts as the default too
        let options = YprOptions {
            fm_change: Some(vec![f64::NAN]),
            ..options
        };
        assert_eq!(
            predict_mod_ypr(&threadfin(), &options)
                .unwrap()
                .fm_change
                .len(),
            101
        );
    }

    #[test]
    fn e_change_is_cut_at_0_9_and_keeps_na() {
        let options = YprOptions {
            e_change: Some(vec![0.0, 0.5, f64::NAN, 0.95]),
            tc_change: Some(vec![0.4]),
            ..YprOptions::default()
        };
        // FM <- (E * M) / (1 - E) of 0, 0.5 and NA; 0.95 dropped
        let fm = predict_mod_ypr(&threadfin(), &options).unwrap().fm_change;
        assert_eq!(fm.len(), 3);
        assert_eq!(fm[1], (0.5 * 1.1) / (1.0 - 0.5));
        assert!(fm[2].is_nan());
    }

    #[test]
    fn a_single_e_change_is_not_used() {
        // length(E_change) != 1 fails: FM_change stays NA, and which.max finds nothing
        let options = YprOptions {
            e_change: Some(vec![0.5]),
            tc_change: Some(vec![0.4]),
            ..YprOptions::default()
        };
        assert_eq!(
            predict_mod_ypr(&threadfin(), &options),
            Err(Error::YprNoReferencePoint {
                run: 0,
                point: "Fmax"
            })
        );
    }

    #[test]
    fn fm_change_wins_over_e_change() {
        let options = YprOptions {
            e_change: Some(vec![0.1, 0.2]),
            ..tc_options(&[0.0, 1.0, 2.0], &[0.4])
        };
        let fm = predict_mod_ypr(&threadfin(), &options).unwrap().fm_change;
        assert_eq!(fm, [0.0, 1.0, 2.0]);
    }

    #[test]
    fn virgin_biomass_at_zero_else_at_the_smallest_fm() {
        assert_eq!(virgin_biomass(&[5.0, 4.0, 3.0], &[1.0, 0.0, 2.0]), [4.0]);
        assert_eq!(virgin_biomass(&[5.0, 4.0, 3.0], &[1.0, 0.5, 2.0]), [4.0]);
        // two zeros: two values, which B_R / Bv_R recycles
        assert_eq!(
            virgin_biomass(&[5.0, 5.0, 3.0], &[0.0, 0.0, 2.0]),
            [5.0, 5.0]
        );
        // an NA fishing mortality compares NA: an NA biomass
        let bv = virgin_biomass(&[5.0, 4.0, 3.0], &[0.0, f64::NAN, 2.0]);
        assert_eq!(bv[0], 5.0);
        assert!(bv[1].is_nan());
    }

    #[test]
    fn two_zeros_recycle_the_virgin_biomass() {
        let ypr = predict_mod_ypr(&threadfin(), &tc_options(&[0.0, 0.0, 1.0], &[0.4])).unwrap();
        let percent = ypr.runs[0].b_r_percent.as_ref().unwrap();
        assert_eq!(percent[..2], [100.0, 100.0]);
    }

    #[test]
    fn lc_is_never_taken_from_s_list() {
        // "L50" %in% s_list tests the list's values: with no tc or Lc anywhere, nothing to run
        let options = YprOptions {
            fm_change: Some(vec![0.0, 1.0]),
            s_list: Some(SelectivityParams {
                l50: Some(50.0),
                l75: Some(54.0),
                ..SelectivityParams::new(SelectionCurve::TrawlOgive)
            }),
            ..YprOptions::default()
        };
        assert_eq!(
            predict_mod_ypr(&hake(), &options),
            Err(Error::MissingFirstCapture { run: 0 })
        );
    }

    #[test]
    fn knife_edge_s_list_runs_the_ogive_but_currents_use_ypr() {
        let knife = SelectivityParams {
            l50: Some(45.0),
            ..SelectivityParams::new(SelectionCurve::KnifeEdge)
        };
        let base = YprOptions {
            fm_change: Some(vec![0.0, 0.5, 1.0]),
            lc_change: Some(vec![50.0]),
            curr_e: Some(0.5),
            curr_lc: Some(50.0),
            ..YprOptions::default()
        };
        let with_list = predict_mod_ypr(
            &hake(),
            &YprOptions {
                s_list: Some(knife),
                ..base.clone()
            },
        )
        .unwrap();
        let without = predict_mod_ypr(&hake(), &base).unwrap();
        // the runs differ (ypr_sel over classes against ypr at tc), the currents do not
        assert_ne!(with_list.runs[0].y_r_rel, without.runs[0].y_r_rel);
        assert_eq!(with_list.currents, without.currents);
    }

    #[test]
    fn tc_beyond_its_vector_is_na() {
        // Lc_change and tc_change both given, tc shorter: tc[3] is NA, not NULL
        let options = YprOptions {
            fm_change: Some(vec![0.0, 0.5]),
            lc_change: Some(vec![40.0, 50.0, 60.0]),
            tc_change: Some(vec![3.0, 4.0]),
            s_list: Some(SelectivityParams {
                l50: Some(50.0),
                l75: Some(54.0),
                ..SelectivityParams::new(SelectionCurve::TrawlOgive)
            }),
            ..YprOptions::default()
        };
        let ypr = predict_mod_ypr(&hake(), &options).unwrap();
        assert_eq!(ypr.runs.len(), 3);
        assert!(ypr.ref_points[2].tc.is_nan());
        assert!(ypr.runs[2].ty.as_ref().unwrap().iter().all(|t| t.is_nan()));
    }

    #[test]
    fn without_winf_only_relative_values() {
        let param = YprParams {
            winf: None,
            ..threadfin()
        };
        let ypr = predict_mod_ypr(&param, &tc_options(&[0.0, 0.5, 1.0], &[0.4])).unwrap();
        let run = &ypr.runs[0];
        assert!(run.y_r.is_none() && run.b_r.is_none() && run.b_r_percent.is_none());
        assert!(run.wy.is_none() && run.ly.is_none() && run.ty.is_some());
        assert_eq!(ypr.ref_points[0].f05, None);
    }

    #[test]
    fn r_stops() {
        let options = tc_options(&[0.0, 1.0], &[0.4]);
        assert_eq!(
            predict_mod_ypr(
                &threadfin(),
                &YprOptions {
                    fm_relative: true,
                    ..options.clone()
                }
            ),
            Err(Error::YprRelativeFishingMortality)
        );
        let no_recruitment = YprParams {
            tr: None,
            ..threadfin()
        };
        assert_eq!(
            predict_mod_ypr(&no_recruitment, &options),
            Err(Error::MissingRecruitment)
        );
        // no tc, Lc or changes
        let none = YprOptions {
            tc_change: None,
            ..options.clone()
        };
        assert_eq!(
            predict_mod_ypr(&threadfin(), &none),
            Err(Error::MissingFirstCapture { run: 0 })
        );
        // Lc without Linf: no age at first capture for the knife edge
        let lc_only = YprOptions {
            tc_change: None,
            lc_change: Some(vec![10.0]),
            ..options.clone()
        };
        assert_eq!(
            predict_mod_ypr(&threadfin(), &lc_only),
            Err(Error::MissingFirstCapture { run: 0 })
        );
        // currents need Linf
        let currents = YprOptions {
            curr_e: Some(0.5),
            curr_lc: Some(10.0),
            ..options
        };
        assert!(matches!(
            predict_mod_ypr(&threadfin(), &currents),
            Err(Error::YprMissingParameter {
                parameter: "Linf",
                ..
            })
        ));
    }

    #[test]
    fn ogive_lengths_follow_seq() {
        let param = YprParams {
            mid_lengths: None,
            ..hake()
        };
        let options = YprOptions {
            lmin: Some(10.0),
            lincr: Some(20.0),
            ..YprOptions::default()
        };
        // seq(10, 130 * 0.98, 20)
        assert_eq!(
            ogive_lengths(&param, &options, 130.0).unwrap(),
            [10.0, 30.0, 50.0, 70.0, 90.0, 110.0]
        );
        // defaults 1 and 2
        let l = ogive_lengths(&param, &YprOptions::default(), 130.0).unwrap();
        assert_eq!((l[0], l[1], l.len()), (1.0, 3.0, 64));
        let above = YprOptions {
            lmin: Some(200.0),
            ..YprOptions::default()
        };
        assert!(matches!(
            ogive_lengths(&param, &above, 130.0),
            Err(Error::InvalidOgiveLengths { .. })
        ));
        // midLengths: as.numeric(as.character()), 15 significant digits
        let noisy = YprParams {
            mid_lengths: Some(vec![0.30000000000000004 * 30.0]),
            ..hake()
        };
        assert_eq!(ogive_lengths(&noisy, &options, 130.0).unwrap(), [9.0]);
    }

    #[test]
    fn which_max_and_min_take_the_first_and_skip_nan() {
        assert_eq!(which_max(&[f64::NAN, 1.0, 3.0, 3.0]), Some(2));
        assert_eq!(which_max(&[f64::NAN]), None);
        assert_eq!(which_min([2.0, f64::NAN, 1.0, 1.0]), Some(2));
        assert_eq!(which_min([]), None);
    }
}

//! TropFishR's Thompson and Bell model, `predict_mod(param, type = "ThompBell", ...)`
//! (`R/predict_mod.R` at the pinned commit): the catch, yield, value, biomass and spawning
//! stock biomass of a stock simulated with `stock_sim` under other fishing mortalities.
//!
//! - The set-up shared by both of R's branches (lines 608-698): [`ThompBellSetup`].
//! - With `Lc_change` or `tc_change` (lines 934-1193): a grid of fishing mortalities and
//!   lengths at first capture, its reference points and the current state ([`ThompBellGrid`]).
//! - With changes of the fishing mortality only (lines 702-931): not ported yet (#122).

use ndarray::Array2;

use super::predict_mod::{which_max, which_min};
use super::stock_sim::{AgeUnit, Stock, StockParams, StockSimOptions, StockTotals};
use crate::error::{Error, Result};
use crate::growth::{VbgfParams, age_at_length, length_at_age};
use crate::lfq::seq_by;
use crate::rnum;
use crate::selectivity::{SelectionCurve, SelectivityParams, select_ogive};
use crate::vpa::LwUnit;

/// The other arguments of `predict_mod(param, type = "ThompBell", ...)`, with R's defaults
/// ([`ThompBellOptions::default`]). `None` is R's default `NA` (or `NULL`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ThompBellOptions {
    /// `FM_change`: the fishing mortalities. Default (with `E_change` too): `seq(0, 10, 0.1)`.
    /// A single NA counts as the default.
    pub fm_change: Option<Vec<f64>>,
    /// `E_change`: exploitation rates, used when `FM_change` is not given and `E_change` has
    /// other than one element: those above 0.9 are dropped and the others turned into `FM =
    /// E M / (1 - E)`. A single exploitation rate is not used (R tests `length(E_change) !=
    /// 1`), which leaves `FM_change` NA and fails.
    pub e_change: Option<Vec<f64>>,
    /// `FM_relative`: the fishing mortalities of the grid are each ogive times `param`'s `FM`
    /// times `FM_change`, instead of each ogive times `FM_change`.
    pub fm_relative: bool,
    /// `Lc_change`: lengths at first capture (converted to ages with `Linf`).
    pub lc_change: Option<Vec<f64>>,
    /// `tc_change`: ages at first capture (converted to lengths with `Linf`).
    pub tc_change: Option<Vec<f64>>,
    /// `s_list`: the selection ogive, moved to each length at first capture. `None` is R's
    /// `NA` or a list of a single element (`length(s_list) == 1`): knife-edge selection.
    pub s_list: Option<SelectivityParams>,
    /// `stock_size_1`, for `stock_sim`.
    pub stock_size_1: Option<f64>,
    /// `age_unit`, for `stock_sim`.
    pub age_unit: AgeUnit,
    /// `plus_group`, for `stock_sim`: counted from 0 (R's row index less 1).
    pub plus_group: Option<usize>,
    /// `curr.E`: the current exploitation rate. Given, the result has
    /// [`ThompBellGrid::currents`].
    pub curr_e: Option<f64>,
    /// `curr.Lc`: the current length at first capture. Without it the current selection is
    /// `param`'s `FM` over its largest.
    pub curr_lc: Option<f64>,
    /// `LW_unit`.
    pub lw_unit: LwUnit,
}

/// The reference points of a length at first capture: a row of R's `df_Es`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThompBellRefPoints {
    /// `Lc`: the length at first capture.
    pub lc: f64,
    /// `tc`: the age at first capture.
    pub tc: f64,
    /// `F01`: the fishing mortality whose slope of the yield, rounded to two decimals, is
    /// closest to a tenth of the first slope (rounded likewise), before `Fmax`.
    pub f01: f64,
    /// `Fmax`: the fishing mortality of the largest yield (the first).
    pub fmax: f64,
    /// `F05`: the fishing mortality of the biomass closest to 50 % of the first.
    pub f05: f64,
    /// `E01`: `E_change` at `F01` (NaN for R's `NA` beyond a shorter `E_change`).
    pub e01: f64,
    /// `Emax`.
    pub emax: f64,
    /// `E05`.
    pub e05: f64,
}

/// The stock at the current exploitation rate and length at first capture: R's `currents`.
#[derive(Debug, Clone, PartialEq)]
pub struct ThompBellCurrents {
    /// `curr.Lc` (NaN for R's `NA`).
    pub curr_lc: f64,
    /// `curr.tc`: `VBGF(L = curr.Lc)`, NaN without `curr.Lc`.
    pub curr_tc: f64,
    /// `curr.E`.
    pub curr_e: f64,
    /// `curr.F`: `M curr.E / (1 - curr.E)`, a value per value of `M`. R's data frame has a
    /// row for each, the other columns repeated.
    pub curr_f: Vec<f64>,
    /// `curr.C`: the catch in numbers.
    pub curr_c: f64,
    /// `curr.Y`: the yield.
    pub curr_y: f64,
    /// `curr.V`: the value.
    pub curr_v: f64,
    /// `curr.B`: the biomass.
    pub curr_b: f64,
    /// `curr.SSB`: the spawning stock biomass.
    pub curr_ssb: f64,
    /// `curr.SPR`: the spawning stock biomass over that without fishing.
    pub curr_spr: f64,
}

/// The result of `predict_mod(type = "ThompBell")` with `Lc_change` or `tc_change`, besides
/// its input. The matrices have a row per fishing mortality ([`fm_change`](Self::fm_change))
/// and a column per length at first capture ([`lc`](Self::lc)), as R returns them.
#[derive(Debug, Clone, PartialEq)]
pub struct ThompBellGrid {
    /// `FM_change`: the fishing mortalities used (from `E_change`, or the default).
    pub fm_change: Vec<f64>,
    /// `E_change`: the exploitation rates, `FM_change / (FM_change + M)` unless given.
    pub e_change: Vec<f64>,
    /// `Lc_change`: as given, or from `tc_change` with `Linf`.
    pub lc_change: Option<Vec<f64>>,
    /// `tc_change`: as given, or from `Lc_change` with `Linf`.
    pub tc_change: Option<Vec<f64>>,
    /// `Lc`: the lengths at first capture of the matrices' columns (their names in R):
    /// `param`'s `Lc`, then `Lc_change`.
    pub lc: Vec<f64>,
    /// `Lt`: the mid-lengths.
    pub lt: Vec<f64>,
    /// `sel`: the selection of `s_list` (or of the knife edge at the first `Lc`) on `Lt`.
    pub sel: Vec<f64>,
    /// `mat_FM_Lc_com.C`: the catch in numbers.
    pub mat_c: Array2<f64>,
    /// `mat_FM_Lc_com.Y`: the yield.
    pub mat_y: Array2<f64>,
    /// `mat_FM_Lc_com.V`: the value.
    pub mat_v: Array2<f64>,
    /// `mat_FM_Lc_com.B`: the biomass.
    pub mat_b: Array2<f64>,
    /// `mat_FM_Lc_com.SSB`: the spawning stock biomass.
    pub mat_ssb: Array2<f64>,
    /// `mat_FM_Lc_com.SPR`: the spawning stock biomass over that without fishing.
    pub mat_spr: Array2<f64>,
    /// `df_Es`: the reference points of each length at first capture. `data.frame()` recycles
    /// `Lc` and `tc` when one has a multiple of the other's values.
    pub ref_points: Vec<ThompBellRefPoints>,
    /// `currents`: with `curr.E`.
    pub currents: Option<ThompBellCurrents>,
}

/// The result of `predict_mod(type = "ThompBell")`: R returns another list for each of its
/// two branches.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ThompBell {
    /// With `Lc_change` or `tc_change`: the grid of fishing mortalities and lengths at first
    /// capture.
    Grid(ThompBellGrid),
}

/// R's arithmetic on two vectors: the shorter is recycled, and either of length 0 gives
/// length 0. (R warns when the longer is not a multiple of the shorter; Rust is silent.)
fn recycled(a: &[f64], b: &[f64], op: impl Fn(f64, f64) -> f64) -> Vec<f64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    (0..a.len().max(b.len()))
        .map(|i| op(a[i % a.len()], b[i % b.len()]))
        .collect()
}

/// `VBGF(L = l, param = list(Linf = Linf, K = K, t0 = t0))`. A `NULL` `K` stays in the list
/// (`"K" %in% names(res)`), and R computes `numeric(0)` from it after its checks of `L[1]`
/// and `Linf`.
fn vbgf_age(linf: f64, k: Option<f64>, t0: f64, l: &[f64]) -> Result<Vec<f64>> {
    match k {
        Some(k) => age_at_length(
            &VbgfParams {
                t0,
                ..VbgfParams::new(linf, k)
            },
            l,
        ),
        None if l.first().is_none_or(|l1| l1.is_nan()) => Err(Error::MissingFirstLength),
        None if linf.is_nan() => Err(Error::MissingLinf),
        None => Ok(Vec::new()),
    }
}

/// `VBGF(t = t, param = list(Linf = Linf, K = K, t0 = t0))`: see [`vbgf_age`].
fn vbgf_length(linf: f64, k: Option<f64>, t0: f64, t: &[f64]) -> Result<Vec<f64>> {
    match k {
        Some(k) => length_at_age(
            &VbgfParams {
                t0,
                ..VbgfParams::new(linf, k)
            },
            t,
        ),
        None if t.first().is_none_or(|t1| t1.is_nan()) => Err(Error::MissingFirstAge),
        None if linf.is_nan() => Err(Error::MissingLinf),
        None => Ok(Vec::new()),
    }
}

/// `c(x, x_change)`: `NULL` only when both are.
fn concat(x: Option<Vec<f64>>, x_change: Option<&Vec<f64>>) -> Option<Vec<f64>> {
    match (x, x_change) {
        (None, None) => None,
        (x, x_change) => {
            let mut x = x.unwrap_or_default();
            x.extend(x_change.into_iter().flatten());
            Some(x)
        }
    }
}

/// What `predict_mod(type = "ThompBell")` works out before either of its branches (lines
/// 608-698): the stock, the mortalities, the lengths and ages at first capture and the
/// fishing mortalities.
pub(super) struct ThompBellSetup<'a> {
    /// `res` for `stock_sim`, with `Lt <- classes.num`.
    pub(super) stock: Stock<'a>,
    /// `FM`: `param$par`'s, else `param`'s; `FM_relative` as 0 or 1 without either (see
    /// [`predict_mod_thomp_bell`]).
    pub(super) fm: Vec<f64>,
    /// `nM`: `M` (`param$par`'s, else `param`'s), else `Z - FM`.
    pub(super) n_m: Vec<f64>,
    /// `Linf`: `param$par`'s when `param` has `par`, else `param`'s.
    pub(super) linf: Option<f64>,
    /// `K`, likewise.
    pub(super) k: Option<f64>,
    /// `t0`.
    pub(super) t0: f64,
    /// `tc <- c(tc, tc_change)`: `None` for R's `NULL`.
    pub(super) tc: Option<Vec<f64>>,
    /// `Lc <- c(Lc, Lc_change)`: `None` for R's `NULL`.
    pub(super) lc: Option<Vec<f64>>,
    /// `tc_change`, as given or from `Lc_change`.
    pub(super) tc_change: Option<Vec<f64>>,
    /// `Lc_change`, as given or from `tc_change`.
    pub(super) lc_change: Option<Vec<f64>>,
    /// `FM_change`.
    pub(super) fm_change: Vec<f64>,
    /// `E_change`.
    pub(super) e_change: Vec<f64>,
    /// `age_unit`, `stock_size_1` and `plus_group`.
    pub(super) sim_options: StockSimOptions,
}

impl<'a> ThompBellSetup<'a> {
    /// Lines 608-698, and `param <- lwUnitA(param, LW_unit)` before them.
    pub(super) fn new(param: &'a StockParams, options: &ThompBellOptions) -> Result<Self> {
        // param <- lwUnitA(param, LW_unit); classes.num
        let stock = Stock::new(param, options.lw_unit)?;

        // mortalities: prefer in par
        let (fm, z, n_m, linf, k, t0, tc, lc) = match &param.par {
            Some(par) => {
                // t0 <- ifelse("t0" %in% names(res),res$par$t0,0): tests param's names, so
                // par's t0 counts only when param has one too, and has to be there then
                let t0 = match param.t0 {
                    Some(_) => par.t0.ok_or(Error::ThompBellMissingParameter {
                        parameter: "par$t0",
                        needed_for: "t0 (param has a t0, so R reads par$t0)",
                    })?,
                    None => 0.0,
                };
                (
                    par.fm.as_ref(),
                    par.z.as_ref(),
                    par.m.as_ref(),
                    par.linf,
                    par.k,
                    t0,
                    par.tc,
                    par.lc,
                )
            }
            None => (
                param.fm.as_ref(),
                param.z.as_ref(),
                param.m.as_ref(),
                param.linf,
                param.k,
                param.t0.unwrap_or(0.0),
                param.tc,
                param.lc,
            ),
        };
        // if null, rates might be in res directly
        // if(is.null(FM)) FM <- res$FM: without an FM, $ matches FM_relative, which
        // predict_mod has put into res, and FM is FALSE or TRUE
        let fm: Vec<f64> = fm
            .or(param.fm.as_ref())
            .cloned()
            .unwrap_or_else(|| vec![f64::from(u8::from(options.fm_relative))]);
        let z = z.or(param.z.as_ref());
        let n_m = n_m.or(param.m.as_ref());
        // if(is.null(nM) && is.null(Z)) stop(...)
        // if(!is.null(nM) && is.null(Z)) Z <- FM + nM
        // else if(is.null(nM) && !is.null(Z)) nM <- Z - FM
        let n_m: Vec<f64> = match (n_m, z) {
            (None, None) => return Err(Error::ThompBellMissingMortality),
            (Some(n_m), _) => n_m.clone(),
            (None, Some(z)) => recycled(z, &fm, |z, fm| z - fm),
        };

        // Selectivity: if("L50" %in% s_list) and if("Lc" %in% s_list) test the list's
        // values, not its names, so never take Lc from s_list
        let (mut tc, mut lc) = (tc.map(|tc| vec![tc]), lc.map(|lc| vec![lc]));
        let (mut tc_change, mut lc_change) = (options.tc_change.clone(), options.lc_change.clone());
        if let Some(linf) = linf {
            // if(is.null(tc) & !is.null(Lc)) tc <- VBGF(L=Lc, ...), and the like
            if let (None, Some(l)) = (&tc, &lc) {
                tc = Some(vbgf_age(linf, k, t0, l)?);
            }
            if let (None, Some(t)) = (&lc, &tc) {
                lc = Some(vbgf_length(linf, k, t0, t)?);
            }
            if let (None, Some(l)) = (&tc_change, &lc_change) {
                tc_change = Some(vbgf_age(linf, k, t0, l)?);
            }
            if let (None, Some(t)) = (&lc_change, &tc_change) {
                lc_change = Some(vbgf_length(linf, k, t0, t)?);
            }
        }
        // tc <- c(tc,tc_change); Lc <- c(Lc,Lc_change)
        let tc = concat(tc, tc_change.as_ref());
        let lc = concat(lc, lc_change.as_ref());

        // length(x) == 1 & is.na(x[1]): R's default NA
        let is_na = |x: &[f64]| x.len() == 1 && x[0].is_nan();
        let mut fm_change = options.fm_change.clone().unwrap_or_else(|| vec![f64::NAN]);
        let mut e_change = options.e_change.clone().unwrap_or_else(|| vec![f64::NAN]);
        if is_na(&fm_change) && is_na(&e_change) {
            // FM_change <- seq(0,10,0.1)
            fm_change = seq_by(0.0, 10.0, 0.1)?;
        }
        // transfer E_change into F_change if provided
        // if(length(FM_change) == 1 & is.na(FM_change[1]) & length(E_change) != 1 &
        //    !is.na(E_change[1]))
        if is_na(&fm_change) && e_change.len() != 1 && e_change.first().is_some_and(|e| !e.is_nan())
        {
            // E_change <- E_change[E_change <= 0.9]: an NA comparison keeps an NA
            e_change.retain(|&e| e.is_nan() || e <= 0.9);
            // FM_change <- (E_change * nM) / (1 - E_change)
            fm_change = recycled(
                &recycled(&e_change, &n_m, |e, n_m| e * n_m),
                &e_change,
                |e_n_m, e| e_n_m / (1.0 - e),
            );
        }
        // if(length(E_change) == 1 & is.na(E_change[1]))
        //     E_change <- FM_change / (FM_change + nM)
        if is_na(&e_change) {
            e_change = recycled(
                &fm_change,
                &recycled(&fm_change, &n_m, |fm, n_m| fm + n_m),
                |fm, z| fm / z,
            );
        }

        Ok(Self {
            stock,
            fm,
            n_m,
            linf,
            k,
            t0,
            tc,
            lc,
            tc_change,
            lc_change,
            fm_change,
            e_change,
            sim_options: StockSimOptions {
                age_unit: options.age_unit,
                stock_size_1: options.stock_size_1,
                plus_group: options.plus_group,
            },
        })
    }

    /// `param.loop$FM <- fm; param.loop$Z <- fm + nM; stock_sim(param.loop, ...)$totals`.
    pub(super) fn totals(&self, fm: &[f64]) -> Result<StockTotals> {
        let z = recycled(fm, &self.n_m, |fm, n_m| fm + n_m);
        Ok(self
            .stock
            .sim(Some(fm), Some(&z), &self.sim_options)?
            .totals)
    }
}

/// The Thompson and Bell model: TropFishR's `predict_mod(param, type = "ThompBell", ...)`
/// (`R/predict_mod.R`, lines 608-1193).
///
/// With `Lc_change` or `tc_change` (lines 934-1193), for each length at first capture
/// (`param`'s `Lc` or `tc`, then `Lc_change` or `tc_change`, converted into each other by
/// `VBGF` when `Linf` is given) and each fishing mortality of `FM_change`: the fishing
/// mortality of each length class is the selection ogive moved to that length
/// (`select_ogive(s_list, Lt, Lc)`, a knife edge without `s_list`) times the fishing
/// mortality (times `param`'s `FM` with `FM_relative`), and `stock_sim` gives the catch,
/// yield, value, biomass and spawning stock biomass. Then the reference points of each
/// length at first capture, and with `curr.E` the stock at the current state.
///
/// With neither (changes of the fishing mortality only, lines 702-931) the reference points
/// need R's `smooth.spline()`: [`Error::ThompBellFmChangeNotPorted`] until #122.
///
/// ```
/// use parrotfish_core::prediction::{
///     StockClasses, StockParams, ThompBell, ThompBellOptions, predict_mod_thomp_bell,
/// };
///
/// let param = StockParams {
///     fm: Some(vec![0.1, 0.3, 0.5, 0.5]),
///     m: Some(vec![0.3]),
///     linf: Some(60.0),
///     k: Some(0.3),
///     a: Some(0.01),
///     b: Some(3.0),
///     lmat: Some(25.0),
///     wmat: Some(5.0),
///     ..StockParams::new(StockClasses::MidLengths(vec![10.0, 20.0, 30.0, 40.0]))
/// };
/// let options = ThompBellOptions {
///     fm_change: Some(vec![0.0, 0.5, 1.0, 1.5]),
///     lc_change: Some(vec![15.0, 25.0]),
///     ..ThompBellOptions::default()
/// };
/// let ThompBell::Grid(grid) = predict_mod_thomp_bell(&param, &options)? else {
///     unreachable!()
/// };
/// // a row per fishing mortality, a column per length at first capture
/// assert_eq!(grid.mat_y.dim(), (4, 2));
/// // no yield and all of the spawning stock without fishing
/// assert_eq!(grid.mat_y[[0, 0]], 0.0);
/// assert_eq!(grid.mat_spr[[0, 1]], 1.0);
/// # Ok::<(), parrotfish_core::Error>(())
/// ```
///
/// The R behaviours reproduced on purpose are listed in TECHNICAL.md, "predict_mod
/// (ThompBell)": the mortalities, `Linf`, `K`, `tc` and `Lc` come from `param$par` when
/// `param` has one; `par`'s `t0` counts only when `param` has a `t0` too; without any `FM`
/// R's `res$FM` matches `FM_relative`, so `FM` is 0 or 1; `stock_sim` takes `Z = FM + M`
/// from `param`'s own `M` when it has one, whatever `par$M`; `Lc` is never taken from
/// `s_list`; a single `E_change` is not used; the slopes for `F01` are rounded to two
/// decimals but the first is not; the current selection is a knife edge at `curr.Lc`
/// whatever `s_list`.
///
/// Fails where R stops: [`Error::ThompBellMissingMortality`],
/// [`Error::ThompBellMissingParameter`], VBGF's and `select_ogive`'s errors,
/// [`Error::ThompBellMissingFirstCapture`], `stock_sim`'s errors,
/// [`Error::ThompBellGridWithAges`] (R's grid always stops for age data),
/// [`Error::ThompBellTooFewFishingMortalities`], [`Error::ThompBellSingleFirstCapture`],
/// [`Error::ThompBellFirstCaptureRows`], [`Error::YprNoReferencePoint`]. `stock_sim` rejects
/// what R recycles into nonsense ([`Error::StockSimLengthMismatch`]): as for the currents of a
/// single `FM` without `curr.Lc`.
pub fn predict_mod_thomp_bell(
    param: &StockParams,
    options: &ThompBellOptions,
) -> Result<ThompBell> {
    let setup = ThompBellSetup::new(param, options)?;
    // Only FM change provided without Lc_tc change:
    // if((is.null(tc_change) & is.null(Lc_change)))
    if setup.tc_change.is_none() && setup.lc_change.is_none() {
        return Err(Error::ThompBellFmChangeNotPorted);
    }
    // FM and Lc_tc change provided
    Ok(ThompBell::Grid(grid(&setup, options)?))
}

/// A knife edge at `l50`: `list(selecType = "knife_edge", L50 = l50)`.
fn knife_edge(l50: f64) -> SelectivityParams {
    SelectivityParams {
        l50: Some(l50),
        ..SelectivityParams::new(SelectionCurve::KnifeEdge)
    }
}

/// `E_change[N]` and the like: NA beyond the vector.
fn pick(v: &[f64], i: usize) -> f64 {
    v.get(i).copied().unwrap_or(f64::NAN)
}

/// Lines 934-1193: `if(!is.null(tc_change) | !is.null(Lc_change))`.
#[allow(clippy::too_many_lines)] // R's order, step by step
fn grid(setup: &ThompBellSetup, options: &ThompBellOptions) -> Result<ThompBellGrid> {
    let lt = &setup.stock.classes_num;
    let (fm_change, e_change) = (&setup.fm_change, &setup.e_change);

    // if(length(s_list) == 1) s_list <- list(selecType = "knife_edge", L50 = Lc[1])
    // sel <- select_ogive(s_list, Lt = Lt)
    let s_list = match (&options.s_list, &setup.lc) {
        (Some(s_list), _) => s_list.clone(),
        // Lc[1] is NA for an empty Lc
        (None, Some(lc)) => knife_edge(pick(lc, 0)),
        // and NULL for a NULL one: sel is all 0, and the first select_ogive(Lc = NULL) below
        // stops in if(is.na(Lc))
        (None, None) => return Err(Error::ThompBellMissingFirstCapture),
    };
    let sel = select_ogive(&s_list, lt, None)?;

    // for(x19 in 1:length(Lc)) sel.list[[x19]] <- select_ogive(s_list, Lt = Lt, Lc = Lc[x19])
    // without an Lc, 1:0 runs to Lc[0] and select_ogive stops in if(is.na(Lc))
    let lc = setup
        .lc
        .as_deref()
        .filter(|lc| !lc.is_empty())
        .ok_or(Error::ThompBellMissingFirstCapture)?;
    let mut lc_mat = Vec::with_capacity(lc.len());
    for &lc in lc {
        let sel_lc = select_ogive(&s_list, lt, Some(lc))?;
        // FM_Lc_com_mat.list[[x20]] <- as.matrix(Lc_mat_FM[,x20]) %*% FM_change, or with
        // FM_relative as.matrix(Lc_mat_FM[,x20] * FM) %*% FM_change
        lc_mat.push(if options.fm_relative {
            recycled(&sel_lc, &setup.fm, |sel, fm| sel * fm)
        } else {
            sel_lc
        });
    }
    // for(x22 in 1:dim(mati)[2]): without a fishing mortality 1:0 reads mati[,1]
    let k = fm_change.len();
    if k == 0 {
        return Err(Error::ThompBellTooFewFishingMortalities(0));
    }

    let n_lc = lc.len();
    let mut totals: Vec<Vec<StockTotals>> = Vec::with_capacity(n_lc);
    let mut ssb0 = f64::NAN;
    for (x21, mati) in lc_mat.iter().enumerate() {
        let mut loop1 = Vec::with_capacity(k);
        for &fm_x22 in fm_change {
            // param.loop$FM <- mati[,x22]; param.loop$Z <- mati[,x22] + nM
            let fm: Vec<f64> = mati.iter().map(|&m| m * fm_x22).collect();
            loop1.push(setup.totals(&fm)?);
        }
        totals.push(loop1);
        // SSB0 for SPR: param.loop$FM <- 0.0 * FM_Lc_com_mat.list[[1]][,1], the same for
        // every Lc; SSB0 <- tmp$totals$meanSSB. Age data has no meanSSB, and
        // prev_mat[,'meanSSB'] stops
        if x21 == 0 {
            let fm: Vec<f64> = lc_mat[0]
                .iter()
                .map(|&m| 0.0 * (m * fm_change[0]))
                .collect();
            ssb0 = setup
                .totals(&fm)?
                .mean_ssb
                .ok_or(Error::ThompBellGridWithAges)?;
        }
    }

    // mat_FM_Lc_com.C and the others, transposed: a row per FM, a column per Lc
    let mat = |value: &dyn Fn(&StockTotals) -> f64| {
        Array2::from_shape_fn((k, n_lc), |(fm, lc)| value(&totals[lc][fm]))
    };
    let mean_ssb = |t: &StockTotals| t.mean_ssb.unwrap_or(f64::NAN);
    let mat_c = mat(&|t| t.tot_c);
    let mat_y = mat(&|t| t.tot_y);
    let mat_v = mat(&|t| t.tot_v);
    let mat_b = mat(&|t| t.mean_b);
    let mat_ssb = mat(&mean_ssb);
    // prev_matSPR <- prev_mat[,'meanSSB'] / SSB0
    let mat_spr = mat(&|t| mean_ssb(t) / ssb0);

    // reference points
    // the slopes read rows 2 and 3 of the yields
    if k < 3 {
        return Err(Error::ThompBellTooFewFishingMortalities(k));
    }
    // dif <- t(apply(slopes,1,...)) of a single column is a row, and difpot[Nmax[i]:1, i]
    // stops
    if n_lc == 1 {
        return Err(Error::ThompBellSingleFirstCapture);
    }
    let mut n_max = Vec::with_capacity(n_lc);
    let mut n_01 = Vec::with_capacity(n_lc);
    let mut n_05 = Vec::with_capacity(n_lc);
    for x in 0..n_lc {
        let y: Vec<f64> = mat_y.column(x).to_vec();
        // Fmax: Nmax <- apply(mat_FM_Lc_com.Y, MARGIN = 2, FUN = which.max)
        let nmax = which_max(&y).ok_or(Error::YprNoReferencePoint {
            run: x,
            point: "Fmax",
        })?;
        // F01 (proxy for Fmsy in ICES)
        // slopeOrg <- (Y[2,] - Y[1,]) / (FM_change[2] - FM_change[1])
        let slope_org = (y[1] - y[0]) / (fm_change[1] - fm_change[0]);
        // slope01 <- round(0.1*slopeOrg, 2)
        let slope01 = rnum::round(0.1 * slope_org, 2.0);
        // slopes[1,] <- slopeOrg (not rounded);
        // slopes[i-1,] <- round((Y[i,] - Y[i-1,]) / (FM_change[i] - FM_change[i-1]),2) for
        // i in 3:length(FM_change); the last row stays NA
        let slope = |row: usize| {
            if row == 0 {
                slope_org
            } else if row < k - 1 {
                rnum::round(
                    (y[row + 1] - y[row]) / (fm_change[row + 1] - fm_change[row]),
                    2.0,
                )
            } else {
                f64::NAN
            }
        };
        // dif <- abs(slopes - slope01); dif[is.na(dif)] <- 1e+11;
        // difpot[(Nmax[i]:nrow(difpot)),i] <- 1e+11; N01 <- which.min(difpot[,i])
        let difpot = (0..k).map(|row| {
            let dif = (slope(row) - slope01).abs();
            if dif.is_nan() || row >= nmax {
                1e11
            } else {
                dif
            }
        });
        let n01 = which_min(difpot).unwrap_or(0);
        // F05: Bper[1,] <- 100; Bper[ix,] <- B[ix,]/B[1,] *100;
        // N05 <- which.min(abs(Bper - 50))
        let b = mat_b.column(x);
        let bper = (0..k).map(|ix| {
            let bper = if ix == 0 { 100.0 } else { b[ix] / b[0] * 100.0 };
            (bper - 50.0).abs()
        });
        let n05 = which_min(bper).unwrap_or(0);
        n_max.push(nmax);
        n_01.push(n01);
        n_05.push(n05);
    }

    // if((!is.null(Lc[1]) & !is.null(tc[1])) | (!is.na(Lc[1]) & !is.na(tc[1]))): the if()
    // of a NULL tc stops
    let tc = setup
        .tc
        .as_deref()
        .ok_or(Error::ThompBellMissingFirstCapture)?;
    // df_Es <- data.frame(Lc = Lc, tc = tc, F01 = FM_change[N01], ...): the longest column
    // gives the rows, and has to be a multiple of each
    let n_tc = tc.len();
    let rows = n_lc.max(n_tc);
    if n_tc == 0 || rows % n_lc != 0 || rows % n_tc != 0 {
        return Err(Error::ThompBellFirstCaptureRows { lc: n_lc, tc: n_tc });
    }
    let ref_points = (0..rows)
        .map(|row| {
            let x = row % n_lc;
            ThompBellRefPoints {
                lc: lc[x],
                tc: tc[row % n_tc],
                f01: pick(fm_change, n_01[x]),
                fmax: pick(fm_change, n_max[x]),
                f05: pick(fm_change, n_05[x]),
                e01: pick(e_change, n_01[x]),
                emax: pick(e_change, n_max[x]),
                e05: pick(e_change, n_05[x]),
            }
        })
        .collect();

    // if(!is.na(curr.E))
    let currents = match options.curr_e.filter(|e| !e.is_nan()) {
        None => None,
        Some(curr_e) => Some(currents(setup, curr_e, options.curr_lc)?),
    };

    Ok(ThompBellGrid {
        fm_change: fm_change.clone(),
        e_change: e_change.clone(),
        lc_change: setup.lc_change.clone(),
        tc_change: setup.tc_change.clone(),
        lc: lc.to_vec(),
        lt: lt.clone(),
        sel,
        mat_c,
        mat_y,
        mat_v,
        mat_b,
        mat_ssb,
        mat_spr,
        ref_points,
        currents,
    })
}

/// The current state (lines 1148-1191).
fn currents(
    setup: &ThompBellSetup,
    curr_e: f64,
    curr_lc: Option<f64>,
) -> Result<ThompBellCurrents> {
    let lt = &setup.stock.classes_num;
    let curr_lc = curr_lc.filter(|lc| !lc.is_nan());
    // if(!is.na(curr.Lc)) curr.tc <- VBGF(L=curr.Lc, param = list(Linf=Linf, K=K, t0=t0))
    // else curr.tc <- NA: VBGF stops for a NULL Linf, and gives numeric(0) for a NULL K
    let curr_tc = match curr_lc {
        Some(curr_lc) => {
            let linf = setup.linf.ok_or(Error::ThompBellMissingParameter {
                parameter: "Linf",
                needed_for: "curr.tc",
            })?;
            vbgf_age(linf, setup.k, setup.t0, &[curr_lc])?
                .first()
                .copied()
        }
        None => Some(f64::NAN),
    };

    // current exploitation rate
    // curr.F = (nM * curr.E)/(1-curr.E)
    let curr_f: Vec<f64> = setup
        .n_m
        .iter()
        .map(|&n_m| (n_m * curr_e) / (1.0 - curr_e))
        .collect();

    let sel = match curr_lc {
        // if(is.na(curr.Lc)) sel <- FM / max(FM, na.rm = TRUE): -Inf without any FM
        None => {
            let max = setup
                .fm
                .iter()
                .copied()
                .filter(|fm| !fm.is_nan())
                .fold(f64::NEG_INFINITY, f64::max);
            setup.fm.iter().map(|&fm| fm / max).collect()
        }
        // else if(!is.na(curr.Lc) | length(s_list) == 1): always, for a curr.Lc, so the
        // branch for an ogive in s_list is never reached
        // s_list <- list(selecType = "knife_edge", L50 = curr.Lc)
        // sel <- select_ogive(s_list, Lt = Lt, Lc = curr.Lc)
        Some(curr_lc) => select_ogive(&knife_edge(curr_lc), lt, Some(curr_lc))?,
    };
    // mati <- sel * curr.F; param.loop$FM <- mati; param.loop$Z <- mati + nM
    let mati = recycled(&sel, &curr_f, |sel, curr_f| sel * curr_f);
    let mati2 = setup.totals(&mati)?;

    // SPR: param.loop$FM <- 0.0 * sel; param.loop$Z <- nM + param.loop$FM
    let fm: Vec<f64> = sel.iter().map(|&sel| 0.0 * sel).collect();
    let ssb0 = setup
        .totals(&fm)?
        .mean_ssb
        .ok_or(Error::ThompBellGridWithAges)?;
    let curr_ssb = mati2.mean_ssb.ok_or(Error::ThompBellGridWithAges)?;

    // df_currents <- data.frame(curr.Lc = curr.Lc, curr.tc = curr.tc, ...): a curr.tc of
    // length 0 stops it
    let curr_tc = curr_tc.ok_or(Error::ThompBellMissingParameter {
        parameter: "K",
        needed_for: "curr.tc",
    })?;
    Ok(ThompBellCurrents {
        curr_lc: curr_lc.unwrap_or(f64::NAN),
        curr_tc,
        curr_e,
        curr_f,
        curr_c: mati2.tot_c,
        curr_y: mati2.tot_y,
        curr_v: mati2.tot_v,
        curr_b: mati2.mean_b,
        curr_ssb,
        // SPR <- mati2$meanSSB/SSB0
        curr_spr: curr_ssb / ssb0,
    })
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::super::stock_sim::{StockClasses, StockPar, stock_sim};
    use super::*;

    /// Four length classes of 10 cm, constant M, a fishing mortality per class.
    fn stock() -> StockParams {
        StockParams {
            mean_value: Some(vec![1.0, 2.0, 3.0, 4.0]),
            fm: Some(vec![0.1, 0.3, 0.5, 0.25]),
            m: Some(vec![0.3]),
            linf: Some(60.0),
            k: Some(0.3),
            a: Some(0.01),
            b: Some(3.0),
            lmat: Some(25.0),
            wmat: Some(5.0),
            ..StockParams::new(StockClasses::MidLengths(vec![10.0, 20.0, 30.0, 40.0]))
        }
    }

    /// `FM_change = 0, 0.5, 1, 1.5` and `Lc_change = 15, 25`.
    fn options() -> ThompBellOptions {
        ThompBellOptions {
            fm_change: Some(vec![0.0, 0.5, 1.0, 1.5]),
            lc_change: Some(vec![15.0, 25.0]),
            ..ThompBellOptions::default()
        }
    }

    fn grid_of(param: &StockParams, options: &ThompBellOptions) -> ThompBellGrid {
        match predict_mod_thomp_bell(param, options) {
            Ok(ThompBell::Grid(grid)) => grid,
            Err(e) => panic!("{e}"),
        }
    }

    fn error_of(param: &StockParams, options: &ThompBellOptions) -> Error {
        predict_mod_thomp_bell(param, options).unwrap_err()
    }

    /// `stock_sim`'s totals for the stock with this fishing mortality per class.
    fn totals_at(param: &StockParams, fm: &[f64]) -> StockTotals {
        let param = StockParams {
            fm: Some(fm.to_vec()),
            ..param.clone()
        };
        stock_sim(&param, &StockSimOptions::default())
            .unwrap()
            .totals
    }

    #[test]
    fn each_cell_is_stock_sim_of_the_knife_edge_times_the_fishing_mortality() {
        let grid = grid_of(&stock(), &options());
        // a row per FM_change, a column per Lc
        assert_eq!(grid.mat_y.dim(), (4, 2));
        assert_eq!(grid.lc, [15.0, 25.0]);
        assert_eq!(grid.lt, [10.0, 20.0, 30.0, 40.0]);
        // sel: the knife edge at the first Lc
        assert_eq!(grid.sel, [0.0, 1.0, 1.0, 1.0]);
        // FM = 1 from 15 cm on (the first column), and from 25 cm on (the second)
        for (column, fm) in [(0, [0.0, 1.0, 1.0, 1.0]), (1, [0.0, 0.0, 1.0, 1.0])] {
            let totals = totals_at(&stock(), &fm);
            assert_eq!(grid.mat_c[[2, column]], totals.tot_c);
            assert_eq!(grid.mat_y[[2, column]], totals.tot_y);
            assert_eq!(grid.mat_v[[2, column]], totals.tot_v);
            assert_eq!(grid.mat_b[[2, column]], totals.mean_b);
            assert_eq!(grid.mat_ssb[[2, column]], totals.mean_ssb.unwrap());
        }
        // without fishing: no catch, and all of the spawning stock
        let unfished = totals_at(&stock(), &[0.0; 4]);
        for column in 0..2 {
            assert_eq!(grid.mat_c[[0, column]], 0.0);
            assert_eq!(grid.mat_y[[0, column]], 0.0);
            assert_eq!(grid.mat_spr[[0, column]], 1.0);
            // SPR = meanSSB / SSB0
            assert_eq!(
                grid.mat_spr[[3, column]],
                grid.mat_ssb[[3, column]] / unfished.mean_ssb.unwrap()
            );
        }
        // E_change = FM_change / (FM_change + M)
        assert_eq!(grid.e_change, [0.0, 0.5 / 0.8, 1.0 / 1.3, 1.5 / 1.8]);
        // tc_change from Lc_change: t0 - log(1 - L / Linf) / K
        let tc = grid.tc_change.unwrap();
        assert!((tc[0] - -rnum::c_log(0.75) / 0.3).abs() < 1e-15);
        assert_eq!(grid.ref_points[1].tc, tc[1]);
        assert_eq!(grid.ref_points[1].lc, 25.0);
        assert!(grid.currents.is_none());
    }

    #[test]
    fn reference_points_by_hand() {
        let fm_change: Vec<f64> = (0..=30).map(|i| f64::from(i) * 0.1).collect();
        let options = ThompBellOptions {
            fm_change: Some(fm_change.clone()),
            ..options()
        };
        let grid = grid_of(&stock(), &options);
        for (x, rp) in grid.ref_points.iter().enumerate() {
            let y: Vec<f64> = grid.mat_y.column(x).to_vec();
            let b: Vec<f64> = grid.mat_b.column(x).to_vec();
            // Fmax: the first largest yield
            let mut nmax = 0;
            for i in 0..y.len() {
                if y[i] > y[nmax] {
                    nmax = i;
                }
            }
            assert_eq!(rp.fmax, fm_change[nmax], "Fmax of column {x}");
            assert_eq!(rp.emax, grid.e_change[nmax]);
            // F01: the slope closest to a tenth of the first, both rounded to 2 decimals
            // (but the first slope itself is not rounded), before Fmax
            let slope = |i: usize| (y[i + 1] - y[i]) / (fm_change[i + 1] - fm_change[i]);
            let slope01 = rnum::round(0.1 * slope(0), 2.0);
            let mut n01 = 0;
            let mut best = f64::INFINITY;
            for i in 0..nmax {
                let s = if i == 0 {
                    slope(0)
                } else {
                    rnum::round(slope(i), 2.0)
                };
                if (s - slope01).abs() < best {
                    best = (s - slope01).abs();
                    n01 = i;
                }
            }
            assert_eq!(rp.f01, fm_change[n01], "F01 of column {x}");
            assert!(n01 > 0 && n01 < nmax, "F01 is between 0 and Fmax here");
            // F05: the biomass closest to half of the first
            let mut n05 = 0;
            for i in 0..b.len() {
                let percent = |i: usize| (b[i] / b[0] * 100.0 - 50.0).abs();
                if percent(i) < percent(n05) {
                    n05 = i;
                }
            }
            assert_eq!(rp.f05, fm_change[n05], "F05 of column {x}");
            assert_eq!(rp.e05, grid.e_change[n05]);
        }
        // a larger mesh moves Fmax up
        assert!(grid.ref_points[1].fmax >= grid.ref_points[0].fmax);
    }

    #[test]
    fn when_the_first_yield_is_the_largest_f01_is_the_first_too() {
        // every class is below the lengths at first capture: no yield at all
        let options = ThompBellOptions {
            lc_change: Some(vec![45.0, 50.0]),
            ..options()
        };
        let grid = grid_of(&stock(), &options);
        assert!(grid.mat_y.iter().all(|&y| y == 0.0));
        assert_eq!(
            (grid.ref_points[0].fmax, grid.ref_points[0].f01),
            (0.0, 0.0)
        );
    }

    #[test]
    fn e_change_gives_the_fishing_mortalities() {
        // the rates above 0.9 are dropped; FM = E M / (1 - E)
        let with_e = ThompBellOptions {
            fm_change: None,
            e_change: Some(vec![0.0, 0.25, 0.5, 0.95]),
            ..options()
        };
        let grid = grid_of(&stock(), &with_e);
        assert_eq!(grid.e_change, [0.0, 0.25, 0.5]);
        assert_eq!(
            grid.fm_change,
            [0.0, (0.25 * 0.3) / 0.75, (0.5 * 0.3) / 0.5]
        );
        // a single E_change is not used: FM_change stays NA
        let single = ThompBellOptions {
            fm_change: None,
            e_change: Some(vec![0.5]),
            ..options()
        };
        assert_eq!(
            error_of(&stock(), &single),
            Error::ThompBellTooFewFishingMortalities(1)
        );
        // with FM_change too, E_change is returned as given, and E01 beyond it is NA
        let both = ThompBellOptions {
            e_change: Some(vec![0.7]),
            ..options()
        };
        let grid = grid_of(&stock(), &both);
        assert_eq!(grid.e_change, [0.7]);
        assert_eq!(grid.fm_change, [0.0, 0.5, 1.0, 1.5]);
        assert!(grid.ref_points[0].emax.is_nan());
    }

    #[test]
    fn default_fishing_mortalities_are_0_to_10() {
        let default = ThompBellOptions {
            fm_change: None,
            ..options()
        };
        let grid = grid_of(&stock(), &default);
        assert_eq!(grid.fm_change.len(), 101);
        assert_eq!(grid.fm_change[100], 10.0);
        // a single NA is the default too
        let na = ThompBellOptions {
            fm_change: Some(vec![f64::NAN]),
            e_change: Some(vec![f64::NAN]),
            ..options()
        };
        assert_eq!(grid_of(&stock(), &na), grid);
    }

    #[test]
    fn fm_relative_multiplies_the_ogive_by_fm() {
        let relative = ThompBellOptions {
            fm_relative: true,
            ..options()
        };
        let grid = grid_of(&stock(), &relative);
        // FM_change = 1 (row 2), Lc = 15: the knife edge times param's FM
        let totals = totals_at(&stock(), &[0.0, 0.3, 0.5, 0.25]);
        assert_eq!(grid.mat_y[[2, 0]], totals.tot_y);
        // a single FM is recycled
        let scalar = StockParams {
            fm: Some(vec![0.5]),
            ..stock()
        };
        let grid = grid_of(&scalar, &relative);
        let totals = totals_at(&stock(), &[0.0, 0.5, 0.5, 0.5]);
        assert_eq!(grid.mat_y[[2, 0]], totals.tot_y);
    }

    #[test]
    fn without_fm_r_reads_fm_relative() {
        // res$FM matches FM_relative: FM is FALSE or TRUE
        let no_fm = StockParams {
            fm: None,
            ..stock()
        };
        let setup = ThompBellSetup::new(&no_fm, &options()).unwrap();
        assert_eq!(setup.fm, [0.0]);
        let relative = ThompBellOptions {
            fm_relative: true,
            ..options()
        };
        let setup = ThompBellSetup::new(&no_fm, &relative).unwrap();
        assert_eq!(setup.fm, [1.0]);
        // so FM_relative multiplies by 1
        assert_eq!(grid_of(&no_fm, &relative), grid_of(&stock(), &options()));
        // Z without M: nM = Z - FM = Z - TRUE
        let z_only = StockParams {
            m: None,
            z: Some(vec![1.3]),
            ..no_fm
        };
        let setup = ThompBellSetup::new(&z_only, &relative).unwrap();
        assert!((setup.n_m[0] - 0.3).abs() < 1e-15);
    }

    #[test]
    fn mortalities_come_from_par_then_param() {
        // neither M nor Z
        let none = StockParams { m: None, ..stock() };
        assert_eq!(
            error_of(&none, &options()),
            Error::ThompBellMissingMortality
        );
        // before the branch without Lc_change and tc_change is refused
        assert_eq!(
            error_of(&none, &ThompBellOptions::default()),
            Error::ThompBellMissingMortality
        );
        // Z - FM, per class
        let z_only = StockParams {
            m: None,
            z: Some(vec![0.4, 0.6, 0.8, 0.55]),
            ..stock()
        };
        let setup = ThompBellSetup::new(&z_only, &options()).unwrap();
        assert_eq!(setup.n_m, [0.4 - 0.1, 0.6 - 0.3, 0.8 - 0.5, 0.55 - 0.25]);
        // par's M wins for nM (E_change), but stock_sim takes Z = FM + M from param's own M
        let both = StockParams {
            par: Some(StockPar {
                m: Some(vec![0.6]),
                linf: Some(60.0),
                k: Some(0.3),
                a: Some(0.01),
                b: Some(3.0),
                lmat: Some(25.0),
                wmat: Some(5.0),
                ..StockPar::default()
            }),
            ..stock()
        };
        let grid = grid_of(&both, &options());
        assert_eq!(grid.e_change[1], 0.5 / (0.5 + 0.6));
        assert_eq!(grid.mat_y, grid_of(&stock(), &options()).mat_y);
        // with M only in par, stock_sim takes predict_mod's Z, and mean(Z - FM) for nM
        let par_only = StockParams {
            m: None,
            par: Some(StockPar {
                m: Some(vec![0.3]),
                ..both.par.clone().unwrap()
            }),
            ..stock()
        };
        let grid = grid_of(&par_only, &options());
        let reference = grid_of(&stock(), &options());
        for (a, b) in grid.mat_y.iter().zip(&reference.mat_y) {
            assert!((a - b).abs() <= 1e-12 * b.abs(), "{a} vs {b}");
        }
    }

    #[test]
    fn par_t0_counts_only_when_param_has_a_t0() {
        let par = StockPar {
            linf: Some(60.0),
            k: Some(0.3),
            t0: Some(-0.5),
            a: Some(0.01),
            b: Some(3.0),
            ..StockPar::default()
        };
        // "t0" %in% names(res) tests param: without one there, t0 is 0
        let ignored = StockParams {
            par: Some(par.clone()),
            ..stock()
        };
        assert_eq!(ThompBellSetup::new(&ignored, &options()).unwrap().t0, 0.0);
        let gated = StockParams {
            t0: Some(9.0),
            ..ignored.clone()
        };
        assert_eq!(ThompBellSetup::new(&gated, &options()).unwrap().t0, -0.5);
        // param has a t0 and par none: ifelse(TRUE, NULL, 0) stops
        let missing = StockParams {
            t0: Some(9.0),
            par: Some(StockPar { t0: None, ..par }),
            ..stock()
        };
        assert!(matches!(
            error_of(&missing, &options()),
            Error::ThompBellMissingParameter {
                parameter: "par$t0",
                ..
            }
        ));
        // without par, param's t0
        let plain = StockParams {
            t0: Some(-0.25),
            ..stock()
        };
        assert_eq!(ThompBellSetup::new(&plain, &options()).unwrap().t0, -0.25);
    }

    #[test]
    fn lengths_and_ages_at_first_capture() {
        // tc_change gives Lc_change through VBGF, and the same grid
        let by_length = grid_of(&stock(), &options());
        let by_age = ThompBellOptions {
            lc_change: None,
            tc_change: by_length.tc_change.clone(),
            ..options()
        };
        let grid = grid_of(&stock(), &by_age);
        for (a, b) in grid.lc.iter().zip([15.0, 25.0]) {
            assert!((a - b).abs() < 1e-12);
        }
        // param's Lc comes first
        let with_lc = StockParams {
            lc: Some(35.0),
            ..stock()
        };
        let grid = grid_of(&with_lc, &options());
        assert_eq!(grid.lc, [35.0, 15.0, 25.0]);
        assert_eq!(grid.lc_change, Some(vec![15.0, 25.0]));
        // and gives the knife edge of sel
        assert_eq!(grid.sel, [0.0, 0.0, 0.0, 1.0]);
        assert_eq!(grid.ref_points.len(), 3);
        // a missing Lc after the first takes the knife edge's L50, the first Lc
        let na = ThompBellOptions {
            lc_change: Some(vec![15.0, f64::NAN, 25.0]),
            ..options()
        };
        let grid = grid_of(&stock(), &na);
        assert_eq!(grid.mat_y.column(1), grid.mat_y.column(0));
        assert!(grid.ref_points[1].lc.is_nan());
    }

    #[test]
    fn without_linf_or_k_one_of_lengths_and_ages_is_missing() {
        let no_linf = StockParams {
            linf: None,
            ..stock()
        };
        // Lc_change alone: no tc for df_Es
        assert_eq!(
            error_of(&no_linf, &options()),
            Error::ThompBellMissingFirstCapture
        );
        // tc_change alone: no Lc for the ogives
        let by_age = ThompBellOptions {
            lc_change: None,
            tc_change: Some(vec![1.0, 2.0]),
            ..options()
        };
        assert_eq!(
            error_of(&no_linf, &by_age),
            Error::ThompBellMissingFirstCapture
        );
        // both: runs (stock_sim's numbers are NA without Linf, and every total 0)
        let both = ThompBellOptions {
            tc_change: Some(vec![1.0, 2.0]),
            ..options()
        };
        let grid = grid_of(&no_linf, &both);
        assert!(grid.mat_y.iter().all(|&y| y == 0.0));
        assert_eq!(grid.ref_points[1].tc, 2.0);

        // without K, VBGF gives numeric(0)
        let no_k = StockParams { k: None, ..stock() };
        assert_eq!(
            error_of(&no_k, &options()),
            Error::ThompBellFirstCaptureRows { lc: 2, tc: 0 }
        );
        assert_eq!(
            error_of(&no_k, &by_age),
            Error::ThompBellMissingFirstCapture
        );
        // VBGF's own checks come first
        let na_first = ThompBellOptions {
            lc_change: Some(vec![f64::NAN, 25.0]),
            ..options()
        };
        assert_eq!(error_of(&no_k, &na_first), Error::MissingFirstLength);
        assert_eq!(error_of(&stock(), &na_first), Error::MissingFirstLength);
    }

    #[test]
    fn df_es_recycles_lengths_and_ages_as_data_frame_does() {
        let no_linf = StockParams {
            linf: None,
            ..stock()
        };
        // 2 lengths and 4 ages: 4 rows, the lengths and their reference points twice
        let recycled = ThompBellOptions {
            tc_change: Some(vec![1.0, 2.0, 3.0, 4.0]),
            ..options()
        };
        let grid = grid_of(&no_linf, &recycled);
        assert_eq!(grid.mat_y.ncols(), 2);
        let rows: Vec<(f64, f64)> = grid.ref_points.iter().map(|r| (r.lc, r.tc)).collect();
        assert_eq!(rows, [(15.0, 1.0), (25.0, 2.0), (15.0, 3.0), (25.0, 4.0)]);
        // 2 and 3 do not fit
        let mismatch = ThompBellOptions {
            tc_change: Some(vec![1.0, 2.0, 3.0]),
            ..options()
        };
        assert_eq!(
            error_of(&no_linf, &mismatch),
            Error::ThompBellFirstCaptureRows { lc: 2, tc: 3 }
        );
    }

    #[test]
    fn r_stops_of_the_grid() {
        // a single length at first capture
        let single = ThompBellOptions {
            lc_change: Some(vec![15.0]),
            ..options()
        };
        assert_eq!(
            error_of(&stock(), &single),
            Error::ThompBellSingleFirstCapture
        );
        // fewer than three fishing mortalities
        for fm_change in [vec![], vec![0.5], vec![0.0, 0.5]] {
            let n = fm_change.len();
            let few = ThompBellOptions {
                fm_change: Some(fm_change),
                // an empty E_change is not R's default, so FM_change stays as given
                e_change: Some(vec![]),
                ..options()
            };
            assert_eq!(
                error_of(&stock(), &few),
                Error::ThompBellTooFewFishingMortalities(n)
            );
        }
        // three are enough
        let three = ThompBellOptions {
            fm_change: Some(vec![0.0, 0.5, 1.0]),
            ..options()
        };
        assert_eq!(grid_of(&stock(), &three).mat_y.nrows(), 3);
        // stock_sim's own: a fishing mortality per class is needed with FM_relative
        let two_fm = StockParams {
            fm: Some(vec![0.1; 5]),
            ..stock()
        };
        let relative = ThompBellOptions {
            fm_relative: true,
            ..options()
        };
        assert_eq!(
            error_of(&two_fm, &relative),
            Error::StockSimLengthMismatch {
                name: "FM",
                len: 5,
                classes: 4
            }
        );
    }

    #[test]
    fn age_data_always_stops_in_the_grid() {
        let ages = StockParams {
            mean_weight: Some(vec![1.0, 2.0, 3.0]),
            mean_value: Some(vec![1.0, 1.0, 1.0]),
            fm: Some(vec![0.2, 0.4, 0.4]),
            m: Some(vec![0.3]),
            ..StockParams::new(StockClasses::Ages(vec![1.0, 2.0, 3.0]))
        };
        let both = ThompBellOptions {
            tc_change: Some(vec![1.0, 2.0]),
            ..options()
        };
        // totals without meanSSB
        assert_eq!(error_of(&ages, &both), Error::ThompBellGridWithAges);
        // tc_change alone has no Lc (no Linf)
        let by_age = ThompBellOptions {
            lc_change: None,
            ..both.clone()
        };
        assert_eq!(
            error_of(&ages, &by_age),
            Error::ThompBellMissingFirstCapture
        );
        // stock_sim stops first
        let plus = ThompBellOptions {
            plus_group: Some(7),
            ..both
        };
        assert_eq!(
            error_of(&ages, &plus),
            Error::StockSimPlusGroup {
                plus_group: 7,
                classes: 3
            }
        );
    }

    #[test]
    fn currents_use_a_knife_edge_at_curr_lc_whatever_s_list() {
        let trawl = SelectivityParams {
            l50: Some(20.0),
            l75: Some(24.0),
            ..SelectivityParams::new(SelectionCurve::TrawlOgive)
        };
        let with = ThompBellOptions {
            s_list: Some(trawl),
            curr_e: Some(0.5),
            curr_lc: Some(25.0),
            ..options()
        };
        let grid = grid_of(&stock(), &with);
        // the grid's ogive is the trawl's
        assert!(grid.sel[0] > 0.0 && grid.sel[0] < 1.0);
        let c = grid.currents.unwrap();
        // curr.F = M E / (1 - E)
        assert_eq!(c.curr_f, [(0.3 * 0.5) / 0.5]);
        assert_eq!((c.curr_lc, c.curr_e), (25.0, 0.5));
        assert!((c.curr_tc - -rnum::c_log(1.0 - 25.0 / 60.0) / 0.3).abs() < 1e-15);
        // a knife edge at 25 cm times curr.F
        let f = c.curr_f[0];
        let totals = totals_at(&stock(), &[0.0, 0.0, f, f]);
        assert_eq!(c.curr_y, totals.tot_y);
        assert_eq!(c.curr_c, totals.tot_c);
        assert_eq!(c.curr_v, totals.tot_v);
        assert_eq!(c.curr_b, totals.mean_b);
        assert_eq!(c.curr_ssb, totals.mean_ssb.unwrap());
        let unfished = totals_at(&stock(), &[0.0; 4]);
        assert_eq!(c.curr_spr, c.curr_ssb / unfished.mean_ssb.unwrap());
    }

    #[test]
    fn currents_without_curr_lc_scale_fm_by_its_largest() {
        let with = ThompBellOptions {
            curr_e: Some(0.5),
            ..options()
        };
        let c = grid_of(&stock(), &with).currents.unwrap();
        assert!(c.curr_lc.is_nan() && c.curr_tc.is_nan());
        // sel = FM / max(FM) = 0.2, 0.6, 1, 0.5
        let f = c.curr_f[0];
        let totals = totals_at(&stock(), &[0.1 / 0.5 * f, 0.3 / 0.5 * f, f, 0.25 / 0.5 * f]);
        assert_eq!(c.curr_y, totals.tot_y);
        // a single FM does not make a fishing mortality per class: rejected (R recycles)
        let scalar = StockParams {
            fm: Some(vec![0.5]),
            ..stock()
        };
        assert_eq!(
            error_of(&scalar, &with),
            Error::StockSimLengthMismatch {
                name: "FM",
                len: 1,
                classes: 4
            }
        );
        // an NA curr.E is none
        let na = ThompBellOptions {
            curr_e: Some(f64::NAN),
            curr_lc: Some(25.0),
            ..options()
        };
        assert!(grid_of(&stock(), &na).currents.is_none());
    }

    #[test]
    fn currents_with_a_mortality_per_class_have_a_curr_f_per_class() {
        let per_class = StockParams {
            m: Some(vec![0.4, 0.3, 0.3, 0.2]),
            ..stock()
        };
        let with = ThompBellOptions {
            curr_e: Some(0.5),
            curr_lc: Some(25.0),
            ..options()
        };
        let grid = grid_of(&per_class, &with);
        assert_eq!(grid.currents.unwrap().curr_f, [0.4, 0.3, 0.3, 0.2]);
        // and E_change is recycled over the classes
        assert_eq!(grid.e_change.len(), 4);
        assert_eq!(grid.e_change[1], 0.5 / (0.5 + 0.3));
    }

    #[test]
    fn curr_tc_needs_linf_and_k() {
        let with = ThompBellOptions {
            tc_change: Some(vec![1.0, 2.0]),
            curr_e: Some(0.5),
            curr_lc: Some(25.0),
            ..options()
        };
        let no_linf = StockParams {
            linf: None,
            ..stock()
        };
        assert_eq!(
            error_of(&no_linf, &with),
            Error::ThompBellMissingParameter {
                parameter: "Linf",
                needed_for: "curr.tc"
            }
        );
        let no_k = StockParams { k: None, ..stock() };
        assert_eq!(
            error_of(&no_k, &with),
            Error::ThompBellMissingParameter {
                parameter: "K",
                needed_for: "curr.tc"
            }
        );
    }

    #[test]
    fn lw_unit_g_divides_a_by_1000() {
        let in_g = ThompBellOptions {
            lw_unit: LwUnit::G,
            ..options()
        };
        let grams = StockParams {
            a: Some(10.0),
            ..stock()
        };
        assert_eq!(
            grid_of(&grams, &in_g).mat_y,
            grid_of(&stock(), &options()).mat_y
        );
    }

    #[test]
    fn changes_of_the_fishing_mortality_only_are_not_ported_yet() {
        let fm_only = ThompBellOptions {
            lc_change: None,
            ..options()
        };
        let e = error_of(&stock(), &fm_only);
        assert_eq!(e, Error::ThompBellFmChangeNotPorted);
        assert!(e.to_string().contains("#122"));
    }

    #[test]
    fn stock_size_and_the_other_stock_sim_arguments_are_passed_on() {
        let sized = ThompBellOptions {
            stock_size_1: Some(10.0),
            ..options()
        };
        let small = grid_of(&stock(), &sized);
        let base = grid_of(&stock(), &options());
        assert!((small.mat_y[[2, 0]] - base.mat_y[[2, 0]] / 100.0).abs() < 1e-12);
        // the yields scale, so the reference points stay
        assert_eq!(small.ref_points[0].fmax, base.ref_points[0].fmax);
    }
}

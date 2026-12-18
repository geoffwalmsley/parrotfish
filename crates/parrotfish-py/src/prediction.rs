//! `parrotfish.prediction`: the yield, biomass and value a stock gives under other fishing
//! mortalities and gear, TropFishR's `predict_mod` (`parrotfish_core::prediction`):
//! `predict_mod_ypr` (`type = "ypr"`) and `predict_mod_thomp_bell` (`type = "ThompBell"`).
//!
//! `param` is a mapping by R's names (``mid_lengths``, ``mean_weight`` and ``mean_value`` in
//! snake case); `s_list` is taken as `select_ogive` takes it
//! ([`crate::selectivity::s_list_arg`]), a mapping of one entry being R's list of length 1,
//! the knife edge; the results are converted in [`ypr_dict`] and [`thomp_bell_dict`].
//! `predict_mod_boot`, `predict_mod` with `boot`, is in [`boot`].

use numpy::{PyArray1, PyArray2};
use parrotfish_core::prediction::{
    self as core, AgeUnit, StockClasses, StockPar, StockParams, ThompBell, ThompBellCurrents,
    ThompBellFm, ThompBellGrid, ThompBellOptions, Ypr, YprOptions, YprParams,
};
use parrotfish_core::selectivity::SelectivityParams;
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyMapping};

use crate::convert::{float_values, repr};
use crate::mortality::{OwnedAges, ages_arg, r_number};
use crate::selectivity::s_list_arg;
use crate::vpa::lw_unit_arg;
use crate::{core_error, invalid};

pub(crate) mod boot;

/// The keys of `param` that `predict_mod(type = "ypr")` reads.
const YPR_PARAMS: [&str; 12] = [
    "Linf",
    "Winf",
    "K",
    "t0",
    "M",
    "a",
    "b",
    "tr",
    "Lr",
    "tc",
    "Lc",
    "mid_lengths",
];

/// The keys of `param` that the Thompson and Bell model reads, besides `age` or
/// `mid_lengths` and `par`.
const STOCK_PARAMS: [&str; 14] = [
    "mean_weight",
    "mean_value",
    "FM",
    "Z",
    "M",
    "Linf",
    "K",
    "t0",
    "tc",
    "Lc",
    "Lmat",
    "wmat",
    "a",
    "b",
];

/// The keys of `param$par` that the Thompson and Bell model reads.
const PAR_PARAMS: [&str; 12] = [
    "FM", "Z", "M", "Linf", "K", "t0", "tc", "Lc", "Lmat", "wmat", "a", "b",
];

/// The keys of an ELEFAN fit's `par` that `predict_mod` does not read, ignored so that it can
/// be passed as it is.
const IGNORED: [&str; 4] = ["C", "ts", "t_anchor", "phiL"];

/// The entries of the mapping `value` (`what`) that are not `None`, each key one of `keys`
/// (those of `ignored` skipped); any other key raises.
fn entries<'py>(
    value: &Bound<'py, PyAny>,
    what: &str,
    keys: &[&str],
    ignored: &[&str],
) -> PyResult<Vec<(String, Bound<'py, PyAny>)>> {
    let mapping = value.cast::<PyMapping>().map_err(|_| {
        PyTypeError::new_err(format!(
            "{what} must be a dict (a mapping), got {}",
            value
                .get_type()
                .name()
                .map_or_else(|_| "?".into(), |n| n.to_string())
        ))
    })?;
    let mut entries = Vec::new();
    for item in mapping.items()?.iter() {
        let (key, v): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item.extract()?;
        let key: String = key
            .extract()
            .map_err(|_| invalid(format!("{what}: keys must be strings, got {}", repr(&key))))?;
        if ignored.contains(&key.as_str()) {
            continue;
        }
        if !keys.contains(&key.as_str()) {
            return Err(invalid(format!(
                "{what}: unknown key '{key}'; predict_mod reads {}",
                keys.join(", ")
            )));
        }
        if !v.is_none() {
            entries.push((key, v));
        }
    }
    Ok(entries)
}

/// A number of `param` (`what`).
fn number(what: &str, key: &str, v: &Bound<'_, PyAny>) -> PyResult<f64> {
    v.extract::<f64>()
        .map_err(|_| invalid(format!("{what}: {key} must be a number, got {}", repr(v))))
}

/// `param` of `predict_mod(type = "ypr")`: R's names, `mid_lengths` in snake case. `K` and `M`
/// are required.
fn ypr_param_arg(value: &Bound<'_, PyAny>) -> PyResult<YprParams> {
    const WHAT: &str = "param";
    let mut k = None;
    let mut m = None;
    let mut param = YprParams::new(f64::NAN, f64::NAN);
    for (key, v) in entries(value, WHAT, &YPR_PARAMS, &IGNORED)? {
        if key == "mid_lengths" {
            param.mid_lengths = Some(float_values("param: mid_lengths", &v)?);
            continue;
        }
        let x = number(WHAT, &key, &v)?;
        match key.as_str() {
            "Linf" => param.linf = Some(x),
            "Winf" => param.winf = Some(x),
            "K" => k = Some(x),
            "t0" => param.t0 = Some(x),
            "M" => m = Some(x),
            "a" => param.a = Some(x),
            "b" => param.b = Some(x),
            "tr" => param.tr = Some(x),
            "Lr" => param.lr = Some(x),
            "tc" => param.tc = Some(x),
            _ => param.lc = Some(x),
        }
    }
    let (Some(k), Some(m)) = (k, m) else {
        return Err(invalid("param needs K and M"));
    };
    param.k = k;
    param.m = m;
    Ok(param)
}

/// `param$par` of the Thompson and Bell model.
fn par_arg(value: &Bound<'_, PyAny>) -> PyResult<StockPar> {
    const WHAT: &str = "param: par";
    let mut par = StockPar::default();
    for (key, v) in entries(value, WHAT, &PAR_PARAMS, &IGNORED)? {
        let values = || float_values(&format!("{WHAT}: {key}"), &v);
        match key.as_str() {
            "FM" => par.fm = Some(values()?),
            "Z" => par.z = Some(values()?),
            "M" => par.m = Some(values()?),
            _ => {
                let x = Some(number(WHAT, &key, &v)?);
                match key.as_str() {
                    "Linf" => par.linf = x,
                    "K" => par.k = x,
                    "t0" => par.t0 = x,
                    "tc" => par.tc = x,
                    "Lc" => par.lc = x,
                    "Lmat" => par.lmat = x,
                    "wmat" => par.wmat = x,
                    "a" => par.a = x,
                    _ => par.b = x,
                }
            }
        }
    }
    Ok(par)
}

/// `param` of the Thompson and Bell model: `age` (numbers, or strings such as `"7+"`) or
/// `mid_lengths`, the other elements by R's names (`mean_weight` and `mean_value` in snake
/// case), and `par`.
fn stock_param_arg(value: &Bound<'_, PyAny>) -> PyResult<StockParams> {
    const WHAT: &str = "param";
    let mut keys: Vec<&str> = STOCK_PARAMS.to_vec();
    keys.extend(["age", "mid_lengths", "par"]);
    let entries = entries(value, WHAT, &keys, &IGNORED)?;
    let get = |name: &str| entries.iter().find(|(k, _)| k == name).map(|(_, v)| v);
    let classes = match (get("age"), get("mid_lengths")) {
        (Some(age), None) => match ages_arg(age)? {
            OwnedAges::Numeric(ages) => StockClasses::Ages(ages),
            OwnedAges::Labels(labels) => StockClasses::AgeLabels(labels),
        },
        (None, Some(mid_lengths)) => {
            StockClasses::MidLengths(float_values("param: mid_lengths", mid_lengths)?)
        }
        _ => {
            return Err(invalid(
                "param needs either age (age data) or mid_lengths (length data)",
            ));
        }
    };
    let mut param = StockParams::new(classes);
    for (key, v) in &entries {
        let values = || float_values(&format!("{WHAT}: {key}"), v);
        match key.as_str() {
            "age" | "mid_lengths" => {}
            "par" => param.par = Some(par_arg(v)?),
            "mean_weight" => param.mean_weight = Some(values()?),
            "mean_value" => param.mean_value = Some(values()?),
            "FM" => param.fm = Some(values()?),
            "Z" => param.z = Some(values()?),
            "M" => param.m = Some(values()?),
            _ => {
                let x = Some(number(WHAT, key, v)?);
                match key.as_str() {
                    "Linf" => param.linf = x,
                    "K" => param.k = x,
                    "t0" => param.t0 = x,
                    "tc" => param.tc = x,
                    "Lc" => param.lc = x,
                    "Lmat" => param.lmat = x,
                    "wmat" => param.wmat = x,
                    "a" => param.a = x,
                    _ => param.b = x,
                }
            }
        }
    }
    Ok(param)
}

/// `s_list`: `None` (R's `NA`) or a mapping of one entry (R's list of length 1) is the knife
/// edge, as R tests `length(s_list) == 1`; else the selection ogive, as `select_ogive` takes
/// it.
fn s_list_option(value: Option<&Bound<'_, PyAny>>) -> PyResult<Option<SelectivityParams>> {
    let Some(value) = value.filter(|v| !v.is_none()) else {
        return Ok(None);
    };
    if let Ok(mapping) = value.cast::<PyMapping>() {
        let mut length = 0;
        for item in mapping.items()?.iter() {
            let (_, v): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item.extract()?;
            length += usize::from(!v.is_none());
        }
        if length <= 1 {
            return Ok(None);
        }
    }
    s_list_arg(value).map(Some)
}

/// An optional vector argument.
fn values_option(name: &str, value: Option<&Bound<'_, PyAny>>) -> PyResult<Option<Vec<f64>>> {
    value
        .filter(|v| !v.is_none())
        .map(|v| float_values(name, v))
        .transpose()
}

/// An optional vector as an array, `None` for R's `NULL` (or a column R's data frame lacks).
fn optional<'py>(py: Python<'py>, values: Option<&[f64]>) -> Bound<'py, PyAny> {
    values.map_or_else(
        || py.None().into_bound(py),
        |v| PyArray1::from_slice(py, v).into_any(),
    )
}

/// The result of `type = "ypr"` as a dict: R's names, with `_` for R's `.`.
fn ypr_dict<'py>(py: Python<'py>, ypr: &Ypr) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("FM_change", PyArray1::from_slice(py, &ypr.fm_change))?;
    dict.set_item("Lc", PyArray1::from_slice(py, &ypr.lc))?;
    dict.set_item("tc", PyArray1::from_slice(py, &ypr.tc))?;
    let runs = PyList::empty(py);
    for run in &ypr.runs {
        let r = PyDict::new(py);
        r.set_item("FM", PyArray1::from_slice(py, &run.fm))?;
        r.set_item("E", PyArray1::from_slice(py, &run.e))?;
        r.set_item("Ty", optional(py, run.ty.as_deref()))?;
        r.set_item("Ly", optional(py, run.ly.as_deref()))?;
        r.set_item("Wy", optional(py, run.wy.as_deref()))?;
        r.set_item("Y_R_rel", PyArray1::from_slice(py, &run.y_r_rel))?;
        r.set_item("B_R_rel", PyArray1::from_slice(py, &run.b_r_rel))?;
        r.set_item("Y_R", optional(py, run.y_r.as_deref()))?;
        r.set_item("B_R", optional(py, run.b_r.as_deref()))?;
        r.set_item("B_R_percent", optional(py, run.b_r_percent.as_deref()))?;
        runs.append(r)?;
    }
    dict.set_item("list_Lc_runs", runs)?;
    let rp = &ypr.ref_points;
    let df = PyDict::new(py);
    let column = |key: &str, values: Vec<f64>| df.set_item(key, PyArray1::from_vec(py, values));
    column("Lc", rp.iter().map(|r| r.lc).collect())?;
    column("tc", rp.iter().map(|r| r.tc).collect())?;
    column("F01", rp.iter().map(|r| r.f01).collect())?;
    column("Fmax", rp.iter().map(|r| r.fmax).collect())?;
    let f05: Option<Vec<f64>> = rp.iter().map(|r| r.f05).collect();
    df.set_item("F05", optional(py, f05.as_deref()))?;
    column("E01", rp.iter().map(|r| r.e01).collect())?;
    column("Emax", rp.iter().map(|r| r.emax).collect())?;
    let e05: Option<Vec<f64>> = rp.iter().map(|r| r.e05).collect();
    df.set_item("E05", optional(py, e05.as_deref()))?;
    dict.set_item("df_Es", df)?;
    match &ypr.currents {
        Some(c) => {
            let currents = PyDict::new(py);
            currents.set_item("curr_Lc", c.curr_lc)?;
            currents.set_item("curr_tc", c.curr_tc)?;
            currents.set_item("curr_E", c.curr_e)?;
            currents.set_item("curr_F", c.curr_f)?;
            currents.set_item("curr_YPR", c.curr_ypr)?;
            currents.set_item("curr_YPR_rel", c.curr_ypr_rel)?;
            currents.set_item("curr_BPR", c.curr_bpr)?;
            currents.set_item("curr_BPR_rel", c.curr_bpr_rel)?;
            dict.set_item("currents", currents)?;
        }
        None => dict.set_item("currents", py.None())?,
    }
    Ok(dict)
}

/// `currents` of the Thompson and Bell model, or `None`.
fn tb_currents<'py>(
    py: Python<'py>,
    currents: Option<&ThompBellCurrents>,
) -> PyResult<Bound<'py, PyAny>> {
    let Some(c) = currents else {
        return Ok(py.None().into_bound(py));
    };
    let dict = PyDict::new(py);
    dict.set_item("curr_Lc", c.curr_lc)?;
    dict.set_item("curr_tc", c.curr_tc)?;
    dict.set_item("curr_E", c.curr_e)?;
    dict.set_item("curr_F", PyArray1::from_slice(py, &c.curr_f))?;
    dict.set_item("curr_C", c.curr_c)?;
    dict.set_item("curr_Y", c.curr_y)?;
    dict.set_item("curr_V", c.curr_v)?;
    dict.set_item("curr_B", c.curr_b)?;
    dict.set_item("curr_SSB", c.curr_ssb)?;
    dict.set_item("curr_SPR", c.curr_spr)?;
    Ok(dict.into_any())
}

fn grid_dict<'py>(py: Python<'py>, grid: &ThompBellGrid) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("branch", "grid")?;
    dict.set_item("FM_change", PyArray1::from_slice(py, &grid.fm_change))?;
    dict.set_item("E_change", PyArray1::from_slice(py, &grid.e_change))?;
    dict.set_item("Lc_change", optional(py, grid.lc_change.as_deref()))?;
    dict.set_item("tc_change", optional(py, grid.tc_change.as_deref()))?;
    dict.set_item("Lc", PyArray1::from_slice(py, &grid.lc))?;
    dict.set_item("Lt", PyArray1::from_slice(py, &grid.lt))?;
    dict.set_item("sel", PyArray1::from_slice(py, &grid.sel))?;
    for (key, mat) in [
        ("mat_FM_Lc_com_C", &grid.mat_c),
        ("mat_FM_Lc_com_Y", &grid.mat_y),
        ("mat_FM_Lc_com_V", &grid.mat_v),
        ("mat_FM_Lc_com_B", &grid.mat_b),
        ("mat_FM_Lc_com_SSB", &grid.mat_ssb),
        ("mat_FM_Lc_com_SPR", &grid.mat_spr),
    ] {
        dict.set_item(key, PyArray2::from_array(py, mat))?;
    }
    let rp = &grid.ref_points;
    let df = PyDict::new(py);
    let column = |key: &str, values: Vec<f64>| df.set_item(key, PyArray1::from_vec(py, values));
    column("Lc", rp.iter().map(|r| r.lc).collect())?;
    column("tc", rp.iter().map(|r| r.tc).collect())?;
    column("F01", rp.iter().map(|r| r.f01).collect())?;
    column("Fmax", rp.iter().map(|r| r.fmax).collect())?;
    column("F05", rp.iter().map(|r| r.f05).collect())?;
    column("E01", rp.iter().map(|r| r.e01).collect())?;
    column("Emax", rp.iter().map(|r| r.emax).collect())?;
    column("E05", rp.iter().map(|r| r.e05).collect())?;
    dict.set_item("df_Es", df)?;
    dict.set_item("currents", tb_currents(py, grid.currents.as_ref())?)?;
    Ok(dict)
}

fn fm_dict<'py>(py: Python<'py>, fm: &ThompBellFm) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("branch", "FM_change")?;
    dict.set_item("FM_change", PyArray1::from_slice(py, &fm.fm_change))?;
    dict.set_item("E_change", PyArray1::from_slice(py, &fm.e_change))?;
    dict.set_item("totC", PyArray1::from_slice(py, &fm.tot_c))?;
    dict.set_item("totY", PyArray1::from_slice(py, &fm.tot_y))?;
    dict.set_item("totV", PyArray1::from_slice(py, &fm.tot_v))?;
    dict.set_item("meanB", PyArray1::from_slice(py, &fm.mean_b))?;
    dict.set_item("meanSSB", optional(py, fm.mean_ssb.as_deref()))?;
    dict.set_item("SPR", optional(py, fm.spr.as_deref()))?;
    let rp = &fm.ref_points;
    let df = PyDict::new(py);
    df.set_item("Lc", rp.lc)?;
    df.set_item("tc", rp.tc)?;
    for (key, value) in [
        ("F01", rp.f01),
        ("Fmax", rp.fmax),
        ("F05", rp.f05),
        ("F04", rp.f04),
        ("E01", rp.e01),
        ("Emax", rp.emax),
        ("E05", rp.e05),
        ("E04", rp.e04),
        ("YPR_F01", rp.ypr_f01),
        ("YPR_Fmax", rp.ypr_fmax),
        ("YPR_F05", rp.ypr_f05),
        ("YPR_F04", rp.ypr_f04),
        ("BPR_F01", rp.bpr_f01),
        ("BPR_Fmax", rp.bpr_fmax),
        ("BPR_F05", rp.bpr_f05),
        ("BPR_F04", rp.bpr_f04),
        ("SPR_F01", rp.spr_f01),
        ("SPR_Fmax", rp.spr_fmax),
        ("SPR_F05", rp.spr_f05),
        ("SPR_F04", rp.spr_f04),
    ] {
        df.set_item(key, value)?;
    }
    dict.set_item("df_Es", df)?;
    dict.set_item(
        "spr_spline_error",
        fm.spr_spline_error.as_ref().map(ToString::to_string),
    )?;
    dict.set_item("currents", tb_currents(py, fm.currents.as_ref())?)?;
    Ok(dict)
}

/// The result of `type = "ThompBell"` as a dict, `branch` saying which of R's two lists it is.
fn thomp_bell_dict<'py>(py: Python<'py>, result: &ThompBell) -> PyResult<Bound<'py, PyDict>> {
    match result {
        ThompBell::Grid(grid) => grid_dict(py, grid),
        ThompBell::FmChange(fm) => fm_dict(py, fm),
        _ => Err(invalid(
            "predict_mod returned a result this version cannot convert",
        )),
    }
}

/// Beverton and Holt's yield per recruit: TropFishR's ``predict_mod(param, type = "ypr",
/// FM_change, E_change, FM_relative, Lc_change, tc_change, s_list, curr.E, curr.Lc, Lmin,
/// Lincr, LW_unit)``, without the plot. With ``boot``: :func:`predict_mod_boot`.
///
/// For each length or age at first capture (``param``'s ``Lc`` or ``tc``, then ``Lc_change``
/// or ``tc_change``, converted into each other with the VBGF when ``Linf`` is given), the
/// yield and biomass per recruit of each fishing mortality: with knife-edge selection at
/// that age, or, given ``s_list``, with its selection ogive moved to that length on the
/// length classes (``mid_lengths``, or ``Lmin`` to ``Linf * 0.98`` by ``Lincr``); then the
/// reference points of each (``F01``, ``Fmax``, ``F05``), and with ``curr_E`` and ``curr_Lc``,
/// the yield and biomass at the current state.
///
/// Parameters
/// ----------
/// param : dict
///     The parameters (R: ``param``), by TropFishR's names: ``K`` and ``M`` (required);
///     ``Linf`` or ``Winf``; ``t0``; ``a`` and ``b`` (with ``Linf``, ``Winf`` is ``a *
///     Linf^b``); ``tr`` or ``Lr``, the age or length at recruitment; ``tc`` or ``Lc``, an age
///     or length at first capture before those of ``tc_change`` and ``Lc_change``;
///     ``mid_lengths`` (R: ``midLengths``), the length classes of the ogive. A key left out or
///     ``None`` is missing (R's ``NULL``), NaN is R's ``NA``. ``C``, ``ts``, ``t_anchor`` and
///     ``phiL`` are ignored, so the ``par`` of an ELEFAN fit can be passed with ``M`` added;
///     any other key raises.
/// FM_change : array_like of float, optional
///     The fishing mortalities. Default (with ``E_change`` too): ``seq(0, 10, 0.1)``.
/// E_change : array_like of float, optional
///     Exploitation rates, used without ``FM_change``: those above 0.9 are dropped and the
///     others turned into ``FM = E M / (1 - E)``. A single rate is not used, as in R.
/// FM_relative : bool, default False
///     R stops: the yield per recruit takes absolute fishing mortalities only.
/// Lc_change, tc_change : array_like of float, optional
///     Lengths or ages at first capture.
/// s_list : dict, optional
///     The selection ogive, as :func:`parrotfish.selectivity.select_ogive` takes it. ``None``
///     (R's ``NA``) or a dict of one entry (R's list of length 1, such as ``{"selec_type":
///     "trawl_ogive"}``) is knife-edge selection, as in R.
/// curr_E, curr_Lc : float, optional
///     The current exploitation rate and length at first capture (R: ``curr.E``,
///     ``curr.Lc``): with both, the result has ``currents``.
/// Lmin, Lincr : float, optional
///     Without ``mid_lengths``, the ogive's length classes ``seq(Lmin, Linf * 0.98, Lincr)``
///     (defaults 1 and 2).
/// LW_unit : {"kg", "g"}, default "kg"
///     The unit of the weight in the length-weight relationship (``a`` is divided by 1000 for
///     ``"g"``). R's ``match.arg()`` also takes the prefix ``"k"``.
///
/// Returns
/// -------
/// dict
///     ``PredictModYpr``, by R's names (``_`` for R's ``.``): ``FM_change``, the fishing
///     mortalities used; ``Lc`` and ``tc``, the lengths and ages at first capture of the runs;
///     ``list_Lc_runs``, a dict of columns per run (``FM``, ``E``, ``Ty``, ``Ly``, ``Wy``,
///     ``Y_R_rel``, ``B_R_rel``, ``Y_R``, ``B_R``, ``B_R_percent``; ``None`` for a column R's
///     data frame lacks); ``df_Es``, the reference points, a column per name (``F05`` and
///     ``E05`` ``None`` where R has none); ``currents``, a dict of numbers or ``None``.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: an unknown ``LW_unit``, ``FM_relative``, neither ``tr`` nor ``Lr``, the
///     VBGF's errors, no age at first capture, too few length classes for the ogive, no
///     reference point (as for an NA or empty ``FM_change``, or a single ``E_change``), and
///     ``select_ogive``'s errors; also where R has no defined result (the ogive and
///     ``curr_Lc`` without ``Linf``, the currents without ``Winf`` and ``tr``), and ``K`` or
///     ``M`` missing.
#[pyfunction]
#[pyo3(signature = (
    param, *, FM_change = None, E_change = None, FM_relative = false, Lc_change = None,
    tc_change = None, s_list = None, curr_E = None, curr_Lc = None, Lmin = None,
    Lincr = None, LW_unit = "kg"
))]
#[allow(non_snake_case, clippy::too_many_arguments)] // R's arguments, by R's names
pub(crate) fn predict_mod_ypr<'py>(
    py: Python<'py>,
    param: &Bound<'py, PyAny>,
    FM_change: Option<&Bound<'py, PyAny>>,
    E_change: Option<&Bound<'py, PyAny>>,
    FM_relative: bool,
    Lc_change: Option<&Bound<'py, PyAny>>,
    tc_change: Option<&Bound<'py, PyAny>>,
    s_list: Option<&Bound<'py, PyAny>>,
    curr_E: Option<f64>,
    curr_Lc: Option<f64>,
    Lmin: Option<f64>,
    Lincr: Option<f64>,
    LW_unit: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let param = ypr_param_arg(param)?;
    let options = YprOptions {
        fm_change: values_option("FM_change", FM_change)?,
        e_change: values_option("E_change", E_change)?,
        fm_relative: FM_relative,
        lc_change: values_option("Lc_change", Lc_change)?,
        tc_change: values_option("tc_change", tc_change)?,
        s_list: s_list_option(s_list)?,
        curr_e: curr_E,
        curr_lc: curr_Lc,
        lmin: Lmin,
        lincr: Lincr,
        lw_unit: lw_unit_arg(LW_unit)?,
    };
    let ypr = py
        .detach(|| core::predict_mod_ypr(&param, &options))
        .map_err(core_error)?;
    ypr_dict(py, &ypr)
}

/// Thompson and Bell's model: TropFishR's ``predict_mod(param, type = "ThompBell", FM_change,
/// E_change, FM_relative, Lc_change, tc_change, s_list, stock_size_1, age_unit, curr.E,
/// curr.Lc, plus_group, LW_unit)``, without the plot. With ``boot``: :func:`predict_mod_boot`.
///
/// The catch, yield, value, biomass and spawning stock biomass of the stock (``stock_sim``)
/// under each fishing mortality. With ``Lc_change`` or ``tc_change``, a grid of fishing
/// mortalities and lengths at first capture, the selection ogive (or the knife edge) moved
/// to each, and the reference points of each length at first capture; without either, the
/// totals for each fishing mortality, and the reference points read off ``smooth.spline()``
/// fits of them.
///
/// Parameters
/// ----------
/// param : dict
///     The stock (R: ``param``), by TropFishR's names, in snake case where R's are in camel
///     case: ``age`` (numbers, or strings such as ``"7+"``) or ``mid_lengths`` (R:
///     ``midLengths``), the classes; ``mean_weight`` and ``mean_value`` (R: ``meanWeight``,
///     ``meanValue``), per age class; ``FM``, ``Z`` and ``M``, a number or one per class;
///     ``Linf``, ``K``, ``t0``; ``tc`` or ``Lc``, an age or length at first capture before
///     those of ``tc_change`` and ``Lc_change``; ``Lmat`` and ``wmat``, the maturity ogive;
///     ``a`` and ``b``, the length-weight relationship; and ``par`` (R: ``param$par``), a dict
///     of ``FM``, ``Z``, ``M``, ``Linf``, ``K``, ``t0``, ``tc``, ``Lc``, ``Lmat``, ``wmat``,
///     ``a`` and ``b``, read before ``param``'s as R reads them. A key left out or ``None``
///     is missing (R's ``NULL``), NaN is R's ``NA``. ``C``, ``ts``, ``t_anchor`` and ``phiL``
///     are ignored; any other key raises.
/// FM_change : array_like of float, optional
///     The fishing mortalities (with ``FM_relative``, factors of ``param``'s ``FM``). Default
///     (with ``E_change`` too): ``seq(0, 10, 0.1)``.
/// E_change : array_like of float, optional
///     Exploitation rates, used without ``FM_change``: those above 0.9 are dropped and the
///     others turned into ``FM = E M / (1 - E)``. A single rate is not used, as in R.
/// FM_relative : bool, default False
///     The fishing mortalities are ``param``'s ``FM`` times ``FM_change``.
/// Lc_change, tc_change : array_like of float, optional
///     Lengths or ages at first capture: the grid.
/// s_list : dict, optional
///     The selection ogive, as :func:`parrotfish.selectivity.select_ogive` takes it. ``None``
///     (R's ``NA``) or a dict of one entry (R's list of length 1) is knife-edge selection.
/// stock_size_1 : float, optional
///     The number in the first class (default, ``None`` or NaN: 1000).
/// age_unit : {"year", "month"}, default "year"
///     The unit of the ages, for age data.
/// curr_E, curr_Lc : float, optional
///     The current exploitation rate and length at first capture (R: ``curr.E``,
///     ``curr.Lc``): with ``curr_E``, the result has ``currents``.
/// plus_group : int, optional
///     For age data, the age class to turn into a plus group, counted from 1 as R's row
///     index.
/// LW_unit : {"kg", "g"}, default "kg"
///     As :func:`predict_mod_ypr`.
///
/// Returns
/// -------
/// dict
///     ``PredictModThompBellGrid`` (``branch`` ``"grid"``) with ``Lc_change`` or
///     ``tc_change``: ``FM_change``, ``E_change``, ``Lc_change`` and ``tc_change`` (``None``
///     for R's ``NULL``), ``Lc`` (the matrices' columns), ``Lt``, ``sel``, the six matrices
///     ``mat_FM_Lc_com_C``, ``_Y``, ``_V``, ``_B``, ``_SSB`` and ``_SPR`` (a row per fishing
///     mortality, a column per length at first capture), ``df_Es`` (a column per name) and
///     ``currents``. Else ``PredictModThompBellFm`` (``branch`` ``"FM_change"``):
///     ``FM_change``, ``E_change``, ``totC``, ``totY``, ``totV``, ``meanB``, ``meanSSB`` and
///     ``SPR`` (``None`` for age data), ``df_Es`` (one number per name; ``Lc`` and ``tc``
///     ``None`` where R's data frame lacks them), ``spr_spline_error`` (the message of the
///     error R's ``try()`` keeps from the spline of the SPR, or ``None``) and ``currents``.
///     ``currents`` is a dict of numbers, ``curr_F`` one per value of ``M``, or ``None``.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops, and where R has no defined result: neither ``M`` nor ``Z``, an unknown
///     ``LW_unit`` or ``age_unit``, ``stock_sim``'s errors, too few fishing mortalities or
///     lengths at first capture, lengths and ages at first capture that do not fit together,
///     no selection, the currents of age data, ``smooth.spline()``'s errors, and the VBGF's.
#[pyfunction]
#[pyo3(signature = (
    param, *, FM_change = None, E_change = None, FM_relative = false, Lc_change = None,
    tc_change = None, s_list = None, stock_size_1 = None, age_unit = "year", curr_E = None,
    curr_Lc = None, plus_group = None, LW_unit = "kg"
))]
#[allow(non_snake_case, clippy::too_many_arguments)] // R's arguments, by R's names
pub(crate) fn predict_mod_thomp_bell<'py>(
    py: Python<'py>,
    param: &Bound<'py, PyAny>,
    FM_change: Option<&Bound<'py, PyAny>>,
    E_change: Option<&Bound<'py, PyAny>>,
    FM_relative: bool,
    Lc_change: Option<&Bound<'py, PyAny>>,
    tc_change: Option<&Bound<'py, PyAny>>,
    s_list: Option<&Bound<'py, PyAny>>,
    stock_size_1: Option<f64>,
    age_unit: &str,
    curr_E: Option<f64>,
    curr_Lc: Option<f64>,
    plus_group: Option<f64>,
    LW_unit: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let param = stock_param_arg(param)?;
    let options = ThompBellOptions {
        fm_change: values_option("FM_change", FM_change)?,
        e_change: values_option("E_change", E_change)?,
        fm_relative: FM_relative,
        lc_change: values_option("Lc_change", Lc_change)?,
        tc_change: values_option("tc_change", tc_change)?,
        s_list: s_list_option(s_list)?,
        stock_size_1,
        age_unit: age_unit.parse::<AgeUnit>().map_err(core_error)?,
        // R's row index; NaN is R's NA
        plus_group: plus_group
            .filter(|p| !p.is_nan())
            .map(|p| r_number("plus_group", p))
            .transpose()?,
        curr_e: curr_E,
        curr_lc: curr_Lc,
        lw_unit: lw_unit_arg(LW_unit)?,
    };
    let result = py
        .detach(|| core::predict_mod_thomp_bell(&param, &options))
        .map_err(core_error)?;
    thomp_bell_dict(py, &result)
}

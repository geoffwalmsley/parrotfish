//! `parrotfish.selectivity`: selection curves, the fraction of each length the gear retains
//! (`parrotfish_core::selectivity`): `select_ogive`, and `select`, selectivity from a gillnet
//! or covered codend experiment.
//!
//! `select`'s result is converted in one function ([`select_dict`]).

use numpy::PyArray1;
use parrotfish_core::mortality::AgeClasses;
use parrotfish_core::selectivity::{
    self as core, Select, SelectParams, SelectionCurve, SelectivityParams,
};
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyMapping};

use crate::convert::{float_matrix, float_values, repr};
use crate::mortality::{OwnedAges, ages_named};
use crate::{core_error, invalid};

/// The keys `s_list` takes, by R's names in snake case.
const S_LIST_KEYS: [&str; 8] = [
    "selec_type",
    "Lc",
    "L50",
    "L75",
    "mesh_sizes",
    "select_p1",
    "select_p2",
    "tc",
];

/// `s_list`: a mapping of `selec_type` (R: `selecType`), by R's name of the curve, and the
/// curve's parameters. A key left out or `None` is missing from R's list (`NULL`); NaN is
/// R's `NA`. `tc`, which no curve reads, is ignored; any other key raises.
pub(crate) fn s_list_arg(value: &Bound<'_, PyAny>) -> PyResult<SelectivityParams> {
    let mapping = value.cast::<PyMapping>().map_err(|_| {
        PyTypeError::new_err(format!(
            "s_list must be a dict (a mapping), got {}",
            value
                .get_type()
                .name()
                .map_or_else(|_| "?".into(), |n| n.to_string())
        ))
    })?;
    let mut selec_type: Option<String> = None;
    let mut s = SelectivityParams::new(SelectionCurve::KnifeEdge);
    for item in mapping.items()?.iter() {
        let (key, v): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item.extract()?;
        let key: String = key
            .extract()
            .map_err(|_| invalid(format!("s_list: keys must be strings, got {}", repr(&key))))?;
        if v.is_none() {
            if !S_LIST_KEYS.contains(&key.as_str()) {
                return Err(unknown_key(&key));
            }
            continue;
        }
        let number = |v: &Bound<'_, PyAny>| {
            v.extract::<f64>()
                .map_err(|_| invalid(format!("s_list: {key} must be a number, got {}", repr(v))))
        };
        match key.as_str() {
            "selec_type" => {
                selec_type = Some(v.extract().map_err(|_| {
                    invalid(format!(
                        "s_list: selec_type must be a string, got {}",
                        repr(&v)
                    ))
                })?);
            }
            "Lc" => s.lc = Some(number(&v)?),
            "L50" => s.l50 = Some(number(&v)?),
            "L75" => s.l75 = Some(number(&v)?),
            "select_p1" => s.select_p1 = Some(number(&v)?),
            "select_p2" => s.select_p2 = Some(number(&v)?),
            "mesh_sizes" => s.mesh_sizes = Some(float_values("s_list: mesh_sizes", &v)?),
            "tc" => {}
            _ => return Err(unknown_key(&key)),
        }
    }
    let name = selec_type.ok_or_else(|| invalid("s_list needs selec_type, the curve"))?;
    s.selec_type = name.parse().map_err(core_error)?;
    Ok(s)
}

fn unknown_key(key: &str) -> PyErr {
    invalid(format!(
        "s_list: unknown key '{key}'; the keys are {}",
        S_LIST_KEYS.join(", ")
    ))
}

/// The fraction of each length retained by the gear: TropFishR's ``select_ogive(s_list, Lt,
/// Lc)``.
///
/// Four curves, by R's names: ``"knife_edge"``, 0 below ``L50`` and 1 from it;
/// ``"trawl_ogive"``, the logistic curve through 50% at ``L50`` and 75% at ``L75``;
/// ``"lognormal"``, the lognormal gillnet curve of the second mesh size (``select_p1`` is mu,
/// ``select_p2`` sigma); and ``"normal_fixed"``, the normal gillnet curve with fixed spread,
/// its mode at the first mesh size times ``select_p1``, its spread ``select_p2``.
///
/// Parameters
/// ----------
/// s_list : dict
///     The selectivity parameters (R: ``s_list``), by R's names: ``selec_type`` (R:
///     ``selecType``), the curve, and those it reads: ``L50`` (or ``Lc`` when there is no
///     ``L50``) and ``L75`` for the knife edge and the trawl ogive; ``mesh_sizes`` (R:
///     ``meshSizes``), ``select_p1`` and ``select_p2`` for the gillnet curves. A key left out
///     or ``None`` is missing from R's list; NaN is R's ``NA``. ``tc`` is ignored, as R ignores
///     it; any other key raises.
/// Lt : array_like of float
///     The lengths (R: ``Lt``); a number is one length. NaN gives NaN, as in R (0 for the knife
///     edge).
/// Lc : float, optional
///     A new length at first capture (R: ``Lc``; ``None`` or NaN is R's default ``NA``): it
///     replaces ``L50`` in the knife edge and the trawl ogive, and moves the trawl ogive's
///     ``L75`` to ``L75 * (Lc / L50)``. The gillnet curves do not read it.
///
/// Returns
/// -------
/// numpy.ndarray of float
///     The fraction of each length retained, one per length.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: an unknown curve. Also, where R computes an empty selection (or the knife
///     edge's zeros), a parameter the curve reads missing from ``s_list``; and ``selec_type``
///     missing.
#[pyfunction]
#[pyo3(signature = (s_list, Lt, Lc = None))]
#[allow(non_snake_case)] // R's arguments
pub(crate) fn select_ogive<'py>(
    py: Python<'py>,
    s_list: &Bound<'py, PyAny>,
    Lt: &Bound<'py, PyAny>,
    Lc: Option<f64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let s_list = s_list_arg(s_list)?;
    let lt = float_values("Lt", Lt)?;
    let sel = py
        .detach(|| core::select_ogive(&s_list, &lt, Lc))
        .map_err(core_error)?;
    Ok(PyArray1::from_vec(py, sel))
}

/// `select`'s result as a dict, its keys R's names (`classes.num` and `stand.dev` with `_`) in
/// R's order, after `type`.
fn select_dict<'py>(py: Python<'py>, sel: &Select) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    match sel {
        Select::Gillnet(g) => {
            dict.set_item("type", "gillnet")?;
            dict.set_item("classes_num", PyArray1::from_slice(py, &g.classes_num))?;
            dict.set_item("SNet1", PyArray1::from_slice(py, &g.s_net1))?;
            dict.set_item("SNet2", PyArray1::from_slice(py, &g.s_net2))?;
            dict.set_item("lnNet2_Net1", PyArray1::from_slice(py, &g.ln_net2_net1))?;
            dict.set_item("linear_mod", (g.linear_mod[0], g.linear_mod[1]))?;
            dict.set_item("LmNet1", g.lm_net1)?;
            dict.set_item("LmNet2", g.lm_net2)?;
            dict.set_item("SF", g.sf)?;
            dict.set_item("stand_dev", g.stand_dev)?;
        }
        Select::TrawlNet(t) => {
            dict.set_item("type", "trawl_net")?;
            dict.set_item("classes_num", PyArray1::from_slice(py, &t.classes_num))?;
            dict.set_item("SLobs", PyArray1::from_slice(py, &t.sl_obs))?;
            dict.set_item("SLest", PyArray1::from_slice(py, &t.sl_est))?;
            dict.set_item("lnSL", PyArray1::from_slice(py, &t.ln_sl))?;
            dict.set_item("linear_mod", (t.linear_mod[0], t.linear_mod[1]))?;
            dict.set_item("S1", t.s1)?;
            dict.set_item("S2", t.s2)?;
            dict.set_item("L25", t.l25)?;
            dict.set_item("L50", t.l50)?;
            dict.set_item("L75", t.l75)?;
            dict.set_item("SF", t.sf)?;
        }
    }
    Ok(dict)
}

/// Selectivity from an experiment with two gillnets or a covered codend: TropFishR's
/// ``select(param, plot = FALSE)``.
///
/// Gillnets (Holt's method): ``ln(net 2 / net 1)`` regressed on length gives the selection
/// factor ``SF = -2a / (b (m1 + m2))``, the optimum length of each net (``SF`` times its mesh
/// size) and the common spread of their normal selection curves. Trawl nets: ``ln(1/SL - 1)``
/// of the fraction ``SL`` retained in the codend, regressed on length up to the first length
/// retained in full, gives the logistic curve's ``S1`` and ``S2``, ``L25``, ``L50``, ``L75``
/// and ``SF = L50 / m2``.
///
/// Parameters
/// ----------
/// mid_lengths : array_like or None
///     The length classes (R: ``param$midLengths``): numbers, or strings read up to a ``+``
///     (``"25.5+"`` is 25.5). ``None`` is R's ``NULL``, which R stops on.
/// type : {"gillnet", "trawl_net"} or None
///     The experiment (R: ``param$type``), case-sensitive. ``None`` is R's ``NULL``, which R
///     stops on.
/// catch_per_net : array_like of float, shape (n_lengths, n_nets)
///     The catch of each length class in each net (R: ``param$CatchPerNet_mat``): for gillnets
///     net 1 and net 2; for trawl nets the cover (column 1) and the codend (column 2). Further
///     columns are not used. NaN is R's ``NA``.
/// mesh_sizes : array_like of float or None
///     The mesh sizes, in the order of the columns (R: ``param$meshSizes``): gillnets read the
///     first two, trawl nets the second; one beyond the vector is NaN, as R's ``NA``.
///
/// Returns
/// -------
/// dict
///     ``type``, then what R adds to ``param``, by R's names (``classes.num`` and
///     ``stand.dev`` with ``_``): for gillnets (``SelectGillnet``) ``classes_num``, ``SNet1``,
///     ``SNet2``, ``lnNet2_Net1`` (float64 arrays), ``linear_mod`` (the regression's intercept
///     and slope), ``LmNet1``, ``LmNet2``, ``SF`` and ``stand_dev``; for trawl nets
///     (``SelectTrawlNet``) ``classes_num``, ``SLobs``, ``SLest``, ``lnSL``, ``linear_mod``,
///     ``S1``, ``S2``, ``L25``, ``L50``, ``L75`` and ``SF``. When the slope cannot be
///     estimated (one point left), the slope R reads is the intercept's standard error.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: no ``mid_lengths`` or ``type``; a catch matrix of fewer than two columns;
///     length classes and catch rows of different numbers; no point left for the regression,
///     or an infinite length; a ``type`` other than R's two. Also an empty label (R's
///     ``lm()`` stops on the lengths it drops), and no mesh sizes (R gives results of length 0).
#[pyfunction]
#[pyo3(signature = (mid_lengths, r#type, catch_per_net, mesh_sizes))]
pub(crate) fn select<'py>(
    py: Python<'py>,
    mid_lengths: Option<&Bound<'py, PyAny>>,
    r#type: Option<String>,
    catch_per_net: &Bound<'py, PyAny>,
    mesh_sizes: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let classes = mid_lengths
        .map(|m| ages_named(m, "mid_lengths"))
        .transpose()?;
    let catch = float_matrix("catch_per_net", catch_per_net)?;
    let mesh_sizes = mesh_sizes
        .map(|m| float_values("mesh_sizes", m))
        .transpose()?
        .unwrap_or_default();
    let labels: Option<Vec<&str>> = match &classes {
        Some(OwnedAges::Labels(l)) => Some(l.iter().map(String::as_str).collect()),
        _ => None,
    };
    let mid_lengths = match (&classes, &labels) {
        (Some(OwnedAges::Numeric(n)), _) => Some(AgeClasses::Numeric(n)),
        (Some(OwnedAges::Labels(_)), Some(l)) => Some(AgeClasses::Labels(l)),
        _ => None,
    };
    let sel = py
        .detach(|| {
            core::select(&SelectParams {
                mid_lengths,
                select_type: r#type.as_deref(),
                catch_per_net: catch.view(),
                mesh_sizes: &mesh_sizes,
            })
        })
        .map_err(core_error)?;
    select_dict(py, &sel)
}

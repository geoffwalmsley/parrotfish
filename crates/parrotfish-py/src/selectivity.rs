//! `parrotfish.selectivity`: selection curves, the fraction of each length the gear retains
//! (`parrotfish_core::selectivity`): `select_ogive`.

use numpy::PyArray1;
use parrotfish_core::selectivity::{self as core, SelectionCurve, SelectivityParams};
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use pyo3::types::PyMapping;

use crate::convert::{float_values, repr};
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

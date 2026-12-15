//! `z_beverton_holt` and `z_beverton_holt_age`: total mortality Z from the mean length or age,
//! TropFishR's `Z_BevertonHolt` (`parrotfish_core::mortality::z_beverton_holt`,
//! `z_beverton_holt_age`).
//!
//! The result is converted in one function ([`z_dict`]).

use parrotfish_core::mortality::{self as core, AgeClasses, ZBevertonHolt};
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyMapping};

use super::{OwnedAges, ages_arg, catch_arg, catch_columns_arg, data_mapping, length_data};
use crate::convert::repr;
use crate::{core_error, invalid};

/// The keys of `par` that `Z_BevertonHolt` does not read, ignored so that the `par` of an
/// ELEFAN fit can be passed as it is.
const IGNORED: [&str; 5] = ["t0", "C", "ts", "t_anchor", "phiL"];

/// `Linf` and `K` from `par` (R: `param$Linf` and `param$K`), both required; NaN is R's `NA`.
fn linf_k(value: &Bound<'_, PyAny>) -> PyResult<(f64, f64)> {
    let mapping = value.cast::<PyMapping>().map_err(|_| {
        PyTypeError::new_err(format!(
            "par must be a dict (a mapping), got {}",
            value
                .get_type()
                .name()
                .map_or_else(|_| "?".into(), |n| n.to_string())
        ))
    })?;
    let (mut linf, mut k) = (None, None);
    for item in mapping.items()?.iter() {
        let (key, v): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item.extract()?;
        let key: String = key
            .extract()
            .map_err(|_| invalid(format!("par: keys must be strings, got {}", repr(&key))))?;
        let slot = match key.as_str() {
            "Linf" => &mut linf,
            "K" => &mut k,
            k if IGNORED.contains(&k) => continue,
            _ => {
                return Err(invalid(format!(
                    "par: unknown parameter '{key}'; Z_BevertonHolt reads Linf and K"
                )));
            }
        };
        if v.is_none() {
            continue;
        }
        *slot = Some(
            v.extract::<f64>()
                .map_err(|_| invalid(format!("par: {key} must be a number, got {}", repr(&v))))?,
        );
    }
    match (linf, k) {
        (Some(linf), Some(k)) => Ok((linf, k)),
        _ => Err(invalid(
            "par needs Linf and K (R computes an empty Z without them)",
        )),
    }
}

/// R's three values as a dict: `Lmean`, `Lprime` and `Z`, or `tmean`, `tprime` and `Z`.
fn z_dict<'py>(
    py: Python<'py>,
    z: ZBevertonHolt,
    names: [&str; 2],
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item(names[0], z.mean)?;
    dict.set_item(names[1], z.prime)?;
    dict.set_item("Z", z.z)?;
    Ok(dict)
}

/// Total mortality Z from the mean length: TropFishR's ``Z_BevertonHolt(param, catch_columns,
/// Lprime_tprime)`` for length-frequency data.
///
/// Beverton and Holt (1956): of the fish at and above ``Lprime``, the length from which all
/// are fully exploited, the mean length ``Lmean`` gives ``Z = K (Linf - Lmean) / (Lmean -
/// Lprime)``.
///
/// Parameters
/// ----------
/// data : LfqData or dict
///     The data (R: ``param``), as :func:`catch_curve` takes it: an :class:`LfqData` (its
///     catch matrix), or a dict of ``mid_lengths`` (R: ``midLengths``) and ``catch`` (a
///     1-dimensional array is R's vector, a 2-dimensional one R's matrix, a pandas DataFrame
///     R's data frame).
/// par : dict
///     ``Linf`` and ``K`` (R: ``param$Linf``, ``param$K``), both required; NaN (R's ``NA``)
///     gives a NaN ``Z``. ``t0``, ``C``, ``ts``, ``t_anchor`` and ``phiL``, which R does not
///     read, are ignored, so the ``par`` of an ELEFAN fit can be passed as it is; any other key
///     raises.
/// Lprime_tprime : float
///     The length from which all fish are fully exploited, as a mid-length (R:
///     ``Lprime_tprime``): the mean starts at the class nearest it (the first on a tie).
/// catch_columns : int or sequence of int, optional
///     The column of a catch matrix to use, counted from 1 as in R; several are summed
///     (``rowSums(na.rm = TRUE)``). Required for a catch matrix (an :class:`LfqData`'s
///     included); ignored for a vector.
///
/// Returns
/// -------
/// dict
///     ``ZBevertonHolt``: ``Lmean``, the mean length of the catch from the class nearest
///     ``Lprime_tprime`` on; ``Lprime``, ``Lprime_tprime`` less half the width of the first
///     class; and ``Z``, total mortality, per year.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops, in R's order: a catch matrix without ``catch_columns``, a column beyond it,
///     a catch of another length than the classes, and no class nearest ``Lprime_tprime``
///     (it, or every mid-length, NaN). Also, where R has no defined result: ``Linf`` or ``K``
///     missing, and column numbers below 1 or not whole.
#[pyfunction]
#[pyo3(signature = (data, par, *, Lprime_tprime, catch_columns = None))]
#[allow(non_snake_case)] // R's argument
pub(crate) fn z_beverton_holt<'py>(
    py: Python<'py>,
    data: &Bound<'py, PyAny>,
    par: &Bound<'py, PyAny>,
    Lprime_tprime: f64,
    catch_columns: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let (mid_lengths, catch) = length_data(data)?;
    let (linf, k) = linf_k(par)?;
    let columns = catch_columns_arg(catch_columns)?;
    let z = py
        .detach(|| {
            core::z_beverton_holt(
                &mid_lengths,
                catch.view(),
                linf,
                k,
                Lprime_tprime,
                columns.as_deref(),
            )
        })
        .map_err(core_error)?;
    z_dict(py, z, ["Lmean", "Lprime"])
}

/// Total mortality Z from the mean age: TropFishR's ``Z_BevertonHolt(param, catch_columns,
/// Lprime_tprime)`` for age composition data.
///
/// Beverton and Holt (1956): of the fish at and above age ``tprime``, the age from which all
/// are fully exploited, the mean age ``tmean`` gives ``Z = 1 / (tmean - tprime)``.
///
/// Parameters
/// ----------
/// data : dict
///     The data (R: ``param``): ``age`` (R: ``age``, or ``midAge``), numbers or strings
///     (``"7+"``: R reads the text up to a ``+``), and ``catch``, as :func:`catch_curve_age`
///     takes it.
/// Lprime_tprime : float
///     The age from which all fish are fully exploited (R: ``Lprime_tprime``): the mean starts
///     at the age nearest it (the first on a tie).
/// catch_columns : int or sequence of int, optional
///     As :func:`z_beverton_holt`: required for a catch matrix.
///
/// Returns
/// -------
/// dict
///     ``ZBevertonHoltAge``: ``tmean``, the mean age of the catch from the age nearest
///     ``Lprime_tprime`` on; ``tprime``, ``Lprime_tprime`` less half the step of the first
///     age; and ``Z``, total mortality, per year.
///
/// Raises
/// ------
/// ParrotfishError
///     As :func:`z_beverton_holt`; also, where R has no defined result, an empty age.
#[pyfunction]
#[pyo3(signature = (data, *, Lprime_tprime, catch_columns = None))]
#[allow(non_snake_case)] // R's argument
pub(crate) fn z_beverton_holt_age<'py>(
    py: Python<'py>,
    data: &Bound<'py, PyAny>,
    Lprime_tprime: f64,
    catch_columns: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let (age, catch) = data_mapping(data, "age", "a dict")?;
    let ages = ages_arg(&age)?;
    let catch = catch_arg(&catch)?;
    let columns = catch_columns_arg(catch_columns)?;
    let z = py
        .detach(|| match &ages {
            OwnedAges::Numeric(a) => core::z_beverton_holt_age(
                AgeClasses::Numeric(a),
                catch.view(),
                Lprime_tprime,
                columns.as_deref(),
            ),
            OwnedAges::Labels(labels) => {
                let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
                core::z_beverton_holt_age(
                    AgeClasses::Labels(&labels),
                    catch.view(),
                    Lprime_tprime,
                    columns.as_deref(),
                )
            }
        })
        .map_err(core_error)?;
    z_dict(py, z, ["tmean", "tprime"])
}

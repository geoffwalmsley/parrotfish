//! `z_cpue`: total mortality Z from catch per unit of effort by age, TropFishR's `Z_CPUE`
//! (`parrotfish_core::mortality::z_cpue`).
//!
//! The result is converted in one function ([`z_cpue_dict`]).

use numpy::PyArray1;
use parrotfish_core::mortality::{self as core, AgeClasses, ZCpue, ZCpueMethod, ZMatValues};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyString};

use super::{OwnedAges, ages_arg};
use crate::convert::{float_values, repr};
use crate::{core_error, invalid};

/// `cohort`: a sequence of strings, the labels as R's `paste()` writes them.
fn cohort_arg(value: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    let not_labels = || {
        invalid(format!(
            "cohort must be a sequence of strings (the cohort labels), got {}",
            repr(value)
        ))
    };
    if value.is_instance_of::<PyString>() {
        return Err(not_labels());
    }
    value
        .try_iter()
        .map_err(|_| not_labels())?
        .map(|item| item?.extract::<String>().map_err(|_| not_labels()))
        .collect()
}

/// The result as a dict: `Z_mat` (the standard method), or `Z`.
fn z_cpue_dict<'py>(py: Python<'py>, z: &ZCpue) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    match z {
        ZCpue::Z(z) => dict.set_item("Z", *z)?,
        ZCpue::ZMat(m) => {
            let columns = PyDict::new(py);
            for c in &m.columns {
                match &c.values {
                    ZMatValues::Cohort(labels) => {
                        columns.set_item(&c.name, PyList::new(py, labels)?)?;
                    }
                    ZMatValues::Z(z) => columns.set_item(&c.name, PyArray1::from_slice(py, z))?,
                }
            }
            dict.set_item("Z_mat", columns)?;
        }
    }
    Ok(dict)
}

/// Total mortality Z from catch per unit of effort by age: TropFishR's ``Z_CPUE(param,
/// method, omit_age1)``.
///
/// The standard method gives Z between every pair of age groups ``k < i``,
/// ``ln(CPUE_k / CPUE_i) / (t_i - t_k)``, rounded to two digits, as R does; Heincke's
/// ``-ln(sum of CPUE but the first / sum of CPUE)``; Robson and Chapman's ``-ln(T / (sum of
/// CPUE + T - 1))``, ``T`` the CPUE weighted by their rank from 0.
///
/// Parameters
/// ----------
/// cohort : sequence of str
///     The cohort of each age group (R: ``param$cohort``), the labels as R's ``paste()`` writes
///     them (``"1982A"``, ``"2001"``). Only the standard method uses them.
/// age : array_like
///     The age of each group (R: ``param$age``): numbers, or strings (``"7+"``: R reads the
///     text up to a ``+``). Only the standard method uses them.
/// cpue : array_like of float
///     The catch per unit of effort of each age group (R: ``param$CPUE``); NaN is R's ``NA``.
/// method : {"standard", "Heincke", "RobsonChapman"}, default "standard"
///     The method, by R's name (case-sensitive, as R's ``switch()``).
/// omit_age1 : bool, default False
///     Leave out the first CPUE (Heincke's and Robson and Chapman's methods only).
///
/// Returns
/// -------
/// dict
///     What R adds to ``param``: with the standard method, ``Z_mat`` (``ZCpueMatrix``), R's
///     data frame as a dict of columns in R's order: ``cohort``, the labels of the rows (all
///     but the last cohort), then a float64 array of Z per cohort from the second, named by
///     its label, NaN below the diagonal. A label met twice overwrites its column, and a label
///     ``"cohort"`` the cohort column, as in R, so there can be fewer columns than age groups.
///     With Heincke's or Robson and Chapman's method, ``Z`` (``ZCpueZ``), a float. A zero CPUE
///     gives an infinite Z, a negative one NaN, as in R.
///
/// Raises
/// ------
/// ParrotfishError
///     Where R has no defined result: a method other than R's (R returns ``NULL``); fewer than
///     two age groups, or CPUE once ``omit_age1`` drops the first (R stops or gives NA); for
///     the standard method, cohorts, ages and CPUE of different lengths (R stops or reads past
///     the end) and an empty age label.
#[pyfunction]
#[pyo3(signature = (cohort, age, cpue, *, method = "standard", omit_age1 = false))]
pub(crate) fn z_cpue<'py>(
    py: Python<'py>,
    cohort: &Bound<'py, PyAny>,
    age: &Bound<'py, PyAny>,
    cpue: &Bound<'py, PyAny>,
    method: &str,
    omit_age1: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let cohort = cohort_arg(cohort)?;
    let ages = ages_arg(age)?;
    let cpue = float_values("cpue", cpue)?;
    let method = method.parse::<ZCpueMethod>().map_err(core_error)?;
    let cohort: Vec<&str> = cohort.iter().map(String::as_str).collect();
    let z = py
        .detach(|| match &ages {
            OwnedAges::Numeric(a) => {
                core::z_cpue(&cohort, AgeClasses::Numeric(a), &cpue, method, omit_age1)
            }
            OwnedAges::Labels(labels) => {
                let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
                core::z_cpue(
                    &cohort,
                    AgeClasses::Labels(&labels),
                    &cpue,
                    method,
                    omit_age1,
                )
            }
        })
        .map_err(core_error)?;
    z_cpue_dict(py, &z)
}

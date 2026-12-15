//! `powell_wetherall`: `Linf` and Z/K from the mean length above each length, TropFishR's
//! `powell_wetherall` (`parrotfish_core::mortality::powell_wetherall`).
//!
//! The result is converted in one function ([`powell_wetherall_dict`]).

use numpy::PyArray1;
use parrotfish_core::mortality::{self as core, PowellWetherall};
use pyo3::prelude::*;
use pyo3::types::PyDict;

use super::{catch_columns_arg, length_data, r_number};
use crate::convert::float_values;
use crate::{core_error, invalid};

/// `reg_int`: the first and the last row of the regression, counted from 1 as in R.
fn reg_int_arg(value: &Bound<'_, PyAny>) -> PyResult<(usize, usize)> {
    match float_values("reg_int", value)?[..] {
        [first, last] => Ok((r_number("reg_int", first)?, r_number("reg_int", last)?)),
        ref other => Err(invalid(format!(
            "reg_int must be a pair (first, last), got {} values",
            other.len()
        ))),
    }
}

/// The result as a dict.
fn powell_wetherall_dict<'py>(
    py: Python<'py>,
    pw: &PowellWetherall,
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("Lmean_Lprime", PyArray1::from_slice(py, &pw.lmean_lprime))?;
    dict.set_item("Lprime", PyArray1::from_slice(py, &pw.lprime))?;
    dict.set_item("Linf_est", pw.linf)?;
    dict.set_item("se_Linf", pw.se_linf)?;
    dict.set_item(
        "confidenceInt_Linf",
        (pw.conf_int_linf[0], pw.conf_int_linf[1]),
    )?;
    dict.set_item("ZK", pw.zk)?;
    dict.set_item("se_ZK", pw.se_zk)?;
    dict.set_item("confidenceInt_ZK", (pw.conf_int_zk[0], pw.conf_int_zk[1]))?;
    // the line R draws: summary(lm)$coefficients[1] and [2]
    dict.set_item("intercept", pw.fit.summary_coefficient(1))?;
    dict.set_item("slope", pw.fit.summary_coefficient(2))?;
    dict.set_item("r_squared", pw.fit.r_squared)?;
    dict.set_item("df_residual", pw.fit.df_residual)?;
    Ok(dict)
}

/// ``Linf`` and Z/K from the mean length above each length: TropFishR's
/// ``powell_wetherall(param, catch_columns, reg_int)``, without the plot.
///
/// Powell (1979) and Wetherall et al. (1987): for each length ``Lprime``, the mean length
/// ``Lmean`` of the fish at and above it gives the straight line ``Lmean - Lprime = a + b
/// Lprime``, with ``Linf = -a/b`` and ``Z/K = -(1 + b)/b``. Not ported: choosing the points on
/// a plot (R's default, ``identify()``).
///
/// Parameters
/// ----------
/// data : LfqData or dict
///     The data (R: ``param``), as :func:`catch_curve` takes it: an :class:`LfqData` (its
///     catch matrix), or a dict of ``mid_lengths`` and ``catch`` (a vector, a matrix or a
///     pandas DataFrame).
/// reg_int : (int, int)
///     The first and the last length class of the regression (R: ``reg_int``), counted from 1
///     as in R, in either order; classes beyond the last are missing, and left out.
/// catch_columns : int or sequence of int, optional
///     The column of a catch matrix to use, counted from 1 as in R; several are summed
///     (``rowSums(na.rm = TRUE)``). Without it R keeps the matrix whole, which only a matrix of
///     one column (or a data frame of no more columns than rows) survives; ignored for a
///     vector.
///
/// Returns
/// -------
/// dict
///     ``PowellWetherall``: ``Lmean_Lprime`` and ``Lprime``, the points (one per class, NaN
///     where the mean is missing); ``Linf_est``, ``se_Linf`` and ``confidenceInt_Linf``;
///     ``ZK``, ``se_ZK`` and ``confidenceInt_ZK``; and the regression line R draws,
///     ``intercept`` and ``slope`` (``summary(lm)$coefficients[1]`` and ``[2]``),
///     ``r_squared`` and ``df_residual``.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops, in R's order: a column beyond the catch, a catch of another length than
///     the classes, a regression without a point that has no missing value or with an
///     infinite one, and a line R cannot draw (one point). Where R stops in its plot, a catch
///     matrix of several columns without ``catch_columns``, the error is R's but raised before
///     the regression. Also, where R has no defined result: numbers below 1 or not whole.
#[pyfunction]
#[pyo3(signature = (data, *, reg_int, catch_columns = None))]
pub(crate) fn powell_wetherall<'py>(
    py: Python<'py>,
    data: &Bound<'py, PyAny>,
    reg_int: &Bound<'py, PyAny>,
    catch_columns: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let (mid_lengths, catch) = length_data(data)?;
    let reg_int = reg_int_arg(reg_int)?;
    let columns = catch_columns_arg(catch_columns)?;
    let pw = py
        .detach(|| core::powell_wetherall(&mid_lengths, catch.view(), columns.as_deref(), reg_int))
        .map_err(core_error)?;
    powell_wetherall_dict(py, &pw)
}

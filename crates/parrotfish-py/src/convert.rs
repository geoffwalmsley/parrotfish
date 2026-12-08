//! Python objects to and from parrotfish-core's types, through numpy.
//!
//! Inputs go through `numpy.asarray`, so anything numpy reads (lists, arrays of any dtype,
//! memory order or strides, pandas objects) is accepted; outputs are new numpy arrays that the
//! caller owns.

use chrono::NaiveDate;
use ndarray::{Array2, ArrayViewD, Ix2};
use numpy::{PyArray1, PyArray2, PyArrayDyn, PyArrayMethods, PyUntypedArrayMethods};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::pyclass::CompareOp;
use pyo3::sync::PyOnceLock;
use pyo3::types::{IntoPyDict, PyModule};

use crate::invalid;

/// The `numpy` module, imported once.
pub(crate) fn numpy(py: Python<'_>) -> PyResult<&Bound<'_, PyModule>> {
    static NUMPY: PyOnceLock<Py<PyModule>> = PyOnceLock::new();
    NUMPY
        .get_or_try_init(py, || py.import("numpy").map(Bound::unbind))
        .map(|m| m.bind(py))
}

/// numpy's `ValueError` or `TypeError` as a [`crate::ParrotfishError`], its message prefixed by
/// `context`; other errors (`MemoryError`, ...) unchanged.
fn reword(py: Python<'_>, err: PyErr, context: &str) -> PyErr {
    if err.is_instance_of::<PyValueError>(py) || err.is_instance_of::<PyTypeError>(py) {
        invalid(format!("{context}: {}", err.value(py)))
    } else {
        err
    }
}

/// `value` as a float64 array of `ndim` dimensions, read by `numpy.asarray`. A masked array's
/// masked values become NaN (missing); `None` in a list becomes NaN too (numpy's rule).
fn float_array<'py>(
    name: &str,
    value: &Bound<'py, PyAny>,
    ndim: usize,
) -> PyResult<Bound<'py, PyArrayDyn<f64>>> {
    let py = value.py();
    let np = numpy(py)?;
    let dtype = [("dtype", "float64")].into_py_dict(py)?;
    let ma = np.getattr("ma")?;
    let array = if value.is_instance(&ma.getattr("MaskedArray")?)? {
        ma.call_method("asarray", (value,), Some(&dtype))
            .and_then(|a| a.call_method1("filled", (f64::NAN,)))
    } else {
        np.call_method("asarray", (value,), Some(&dtype))
    }
    .map_err(|e| reword(py, e, name))?;
    let array = array.cast_into::<PyArrayDyn<f64>>()?;
    if array.ndim() != ndim {
        return Err(invalid(format!(
            "{name} must have {ndim} dimension{}, got {}",
            if ndim == 1 { "" } else { "s" },
            array.ndim()
        )));
    }
    Ok(array)
}

/// `value` as a vector of floats (mid-lengths).
pub(crate) fn float_vec(name: &str, value: &Bound<'_, PyAny>) -> PyResult<Vec<f64>> {
    let array = float_array(name, value, 1)?;
    let view = array.readonly();
    Ok(view.as_array().iter().copied().collect())
}

/// `value` as a matrix of floats (the catch), in standard (row-major) layout whatever the
/// memory order and strides of the input.
pub(crate) fn float_matrix(name: &str, value: &Bound<'_, PyAny>) -> PyResult<Array2<f64>> {
    let array = float_array(name, value, 2)?;
    let view = array.readonly();
    let view: ArrayViewD<'_, f64> = view.as_array();
    let view = view
        .into_dimensionality::<Ix2>()
        .expect("float_array checked the dimensions");
    Ok(view.as_standard_layout().into_owned())
}

/// `value` as dates. Anything `numpy.asarray(value, dtype="datetime64")` reads is accepted
/// (`datetime.date` and `datetime.datetime`, `numpy.datetime64`, ISO 8601 strings, pandas
/// timestamps), provided each date is a whole day: a time of day other than midnight, `NaT`, and
/// a month or a year without the day are rejected.
pub(crate) fn dates_vec(name: &str, value: &Bound<'_, PyAny>) -> PyResult<Vec<NaiveDate>> {
    let py = value.py();
    let np = numpy(py)?;
    let dtype = [("dtype", "datetime64")].into_py_dict(py)?;
    let array = np
        .call_method("asarray", (value,), Some(&dtype))
        .map_err(|e| {
            let context = format!(
                "{name} must be dates (datetime.date, numpy.datetime64 or 'YYYY-MM-DD' strings)"
            );
            reword(py, e, &context)
        })?;
    let ndim: usize = array.getattr("ndim")?.extract()?;
    if ndim != 1 {
        return Err(invalid(format!("{name} must have 1 dimension, got {ndim}")));
    }
    let size: usize = array.getattr("size")?.extract()?;
    if size == 0 {
        return Ok(Vec::new());
    }
    let (unit, _count): (String, i64) = np
        .call_method1("datetime_data", (array.getattr("dtype")?,))?
        .extract()?;
    if matches!(unit.as_str(), "Y" | "M" | "W" | "generic") {
        let first = array.get_item(0)?;
        return Err(invalid(format!(
            "{name} must be whole days, but {} is not (numpy unit '{unit}')",
            first.str()?
        )));
    }
    // Days since 1970-01-01; NaT, and dates with a time of day, change when cut to days.
    let days = array.call_method1("astype", ("datetime64[D]",))?;
    let changed = np.call_method1("flatnonzero", (days.rich_compare(&array, CompareOp::Ne)?,))?;
    if changed.len()? > 0 {
        let first = array.get_item(changed.get_item(0)?)?;
        return Err(invalid(format!(
            "{name} must be whole days, without a time of day, and not NaT; got {}",
            first.str()?
        )));
    }
    let days = days
        .call_method1("view", ("int64",))?
        .cast_into::<PyArray1<i64>>()?;
    let days = days.readonly();
    days.as_array()
        .iter()
        .map(|&d| {
            i32::try_from(d)
                .ok()
                .and_then(NaiveDate::from_epoch_days)
                .ok_or_else(|| invalid(format!("{name}: day {d} since 1970-01-01 is out of range")))
        })
        .collect()
}

/// Dates as a numpy `datetime64[D]` array.
pub(crate) fn dates_array<'py>(
    py: Python<'py>,
    dates: &[NaiveDate],
) -> PyResult<Bound<'py, PyAny>> {
    let days: Vec<i64> = dates.iter().map(|d| i64::from(d.to_epoch_days())).collect();
    PyArray1::from_vec(py, days).call_method1("view", ("datetime64[D]",))
}

/// A matrix as a new numpy array.
pub(crate) fn matrix_array<'py, T: numpy::Element>(
    py: Python<'py>,
    matrix: Array2<T>,
) -> Bound<'py, PyArray2<T>> {
    PyArray2::from_owned_array(py, matrix)
}

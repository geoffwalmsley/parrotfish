//! Python objects to and from parrotfish-core's types, through numpy.
//!
//! Inputs go through `numpy.asarray`, so anything numpy reads (lists, arrays of any dtype,
//! memory order or strides, pandas objects) is accepted; outputs are new numpy arrays that the
//! caller owns.

use chrono::NaiveDate;
use ndarray::{Array2, ArrayViewD, Ix2};
use numpy::{PyArray1, PyArray2, PyArrayDyn, PyArrayMethods, PyUntypedArrayMethods};
use parrotfish_core::elefan::{GrowthParams, PartialGrowthParams};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::pyclass::CompareOp;
use pyo3::sync::PyOnceLock;
use pyo3::types::{IntoPyDict, PyDict, PyMapping, PyModule};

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

/// `value` as a float64 array of `ndim` dimensions (any, for `None`), read by `numpy.asarray`. A masked array's
/// masked values become NaN (missing); `None` in a list becomes NaN too (numpy's rule).
pub(crate) fn float_array<'py>(
    name: &str,
    value: &Bound<'py, PyAny>,
    ndim: Option<usize>,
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
    if let Some(ndim) = ndim
        && array.ndim() != ndim
    {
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
    let array = float_array(name, value, Some(1))?;
    let view = array.readonly();
    Ok(view.as_array().iter().copied().collect())
}

/// `value` as a vector of floats, a number being one value (VBGF's ages and lengths).
pub(crate) fn float_values(name: &str, value: &Bound<'_, PyAny>) -> PyResult<Vec<f64>> {
    let array = float_array(name, value, None)?;
    if array.ndim() > 1 {
        return Err(invalid(format!(
            "{name} must be a number or have 1 dimension, got {}",
            array.ndim()
        )));
    }
    let view = array.readonly();
    Ok(view.as_array().iter().copied().collect())
}

/// `value` as a matrix of floats (the catch), in standard (row-major) layout whatever the
/// memory order and strides of the input.
pub(crate) fn float_matrix(name: &str, value: &Bound<'_, PyAny>) -> PyResult<Array2<f64>> {
    let array = float_array(name, value, Some(2))?;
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
    let dates = read_dates(name, value, false)?;
    Ok(dates
        .into_iter()
        .map(|d| d.expect("read_dates rejects NaT"))
        .collect())
}

/// `value` as dates, read as [`dates_vec`] reads them, but `NaT` (and `None` in a list) is a
/// missing date (R's `NA`), `None` here: the dates of individual measurements.
pub(crate) fn optional_dates_vec(
    name: &str,
    value: &Bound<'_, PyAny>,
) -> PyResult<Vec<Option<NaiveDate>>> {
    read_dates(name, value, true)
}

/// [`dates_vec`] and [`optional_dates_vec`]: `NaT` is `None` where `allow_nat`, else an error.
fn read_dates(
    name: &str,
    value: &Bound<'_, PyAny>,
    allow_nat: bool,
) -> PyResult<Vec<Option<NaiveDate>>> {
    let py = value.py();
    let np = numpy(py)?;
    let dtype = [("dtype", "datetime64")].into_py_dict(py)?;
    let as_dates = || np.call_method("asarray", (value,), Some(&dtype));
    let array = if allow_nat {
        // numpy reads a list of only None as the generic unit, with a DeprecationWarning
        // (numpy 2.5); every date is then missing, which is fine here.
        let warnings = py.import("warnings")?;
        let guard = warnings.call_method0("catch_warnings")?;
        guard.call_method0("__enter__")?;
        warnings.call_method1(
            "simplefilter",
            (
                "ignore",
                py.get_type::<pyo3::exceptions::PyDeprecationWarning>(),
            ),
        )?;
        let array = as_dates();
        guard.call_method1("__exit__", (py.None(), py.None(), py.None()))?;
        array
    } else {
        as_dates()
    }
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
    let nat = np.call_method1("isnat", (&array,))?;
    let (unit, _count): (String, i64) = np
        .call_method1("datetime_data", (array.getattr("dtype")?,))?
        .extract()?;
    if matches!(unit.as_str(), "Y" | "M" | "W" | "generic") {
        // Only NaT, as numpy reads a list of None: generic, and every date missing.
        if allow_nat && nat.call_method0("all")?.extract::<bool>()? {
            return Ok(vec![None; size]);
        }
        let first = array.get_item(0)?;
        return Err(invalid(format!(
            "{name} must be whole days, but {} is not (numpy unit '{unit}')",
            first.str()?
        )));
    }
    // Days since 1970-01-01; NaT, and dates with a time of day, change when cut to days.
    let days = array.call_method1("astype", ("datetime64[D]",))?;
    let mut changed = days.rich_compare(&array, CompareOp::Ne)?;
    if allow_nat {
        changed = changed.call_method1("__and__", (nat.call_method0("__invert__")?,))?;
    }
    let changed = np.call_method1("flatnonzero", (changed,))?;
    if changed.len()? > 0 {
        let first = array.get_item(changed.get_item(0)?)?;
        return Err(invalid(format!(
            "{name} must be whole days, without a time of day{}; got {}",
            if allow_nat { "" } else { ", and not NaT" },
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
            if d == NAT {
                return Ok(None);
            }
            i32::try_from(d)
                .ok()
                .and_then(NaiveDate::from_epoch_days)
                .map(Some)
                .ok_or_else(|| invalid(format!("{name}: day {d} since 1970-01-01 is out of range")))
        })
        .collect()
}

/// numpy's `NaT` as a `datetime64[D]` viewed as `int64`.
const NAT: i64 = i64::MIN;

/// Dates, some missing (`None`), as a numpy `datetime64[D]` array with `NaT` where missing.
pub(crate) fn optional_dates_array<'py>(
    py: Python<'py>,
    dates: &[Option<NaiveDate>],
) -> PyResult<Bound<'py, PyAny>> {
    let days: Vec<i64> = dates
        .iter()
        .map(|d| d.map_or(NAT, |d| i64::from(d.to_epoch_days())))
        .collect();
    PyArray1::from_vec(py, days).call_method1("view", ("datetime64[D]",))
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

/// TropFishR's names of the growth parameters, in the order of `ELEFAN_GA`'s `par`.
pub(crate) const GROWTH_PARAMS: [&str; 5] = ["Linf", "K", "t_anchor", "C", "ts"];

/// Growth parameters from a mapping keyed by TropFishR's names (R's `list(Linf = , K = , ...)`):
/// any of `Linf`, `K`, `t_anchor`, `C` and `ts`, each a number or `None` (left out). `phiL`
/// is ignored where `allow_phil` (it is derived, and R's `par` lists carry it); any other key
/// is an error, so a misspelt parameter cannot silently take its default.
pub(crate) fn partial_growth_params(
    name: &str,
    value: &Bound<'_, PyAny>,
    allow_phil: bool,
) -> PyResult<PartialGrowthParams> {
    let mapping = value.cast::<PyMapping>().map_err(|_| {
        PyTypeError::new_err(format!(
            "{name} must be a dict (a mapping), got {}",
            value
                .get_type()
                .name()
                .map_or_else(|_| "?".into(), |n| n.to_string())
        ))
    })?;
    let mut par = PartialGrowthParams::default();
    for item in mapping.items()?.iter() {
        let (key, v): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item.extract()?;
        let key: String = key
            .extract()
            .map_err(|_| invalid(format!("{name}: keys must be strings, got {}", repr(&key))))?;
        let slot = match key.as_str() {
            "Linf" => &mut par.linf,
            "K" => &mut par.k,
            "t_anchor" => &mut par.t_anchor,
            "C" => &mut par.c,
            "ts" => &mut par.ts,
            "phiL" if allow_phil => continue,
            _ => {
                return Err(invalid(format!(
                    "{name}: unknown parameter '{key}'; the parameters are {}",
                    GROWTH_PARAMS.join(", ")
                )));
            }
        };
        *slot = if v.is_none() {
            None
        } else {
            Some(v.extract::<f64>().map_err(|_| {
                invalid(format!("{name}: {key} must be a number, got {}", repr(&v)))
            })?)
        };
    }
    Ok(par)
}

/// The parameters `lfqFitCurves` scores, from its `par` (see [`partial_growth_params`]):
/// `Linf`, `K` and `t_anchor` are required, as R stops without them; `C` and `ts` default to 0
/// (`VBGF`'s defaults).
pub(crate) fn growth_params(value: &Bound<'_, PyAny>) -> PyResult<GrowthParams> {
    let par = partial_growth_params("par", value, true)?;
    match (par.linf, par.k, par.t_anchor) {
        (Some(linf), Some(k), Some(t_anchor)) => Ok(GrowthParams {
            linf,
            k,
            t_anchor,
            c: par.c.unwrap_or(0.0),
            ts: par.ts.unwrap_or(0.0),
        }),
        _ => Err(invalid("Linf, K and t_anchor have to be provided in par")),
    }
}

/// A dictionary of the first `values.len()` growth parameters, by TropFishR's names.
pub(crate) fn growth_dict<'py>(py: Python<'py>, values: &[f64]) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    for (name, v) in GROWTH_PARAMS.iter().zip(values) {
        dict.set_item(name, v)?;
    }
    Ok(dict)
}

/// A count (`popSize`, `maxiter`, ...) from a Python integer, which must not be negative.
pub(crate) fn count(name: &str, value: i64) -> PyResult<usize> {
    usize::try_from(value).map_err(|_| {
        invalid(format!(
            "{name} must be a whole number of at least 0, got {value}"
        ))
    })
}

/// `repr(value)`, or `?` if that raises.
pub(crate) fn repr(value: &Bound<'_, PyAny>) -> String {
    value.repr().map_or_else(|_| "?".into(), |r| r.to_string())
}

/// A whole number of type `T` from a Python integer, or a [`crate::ParrotfishError`] naming
/// the range (`maxit`, `seed`, ...).
pub(crate) fn whole<T>(name: &str, value: i64, range: &str) -> PyResult<T>
where
    T: TryFrom<i64>,
{
    T::try_from(value).map_err(|_| {
        invalid(format!(
            "{name} must be an integer from {range}, got {value}"
        ))
    })
}

/// One date (`cross.date`), read as [`dates_vec`] reads each date.
pub(crate) fn one_date(name: &str, value: &Bound<'_, PyAny>) -> PyResult<NaiveDate> {
    let list = pyo3::types::PyList::new(value.py(), [value])?;
    let dates = dates_vec(name, list.as_any())?;
    Ok(dates[0])
}

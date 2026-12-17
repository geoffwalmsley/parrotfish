//! `parrotfish.vpa.lfq_raise`: raising length-frequency samples to the total catch, TropFishR's
//! `lfqRaise` (`parrotfish_core::vpa::lfq_raise`); and the conversions of `landings`,
//! `sampleWeight` and the raising table that `vpa_length` shares.

use numpy::PyArray1;
use parrotfish_core::vpa::{self as core, PerGroup, RaiseBy, RaiseOptions, RaisedCatch, Raising};
use pyo3::prelude::*;
use pyo3::types::{IntoPyDict, PyDict, PyList, PyMapping};

use super::lw_unit_arg;
use crate::convert::{float_values, float_vec, matrix_array};
use crate::core_error;
use crate::mortality::dated_length_data;

/// `str()` of each label (a dict's keys, a pandas index): R's `names()` are text.
fn names_of(labels: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    labels
        .try_iter()?
        .map(|label| Ok(label?.str()?.to_string()))
        .collect()
}

/// `landings` or `sampleWeight`: one value per sample or year. A mapping (a dict) and a pandas
/// Series are R's named vector, their keys or index (as `str()` writes them) the names;
/// anything else numpy reads as numbers is an unnamed one, a number being one value.
pub(crate) fn per_group_arg(name: &str, value: &Bound<'_, PyAny>) -> PyResult<PerGroup> {
    let py = value.py();
    let is_series =
        value.hasattr("index")? && value.hasattr("to_numpy")? && !value.hasattr("columns")?;
    if is_series {
        let names = names_of(&value.getattr("index")?)?;
        let kwargs = [
            ("dtype", "float64".into_pyobject(py)?.into_any()),
            ("na_value", f64::NAN.into_pyobject(py)?.into_any()),
        ]
        .into_py_dict(py)?;
        let values = value.call_method("to_numpy", (), Some(&kwargs))?;
        return Ok(PerGroup {
            values: float_vec(name, &values)?,
            names: Some(names),
        });
    }
    if let Ok(mapping) = value.cast::<PyMapping>() {
        return Ok(PerGroup {
            values: float_vec(name, mapping.values()?.as_any())?,
            names: Some(names_of(mapping.keys()?.as_any())?),
        });
    }
    Ok(PerGroup::new(float_values(name, value)?))
}

/// `by` (`raiseBy` in `VPA`): R's `"sample"` or `"year"`, as the core reads them.
pub(crate) fn raise_by_arg(value: &str) -> PyResult<RaiseBy> {
    value.parse().map_err(core_error)
}

/// R's `raising` data frame as a dict of its columns: `by`, the name of R's first column
/// (`"sample"` or `"year"`), `group`, that column, and `landings`, `sampleWeight`, `estimated`
/// (one value: R's column repeats it) and `factor`.
pub(crate) fn raising_dict<'py>(
    py: Python<'py>,
    raising: &Raising,
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("by", raising.by.r_name())?;
    dict.set_item("group", PyList::new(py, &raising.group)?)?;
    dict.set_item("landings", PyArray1::from_slice(py, &raising.landings))?;
    dict.set_item(
        "sampleWeight",
        PyArray1::from_slice(py, &raising.sample_weight),
    )?;
    dict.set_item("estimated", raising.estimated)?;
    dict.set_item("factor", PyArray1::from_slice(py, &raising.factor))?;
    Ok(dict)
}

/// Raises length-frequency samples to the total catch: TropFishR's ``lfqRaise(lfq, landings,
/// sampleWeight, by, a, b, LW_unit)``.
///
/// The sampled numbers of fish per length class are multiplied, sample by sample or year by
/// year, by the landings in kg over the weight of the sample(s): the measured weight
/// (``sample_weight``), or the weight estimated from the length-weight relationship, the sum of
/// ``catch * a * mid_lengths ** b``. Methods that need the numbers caught, such as
/// :func:`vpa_length`, take the raised catch; ELEFAN, the catch curve and the bootstrap take
/// the sampled numbers. :func:`vpa_length` raises the catch itself, given ``landings``.
///
/// Parameters
/// ----------
/// data : LfqData or dict
///     The data (R: ``lfq``): an :class:`LfqData`, or a dict of ``mid_lengths`` (R:
///     ``midLengths``), ``catch`` (a 1-dimensional array is R's catch vector, one sample; a
///     2-dimensional one R's matrix, a column per sample; a pandas DataFrame R's data frame)
///     and, optionally, ``dates`` (R: ``dates``, as :class:`LfqData` takes them; ``None`` or
///     left out is R's ``NULL``). The dates name the samples and give the years of
///     ``by="year"``; unless there is one per sample they are not used, as in R.
/// landings : float, array_like, dict or pandas.Series
///     The total landings (or catch) in kg: one value per sample (``by="sample"``) or per year
///     (``by="year"``). A dict or a pandas Series is R's named vector, its keys or index the
///     names (as ``str()`` writes them, so ``{2016: 240000}`` names the year 2016): by year,
///     named values are matched to the years by name, and others are taken in the order of the
///     years; by sample the names are ignored, as in R.
/// sample_weight : float, array_like, dict or pandas.Series, optional
///     The measured weight of the samples in kg (R: ``sampleWeight``), one value per sample or
///     year, as ``landings``. ``None`` (R's ``NULL``) estimates it from ``a`` and ``b``.
/// by : {"sample", "year"}, default "sample"
///     Raise each sample (column of the catch) by itself, or all the samples of a year with
///     one factor, the landings of the year over the weight of its samples.
/// a, b : float, optional
///     The length-weight relationship ``W = a L^b``, needed to estimate the sample weights.
///     R's ``lfq$par$a`` and ``lfq$a`` (its defaults) are given here: the data carries no
///     parameters.
/// LW_unit : {"kg", "g"}, default "kg"
///     The unit of the weight in the length-weight relationship (``a`` is divided by 1000 for
///     ``"g"``); R's ``match.arg()`` also takes the prefix ``"k"``. Used, as ``a`` and ``b``,
///     only when the sample weights are estimated, so another value raises only then.
///
/// Returns
/// -------
/// dict
///     ``Raised``: ``catch``, the raised catch (R: ``lfq$catch``), 1-dimensional for a catch
///     vector and else 2-dimensional (a row per length class, a column per sample), and
///     ``raising`` (R: ``lfq$raising``), the table of the samples or years: ``by``, ``group``
///     (the samples' dates, or their numbers without a date each, or the years),
///     ``landings``, ``sampleWeight``, ``estimated`` and ``factor``.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops, in R's order: a catch with another number of rows than length classes;
///     ``by="year"`` without a date per sample; ``landings`` (then ``sample_weight``) without
///     one value per sample or year, with names that miss a year, or missing, infinite or
///     negative; no ``a`` or ``b`` without ``sample_weight``; a sample or year with no weight
///     but landings. Also ``by`` other than R's values, and ``LW_unit`` likewise.
#[pyfunction]
#[pyo3(signature = (
    data, landings, *, sample_weight = None, by = "sample", a = None, b = None, LW_unit = "kg"
))]
#[allow(non_snake_case, clippy::too_many_arguments)] // R's arguments, by R's names
pub(crate) fn lfq_raise<'py>(
    py: Python<'py>,
    data: &Bound<'py, PyAny>,
    landings: &Bound<'py, PyAny>,
    sample_weight: Option<&Bound<'py, PyAny>>,
    by: &str,
    a: Option<f64>,
    b: Option<f64>,
    LW_unit: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let data = dated_length_data(data)?;
    let sample_weight = sample_weight
        .filter(|w| !w.is_none())
        .map(|w| per_group_arg("sample_weight", w))
        .transpose()?;
    let options = RaiseOptions {
        landings: per_group_arg("landings", landings)?,
        by: raise_by_arg(by)?,
        a,
        b,
        // lwUnitA() runs only when the sample weights are estimated
        lw_unit: match sample_weight {
            None => lw_unit_arg(LW_unit)?,
            Some(_) => core::LwUnit::Kg,
        },
        sample_weight,
    };
    let raised = py
        .detach(|| {
            core::lfq_raise(
                &data.mid_lengths,
                data.dates.as_deref(),
                data.catch.view(),
                &options,
            )
        })
        .map_err(core_error)?;
    let dict = PyDict::new(py);
    match raised.catch {
        RaisedCatch::Vector(v) => dict.set_item("catch", PyArray1::from_vec(py, v))?,
        RaisedCatch::Matrix(m) => dict.set_item("catch", matrix_array(py, m))?,
    }
    dict.set_item("raising", raising_dict(py, &raised.raising)?)?;
    Ok(dict)
}

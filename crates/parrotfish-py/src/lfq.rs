//! `parrotfish.LfqData`: [`parrotfish_core::LfqData`], TropFishR's `lfq` object; and
//! `parrotfish.lfq_create`, `lfq_modify` and `read_measurements_csv`
//! (`parrotfish_core::lfq`), which make and change it.

use numpy::PyArray1;
use parrotfish_core::lfq::{Aggregate, CreateOptions, LengthUnit, Measurements, ModifyOptions};
use pyo3::prelude::*;
use pyo3::types::{IntoPyDict, PyBool, PyBytes, PyDict, PyString, PyTuple, PyType};

use crate::convert::{
    dates_array, dates_vec, float_matrix, float_vec, matrix_array, one_date, optional_dates_array,
    optional_dates_vec, repr,
};
use crate::{core_error, invalid};

pub(crate) mod resample;

/// Length-frequency data: counts per length class and sampling date.
///
/// TropFishR's ``lfq`` object (``lfqCreate``), with its ``midLengths``, ``dates`` and
/// ``catch``: the catch matrix has one row per length class and one column per sample.
///
/// Parameters
/// ----------
/// mid_lengths : array_like of float, shape (n_lengths,)
///     Mid-lengths of the length classes (R: ``midLengths``); finite and strictly increasing.
/// dates : array_like of dates, shape (n_samples,)
///     Sampling dates (R: ``dates``): ``datetime.date``, ``numpy.datetime64``, ISO
///     ``"YYYY-MM-DD"`` strings, or anything else ``numpy.asarray(dates, dtype="datetime64")``
///     reads, as whole days. They need not be ordered or unique, as in R.
/// catch : array_like of float, shape (n_lengths, n_samples)
///     Counts (R: ``catch``); finite and non-negative, or missing (NaN or ``None``, R's
///     ``NA``). Any dtype, memory order or strides; the data is copied.
///
/// Raises
/// ------
/// ParrotfishError
///     If the shapes disagree, a mid-length is not finite or not larger than the one before
///     it, a count is negative or infinite, or a date is not a whole day. TropFishR checks
///     none of these.
#[pyclass(frozen, module = "parrotfish")]
pub(crate) struct LfqData {
    pub(crate) inner: parrotfish_core::LfqData,
}

impl LfqData {
    fn from_parts(
        mid_lengths: &Bound<'_, PyAny>,
        dates: &Bound<'_, PyAny>,
        catch: &Bound<'_, PyAny>,
    ) -> PyResult<Self> {
        let mid_lengths = float_vec("mid_lengths", mid_lengths)?;
        let dates = dates_vec("dates", dates)?;
        let catch = float_matrix("catch", catch)?;
        let inner = parrotfish_core::LfqData::new(mid_lengths, dates, catch).map_err(core_error)?;
        Ok(Self { inner })
    }

    fn from_csv_bytes(bytes: &[u8]) -> PyResult<Self> {
        let inner = parrotfish_core::LfqData::from_csv_reader(bytes).map_err(core_error)?;
        Ok(Self { inner })
    }
}

/// The contents of a file-like object, as bytes (UTF-8 for text).
fn read_all(file: &Bound<'_, PyAny>) -> PyResult<Vec<u8>> {
    let data = file.call_method0("read")?;
    if let Ok(text) = data.cast::<PyString>() {
        Ok(text.to_str()?.as_bytes().to_vec())
    } else {
        Ok(data.cast_into::<PyBytes>()?.as_bytes().to_vec())
    }
}

/// The contents of a path or of an open file (text or binary), as bytes.
fn read_source(source: &Bound<'_, PyAny>) -> PyResult<Vec<u8>> {
    if source.hasattr("read")? {
        return read_all(source);
    }
    let file = source
        .py()
        .import("builtins")?
        .call_method1("open", (source, "rb"))?;
    let bytes = read_all(&file);
    file.call_method0("close")?;
    bytes
}

#[pymethods]
impl LfqData {
    #[new]
    fn new(
        mid_lengths: &Bound<'_, PyAny>,
        dates: &Bound<'_, PyAny>,
        catch: &Bound<'_, PyAny>,
    ) -> PyResult<Self> {
        Self::from_parts(mid_lengths, dates, catch)
    }

    /// Reads length-frequency data in the wide CSV layout.
    ///
    /// A header of a label (any text) and the sampling dates (``YYYY-MM-DD``), then one row
    /// per length class: its mid-length and one count per date. Empty cells, ``NA`` and
    /// ``NaN`` are missing::
    ///
    ///     length,2024-01-15,2024-02-15
    ///     10.5,0,3
    ///     11.5,2,NA
    ///
    /// Parameters
    /// ----------
    /// source : str, os.PathLike or file-like
    ///     A path, or an open file (text or binary) to read. For CSV text in a string, use
    ///     ``from_csv_text``.
    ///
    /// Raises
    /// ------
    /// ParrotfishError
    ///     If the CSV is not in the wide layout, or its data is invalid (as ``LfqData``).
    /// OSError
    ///     If the file cannot be read.
    #[classmethod]
    fn from_csv(_cls: &Bound<'_, PyType>, source: &Bound<'_, PyAny>) -> PyResult<Self> {
        Self::from_csv_bytes(&read_source(source)?)
    }

    /// Reads length-frequency data from CSV text in the wide layout (see ``from_csv``).
    ///
    /// Raises
    /// ------
    /// ParrotfishError
    ///     If the CSV is not in the wide layout, or its data is invalid (as ``LfqData``).
    #[classmethod]
    fn from_csv_text(_cls: &Bound<'_, PyType>, text: &str) -> PyResult<Self> {
        Self::from_csv_bytes(text.as_bytes())
    }

    /// Length-frequency data from a wide pandas DataFrame.
    ///
    /// The index holds the mid-lengths and the columns the dates, as ``pandas.read_csv(path,
    /// index_col=0)`` reads the wide CSV layout. The column labels may be timestamps, dates or
    /// ISO strings (as ``LfqData``'s ``dates``); missing values (NaN, ``None``, ``pandas.NA``)
    /// are missing counts. pandas itself is not needed by parrotfish otherwise.
    ///
    /// Raises
    /// ------
    /// ParrotfishError
    ///     If the data is invalid (as ``LfqData``).
    /// TypeError
    ///     If ``frame`` is not a DataFrame.
    #[classmethod]
    fn from_pandas(_cls: &Bound<'_, PyType>, frame: &Bound<'_, PyAny>) -> PyResult<Self> {
        let py = frame.py();
        if !(frame.hasattr("index")? && frame.hasattr("columns")? && frame.hasattr("to_numpy")?) {
            return Err(pyo3::exceptions::PyTypeError::new_err(format!(
                "from_pandas needs a pandas DataFrame, got {}",
                frame.get_type().name()?
            )));
        }
        let kwargs = [
            ("dtype", "float64".into_pyobject(py)?.into_any()),
            ("na_value", f64::NAN.into_pyobject(py)?.into_any()),
        ]
        .into_py_dict(py)?;
        let catch = frame.call_method("to_numpy", (), Some(&kwargs))?;
        Self::from_parts(&frame.getattr("index")?, &frame.getattr("columns")?, &catch)
    }

    /// Mid-lengths of the length classes (R: ``midLengths``), a new float64 array.
    #[getter]
    fn mid_lengths<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        PyArray1::from_slice(py, self.inner.mid_lengths())
    }

    /// Sampling dates (R: ``dates``), a new ``datetime64[D]`` array.
    #[getter]
    fn dates<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        dates_array(py, self.inner.dates())
    }

    /// Counts, one row per length class and one column per sample (R: ``catch``), a new
    /// float64 array; NaN where missing.
    #[getter]
    fn catch<'py>(&self, py: Python<'py>) -> Bound<'py, numpy::PyArray2<f64>> {
        matrix_array(py, self.inner.catch().to_owned())
    }

    /// Number of length classes.
    #[getter]
    fn n_lengths(&self) -> usize {
        self.inner.n_lengths()
    }

    /// Number of samples.
    #[getter]
    fn n_samples(&self) -> usize {
        self.inner.n_samples()
    }

    fn __repr__(&self) -> String {
        let lengths = self.inner.mid_lengths();
        let dates = self.inner.dates();
        let (first, last) = (dates.iter().min(), dates.iter().max());
        format!(
            "LfqData({} length classes from {} to {}, {} samples from {} to {})",
            lengths.len(),
            lengths[0],
            lengths[lengths.len() - 1],
            dates.len(),
            first.expect("LfqData has at least one sample"),
            last.expect("LfqData has at least one sample"),
        )
    }

    /// Pickles as the arguments of the constructor.
    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyTuple>> {
        let py = slf.py();
        let this = slf.get();
        let args = (this.mid_lengths(py), this.dates(py)?, this.catch(py));
        (slf.get_type(), args).into_pyobject(py)
    }
}

/// A plus group (R: `plus_group`): a mid-length, or `None` or `False` for none (R's default
/// `FALSE`). `True`, R's interactive plus group, is not ported; a bool is checked first, as
/// Python's `True` would otherwise read as the mid-length 1.
fn plus_group(value: Option<&Bound<'_, PyAny>>) -> PyResult<Option<f64>> {
    let Some(value) = value.filter(|v| !v.is_none()) else {
        return Ok(None);
    };
    if let Ok(flag) = value.cast::<PyBool>() {
        return if flag.is_true() {
            Err(invalid(
                "plus_group=True, which asks for the plus group on R's console, is not ported; \
                 give the mid-length of the plus group",
            ))
        } else {
            Ok(None)
        };
    }
    value.extract::<f64>().map(Some).map_err(|_| {
        invalid(format!(
            "plus_group must be a mid-length, None or False, got {}",
            repr(value)
        ))
    })
}

/// Bins individual length measurements into length-frequency data: TropFishR's
/// ``lfqCreate(data, Lname, Dname, Fname, bin_size, Lmin = Lmin, length_unit, plus_group,
/// aggregate_dates)``.
///
/// R takes a data frame and the names of its columns; here the columns themselves:
/// ``lfq_create(data[Lname], data[Dname], data[Fname])``. The length classes start at ``lmin``
/// and are ``bin_size`` wide, up to the largest length plus ``bin_size``; each class holds the
/// lengths from its lower break up to the next, and the last every length from its break up.
/// Lengths of 0, missing lengths and missing dates are dropped. The samples are the sampling
/// dates (or months), in order. ``species``, ``stock``, ``comment`` and ``plot`` are not taken.
///
/// Parameters
/// ----------
/// lengths : array_like of float, shape (n,)
///     The length of each measurement, in ``length_unit`` (R: the ``Lname`` column); NaN is
///     missing.
/// dates : array_like of dates, shape (n,)
///     The sampling date of each measurement (R: the ``Dname`` column), as ``LfqData``'s
///     ``dates``; ``NaT`` or ``None`` is missing.
/// frequencies : array_like of float, shape (n,), optional
///     How many fish each measurement stands for (R: the ``Fname`` column); NaN is missing.
///     By default each measurement counts once.
/// bin_size : float, default 1
///     Width of the length classes, in cm (R: ``bin_size``).
/// lmin : float, default 0
///     Lower end of the first length class, in cm (R: ``Lmin``).
/// length_unit : {"cm", "mm", "m"}, default "cm"
///     Unit of the lengths, which are converted to cm (R: ``length_unit``).
/// plus_group : float, optional
///     The mid-length of a plus group, which collects its own and every larger class (R:
///     ``plus_group = c(TRUE, <mid-length>)``). ``None`` or ``False`` (R's default): none.
/// aggregate_dates : bool, default False
///     Lump the samples of each month into one, dated the 15th (R: ``aggregate_dates``).
///
/// Returns
/// -------
/// LfqData
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: a length below ``lmin``, ``lmin`` missing or above every length plus
///     ``bin_size``, no measurements left, an infinite length, too many classes (more than
///     10^6 here), a plus group that is not a mid-length. Also, where R has no sensible
///     result: columns of different lengths, a ``bin_size`` that is not finite and positive,
///     a negative or infinite frequency, a ``length_unit`` other than the three (R reads it as
///     cm), and ``plus_group=True`` (not ported).
#[pyfunction]
#[pyo3(signature = (
    lengths, dates, frequencies = None, *, bin_size = 1.0, lmin = 0.0, length_unit = "cm",
    plus_group = None, aggregate_dates = false
))]
#[allow(clippy::too_many_arguments)] // R's arguments
pub(crate) fn lfq_create(
    py: Python<'_>,
    lengths: &Bound<'_, PyAny>,
    dates: &Bound<'_, PyAny>,
    frequencies: Option<&Bound<'_, PyAny>>,
    bin_size: f64,
    lmin: f64,
    length_unit: &str,
    plus_group: Option<&Bound<'_, PyAny>>,
    aggregate_dates: bool,
) -> PyResult<LfqData> {
    let data = Measurements {
        dates: optional_dates_vec("dates", dates)?,
        lengths: float_vec("lengths", lengths)?,
        frequencies: frequencies
            .filter(|f| !f.is_none())
            .map(|f| float_vec("frequencies", f))
            .transpose()?,
    };
    let length_unit = match length_unit {
        "cm" => LengthUnit::Cm,
        "mm" => LengthUnit::Mm,
        "m" => LengthUnit::M,
        other => {
            return Err(invalid(format!(
                "length_unit must be \"cm\", \"mm\" or \"m\", got \"{other}\""
            )));
        }
    };
    let options = CreateOptions {
        bin_size,
        lmin,
        length_unit,
        aggregate_dates,
        plus_group: self::plus_group(plus_group)?,
    };
    let inner = py
        .detach(|| parrotfish_core::lfq::lfq_create(&data, &options))
        .map_err(core_error)?;
    Ok(LfqData { inner })
}

/// Modifies length-frequency data: TropFishR's ``lfqModify(lfq, bin_size, aggregate,
/// plus_group, minDate, maxDate, years, Lmin, Lmax)``.
///
/// In R's order, whatever the order of the arguments: keeps the samples from ``min_date``, up
/// to ``max_date`` and of ``years``, and the length classes from ``lmin`` up to ``lmax``;
/// re-bins into classes ``bin_size`` wide from 0, dropping empty classes at both ends; sums the
/// samples per year, quarter or month, dropping empty classes at both ends; and makes the plus
/// group. Missing counts become 0, except after ``min_date``, which takes them from the data
/// again, as R does. ``par``, ``vectorise_catch`` (``aggregate="year"`` does the same), ``lfq2``
/// and the interactive and ``"Linf"`` plus groups are not taken. The default changes nothing.
///
/// Parameters
/// ----------
/// lfq : LfqData
///     The length-frequency data (R: ``lfq``).
/// bin_size : float, optional
///     Width of the new length classes, from 0 (R: ``bin_size``); at least the width of the
///     classes. ``None`` (R's ``NA``): no re-binning.
/// aggregate : {"year", "quarter", "month"}, optional
///     Sum the samples per year (dated 1 January), quarter (dated 15 February, May, August or
///     November) or month (dated the 15th) (R: ``aggregate``). ``None`` (R's ``NA``): none.
/// plus_group : float, optional
///     The mid-length of a plus group, which collects its own and every larger class (R:
///     ``plus_group``). ``None`` or ``False`` (R's default): none.
/// min_date, max_date : date, optional
///     Keep the samples from, and up to, these dates (R: ``minDate``, ``maxDate``), read as
///     ``LfqData``'s ``dates``.
/// years : int or sequence of int, optional
///     Keep the samples of these years (R: ``years``). ``None`` or empty: all.
/// lmin, lmax : float, optional
///     Keep the length classes with mid-lengths from, and up to, these (R: ``Lmin``,
///     ``Lmax``).
///
/// Returns
/// -------
/// LfqData
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: a ``bin_size`` narrower than the classes, infinite, or making too many
///     classes; re-binning one length class, negative mid-lengths or two samples of one date;
///     a step R cannot take once the catch has dropped to a vector (one sample or one length
///     class left); aggregated counts that are all zero or missing; a plus group that is not a
///     mid-length. Also, where R returns data without samples or length classes, or a catch
///     that fits neither: subsets that leave nothing, and a plus group of one length class
///     over several samples; and ``plus_group=True`` (not ported).
#[pyfunction]
#[pyo3(signature = (
    lfq, *, bin_size = None, aggregate = None, plus_group = None, min_date = None,
    max_date = None, years = None, lmin = None, lmax = None
))]
#[allow(clippy::too_many_arguments)] // R's arguments
pub(crate) fn lfq_modify(
    py: Python<'_>,
    lfq: &Bound<'_, LfqData>,
    bin_size: Option<f64>,
    aggregate: Option<&str>,
    plus_group: Option<&Bound<'_, PyAny>>,
    min_date: Option<&Bound<'_, PyAny>>,
    max_date: Option<&Bound<'_, PyAny>>,
    years: Option<&Bound<'_, PyAny>>,
    lmin: Option<f64>,
    lmax: Option<f64>,
) -> PyResult<LfqData> {
    let date = |name: &str, value: Option<&Bound<'_, PyAny>>| {
        value
            .filter(|v| !v.is_none())
            .map(|v| one_date(name, v))
            .transpose()
    };
    let aggregate = match aggregate {
        None => None,
        Some("year") => Some(Aggregate::Year),
        Some("quarter") => Some(Aggregate::Quarter),
        Some("month") => Some(Aggregate::Month),
        // R's message (lfqModify.R, line 366)
        Some(_) => {
            return Err(invalid(
                "aggregate has to be either NA, \"year\", \"quarter\", or \"month\"",
            ));
        }
    };
    let years = match years.filter(|y| !y.is_none()) {
        None => Vec::new(),
        Some(y) => match y.extract::<i32>() {
            Ok(year) => vec![year],
            Err(_) => y.extract::<Vec<i32>>().map_err(|_| {
                invalid(format!(
                    "years must be a year or a sequence of years (integers), got {}",
                    repr(y)
                ))
            })?,
        },
    };
    let options = ModifyOptions {
        bin_size,
        aggregate,
        plus_group: self::plus_group(plus_group)?,
        min_date: date("min_date", min_date)?,
        max_date: date("max_date", max_date)?,
        years,
        lmin,
        lmax,
    };
    let lfq = &lfq.get().inner;
    let inner = py
        .detach(|| parrotfish_core::lfq::lfq_modify(lfq, &options))
        .map_err(core_error)?;
    Ok(LfqData { inner })
}

/// The dictionary [`read_measurements_csv`] returns.
fn measurements_dict<'py>(py: Python<'py>, data: &Measurements) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("lengths", PyArray1::from_slice(py, &data.lengths))?;
    dict.set_item("dates", optional_dates_array(py, &data.dates)?)?;
    match &data.frequencies {
        Some(f) => dict.set_item("frequencies", PyArray1::from_slice(py, f))?,
        None => dict.set_item("frequencies", py.None())?,
    }
    Ok(dict)
}

/// Reads individual length measurements in the long CSV layout, the input of
/// :func:`lfq_create`.
///
/// A header naming the columns ``date`` (``YYYY-MM-DD``), ``length`` and, optionally,
/// ``frequency``, in any order (other columns are ignored), then one row per measurement.
/// Empty cells, ``NA`` and ``NaN`` are missing::
///
///     date,length,frequency
///     2024-01-15,10.5,2
///     2024-01-15,12,1
///     2024-02-15,NA,1
///
/// The values are not checked here but by :func:`lfq_create`, which drops the rows with a
/// missing date or length, as R's ``lfqCreate`` does.
///
/// Parameters
/// ----------
/// source : str, os.PathLike or file-like
///     A path, or an open file (text or binary) to read. For CSV text in a string, use
///     ``read_measurements_csv_text``.
///
/// Returns
/// -------
/// dict
///     ``lengths`` (float64, NaN where missing), ``dates`` (``datetime64[D]``, ``NaT`` where
///     missing) and ``frequencies`` (float64, or ``None`` without a ``frequency`` column): the
///     arguments of :func:`lfq_create`, so ``lfq_create(**read_measurements_csv(path))``.
///
/// Raises
/// ------
/// ParrotfishError
///     If the CSV is not in the long layout: no ``date`` or ``length`` column, a date or a
///     number that does not parse; the message gives the line.
/// OSError
///     If the file cannot be read.
#[pyfunction]
pub(crate) fn read_measurements_csv<'py>(
    source: &Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyDict>> {
    let bytes = read_source(source)?;
    let data = Measurements::from_csv_reader(bytes.as_slice()).map_err(core_error)?;
    measurements_dict(source.py(), &data)
}

/// Reads individual length measurements from CSV text in the long layout (see
/// ``read_measurements_csv``).
///
/// Raises
/// ------
/// ParrotfishError
///     If the CSV is not in the long layout.
#[pyfunction]
pub(crate) fn read_measurements_csv_text<'py>(
    py: Python<'py>,
    text: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let data = Measurements::from_csv_str(text).map_err(core_error)?;
    measurements_dict(py, &data)
}

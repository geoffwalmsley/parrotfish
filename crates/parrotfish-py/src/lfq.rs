//! `parrotfish.LfqData`: [`parrotfish_core::LfqData`], TropFishR's `lfq` object.

use numpy::PyArray1;
use pyo3::prelude::*;
use pyo3::types::{IntoPyDict, PyBytes, PyString, PyTuple, PyType};

use crate::convert::{dates_array, dates_vec, float_matrix, float_vec, matrix_array};
use crate::core_error;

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
        let bytes = if source.hasattr("read")? {
            read_all(source)?
        } else {
            let file = source
                .py()
                .import("builtins")?
                .call_method1("open", (source, "rb"))?;
            let bytes = read_all(&file);
            file.call_method0("close")?;
            bytes?
        };
        Self::from_csv_bytes(&bytes)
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

//! `parrotfish.elefan`: ELEFAN (`parrotfish_core::elefan`).

use parrotfish_core::elefan::{RestructureOptions, lfq_restructure};
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::convert::matrix_array;
use crate::lfq::LfqData;
use crate::{core_error, invalid};

/// Restructures length-frequency data: TropFishR's ``lfqRestructure(lfq, MA, addl.sqrt)``.
///
/// Scores each sample's counts against a moving average, following Gayanilo (1997): positive
/// scores mark peaks (likely cohorts), negative ones troughs. Missing counts count as zero.
/// The first step of ELEFAN.
///
/// Parameters
/// ----------
/// lfq : LfqData
///     The length-frequency data (R: ``lfq``).
/// ma : int, default 5
///     How many length classes the moving average spans (R: ``MA``); odd.
/// addl_sqrt : bool, default False
///     Divide the positive scores by ``sqrt(1 + 2 / count)`` (Brey et al. 1988), to weaken
///     peaks made of few fish (R: ``addl.sqrt``).
///
/// Returns
/// -------
/// dict
///     What ``lfqRestructure`` adds to the ``lfq`` list: ``rcounts`` (float64, shaped like
///     ``lfq.catch``: the restructured scores), ``peaks_mat`` (int64, the same shape: each run
///     of positive scores numbered uniquely, 0 elsewhere), ``asp`` (float: R's ``ASP``, the
///     available sum of peaks), ``ma`` and ``addl_sqrt``.
///
/// Raises
/// ------
/// ParrotfishError
///     If ``ma`` is even or negative, or a sample has only zero or missing counts (R stops for
///     both, except a negative ``MA``, from which it computes nonsense).
#[pyfunction]
#[pyo3(signature = (lfq, ma = 5, addl_sqrt = false))]
pub(crate) fn restructure<'py>(
    py: Python<'py>,
    lfq: &Bound<'py, LfqData>,
    ma: i64,
    addl_sqrt: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let ma = usize::try_from(ma)
        .map_err(|_| invalid(format!("MA must be an odd integer of at least 1, got {ma}")))?;
    let lfq = &lfq.get().inner;
    let r = py
        .detach(|| lfq_restructure(lfq, RestructureOptions { ma, addl_sqrt }))
        .map_err(core_error)?;
    let peaks_mat = r
        .peaks_mat
        .mapv(|v| i64::try_from(v).expect("a run number fits in i64"));
    let dict = PyDict::new(py);
    dict.set_item("rcounts", matrix_array(py, r.rcounts))?;
    dict.set_item("peaks_mat", matrix_array(py, peaks_mat))?;
    dict.set_item("asp", r.asp)?;
    dict.set_item("ma", r.ma)?;
    dict.set_item("addl_sqrt", r.addl_sqrt)?;
    Ok(dict)
}

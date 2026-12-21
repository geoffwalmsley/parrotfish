//! `m_stoch_then`: natural mortality of Then et al.'s growth-based model for each resample of
//! a bootstrapped growth analysis, TropFishR's `MstochThen`
//! (`parrotfish_core::mortality::m_stoch_then`).
//!
//! The boot object is read as the other `_boot` functions read it ([`crate::boot`]), but every
//! column of `boot_raw` goes to the core, which checks for `Linf` and `K` (R's `checkBoot`) and
//! for one seed per resample itself. The result is converted in one function
//! ([`m_stoch_then_dict`]).

use numpy::PyArray1;
use parrotfish_core::mortality::{self as core, MStochThen, MStochThenOptions};
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::boot::{BootRaw, mapping, seeds_or_empty, summaries_into};
use crate::convert::whole;
use crate::core_error;

/// The result as a dict: the column R adds to `boot$bootRaw` and its summaries.
fn m_stoch_then_dict<'py>(py: Python<'py>, m: &MStochThen) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("M_Then", PyArray1::from_slice(py, &m.m_then))?;
    summaries_into(&dict, &[("M_Then", &m.summary)])?;
    Ok(dict)
}

/// Natural mortality for each resample of a bootstrapped growth analysis, with the
/// uncertainty of the estimator: TropFishR's ``MstochThen(boot, resid, seed, CI)``.
///
/// Then et al.'s (2015) growth-based model ``M = a K^b Linf^c`` (:func:`m_empirical`'s
/// ``"Then_growth"``) was refitted to 2000 bootstrap samples of their data; TropFishR keeps the
/// coefficient sets and the residuals of the fit to all data, embedded here. For each
/// resample, after R's ``set.seed`` of its seed, one coefficient set is drawn, and with
/// ``resid`` one residual (on the log scale), so every M is TropFishR's.
///
/// Parameters
/// ----------
/// boot : dict
///     A bootstrap result, as :func:`parrotfish.elefan.fit_ga_boot` or
///     :func:`parrotfish.elefan.fit_sa_boot` returns (R: ``boot``, an ``lfqBoot``):
///     ``boot_raw``, a dict of a sequence of numbers per estimate with at least ``Linf`` and
///     ``K`` (the other columns are only checked for their length), and ``seed``, the seed of
///     each resample (not used with ``seed``; ``None`` or left out is R's ``NULL``). Other keys
///     are ignored.
/// resid : bool, default False
///     Multiply each M by ``exp()`` of a residual drawn from those of the fit, for the scatter
///     of species around the model (R: ``resid``).
/// seed : int, optional
///     Resample ``x`` (from 1) uses ``set.seed(seed + x)``. ``None`` (R's default ``NULL``):
///     the resamples' own seeds, ``boot["seed"]``.
/// ci : float, default 95
///     The confidence level of the interval, in percent (R: ``CI``).
///
/// Returns
/// -------
/// dict
///     ``MStochThen``: what R adds to the boot object: ``M_Then``, a float64 array, each
///     resample's M (NaN where its ``Linf`` or ``K`` is), the column R adds to
///     ``boot$bootRaw``; and its summary (``bootUniSummary``), as R adds it to ``maxDen``,
///     ``median`` and ``CI``: ``max_den``, ``median`` and ``ci`` (``(lo, up)``), dicts keyed
///     by ``"M_Then"``.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: ``boot_raw`` without ``Linf`` or ``K`` (R's message); without ``seed``,
///     ``boot["seed"]`` of another length than the columns; a ``seed + x`` above 2147483647
///     or of -2147483648 (R's ``NA``). Also, where R has no defined result: ``boot_raw``
///     columns of different lengths, and columns or seeds that are not numbers.
#[pyfunction]
#[pyo3(signature = (boot, *, resid = false, seed = None, ci = 95.0))]
pub(crate) fn m_stoch_then<'py>(
    py: Python<'py>,
    boot: &Bound<'py, PyAny>,
    resid: bool,
    seed: Option<i64>,
    ci: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let boot = mapping("boot", boot)?;
    let raw = BootRaw::of(boot)?;
    // every column, in order: the core checks for Linf and K, and their lengths
    let mut columns = Vec::new();
    for name in raw.names()? {
        if let Some(column) = raw.column(&name)? {
            columns.push((name, column));
        }
    }
    let boot_raw: Vec<(&str, &[f64])> = columns
        .iter()
        .map(|(n, c)| (n.as_str(), c.as_slice()))
        .collect();
    let boot_seed = seeds_or_empty(boot)?;
    let options = MStochThenOptions {
        resid,
        seed: seed
            .map(|s| whole("seed", s, "-2147483648 to 2147483647"))
            .transpose()?,
        ci,
    };
    let m = py
        .detach(|| core::m_stoch_then(&boot_raw, &boot_seed, &options))
        .map_err(core_error)?;
    m_stoch_then_dict(py, &m)
}

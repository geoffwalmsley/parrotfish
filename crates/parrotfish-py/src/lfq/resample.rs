//! `lfq_resample`: TropFishR's `lfqResample` (`parrotfish_core::lfq::{lfq_resample,
//! lfq_resample_seeds}`).

use parrotfish_core::rrandom::RRng;
use pyo3::prelude::*;
use pyo3::types::PyList;

use crate::boot::{mapping, seeds};
use crate::lfq::LfqData;
use crate::{core_error, invalid};

/// Resamples length-frequency data: TropFishR's ``lfqResample(lfq, sampSize, boot)``.
///
/// Each sample's fish are drawn again, with replacement, in proportion to its counts, with R's
/// ``sample()``, and counted into the length classes with R's ``hist()``: the first step of
/// each resample of :func:`parrotfish.elefan.fit_ga_boot` and
/// :func:`parrotfish.elefan.fit_sa_boot`. With the same seed, the counts are R's, draw for
/// draw.
///
/// R draws from its session's generator; here the generator is set first, with ``seed``
/// (``set.seed(seed); lfqResample(lfq)``), or with each seed of ``boot``.
///
/// Parameters
/// ----------
/// lfq : LfqData
///     The length-frequency data (R: ``lfq``): sampled numbers of fish.
/// samp_size : float, optional
///     How many fish to draw for every sample (R: ``sampSize``), rounded half to even; ``None``
///     or NaN (R's ``NA``) draws as many as the sample has.
/// seed : int, optional
///     The seed of R's generator, set before the resampling (``set.seed(seed)``), from
///     -2147483647 to 2147483647.
/// boot : dict, optional
///     A bootstrap result with the seed of each resample as ``seed`` (R: ``boot``, an
///     ``lfqBoot``), such as :func:`parrotfish.elefan.fit_ga_boot`'s or
///     :func:`parrotfish.elefan.fit_sa_boot`'s: the data set of each resample, before
///     ``bin_size``'s re-binning, is made again from its seed.
///
/// Returns
/// -------
/// LfqData or list of LfqData
///     The resampled data (the same mid-lengths and dates) with ``seed``; a list of them, one
///     per seed, with ``boot``.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: one length class, a sample size that is missing (a missing count),
///     negative or above 2147483647, a sample of zeros; a ``boot`` without seeds. Also unless
///     exactly one of ``seed`` and ``boot`` is given.
#[pyfunction]
#[pyo3(signature = (lfq, *, samp_size = None, seed = None, boot = None))]
pub(crate) fn lfq_resample<'py>(
    py: Python<'py>,
    lfq: &Bound<'py, LfqData>,
    samp_size: Option<f64>,
    seed: Option<i64>,
    boot: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let lfq = &lfq.get().inner;
    match (seed, boot.filter(|b| !b.is_none())) {
        (Some(seed), None) => {
            let seed = i32::try_from(seed).map_err(|_| {
                invalid(format!(
                    "seed must be an integer from -2147483647 to 2147483647, got {seed}"
                ))
            })?;
            let inner = py
                .detach(|| {
                    let mut rng = RRng::set_seed(seed)?;
                    parrotfish_core::lfq::lfq_resample(lfq, samp_size, &mut rng)
                })
                .map_err(core_error)?;
            Ok(Bound::new(py, LfqData { inner })?.into_any())
        }
        (None, Some(boot)) => {
            let seeds = seeds(mapping("boot", boot)?)?;
            let sets = py
                .detach(|| parrotfish_core::lfq::lfq_resample_seeds(lfq, samp_size, &seeds))
                .map_err(core_error)?;
            let sets = sets
                .into_iter()
                .map(|inner| Bound::new(py, LfqData { inner }))
                .collect::<PyResult<Vec<_>>>()?;
            Ok(PyList::new(py, sets)?.into_any())
        }
        (Some(_), Some(_)) => Err(invalid("give seed or boot, not both")),
        // R would draw from its session's generator, which Python has not
        (None, None) => Err(invalid(
            "give seed (set.seed(seed) before the resampling) or boot (the seeds of a bootstrap \
             run)",
        )),
    }
}

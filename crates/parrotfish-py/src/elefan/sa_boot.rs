//! `fit_sa_boot`: the bootstrapped `ELEFAN_SA` (`ELEFAN_SA_boot`),
//! `parrotfish_core::elefan::elefan_sa_boot`. Its summary is `boot_summary` (`super::boot`).
//!
//! Each result is converted in one function ([`boot_dict`], [`boot_fit_dict`]), so a change of
//! the core's types changes one place.

use numpy::PyArray1;
use parrotfish_core::elefan::{
    ElefanSaBoot, ElefanSaBootOptions, SaBootFit, SaBootProgress, elefan_sa_boot,
};
use parrotfish_core::gensa::GENSA_SEED;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use super::{InitPar, sa_options, sa_progress_dict, sa_stop_name, seed_arg};
use crate::convert::count;
use crate::lfq::LfqData;
use crate::progress::Progress;

/// Bootstrapped growth parameters by simulated annealing: TropFishR's ``ELEFAN_SA_boot``.
///
/// For each resample ``x`` from 1 to ``nresamp``: sets R's generator with ``set.seed(seed +
/// x)``, resamples the data (``lfqResample``, :func:`parrotfish.lfq_resample`) and fits
/// :func:`fit_sa` to it. GenSA draws from its own generator, which R's GenSA always seeds the
/// same way, so ``seed`` reaches the resampling only. With ``maxit`` and ``sa_time=None``, each
/// resample's estimates are TropFishR's, bit for bit; with a time limit, each resample's
/// annealing stops after ``sa_time`` seconds of its own, as in R.
///
/// The summary TropFishR's ``ELEFAN_SA_boot`` returns besides the fits (``maxDen``,
/// ``median``, ``CI``, ``multiCI``) is :func:`boot_summary` of this result, computed separately
/// so that a run stopped early keeps its fits:
/// ``boot_summary(fit_sa_boot(lfq, agemax=a, ...), agemax=a)`` is R's ``ELEFAN_SA_boot(lfq,
/// agemax = a, ...)``. ``parallel``, ``no_cores``, ``clusterType`` and ``outfile`` are not taken
/// (R's parallel run gives the same fits; ``progress`` replaces ``outfile``).
///
/// The fit runs without the GIL, so other Python threads run meanwhile. Ctrl-C stops it
/// between temperature steps and raises ``KeyboardInterrupt``.
///
/// Parameters
/// ----------
/// lfq : LfqData
///     The length-frequency data (R: ``lfq``): sampled numbers of fish.
/// seasonalised, init_par, low_par, up_par, sa_temp, maxit, ma, addl_sqrt, agemax, flagging_out
///     As :func:`fit_sa`, with the same defaults, passed to ``ELEFAN_SA`` for each resample.
/// sa_time : float or None, default 60
///     As :func:`fit_sa`: the time limit of each resample's annealing, in seconds (R:
///     ``SA_time``), measured with the system's monotonic clock (R measures CPU time).
/// nresamp : int, default 200
///     The number of resamples (R: ``nresamp``).
/// seed : int, optional
///     Resample ``x`` uses ``set.seed(seed + x)`` (R: ``seed``), from -2147483647 to
///     2147483647. With ``None``, a seed is drawn and returned as ``base_seed``.
/// progress : callable, optional
///     Called with the GIL, with a dict: after each temperature step of each resample's
///     annealing, ``kind`` ``"iteration"``, ``resample`` (``x``, from 1), ``nresamp`` and what
///     :func:`fit_sa`'s ``progress`` gets (``iter``, ``maxit``, ``temperature``,
///     ``evaluations``, ``Rn_max``, ``par``); and once per resample when it is done (where R
///     writes "resamp x completed" to ``outfile``), ``kind`` ``"resample"``, ``resample``,
///     ``nresamp`` and ``fit``, its estimates (a dict as one row of the result). If it returns
///     ``False`` the run stops there and returns the fits so far (``cancelled`` is true; the
///     resample whose annealing it stopped is dropped, as its fit is not R's); if it raises,
///     the run stops and the exception propagates. Any other return value goes on.
///
/// Returns
/// -------
/// dict
///     What ``ELEFAN_SA_boot`` returns but its summary: ``boot_raw`` (R's ``bootRaw``, a dict
///     of float64 arrays, a value per resample: ``Linf``, ``K``, ``t_anchor``, ``C`` and
///     ``ts`` when ``seasonalised``, ``phiL`` and ``agemax``), ``seed`` (int64, each
///     resample's seed, ``seed + x``; R's ``seed``) and ``Rn_max`` (each fit's score,
///     unrounded: :func:`boot_summary` rounds it to 3 decimals, as R returns it); and what R
///     does not return: ``seasonalised``, ``base_seed`` (the seed given or drawn),
///     ``cancelled`` (the run stopped before its last resample), and per resample ``ncohort``,
///     ``evaluations`` (of the score) and ``iter`` (GenSA's step when the annealing stopped;
///     int64) and ``stop`` (as :func:`fit_sa`'s: ``"maxit"``, ``"sa_time"`` or
///     ``"max_call"``).
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: ``nresamp`` 0, a ``seed + x`` above 2147483647, a sample of zeros
///     (``lfqResample``), and :func:`fit_sa`'s errors at the first resample that has them.
/// KeyboardInterrupt
///     On Ctrl-C (``SIGINT``) during the run.
#[pyfunction]
#[pyo3(signature = (
    lfq,
    *,
    seasonalised = false,
    init_par = InitPar::RDefault,
    low_par = None,
    up_par = None,
    nresamp = 200,
    sa_time = Some(60.0),
    sa_temp = 1e5,
    maxit = None,
    ma = 5,
    addl_sqrt = false,
    agemax = None,
    flagging_out = true,
    seed = None,
    progress = None,
))]
// The defaults that are not Python literals in the signature above, for `help()` and stubtest
#[pyo3(text_signature = "(lfq, *, seasonalised=False, \
    init_par={'Linf': 50, 'K': 0.5, 't_anchor': 0.5, 'C': 0, 'ts': 0}, low_par=None, up_par=None, \
    nresamp=200, sa_time=60.0, sa_temp=100000.0, maxit=None, ma=5, addl_sqrt=False, \
    agemax=None, flagging_out=True, seed=None, progress=None)")]
#[allow(clippy::too_many_arguments)] // TropFishR's arguments
pub(crate) fn fit_sa_boot<'py>(
    py: Python<'py>,
    lfq: &Bound<'py, LfqData>,
    seasonalised: bool,
    init_par: InitPar,
    low_par: Option<&Bound<'py, PyAny>>,
    up_par: Option<&Bound<'py, PyAny>>,
    nresamp: i64,
    sa_time: Option<f64>,
    sa_temp: f64,
    maxit: Option<i64>,
    ma: i64,
    addl_sqrt: bool,
    agemax: Option<f64>,
    flagging_out: bool,
    seed: Option<i64>,
    progress: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let options = ElefanSaBootOptions {
        // ELEFAN_SA_boot has no nb.stop.improvement, and R's GenSA always uses its own seed
        sa: sa_options(
            py,
            seasonalised,
            &init_par,
            low_par,
            up_par,
            [sa_time, Some(sa_temp)],
            [maxit, None],
            ma,
            addl_sqrt,
            agemax,
            flagging_out,
            i64::from(GENSA_SEED),
        )?,
        nresamp: count("nresamp", nresamp)?,
    };
    let seed = seed_arg(py, seed)?;
    let fitted = if seasonalised { 5 } else { 3 };
    let mut progress = Progress::new(progress)?;
    let lfq = &lfq.get().inner;
    let result = py.detach(|| {
        // The core calls the monitor no more once it has stopped the run.
        let mut monitor =
            |p: &SaBootProgress<'_>| progress.report(|py| progress_dict(py, p, fitted));
        elefan_sa_boot(lfq, &options, seed, &mut monitor)
    });
    let boot = progress.finish(result)?;
    boot_dict(py, &boot)
}

/// What `progress` gets: a temperature step of a resample, or a resample's fit.
fn progress_dict<'py>(
    py: Python<'py>,
    p: &SaBootProgress<'_>,
    fitted: usize,
) -> PyResult<Bound<'py, PyDict>> {
    match p {
        SaBootProgress::Iteration {
            x,
            nresamp,
            progress,
        } => {
            let step = sa_progress_dict(py, progress, fitted)?;
            let info = PyDict::new(py);
            info.set_item("kind", "iteration")?;
            info.set_item("resample", x)?;
            info.set_item("nresamp", nresamp)?;
            info.update(step.as_mapping())?;
            Ok(info)
        }
        SaBootProgress::Resample { nresamp, fit } => {
            let info = PyDict::new(py);
            info.set_item("kind", "resample")?;
            info.set_item("resample", fit.x)?;
            info.set_item("nresamp", nresamp)?;
            info.set_item("fit", boot_fit_dict(py, fit)?)?;
            Ok(info)
        }
    }
}

/// One resample's fit, as a dict: a row of the result.
fn boot_fit_dict<'py>(py: Python<'py>, fit: &SaBootFit) -> PyResult<Bound<'py, PyDict>> {
    let p = &fit.par;
    let dict = crate::convert::growth_dict(py, &[p.linf, p.k, p.t_anchor, p.c, p.ts])?;
    dict.set_item("phiL", fit.phi_l)?;
    dict.set_item("agemax", fit.agemax)?;
    dict.set_item("seed", fit.seed)?;
    dict.set_item("Rn_max", fit.rn_max)?;
    dict.set_item("ncohort", fit.ncohort)?;
    dict.set_item("evaluations", fit.evaluations)?;
    dict.set_item("iter", fit.iterations)?;
    dict.set_item("stop", sa_stop_name(fit.stop))?;
    Ok(dict)
}

/// The dictionary [`fit_sa_boot`] returns.
fn boot_dict<'py>(py: Python<'py>, boot: &ElefanSaBoot) -> PyResult<Bound<'py, PyDict>> {
    let fits = &boot.fits;
    let column = |f: fn(&SaBootFit) -> f64| PyArray1::from_vec(py, fits.iter().map(f).collect());
    let raw = PyDict::new(py);
    raw.set_item("Linf", column(|f| f.par.linf))?;
    raw.set_item("K", column(|f| f.par.k))?;
    raw.set_item("t_anchor", column(|f| f.par.t_anchor))?;
    if boot.seasonalised {
        raw.set_item("C", column(|f| f.par.c))?;
        raw.set_item("ts", column(|f| f.par.ts))?;
    }
    raw.set_item("phiL", column(|f| f.phi_l))?;
    raw.set_item("agemax", column(|f| f.agemax))?;
    let dict = PyDict::new(py);
    dict.set_item("boot_raw", raw)?;
    let ints = |f: &dyn Fn(&SaBootFit) -> i64| PyArray1::from_vec(py, fits.iter().map(f).collect());
    dict.set_item("seed", ints(&|f| i64::from(f.seed)))?;
    dict.set_item("Rn_max", column(|f| f.rn_max))?;
    dict.set_item("seasonalised", boot.seasonalised)?;
    dict.set_item("base_seed", boot.seed)?;
    dict.set_item("cancelled", boot.cancelled)?;
    let whole = |n: usize| i64::try_from(n).unwrap_or(i64::MAX);
    dict.set_item("ncohort", ints(&|f| whole(f.ncohort)))?;
    dict.set_item("evaluations", ints(&|f| whole(f.evaluations)))?;
    dict.set_item("iter", ints(&|f| i64::from(f.iterations)))?;
    let stops: Vec<&str> = fits.iter().map(|f| sa_stop_name(f.stop)).collect();
    dict.set_item("stop", PyList::new(py, stops)?)?;
    Ok(dict)
}

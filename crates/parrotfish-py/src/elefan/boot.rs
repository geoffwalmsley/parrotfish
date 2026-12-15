//! `fit_ga_boot` and `boot_summary`: the bootstrapped `ELEFAN_GA` (`ELEFAN_GA_boot`) and its
//! summary (`bootSummary`), `parrotfish_core::elefan::{elefan_ga_boot, boot_summary}`.
//!
//! Each result is converted in one function ([`boot_dict`], [`boot_fit_dict`],
//! [`summary_dict`]), so a change of the core's types changes one place.

use std::ops::ControlFlow;

use ndarray::{Array2, ShapeBuilder};
use numpy::PyArray1;
use parrotfish_core::elefan::{
    BootFit, BootProgress, BootSummary, BootSummaryOptions, ElefanGaBoot, ElefanGaBootOptions,
    GrowthParams, elefan_ga_boot,
};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use super::{ga_options, ga_stop_name, seed_arg};
use crate::boot::{BootRaw, item, mapping, same_length};
use crate::convert::{count, float_values, matrix_array};
use crate::lfq::LfqData;
use crate::progress::Progress;
use crate::{core_error, invalid};

/// Bootstrapped growth parameters by a genetic algorithm: TropFishR's ``ELEFAN_GA_boot``.
///
/// For each resample ``x`` from 1 to ``nresamp``: sets R's generator with ``set.seed(seed +
/// x)``, resamples the data (``lfqResample``, :func:`parrotfish.lfq_resample`), re-bins it with
/// ``bin_size`` if given, and fits :func:`fit_ga` to it, continuing the same stream of random
/// numbers. Every draw is R's: with the same data, settings and seed, each resample's estimates
/// are TropFishR's, bit for bit.
///
/// The summary TropFishR's ``ELEFAN_GA_boot`` returns besides the fits (``maxDen``,
/// ``median``, ``CI``, ``multiCI``) is :func:`boot_summary` of this result, computed separately
/// so that a run stopped early keeps its fits:
/// ``boot_summary(fit_ga_boot(lfq, agemax=a, ...), agemax=a)`` is R's ``ELEFAN_GA_boot(lfq,
/// agemax = a, ...)``. ``parallel``, ``no_cores``, ``clusterType`` and ``outfile`` are not taken
/// (R's parallel run gives the same fits; ``progress`` replaces ``outfile``).
///
/// The fit runs without the GIL, so other Python threads run meanwhile, and each generation's
/// fitness is evaluated on all cores. Ctrl-C stops it between generations and raises
/// ``KeyboardInterrupt``.
///
/// Parameters
/// ----------
/// lfq : LfqData
///     The length-frequency data (R: ``lfq``): sampled numbers of fish.
/// seasonalised, low_par, up_par, pcrossover, elitism, ma, addl_sqrt, agemax, flagging_out
///     As :func:`fit_ga`, passed to ``ELEFAN_GA`` for each resample.
/// pop_size : int, default 60
///     As :func:`fit_ga`, with ``ELEFAN_GA_boot``'s default (R: ``popSize``).
/// maxiter : int, default 50
///     As :func:`fit_ga`, with ``ELEFAN_GA_boot``'s default.
/// run : int, default 10
///     As :func:`fit_ga`, with ``ELEFAN_GA_boot``'s default.
/// pmutation : float, default 0.2
///     As :func:`fit_ga`, with ``ELEFAN_GA_boot``'s default.
/// nresamp : int, default 200
///     The number of resamples (R: ``nresamp``).
/// bin_size : float, optional
///     Re-bin each resample with ``lfq_modify(bin_size=bin_size)`` before its fit (R:
///     ``bin_size``); ``None`` or NaN (R's ``NA``) does not.
/// seed : int, optional
///     As :func:`fit_ga`: resample ``x`` uses ``seed + x``. With ``None``, a seed is drawn and
///     returned as ``base_seed``.
/// progress : callable, optional
///     Called with the GIL, with a dict: once per generation of each resample's genetic
///     algorithm, ``kind`` ``"generation"``, ``resample`` (``x``, from 1), ``nresamp`` and what
///     :func:`fit_ga`'s ``progress`` gets (``iter``, ``maxiter``, ``best_fitness``,
///     ``mean_fitness``, ``run``); and once per resample when it is done (where R writes
///     "resamp x completed" to ``outfile``), ``kind`` ``"resample"``, ``resample``,
///     ``nresamp`` and ``fit``, its estimates (a dict as one row of the result). If it returns
///     ``False`` the run stops there and returns the fits so far (``cancelled`` is true; the
///     fit of a resample whose genetic algorithm had not stopped by its own rules is dropped,
///     as it is not R's); if it raises, the run stops and the exception propagates. Any other
///     return value goes on.
///
/// Returns
/// -------
/// dict
///     What ``ELEFAN_GA_boot`` returns but its summary: ``boot_raw`` (R's ``bootRaw``, a dict
///     of float64 arrays, a value per resample: ``Linf``, ``K``, ``t_anchor``, ``C`` and
///     ``ts`` when ``seasonalised``, ``phiL`` and ``agemax``), ``seed`` (int64, each
///     resample's seed, ``seed + x``; R's ``seed``) and ``Rn_max`` (each fit's score,
///     unrounded: :func:`boot_summary` rounds it to 3 decimals, as R returns it); and what R
///     does not return: ``seasonalised``, ``base_seed`` (the seed given or drawn),
///     ``cancelled`` (the run stopped before its last resample), and per resample ``ncohort``
///     and ``iter`` (int64) and ``stop`` (as :func:`fit_ga`'s).
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: ``nresamp`` 0, a ``seed + x`` above 2147483647, a sample of zeros
///     (``lfqResample``), and :func:`fit_ga`'s and :func:`parrotfish.lfq_modify`'s errors at
///     the first resample that has them.
/// KeyboardInterrupt
///     On Ctrl-C (``SIGINT``) during the run.
#[pyfunction]
#[pyo3(signature = (
    lfq,
    *,
    seasonalised = false,
    low_par = None,
    up_par = None,
    pop_size = 60,
    maxiter = 50,
    run = 10,
    pmutation = 0.2,
    pcrossover = 0.8,
    elitism = None,
    ma = 5,
    addl_sqrt = false,
    agemax = None,
    flagging_out = true,
    nresamp = 200,
    bin_size = None,
    seed = None,
    progress = None,
))]
#[allow(clippy::too_many_arguments)] // TropFishR's arguments
pub(crate) fn fit_ga_boot<'py>(
    py: Python<'py>,
    lfq: &Bound<'py, LfqData>,
    seasonalised: bool,
    low_par: Option<&Bound<'py, PyAny>>,
    up_par: Option<&Bound<'py, PyAny>>,
    pop_size: i64,
    maxiter: i64,
    run: i64,
    pmutation: f64,
    pcrossover: f64,
    elitism: Option<i64>,
    ma: i64,
    addl_sqrt: bool,
    agemax: Option<f64>,
    flagging_out: bool,
    nresamp: i64,
    bin_size: Option<f64>,
    seed: Option<i64>,
    progress: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let options = ElefanGaBootOptions {
        ga: ga_options(
            seasonalised,
            low_par,
            up_par,
            [pop_size, maxiter, run],
            [pmutation, pcrossover],
            elitism,
            ma,
            addl_sqrt,
            agemax,
            flagging_out,
        )?,
        nresamp: count("nresamp", nresamp)?,
        bin_size,
    };
    let seed = seed_arg(py, seed)?;
    let mut progress = Progress::new(progress)?;
    let lfq = &lfq.get().inner;
    let result = py.detach(|| {
        // Once the callback has stopped the run, it stays stopped: a stop at the generation
        // that ends a resample's genetic algorithm is seen again when the resample is done.
        let mut stopped = false;
        let mut monitor = |p: &BootProgress<'_>| {
            if stopped {
                return ControlFlow::Break(());
            }
            let flow = progress.report(|py| progress_dict(py, p));
            stopped = flow.is_break();
            flow
        };
        elefan_ga_boot(lfq, &options, seed, &mut monitor)
    });
    let boot = progress.finish(result)?;
    boot_dict(py, &boot)
}

/// What `progress` gets: a generation of a resample, or a resample's fit.
fn progress_dict<'py>(py: Python<'py>, p: &BootProgress<'_>) -> PyResult<Bound<'py, PyDict>> {
    let info = PyDict::new(py);
    match p {
        BootProgress::Generation {
            x,
            nresamp,
            generation: g,
        } => {
            info.set_item("kind", "generation")?;
            info.set_item("resample", x)?;
            info.set_item("nresamp", nresamp)?;
            info.set_item("iter", g.iter)?;
            info.set_item("maxiter", g.maxiter)?;
            info.set_item("best_fitness", g.summary.max)?;
            info.set_item("mean_fitness", g.summary.mean)?;
            info.set_item("run", g.run)?;
        }
        BootProgress::Resample { nresamp, fit } => {
            info.set_item("kind", "resample")?;
            info.set_item("resample", fit.x)?;
            info.set_item("nresamp", nresamp)?;
            info.set_item("fit", boot_fit_dict(py, fit)?)?;
        }
    }
    Ok(info)
}

/// One resample's fit, as a dict: a row of the result.
fn boot_fit_dict<'py>(py: Python<'py>, fit: &BootFit) -> PyResult<Bound<'py, PyDict>> {
    let p = &fit.par;
    let dict = crate::convert::growth_dict(py, &[p.linf, p.k, p.t_anchor, p.c, p.ts])?;
    dict.set_item("phiL", fit.phi_l)?;
    dict.set_item("agemax", fit.agemax)?;
    dict.set_item("seed", fit.seed)?;
    dict.set_item("Rn_max", fit.rn_max)?;
    dict.set_item("ncohort", fit.ncohort)?;
    dict.set_item("iter", fit.iter)?;
    dict.set_item("stop", ga_stop_name(fit.stop))?;
    Ok(dict)
}

/// The dictionary [`fit_ga_boot`] returns.
fn boot_dict<'py>(py: Python<'py>, boot: &ElefanGaBoot) -> PyResult<Bound<'py, PyDict>> {
    let fits = &boot.fits;
    let column = |f: fn(&BootFit) -> f64| PyArray1::from_vec(py, fits.iter().map(f).collect());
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
    let ints = |f: &dyn Fn(&BootFit) -> i64| PyArray1::from_vec(py, fits.iter().map(f).collect());
    dict.set_item("seed", ints(&|f| i64::from(f.seed)))?;
    dict.set_item("Rn_max", column(|f| f.rn_max))?;
    dict.set_item("seasonalised", boot.seasonalised)?;
    dict.set_item("base_seed", boot.seed)?;
    dict.set_item("cancelled", boot.cancelled)?;
    let whole = |n: usize| i64::try_from(n).unwrap_or(i64::MAX);
    dict.set_item("ncohort", ints(&|f| whole(f.ncohort)))?;
    dict.set_item("iter", ints(&|f| whole(f.iter)))?;
    let stops: Vec<&str> = fits.iter().map(|f| ga_stop_name(f.stop)).collect();
    dict.set_item("stop", PyList::new(py, stops)?)?;
    Ok(dict)
}

/// The summary of bootstrapped growth parameters: TropFishR's internal ``bootSummary(res, CI,
/// agemax)`` (``R/lfqBoot_internal.R``), which ``ELEFAN_GA_boot`` and ``ELEFAN_SA_boot`` return
/// with their fits.
///
/// Of the estimates of each resample: ``max_den``, the estimates of the resample where their
/// multivariate kernel density is highest (``ks::kde`` with the plug-in bandwidth
/// ``ks::Hpi(x, nstage = 1)``, ``t_anchor`` and ``ts`` unwrapped around the turn of the year
/// first); the medians and univariate confidence intervals (``quantile()``); and the
/// multivariate confidence intervals, the range of the resamples whose density is above its
/// ``(100 - ci)/100`` quantile. It draws no random numbers.
///
/// Parameters
/// ----------
/// boot : dict
///     The fits, as :func:`fit_ga_boot` or :func:`fit_sa_boot` returns them (R: ``res``):
///     ``boot_raw``, a dict of a sequence per estimate, ``Linf``, ``K`` and ``t_anchor``, and
///     ``C`` and ``ts`` (both) when seasonalised (``phiL`` and ``agemax`` are ignored, as R
///     does; any other key raises); and ``Rn_max``, a score per resample. Other keys of
///     ``boot`` are ignored. NaN is R's ``NA``.
/// ci : float, default 95
///     The confidence level of the intervals, in percent (R: ``CI``).
/// agemax : float, optional
///     The ``agemax`` given to :func:`fit_ga_boot` or :func:`fit_sa_boot` (R: ``agemax``,
///     which ``ELEFAN_GA_boot`` and ``ELEFAN_SA_boot`` pass on); ``None`` (R's ``NULL``) derives it from ``K``.
///
/// Returns
/// -------
/// dict
///     ``names`` (the parameters, then ``phiL`` and ``agemax``); ``Rn_max`` (the scores
///     rounded to 3 decimals, as R returns them); ``max_den`` and ``median`` (R's ``maxDen``
///     and ``median``: a float per name; ``t_anchor`` and ``ts`` in [0, 1)), ``ci`` and
///     ``multi_ci`` (R's ``CI`` and ``multiCI``: ``(lo, up)`` per name); ``density`` (``H``,
///     the bandwidth matrix, ``estimate``, the density at each resample, ``max_index``, the
///     resample of ``max_den`` from 0, and ``in_ci``, whether each resample is in the
///     multivariate confidence region), or ``None`` when the density could not be estimated;
///     and ``warning``, R's warning, word for word, when it could not (``max_den`` and
///     ``multi_ci`` are then NaN), else ``None``.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: no resamples, and ``ci`` outside [0, 100]; and for columns of different
///     lengths, a missing ``Linf``, ``K`` or ``t_anchor``, and ``C`` without ``ts`` or the
///     reverse.
#[pyfunction]
#[pyo3(signature = (boot, *, ci = 95.0, agemax = None))]
pub(crate) fn boot_summary<'py>(
    py: Python<'py>,
    boot: &Bound<'py, PyAny>,
    ci: f64,
    agemax: Option<f64>,
) -> PyResult<Bound<'py, PyDict>> {
    let boot = mapping("boot", boot)?;
    let raw = BootRaw::of(boot)?;
    for name in raw.names()? {
        if !["Linf", "K", "t_anchor", "C", "ts", "phiL", "agemax"].contains(&name.as_str()) {
            return Err(invalid(format!(
                "boot_raw: unknown column '{name}'; bootSummary summarises Linf, K, t_anchor, \
                 and C and ts when seasonalised"
            )));
        }
    }
    let rn_max = item(boot, "Rn_max")?
        .ok_or_else(|| invalid("boot must have Rn_max, the score of each resample"))?;
    let rn_max = float_values("boot['Rn_max']", &rn_max)?;
    let column = |name: &str| {
        raw.column(name)?.ok_or_else(|| {
            invalid(format!(
                "boot_raw must have Linf, K and t_anchor; it has no {name}"
            ))
        })
    };
    let (linf, k, t_anchor) = (column("Linf")?, column("K")?, column("t_anchor")?);
    let (c, ts) = match (raw.column("C")?, raw.column("ts")?) {
        (Some(c), Some(ts)) => (Some(c), Some(ts)),
        (None, None) => (None, None),
        _ => {
            return Err(invalid(
                "boot_raw must have both C and ts (seasonalised) or neither",
            ));
        }
    };
    let n = linf.len();
    let mut lengths = vec![
        ("boot_raw['K']", k.len()),
        ("boot_raw['t_anchor']", t_anchor.len()),
        ("boot['Rn_max']", rn_max.len()),
    ];
    if let (Some(c), Some(ts)) = (&c, &ts) {
        lengths.push(("boot_raw['C']", c.len()));
        lengths.push(("boot_raw['ts']", ts.len()));
    }
    same_length(n, &lengths)?;
    let seasonalised = c.is_some();
    let pars: Vec<GrowthParams> = (0..n)
        .map(|i| GrowthParams {
            linf: linf[i],
            k: k[i],
            t_anchor: t_anchor[i],
            c: c.as_ref().map_or(0.0, |c| c[i]),
            ts: ts.as_ref().map_or(0.0, |ts| ts[i]),
        })
        .collect();
    let options = BootSummaryOptions { ci, agemax };
    let summary = py
        .detach(|| parrotfish_core::elefan::boot_summary(&pars, &rn_max, seasonalised, &options))
        .map_err(core_error)?;
    summary_dict(py, &summary)
}

/// The dictionary [`boot_summary`] returns.
fn summary_dict<'py>(py: Python<'py>, s: &BootSummary) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("names", PyList::new(py, &s.names)?)?;
    dict.set_item("Rn_max", PyArray1::from_slice(py, &s.rn_max))?;
    let by_name = |values: &[f64]| -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        for (name, v) in s.names.iter().zip(values) {
            d.set_item(name, v)?;
        }
        Ok(d)
    };
    let pairs = |lo: &[f64], up: &[f64]| -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        for ((name, lo), up) in s.names.iter().zip(lo).zip(up) {
            d.set_item(name, (lo, up))?;
        }
        Ok(d)
    };
    dict.set_item("max_den", by_name(&s.max_den)?)?;
    dict.set_item("median", by_name(&s.median)?)?;
    dict.set_item("ci", pairs(&s.ci_lo, &s.ci_up)?)?;
    dict.set_item("multi_ci", pairs(&s.multi_ci_lo, &s.multi_ci_up)?)?;
    match &s.density {
        Some(density) => {
            let d = s.parameters();
            // H is stored by column
            let h = Array2::from_shape_vec((d, d).f(), density.h.clone())
                .map_err(|e| invalid(format!("the bandwidth matrix: {e}")))?
                .as_standard_layout()
                .into_owned();
            let den = PyDict::new(py);
            den.set_item("H", matrix_array(py, h))?;
            den.set_item("estimate", PyArray1::from_slice(py, &density.estimate))?;
            den.set_item("max_index", density.max_index)?;
            den.set_item("in_ci", PyArray1::from_slice(py, &density.in_ci))?;
            dict.set_item("density", den)?;
        }
        None => dict.set_item("density", py.None())?,
    }
    dict.set_item("warning", &s.warning)?;
    Ok(dict)
}

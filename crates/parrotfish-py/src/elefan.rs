//! `parrotfish.elefan`: ELEFAN (`parrotfish_core::elefan`).

use numpy::PyArray1;
use parrotfish_core::elefan::{
    ElefanGa, ElefanGaOptions, FitCurves, FitCurvesData, FitCurvesOptions, RestructureOptions,
    elefan_ga, lfq_restructure,
};
use parrotfish_core::ga::{GaGeneration, GaStop};
use parrotfish_core::rrandom::seed_from_random_bits;
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::convert::{count, growth_dict, growth_params, matrix_array, partial_growth_params};
use crate::lfq::LfqData;
use crate::progress::Progress;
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
    let options = restructure_options(ma, addl_sqrt)?;
    let lfq = &lfq.get().inner;
    let r = py
        .detach(|| lfq_restructure(lfq, options))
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

/// `MA` and `addl.sqrt`; a negative `MA` gets the message of an even one.
fn restructure_options(ma: i64, addl_sqrt: bool) -> PyResult<RestructureOptions> {
    let ma = usize::try_from(ma)
        .map_err(|_| invalid(format!("MA must be an odd integer of at least 1, got {ma}")))?;
    Ok(RestructureOptions { ma, addl_sqrt })
}

/// The score of growth parameters: TropFishR's ``lfqFitCurves(lfq, par, agemax,
/// flagging.out)``, after ``lfqRestructure(lfq, MA, addl.sqrt)``.
///
/// Draws a von Bertalanffy growth curve per cohort through the samples and scores how well
/// the curves pass through the peaks of the restructured data. This is the score
/// :func:`fit_ga` maximises (``fESP``, ``Rn_max``). Without plotting (R's ``draw``): the curve
/// points are returned to plot.
///
/// Parameters
/// ----------
/// lfq : LfqData
///     The length-frequency data (R: ``lfq``). R's ``lfqFitCurves`` takes it restructured;
///     here it is restructured with ``ma`` and ``addl_sqrt``.
/// par : dict, default ``{"Linf": 100, "K": 0.1, "t_anchor": 0.25, "C": 0, "ts": 0}``
///     The growth parameters (R: ``par``), by TropFishR's names: ``Linf``, ``K`` and
///     ``t_anchor`` (required), ``C`` and ``ts`` (default 0, no seasonality). ``phiL`` is
///     ignored, so the ``par`` of a :func:`fit_ga` result can be passed as it is; any other
///     key raises.
/// agemax : float, optional
///     The oldest relative age a curve is drawn to (R: ``agemax``). By default the age at 95%
///     of ``Linf``, ``ceiling(-log(0.05) / K)``.
/// flagging_out : bool, default True
///     Count each positive peak at most once (R: ``flagging.out``).
/// ma : int, default 5
///     As :func:`restructure` (R: ``MA``).
/// addl_sqrt : bool, default False
///     As :func:`restructure` (R: ``addl.sqrt``).
///
/// Returns
/// -------
/// dict
///     What ``lfqFitCurves`` adds to ``lfq``: ``ESP`` (the explained sum of peaks), ``fASP``
///     (``ESP / ASP``), ``fESP`` (``10^(ESP / ASP) / 10``, the score) and ``Rn_max`` (the same
///     as ``fESP``), ``agemax``, ``ncohort``; the curve points ``curves`` (R's ``Lt``: a dict
///     of arrays ``t``, ``Lt``, ``cohort`` and ``rel_age``, one value per point; ``cohort``
///     counts from 0 and indexes ``anchors``, so R's ``ct`` is ``cohort + 1``); ``anchors``
///     (the cohorts' anchor times as decimal years, R's internal ``tAs``) and ``hit`` (int64,
///     shaped like ``lfq.catch``: how often the score counts each cell).
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: ``par`` without ``Linf``, ``K`` or ``t_anchor``, a missing (NaN) ``Linf``,
///     cohorts that cannot be laid out (``K = 0``, a negative ``agemax``), a single length
///     class; and as :func:`restructure`.
#[pyfunction]
#[pyo3(signature = (lfq, par = None, *, agemax = None, flagging_out = true, ma = 5, addl_sqrt = false))]
pub(crate) fn fit_curves<'py>(
    py: Python<'py>,
    lfq: &Bound<'py, LfqData>,
    par: Option<&Bound<'py, PyAny>>,
    agemax: Option<f64>,
    flagging_out: bool,
    ma: i64,
    addl_sqrt: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let par = match par {
        Some(p) if !p.is_none() => growth_params(p)?,
        _ => parrotfish_core::elefan::GrowthParams::default(),
    };
    let restructure = restructure_options(ma, addl_sqrt)?;
    let options = FitCurvesOptions {
        agemax,
        flagging_out,
    };
    let lfq = &lfq.get().inner;
    let fit = py
        .detach(|| {
            let restructured = lfq_restructure(lfq, restructure)?;
            FitCurvesData::new(lfq, &restructured)?.fit(&par, options)
        })
        .map_err(core_error)?;
    fit_curves_dict(py, fit)
}

/// The dictionary [`fit_curves`] returns.
fn fit_curves_dict(py: Python<'_>, fit: FitCurves) -> PyResult<Bound<'_, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("ESP", fit.esp)?;
    dict.set_item("fASP", fit.fasp)?;
    dict.set_item("fESP", fit.fesp)?;
    dict.set_item("Rn_max", fit.rn_max())?;
    dict.set_item("agemax", fit.agemax)?;
    dict.set_item("ncohort", fit.ncohort())?;
    let curves = PyDict::new(py);
    let column = |f: fn(&parrotfish_core::elefan::CurvePoint) -> f64| -> Vec<f64> {
        fit.lt.iter().map(f).collect()
    };
    curves.set_item("t", PyArray1::from_vec(py, column(|p| p.t)))?;
    curves.set_item("Lt", PyArray1::from_vec(py, column(|p| p.lt)))?;
    let cohort: Vec<i64> = fit
        .lt
        .iter()
        .map(|p| i64::try_from(p.cohort).expect("a cohort index fits in i64"))
        .collect();
    curves.set_item("cohort", PyArray1::from_vec(py, cohort))?;
    curves.set_item("rel_age", PyArray1::from_vec(py, column(|p| p.rel_age)))?;
    dict.set_item("curves", curves)?;
    dict.set_item("anchors", PyArray1::from_slice(py, &fit.anchors))?;
    dict.set_item("hit", matrix_array(py, fit.hit.mapv(i64::from)))?;
    Ok(dict)
}

/// Growth parameters by a genetic algorithm: TropFishR's ``ELEFAN_GA``.
///
/// Searches the growth parameters that maximise the score of :func:`fit_curves` with GA's
/// ``ga()`` (real-valued, its default operators), drawing R's random numbers: with the same
/// data, settings and seed, the estimates are TropFishR's, bit for bit. ``parallel``, ``plot``
/// and ``plot.score`` are not taken; ``progress`` replaces ``monitor``.
///
/// The fit runs without the GIL, so other Python threads run meanwhile. Ctrl-C stops it
/// between generations and raises ``KeyboardInterrupt``.
///
/// Parameters
/// ----------
/// lfq : LfqData
///     The length-frequency data (R: ``lfq``).
/// seasonalised : bool, default False
///     Fit the seasonalised VBGF: ``C`` and ``ts`` as well (R: ``seasonalised``).
/// low_par, up_par : dict, optional
///     Lower and upper bounds of the search (R: ``low_par``, ``up_par``), by TropFishR's
///     names; a parameter left out (or ``None``) takes TropFishR's default: ``Linf`` 0.5 and
///     1.5 times the last mid-length, ``K`` 0.01 and 1, ``t_anchor``, ``C`` and ``ts`` 0 and
///     1. A bound with the same lower and upper value fixes the parameter. Any other key
///     raises.
/// pop_size : int, default 100
///     Individuals per generation (R: ``popSize``).
/// maxiter : int, default 200
///     The most generations to run (R: ``maxiter``).
/// run : int, default 50
///     Stop after this many generations with the best fitness so far (R: ``run``).
/// pmutation : float, default 0.1
///     Probability of mutation (R: ``pmutation``).
/// pcrossover : float, default 0.8
///     Probability of crossover (R: ``pcrossover``).
/// elitism : int, optional
///     Individuals kept from one generation to the next (R: ``elitism``); by default
///     ``max(1, round(pop_size * 0.05))``, rounding halves to even as R does.
/// ma : int, default 5
///     As :func:`restructure` (R: ``MA``).
/// addl_sqrt : bool, default False
///     As :func:`restructure` (R: ``addl.sqrt``).
/// agemax : float, optional
///     As :func:`fit_curves` (R: ``agemax``).
/// flagging_out : bool, default True
///     As :func:`fit_curves` (R: ``flagging.out``).
/// seed : int, optional
///     The seed of R's generator (R: ``seed``, ``set.seed(seed)``), from -2147483647 to
///     2147483647. With ``None``, a seed is drawn from 32 random bits of the operating system
///     (``secrets.randbits``) and returned as ``seed``, so the run can be repeated; R's
///     ``seed = NULL`` cannot be.
/// progress : callable, optional
///     Called once per generation, with the GIL, with a dict: ``iter`` (the generation, from
///     1), ``maxiter``, ``best_fitness`` and ``mean_fitness`` (of this generation) and ``run``
///     (how many generations so far had the best fitness; the fit stops when it reaches the
///     ``run`` argument). If it returns ``False`` the fit stops there and returns its result
///     so far (``stop`` is ``"cancelled"``: the result of ``maxiter`` set to that
///     generation); if it raises, the fit stops and the exception propagates. Any other
///     return value (``None``, ``True``) goes on.
///
/// Returns
/// -------
/// dict
///     The estimates, by TropFishR's names: ``Linf``, ``K``, ``t_anchor``, ``C`` and ``ts``
///     (0 when not ``seasonalised``), ``phiL`` (``log10(K) + 2 log10(Linf)``), ``Rn_max``
///     (the best score); ``par`` (R's ``par`` list: ``C`` and ``ts`` only when
///     ``seasonalised``, and ``phiL``); ``ncohort`` and ``agemax`` (of ``fit_curves`` at
///     ``par``); ``seasonalised``; ``seed`` (the seed used); ``low_par`` and ``up_par`` (the
///     bounds searched); and the genetic algorithm's run, which R does not return: ``iter``
///     (generations run), ``stop`` (why it stopped: ``"run"``, ``"max_fitness"``,
///     ``"maxiter"`` or ``"cancelled"``), ``best_fitness`` and ``mean_fitness`` (float64, one
///     per generation; R's ``fit@summary``), ``solution`` (the best individuals of the last
///     generation, a row each; ``par`` is the first), ``population`` and ``fitness`` (the
///     last generation).
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: invalid settings of ``ga()`` (``maxiter`` below 1, ``elitism`` above
///     ``pop_size``, a probability outside [0, 1]), data without positive peaks, and as
///     :func:`restructure` and :func:`fit_curves`; and for a ``seed`` out of range or
///     R's missing integer, -2147483648.
/// KeyboardInterrupt
///     On Ctrl-C (``SIGINT``) during the fit.
#[pyfunction]
#[pyo3(signature = (
    lfq,
    *,
    seasonalised = false,
    low_par = None,
    up_par = None,
    pop_size = 100,
    maxiter = 200,
    run = 50,
    pmutation = 0.1,
    pcrossover = 0.8,
    elitism = None,
    ma = 5,
    addl_sqrt = false,
    agemax = None,
    flagging_out = true,
    seed = None,
    progress = None,
))]
#[allow(clippy::too_many_arguments)] // TropFishR's arguments
pub(crate) fn fit_ga<'py>(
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
    seed: Option<i64>,
    progress: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let bounds = |name, value: Option<&Bound<'py, PyAny>>| match value {
        Some(v) if !v.is_none() => partial_growth_params(name, v, false),
        _ => Ok(parrotfish_core::elefan::PartialGrowthParams::default()),
    };
    let restructure = restructure_options(ma, addl_sqrt)?;
    let options = ElefanGaOptions {
        seasonalised,
        low_par: bounds("low_par", low_par)?,
        up_par: bounds("up_par", up_par)?,
        pop_size: count("pop_size", pop_size)?,
        maxiter: count("maxiter", maxiter)?,
        run: count("run", run)?,
        pmutation,
        pcrossover,
        elitism: elitism.map(|e| count("elitism", e)).transpose()?,
        ma: restructure.ma,
        addl_sqrt,
        agemax,
        flagging_out,
    };
    let seed = match seed {
        Some(s) => i32::try_from(s).map_err(|_| {
            invalid(format!(
                "seed must be an integer from -2147483647 to 2147483647, got {s}"
            ))
        })?,
        // set.seed(NULL) has no reproducible counterpart: draw 32 bits, report the seed
        None => seed_from_random_bits(
            py.import("secrets")?
                .call_method1("randbits", (32,))?
                .extract::<u32>()?,
        ),
    };
    let mut progress = Progress::new(progress)?;
    let lfq = &lfq.get().inner;
    let result = py.detach(|| {
        let mut monitor = |g: &GaGeneration<'_>| {
            progress.report(|py| {
                let info = PyDict::new(py);
                info.set_item("iter", g.iter)?;
                info.set_item("maxiter", g.maxiter)?;
                info.set_item("best_fitness", g.summary.max)?;
                info.set_item("mean_fitness", g.summary.mean)?;
                info.set_item("run", g.run)?;
                Ok(info)
            })
        };
        elefan_ga(lfq, &options, seed, &mut monitor)
    });
    let fit = progress.finish(result)?;
    fit_ga_dict(py, fit)
}

/// The dictionary [`fit_ga`] returns.
fn fit_ga_dict(py: Python<'_>, fit: ElefanGa) -> PyResult<Bound<'_, PyDict>> {
    let p = &fit.par;
    let dict = growth_dict(py, &[p.linf, p.k, p.t_anchor, p.c, p.ts])?;
    dict.set_item("phiL", fit.phi_l)?;
    dict.set_item("Rn_max", fit.rn_max)?;
    // R's par: C and ts only when seasonalised, then phiL
    let fitted = if fit.seasonalised { 5 } else { 3 };
    let par = growth_dict(py, &[p.linf, p.k, p.t_anchor, p.c, p.ts][..fitted])?;
    par.set_item("phiL", fit.phi_l)?;
    dict.set_item("par", par)?;
    dict.set_item("ncohort", fit.ncohort)?;
    dict.set_item("agemax", fit.agemax)?;
    dict.set_item("seasonalised", fit.seasonalised)?;
    dict.set_item("seed", fit.seed)?;
    dict.set_item("low_par", growth_dict(py, &fit.lower)?)?;
    dict.set_item("up_par", growth_dict(py, &fit.upper)?)?;
    let ga = fit.ga;
    dict.set_item("iter", ga.iter)?;
    dict.set_item(
        "stop",
        match ga.stop {
            GaStop::Run => "run",
            GaStop::MaxFitness => "max_fitness",
            GaStop::MaxIter => "maxiter",
            GaStop::Cancelled => "cancelled",
        },
    )?;
    let best: Vec<f64> = ga.summary.iter().map(|s| s.max).collect();
    let mean: Vec<f64> = ga.summary.iter().map(|s| s.mean).collect();
    dict.set_item("best_fitness", PyArray1::from_vec(py, best))?;
    dict.set_item("mean_fitness", PyArray1::from_vec(py, mean))?;
    dict.set_item("solution", matrix_array(py, ga.solution))?;
    dict.set_item("population", matrix_array(py, ga.population))?;
    dict.set_item("fitness", PyArray1::from_vec(py, ga.fitness))?;
    Ok(dict)
}

//! `parrotfish.elefan`: ELEFAN (`parrotfish_core::elefan`).

use std::ops::ControlFlow;

use numpy::PyArray1;
use parrotfish_core::elefan::{
    CrossBin, ElefanFit, ElefanGa, ElefanGaOptions, ElefanOptions, ElefanProgress, ElefanSa,
    ElefanSaOptions, FitCurves, FitCurvesData, FitCurvesOptions, RestructureOptions, SaHooks,
    SaParams, SaProgress, SaStop, TAnchorMethod, elefan_ga, elefan_sa_with, elefan_with_progress,
    lfq_restructure,
};
use parrotfish_core::ga::{GaGeneration, GaStop};
use parrotfish_core::rrandom::seed_from_random_bits;
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::convert::{
    count, float_vec, growth_dict, growth_params, matrix_array, one_date, partial_growth_params,
    whole,
};
use crate::lfq::LfqData;
use crate::progress::Progress;
use crate::{core_error, invalid};

pub(crate) mod boot;
pub(crate) mod sa_boot;

/// A ``linf_range`` or ``k_range`` as ELEFAN's default, its examples and the vignette write them:
/// R's ``seq(from, to, length.out = length_out)``, or with ``log``, ``exp(seq(log(from), log(to),
/// length.out = length_out))``, evenly spaced on a log scale; ported in
/// ``parrotfish_core::elefan::grid``.
///
/// Bit for bit R's values (numpy's ``linspace`` and ``geomspace`` are not), so that
/// :func:`fit_rsa` scores the cells R scores.
///
/// Parameters
/// ----------
/// from_ : float
///     R's ``from``, the first value.
/// to : float
///     The last value.
/// length_out : int
///     How many values; 1 gives ``from_``, 0 none.
/// log : bool
///     Evenly spaced on a log scale (``exp(seq(log(from), log(to), ...))``).
///
/// Returns
/// -------
/// numpy.ndarray
///     The values, float64.
///
/// Raises
/// ------
/// ParrotfishError
///     As R's ``seq()`` stops: an end that is not finite (on a log scale, an end of 0 or below).
/// ValueError
///     If ``length_out`` is negative.
#[pyfunction]
#[pyo3(signature = (from_, to, length_out, *, log = false))]
pub(crate) fn grid<'py>(
    py: Python<'py>,
    from_: f64,
    to: f64,
    length_out: i64,
    log: bool,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let n = u32::try_from(length_out).map_err(|_| {
        invalid(format!(
            "length_out must be a whole number of at least 0, got {length_out}"
        ))
    })?;
    let x = parrotfish_core::elefan::grid(from_, to, n, log).map_err(core_error)?;
    Ok(PyArray1::from_vec(py, x))
}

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
    let options = ga_options(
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
    )?;
    let seed = seed_arg(py, seed)?;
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

/// `ELEFAN_GA`'s arguments (of [`fit_ga`], and of `fit_ga_boot`) as the core's options:
/// `counts` are `pop_size`, `maxiter` and `run`, `probabilities` `pmutation` and `pcrossover`.
#[allow(clippy::too_many_arguments)] // TropFishR's arguments
fn ga_options(
    seasonalised: bool,
    low_par: Option<&Bound<'_, PyAny>>,
    up_par: Option<&Bound<'_, PyAny>>,
    counts: [i64; 3],
    probabilities: [f64; 2],
    elitism: Option<i64>,
    ma: i64,
    addl_sqrt: bool,
    agemax: Option<f64>,
    flagging_out: bool,
) -> PyResult<ElefanGaOptions> {
    let bounds = |name, value: Option<&Bound<'_, PyAny>>| match value {
        Some(v) if !v.is_none() => partial_growth_params(name, v, false),
        _ => Ok(parrotfish_core::elefan::PartialGrowthParams::default()),
    };
    let restructure = restructure_options(ma, addl_sqrt)?;
    let [pop_size, maxiter, run] = counts;
    let [pmutation, pcrossover] = probabilities;
    Ok(ElefanGaOptions {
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
    })
}

/// R's `seed`: the seed given, which must fit R's integer, or with `None` a seed from 32 bits of
/// `secrets.randbits` (`set.seed(NULL)` has no reproducible counterpart), reported in the result.
pub(crate) fn seed_arg(py: Python<'_>, seed: Option<i64>) -> PyResult<i32> {
    match seed {
        Some(s) => i32::try_from(s).map_err(|_| {
            invalid(format!(
                "seed must be an integer from -2147483647 to 2147483647, got {s}"
            ))
        }),
        None => Ok(seed_from_random_bits(
            py.import("secrets")?
                .call_method1("randbits", (32,))?
                .extract::<u32>()?,
        )),
    }
}

/// Why the genetic algorithm stopped, by the option that stopped it.
fn ga_stop_name(stop: GaStop) -> &'static str {
    match stop {
        GaStop::Run => "run",
        GaStop::MaxFitness => "max_fitness",
        GaStop::MaxIter => "maxiter",
        GaStop::Cancelled => "cancelled",
    }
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
    dict.set_item("stop", ga_stop_name(ga.stop))?;
    let best: Vec<f64> = ga.summary.iter().map(|s| s.max).collect();
    let mean: Vec<f64> = ga.summary.iter().map(|s| s.mean).collect();
    dict.set_item("best_fitness", PyArray1::from_vec(py, best))?;
    dict.set_item("mean_fitness", PyArray1::from_vec(py, mean))?;
    dict.set_item("solution", matrix_array(py, ga.solution))?;
    dict.set_item("population", matrix_array(py, ga.population))?;
    dict.set_item("fitness", PyArray1::from_vec(py, ga.fitness))?;
    Ok(dict)
}

/// Growth parameters by response surface analysis, or a K-scan: TropFishR's ``ELEFAN``.
///
/// Scores a grid of ``Linf`` (columns) and ``K`` (rows) values, or ``K`` alone at
/// ``linf_fix`` (the K-scan), finding ``t_anchor`` in each cell, and returns the best cell. It
/// draws no random numbers: the estimates are TropFishR's. The plots (``plot``, ``contour``,
/// ``add.values``, ``rsa.colors``, ``plot_title``, ``plot.score``) are not made: the score
/// matrix is returned to draw. ``progress`` replaces R's progress bar (``hide.progressbar``).
///
/// The fit runs without the GIL, so other Python threads run meanwhile. Ctrl-C stops it
/// between cells and raises ``KeyboardInterrupt``.
///
/// Parameters
/// ----------
/// lfq : LfqData
///     The length-frequency data (R: ``lfq``).
/// linf_fix : float, optional
///     A K-scan at this ``Linf`` (R: ``Linf_fix``); ``None`` (or NaN, R's ``NA``) for the
///     response surface.
/// linf_range : array_like, optional
///     The ``Linf`` values (R: ``Linf_range``). By default, and when the first is NaN, the
///     largest mid-length plus or minus 5, by 1. Ignored with ``linf_fix``.
/// k_range : array_like, optional
///     The ``K`` values (R: ``K_range``). By default 100 values from 0.1 to 10, evenly spaced
///     on a log scale, R's ``exp(seq(log(0.1), log(10), length.out = 100))``.
/// C, ts : float, default 0
///     The seasonal oscillation of the curves, fixed (R: ``C``, ``ts``; TropFishR's names, as
///     for every growth parameter).
/// ma : int, default 5
///     As :func:`restructure` (R: ``MA``).
/// addl_sqrt : bool, default False
///     As :func:`restructure` (R: ``addl.sqrt``).
/// agemax : float, optional
///     As :func:`fit_curves` (R: ``agemax``); by default from ``Linf`` and ``K`` in each cell.
/// flagging_out : bool, default True
///     As :func:`fit_curves` (R: ``flagging.out``).
/// method : {"optimise", "cross"}, default "optimise"
///     How ``t_anchor`` is found in each cell (R: ``method``): the one that maximises the
///     score, by R's ``optimise``; or that of the curve through a length bin, as FiSAT II
///     (``"cross"``). Any other value raises (R takes it as ``"optimise"``).
/// cross_date : date, optional
///     With ``"cross"``: the date of the bin (R: ``cross.date``), anything
///     :class:`LfqData` reads as a date; it need not be a sampling date.
/// cross_mid_length : float, optional
///     With ``"cross"``: the length of the bin (R: ``cross.midLength``).
/// cross_max : bool, default False
///     With ``"cross"``: through the bin with the highest restructured score instead (R:
///     ``cross.max``).
/// progress : callable, optional
///     Called after each cell of the grid, with the GIL, with a dict: ``cell`` (the cells
///     done, from 1), ``n_cells``, ``row`` and ``column`` (the cell's place in ``score_mat``,
///     from 0), its ``Linf``, ``K``, ``t_anchor``, ``ESP`` and ``score`` (as in
///     ``score_mat``). If it returns ``False`` the fit stops there and returns the cells scored
///     so far (NaN elsewhere) and the best of them, with ``cancelled`` true; if it raises, the
///     fit stops and the exception propagates. Any other return value goes on.
///
/// Returns
/// -------
/// dict
///     The estimates, by TropFishR's names: ``Linf``, ``K``, ``t_anchor``, ``C``, ``ts``,
///     ``phiL`` and ``Rn_max`` (the best score); ``par`` (R's ``par`` list, all six);
///     ``ncohort`` and ``agemax`` (of ``fit_curves`` at ``par``); the surface: ``score_mat``
///     (float64, a row per ``K`` and a column per ``Linf``: each cell's score, rounded to 3
///     decimals), ``linfs`` and ``ks`` (its axes, float64), ``linf_names`` and ``k_names``
///     (R's ``colnames`` and ``rownames`` of ``score_mat``, from which R reads the estimates
///     back: ``K`` to 2 decimals), ``best`` (the best cell, ``(row, column)`` from 0),
///     ``esp_mat`` and ``t_anchor_mat`` (each cell's ``ESP`` and ``t_anchor``, internal in R);
///     and ``cancelled``.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: ``"cross"`` without both ``cross_date`` and ``cross_mid_length`` (or
///     ``cross_max``), cells whose curves cannot be laid out (``K`` of 0 or below, a tiny
///     ``K`` with ``"cross"``), data without positive peaks; and as :func:`restructure`; and
///     for an empty grid and an unknown ``method``.
/// KeyboardInterrupt
///     On Ctrl-C (``SIGINT``) during the fit.
#[pyfunction]
#[pyo3(signature = (
    lfq,
    *,
    linf_fix = None,
    linf_range = None,
    k_range = None,
    C = 0.0,
    ts = 0.0,
    ma = 5,
    addl_sqrt = false,
    agemax = None,
    flagging_out = true,
    method = "optimise",
    cross_date = None,
    cross_mid_length = None,
    cross_max = false,
    progress = None,
))]
#[allow(clippy::too_many_arguments, non_snake_case)] // TropFishR's arguments, and its C
pub(crate) fn fit_rsa<'py>(
    py: Python<'py>,
    lfq: &Bound<'py, LfqData>,
    linf_fix: Option<f64>,
    linf_range: Option<&Bound<'py, PyAny>>,
    k_range: Option<&Bound<'py, PyAny>>,
    C: f64,
    ts: f64,
    ma: i64,
    addl_sqrt: bool,
    agemax: Option<f64>,
    flagging_out: bool,
    method: &str,
    cross_date: Option<&Bound<'py, PyAny>>,
    cross_mid_length: Option<f64>,
    cross_max: bool,
    progress: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let vector = |name, value: Option<&Bound<'py, PyAny>>| match value {
        Some(v) if !v.is_none() => float_vec(name, v).map(Some),
        _ => Ok(None),
    };
    let method = match method {
        "optimise" => TAnchorMethod::Optimise,
        "cross" if cross_max => TAnchorMethod::Cross(CrossBin::Max),
        "cross" => match (cross_date.filter(|d| !d.is_none()), cross_mid_length) {
            (Some(date), Some(mid_length)) => TAnchorMethod::Cross(CrossBin::At {
                date: one_date("cross_date", date)?,
                mid_length,
            }),
            // R's message
            _ => {
                return Err(invalid(
                    "Must define both 'cross.date' and 'cross.midLength' when 'cross.max' \
                     equals FALSE",
                ));
            }
        },
        other => {
            return Err(invalid(format!(
                "method must be \"optimise\" or \"cross\", got \"{other}\""
            )));
        }
    };
    let options = ElefanOptions {
        linf_fix,
        linf_range: vector("linf_range", linf_range)?,
        k_range: vector("k_range", k_range)?,
        c: C,
        ts,
        restructure: restructure_options(ma, addl_sqrt)?,
        agemax,
        flagging_out,
        method,
    };
    let mut progress = Progress::new(progress)?;
    let lfq = &lfq.get().inner;
    let result = py.detach(|| {
        elefan_with_progress(lfq, &options, |p: &ElefanProgress| {
            progress.report(|py| {
                let info = PyDict::new(py);
                info.set_item("cell", p.cells_done)?;
                info.set_item("n_cells", p.n_cells)?;
                info.set_item("row", p.cell.0)?;
                info.set_item("column", p.cell.1)?;
                info.set_item("Linf", p.linf)?;
                info.set_item("K", p.k)?;
                info.set_item("t_anchor", p.t_anchor)?;
                info.set_item("ESP", p.esp)?;
                info.set_item("score", p.score)?;
                Ok(info)
            })
        })
    });
    let fit = progress.finish(result)?;
    fit_rsa_dict(py, fit)
}

/// The dictionary [`fit_rsa`] returns.
fn fit_rsa_dict(py: Python<'_>, fit: ElefanFit) -> PyResult<Bound<'_, PyDict>> {
    let p = &fit.par;
    let estimates = [p.linf, p.k, p.t_anchor, p.c, p.ts];
    let dict = growth_dict(py, &estimates)?;
    dict.set_item("phiL", p.phi_l)?;
    dict.set_item("Rn_max", fit.rn_max)?;
    // R's par: all five, then phiL
    let par = growth_dict(py, &estimates)?;
    par.set_item("phiL", p.phi_l)?;
    dict.set_item("par", par)?;
    dict.set_item("ncohort", fit.ncohort)?;
    dict.set_item("agemax", fit.agemax)?;
    dict.set_item("score_mat", matrix_array(py, fit.score_mat))?;
    dict.set_item("linfs", PyArray1::from_vec(py, fit.linfs))?;
    dict.set_item("ks", PyArray1::from_vec(py, fit.ks))?;
    dict.set_item("linf_names", fit.linf_names)?;
    dict.set_item("k_names", fit.k_names)?;
    dict.set_item("best", fit.best)?;
    dict.set_item("esp_mat", matrix_array(py, fit.esp))?;
    dict.set_item("t_anchor_mat", matrix_array(py, fit.t_anchor))?;
    dict.set_item("cancelled", fit.cancelled)?;
    Ok(dict)
}

/// `init_par` of [`fit_sa`]: R's default list when left out, which differs from `None` (R's
/// `NULL`).
pub(crate) enum InitPar {
    /// Left out: R's default, `list(Linf = 50, K = 0.5, t_anchor = 0.5, C = 0, ts = 0)`.
    RDefault,
    /// Given: a mapping, or `None` (R's `NULL`).
    Given(Py<PyAny>),
}

impl<'a, 'py> FromPyObject<'a, 'py> for InitPar {
    type Error = PyErr;

    fn extract(obj: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        Ok(Self::Given(obj.to_owned().unbind()))
    }
}

/// `init_par`, `low_par` or `up_par` of `ELEFAN_SA` from a mapping (see
/// [`partial_growth_params`]), or `None`: no entries (R's `NULL`), so every parameter takes
/// `ELEFAN_SA`'s default.
fn sa_params(name: &str, value: Option<&Bound<'_, PyAny>>) -> PyResult<SaParams> {
    let Some(value) = value.filter(|v| !v.is_none()) else {
        return Ok(SaParams::none());
    };
    let p = partial_growth_params(name, value, false)?;
    Ok(SaParams {
        linf: p.linf,
        k: p.k,
        t_anchor: p.t_anchor,
        c: p.c,
        ts: p.ts,
    })
}

/// Growth parameters by simulated annealing: TropFishR's ``ELEFAN_SA``.
///
/// Searches the growth parameters that maximise the score of :func:`fit_curves` with GenSA's
/// generalized simulated annealing (``GenSA()``, ported with its own random number generator):
/// with GenSA's seed, the default, a run with ``maxit`` and no time limit is TropFishR's run,
/// bit for bit. ``verbose``, ``plot`` and ``plot.score`` are not taken: ``progress`` reports
/// each temperature step, and ``score_trace`` is the score graph's data.
///
/// The fit runs without the GIL, so other Python threads run meanwhile. Ctrl-C stops it
/// between temperature steps and raises ``KeyboardInterrupt``.
///
/// Parameters
/// ----------
/// lfq : LfqData
///     The length-frequency data (R: ``lfq``).
/// seasonalised : bool, default False
///     Fit the seasonalised VBGF: ``C`` and ``ts`` as well (R: ``seasonalised``).
/// init_par : dict or None, default ``{"Linf": 50, "K": 0.5, "t_anchor": 0.5, "C": 0, "ts": 0}``
///     The starting values (R: ``init_par``), by TropFishR's names. A parameter left out (or
///     ``None``), and every parameter with ``init_par=None`` (R's ``NULL``), starts at its
///     default: ``Linf`` the last mid-length, ``K`` 0.5, ``t_anchor`` 0.5, ``C`` and ``ts`` 0.
///     R's default list starts ``Linf`` at 50, whatever the data.
/// low_par, up_par : dict, optional
///     Lower and upper bounds of the search (R: ``low_par``, ``up_par``); a parameter left
///     out takes TropFishR's default: ``Linf`` 0.5 and 1.5 times the last mid-length, ``K``
///     0.01 and 1, ``t_anchor``, ``C`` and ``ts`` 0 and 1. Any other key raises.
/// sa_time : float or None, default 60
///     Stop after this many seconds (R: ``SA_time``), checked between evaluations of the
///     annealing; ``None`` for no limit. R measures CPU time, this the elapsed time.
/// maxit : int, optional
///     The most temperature steps (R: ``maxit``); by default GenSA's, 5000.
/// nb_stop_improvement : int, optional
///     Stop after this many steps without a better score (R: ``nb.stop.improvement``); by
///     default never.
/// sa_temp : float, default 1e5
///     The starting temperature (R: ``SA_temp``).
/// ma : int, default 5
///     As :func:`restructure` (R: ``MA``).
/// addl_sqrt : bool, default False
///     As :func:`restructure` (R: ``addl.sqrt``).
/// agemax : float, optional
///     As :func:`fit_curves` (R: ``agemax``).
/// flagging_out : bool, default True
///     As :func:`fit_curves` (R: ``flagging.out``).
/// seed : int, default 100377
///     The seed of GenSA's generator, from 0 to 4294967295. R's GenSA ignores its ``seed``
///     control and always uses 100377, so the default gives R's run; another seed another run
///     of the same algorithm.
/// progress : callable, optional
///     Called after each temperature step, with the GIL, with a dict: ``iter`` (GenSA's step,
///     from 1), ``maxit``, ``temperature``, ``evaluations`` (of the score so far), ``Rn_max``
///     (the best score so far) and ``par`` (its parameters: ``C`` and ``ts`` only when
///     ``seasonalised``). If it returns ``False`` the fit stops there and returns the best fit
///     so far (``stop`` is ``"cancelled"``); if it raises, the fit stops and the exception
///     propagates. Any other return value goes on.
///
/// Returns
/// -------
/// dict
///     The estimates, by TropFishR's names: ``Linf``, ``K``, ``t_anchor``, ``C`` and ``ts``
///     (0 when not ``seasonalised``), ``phiL`` and ``Rn_max`` (the best score); ``par`` (R's
///     ``par`` list: ``C`` and ``ts`` only when ``seasonalised``, and ``phiL``); ``ncohort``
///     and ``agemax`` (of ``fit_curves`` at ``par``); ``seasonalised``; ``seed``; and the
///     annealing, which R does not return: ``iter`` (GenSA's step when it stopped), ``stop``
///     (why: ``"maxit"``, ``"sa_time"``, ``"nb_stop_improvement"``, ``"max_call"`` or
///     ``"cancelled"``) and ``score_trace`` (float64: the score of every evaluation, in order,
///     which R's ``plot.score`` draws).
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: bounds that are not increasing, a starting value that is missing (NaN),
///     and as :func:`restructure` and :func:`fit_curves`; and for infinite bounds, and a
///     ``seed``, ``maxit`` or ``nb_stop_improvement`` out of range.
/// KeyboardInterrupt
///     On Ctrl-C (``SIGINT``) during the fit.
#[pyfunction]
#[pyo3(signature = (
    lfq,
    *,
    seasonalised = false,
    init_par = InitPar::RDefault,
    low_par = None,
    up_par = None,
    sa_time = Some(60.0),
    maxit = None,
    nb_stop_improvement = None,
    sa_temp = 1e5,
    ma = 5,
    addl_sqrt = false,
    agemax = None,
    flagging_out = true,
    seed = 100_377,
    progress = None,
))]
// The defaults that are not Python literals in the signature above, for `help()` and stubtest
#[pyo3(text_signature = "(lfq, *, seasonalised=False, \
    init_par={'Linf': 50, 'K': 0.5, 't_anchor': 0.5, 'C': 0, 'ts': 0}, low_par=None, up_par=None, \
    sa_time=60.0, maxit=None, nb_stop_improvement=None, sa_temp=100000.0, ma=5, addl_sqrt=False, \
    agemax=None, flagging_out=True, seed=100377, progress=None)")]
#[allow(clippy::too_many_arguments)] // TropFishR's arguments
pub(crate) fn fit_sa<'py>(
    py: Python<'py>,
    lfq: &Bound<'py, LfqData>,
    seasonalised: bool,
    init_par: InitPar,
    low_par: Option<&Bound<'py, PyAny>>,
    up_par: Option<&Bound<'py, PyAny>>,
    sa_time: Option<f64>,
    maxit: Option<i64>,
    nb_stop_improvement: Option<i64>,
    sa_temp: f64,
    ma: i64,
    addl_sqrt: bool,
    agemax: Option<f64>,
    flagging_out: bool,
    seed: i64,
    progress: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let options = sa_options(
        py,
        seasonalised,
        &init_par,
        low_par,
        up_par,
        [sa_time, Some(sa_temp)],
        [maxit, nb_stop_improvement],
        ma,
        addl_sqrt,
        agemax,
        flagging_out,
        seed,
    )?;
    let fitted = if seasonalised { 5 } else { 3 };
    let mut progress = Progress::new(progress)?;
    let lfq = &lfq.get().inner;
    let result = py.detach(|| {
        let mut on_iteration = |s: &SaProgress| -> ControlFlow<()> {
            progress.report(|py| sa_progress_dict(py, s, fitted))
        };
        let hooks = SaHooks {
            clock: None,
            on_iteration: Some(&mut on_iteration),
        };
        elefan_sa_with(lfq, &options, hooks)
    });
    let fit = progress.finish(result)?;
    fit_sa_dict(py, fit)
}

/// `ELEFAN_SA`'s arguments (of [`fit_sa`], and of `fit_sa_boot`) as the core's options: `reals`
/// are `sa_time` and `sa_temp` (`None` for its default), `steps` `maxit` and
/// `nb_stop_improvement`.
#[allow(clippy::too_many_arguments)] // TropFishR's arguments
pub(crate) fn sa_options(
    py: Python<'_>,
    seasonalised: bool,
    init_par: &InitPar,
    low_par: Option<&Bound<'_, PyAny>>,
    up_par: Option<&Bound<'_, PyAny>>,
    reals: [Option<f64>; 2],
    steps: [Option<i64>; 2],
    ma: i64,
    addl_sqrt: bool,
    agemax: Option<f64>,
    flagging_out: bool,
    seed: i64,
) -> PyResult<ElefanSaOptions> {
    let [sa_time, sa_temp] = reals;
    let [maxit, nb_stop_improvement] = steps;
    let restructure = restructure_options(ma, addl_sqrt)?;
    let defaults = ElefanSaOptions::default();
    Ok(ElefanSaOptions {
        seasonalised,
        init_par: match init_par {
            InitPar::RDefault => defaults.init_par,
            InitPar::Given(v) => sa_params("init_par", Some(v.bind(py)))?,
        },
        low_par: sa_params("low_par", low_par)?,
        up_par: sa_params("up_par", up_par)?,
        sa_time,
        maxit: maxit
            .map(|m| whole("maxit", m, "0 to 4294967295"))
            .transpose()?,
        nb_stop_improvement: nb_stop_improvement
            .map(|n| whole("nb_stop_improvement", n, "-2147483648 to 2147483647"))
            .transpose()?,
        sa_temp: sa_temp.unwrap_or(defaults.sa_temp),
        ma: restructure.ma,
        addl_sqrt,
        agemax,
        flagging_out,
        seed: whole("seed", seed, "0 to 4294967295")?,
    })
}

/// What [`fit_sa`]'s `progress` gets after a temperature step (also within `fit_sa_boot`'s):
/// `par` has the `fitted` parameters.
pub(crate) fn sa_progress_dict<'py>(
    py: Python<'py>,
    s: &SaProgress,
    fitted: usize,
) -> PyResult<Bound<'py, PyDict>> {
    let info = PyDict::new(py);
    info.set_item("iter", s.iteration)?;
    info.set_item("maxit", s.maxit)?;
    info.set_item("temperature", s.temperature)?;
    info.set_item("evaluations", s.evaluations)?;
    info.set_item("Rn_max", s.rn_max)?;
    let p = &s.par;
    let par = [p.linf, p.k, p.t_anchor, p.c, p.ts];
    info.set_item("par", growth_dict(py, &par[..fitted])?)?;
    Ok(info)
}

/// Why the annealing stopped, by the option that stopped it.
pub(crate) fn sa_stop_name(stop: SaStop) -> &'static str {
    match stop {
        SaStop::MaxIterations => "maxit",
        SaStop::MaxTime => "sa_time",
        SaStop::MaxCalls => "max_call",
        SaStop::NoImprovement => "nb_stop_improvement",
        SaStop::Cancelled => "cancelled",
    }
}

/// The dictionary [`fit_sa`] returns.
fn fit_sa_dict(py: Python<'_>, fit: ElefanSa) -> PyResult<Bound<'_, PyDict>> {
    let p = &fit.par;
    let estimates = [p.linf, p.k, p.t_anchor, p.c, p.ts];
    let dict = growth_dict(py, &estimates)?;
    dict.set_item("phiL", fit.phi_l)?;
    dict.set_item("Rn_max", fit.rn_max)?;
    // R's par: C and ts only when seasonalised, then phiL
    let fitted = if fit.seasonalised { 5 } else { 3 };
    let par = growth_dict(py, &estimates[..fitted])?;
    par.set_item("phiL", fit.phi_l)?;
    dict.set_item("par", par)?;
    dict.set_item("ncohort", fit.ncohort)?;
    dict.set_item("agemax", fit.agemax)?;
    dict.set_item("seasonalised", fit.seasonalised)?;
    dict.set_item("seed", fit.seed)?;
    dict.set_item("iter", fit.iterations)?;
    dict.set_item("stop", sa_stop_name(fit.stop))?;
    dict.set_item("score_trace", PyArray1::from_vec(py, fit.score_trace))?;
    Ok(dict)
}

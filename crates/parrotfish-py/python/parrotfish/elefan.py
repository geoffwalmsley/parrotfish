"""ELEFAN (Electronic LEngth Frequency ANalysis): growth parameters from length-frequency data.

Ports TropFishR's ``lfqRestructure`` (:func:`restructure`), the score of growth curves
``lfqFitCurves`` (:func:`fit_curves`), and its three fits: the response surface analysis and
K-scan ``ELEFAN`` (:func:`fit_rsa`), the genetic algorithm ``ELEFAN_GA`` (:func:`fit_ga`) and
the simulated annealing ``ELEFAN_SA`` (:func:`fit_sa`), with ``ELEFAN``'s grid as R computes
it (:func:`grid`); the bootstrapped genetic algorithm
``ELEFAN_GA_boot`` (:func:`fit_ga_boot`) and simulated annealing ``ELEFAN_SA_boot``
(:func:`fit_sa_boot`), with their summary ``bootSummary`` (:func:`boot_summary`).

Growth parameters go in and come out by TropFishR's names: ``Linf``, ``K``, ``t_anchor``,
``C``, ``ts`` and ``phiL``, as in R's ``par`` lists.
"""

from typing import Literal, TypedDict

import numpy as np
import numpy.typing as npt

from parrotfish._core import (
    boot_summary,
    fit_curves,
    fit_ga,
    fit_ga_boot,
    fit_rsa,
    fit_sa,
    fit_sa_boot,
    grid,
    restructure,
)

__all__ = [
    "BootDensity",
    "BootFit",
    "BootGenerationProgress",
    "BootProgress",
    "BootRaw",
    "BootResampleProgress",
    "BootSummary",
    "CurveFit",
    "Curves",
    "GaBoot",
    "GaFit",
    "GaProgress",
    "GrowthPar",
    "Restructured",
    "RsaFit",
    "RsaProgress",
    "SaBoot",
    "SaBootFit",
    "SaBootIterationProgress",
    "SaBootProgress",
    "SaBootResampleProgress",
    "SaFit",
    "SaProgress",
    "boot_summary",
    "fit_curves",
    "fit_ga",
    "fit_ga_boot",
    "fit_rsa",
    "fit_sa",
    "fit_sa_boot",
    "grid",
    "restructure",
]


class Restructured(TypedDict):
    """What :func:`restructure` returns: what TropFishR's ``lfqRestructure`` adds to ``lfq``."""

    rcounts: npt.NDArray[np.float64]
    """The restructured scores (R: ``rcounts``), shaped like ``lfq.catch``."""
    peaks_mat: npt.NDArray[np.int64]
    """Each run of positive scores numbered uniquely, 0 elsewhere (R: ``peaks_mat``)."""
    asp: float
    """The available sum of peaks (R: ``ASP``)."""
    ma: int
    """The moving average used (R: ``MA``)."""
    addl_sqrt: bool
    """Whether the square-root adjustment was made (R: ``addl.sqrt``)."""


class GrowthPar(TypedDict, total=False):
    """Growth parameters by TropFishR's names: R's ``par``, ``low_par`` and ``up_par`` lists.

    Every key is optional here; :func:`fit_curves` requires ``Linf``, ``K`` and ``t_anchor``.
    """

    Linf: float
    """The asymptotic length."""
    K: float
    """The growth coefficient, per year."""
    t_anchor: float
    """The time of year (0 to 1) at which the cohorts have length 0."""
    C: float
    """The amplitude of the seasonal oscillation (0: none)."""
    ts: float
    """The onset of the seasonal oscillation."""
    phiL: float
    """The growth performance index ``log10(K) + 2 log10(Linf)`` (in results only)."""


class Curves(TypedDict):
    """The points of the growth curves (R's ``Lt`` data frame), one array value per point."""

    t: npt.NDArray[np.float64]
    """The time, a sampling time or the last one plus 0.2 years, as a decimal year."""
    Lt: npt.NDArray[np.float64]
    """The length at that time."""
    cohort: npt.NDArray[np.int64]
    """The cohort, from 0, an index into ``anchors`` (R's ``ct`` is ``cohort + 1``)."""
    rel_age: npt.NDArray[np.float64]
    """The time since the cohort's anchor (R: ``rel.age``)."""


class CurveFit(TypedDict):
    """What :func:`fit_curves` returns: what TropFishR's ``lfqFitCurves`` adds to ``lfq``."""

    ESP: float
    """The explained sum of peaks."""
    fASP: float
    """``ESP / ASP``."""
    fESP: float
    """``10^(ESP / ASP) / 10``, the score ELEFAN maximises."""
    Rn_max: float
    """The same as ``fESP``."""
    agemax: float
    """The oldest relative age drawn."""
    ncohort: int
    """The number of cohorts."""
    curves: Curves
    """The curve points (R: ``Lt``)."""
    anchors: npt.NDArray[np.float64]
    """The anchor times of the cohorts, as decimal years (R's internal ``tAs``)."""
    hit: npt.NDArray[np.int64]
    """How often the score counts each cell, shaped like ``lfq.catch`` (R's internal ``hit``)."""


class GaProgress(TypedDict):
    """What :func:`fit_ga`'s ``progress`` callback gets, once per generation."""

    iter: int
    """The generation, from 1."""
    maxiter: int
    """The most generations the fit runs."""
    best_fitness: float
    """The best score (``fESP``) of this generation."""
    mean_fitness: float
    """The mean score of this generation."""
    run: int
    """How many generations so far had the best score; the fit stops when it reaches ``run``."""


class GaFit(TypedDict):
    """What :func:`fit_ga` returns: TropFishR's ``ELEFAN_GA`` estimates, and the run."""

    Linf: float
    """The asymptotic length."""
    K: float
    """The growth coefficient, per year."""
    t_anchor: float
    """The time of year (0 to 1) at which the cohorts have length 0."""
    C: float
    """The amplitude of the seasonal oscillation; 0 when not ``seasonalised``."""
    ts: float
    """The onset of the seasonal oscillation; 0 when not ``seasonalised``."""
    phiL: float
    """The growth performance index ``log10(K) + 2 log10(Linf)``."""
    Rn_max: float
    """The best score (``fESP``)."""
    par: GrowthPar
    """R's ``par``: ``Linf``, ``K``, ``t_anchor``, ``C`` and ``ts`` when seasonalised, ``phiL``."""
    ncohort: int
    """The number of cohorts of :func:`fit_curves` at ``par``."""
    agemax: float
    """The oldest relative age of :func:`fit_curves` at ``par``."""
    seasonalised: bool
    """Whether ``C`` and ``ts`` were fitted."""
    seed: int
    """The seed the run started from: the one given, or the one drawn."""
    low_par: GrowthPar
    """The lower bounds searched."""
    up_par: GrowthPar
    """The upper bounds searched."""
    iter: int
    """The generations run."""
    stop: Literal["run", "max_fitness", "maxiter", "cancelled"]
    """Why the run stopped."""
    best_fitness: npt.NDArray[np.float64]
    """The best score of each generation (R: ``fit@summary[, "max"]``)."""
    mean_fitness: npt.NDArray[np.float64]
    """The mean score of each generation (R: ``fit@summary[, "mean"]``)."""
    solution: npt.NDArray[np.float64]
    """The best individuals of the last generation, a row each; ``par`` is the first."""
    population: npt.NDArray[np.float64]
    """The last generation, a row per individual."""
    fitness: npt.NDArray[np.float64]
    """The last generation's scores (NaN where missing)."""


class RsaProgress(TypedDict):
    """What :func:`fit_rsa`'s ``progress`` callback gets, after each cell of the grid."""

    cell: int
    """The cells done, from 1 (R's progress bar ``counter``)."""
    n_cells: int
    """The cells of the grid."""
    row: int
    """The cell's row in ``score_mat`` (its ``K``), from 0."""
    column: int
    """The cell's column in ``score_mat`` (its ``Linf``), from 0."""
    Linf: float
    """The cell's ``Linf``."""
    K: float
    """The cell's ``K``."""
    t_anchor: float
    """The cell's ``t_anchor``."""
    ESP: float
    """The cell's explained sum of peaks."""
    score: float
    """The cell's score, as in ``score_mat``."""


class RsaFit(TypedDict):
    """What :func:`fit_rsa` returns: TropFishR's ``ELEFAN`` estimates and score surface."""

    Linf: float
    """The asymptotic length: the best cell's, as R reads it back from ``linf_names``."""
    K: float
    """The growth coefficient, per year: the best cell's, from ``k_names`` (2 decimals)."""
    t_anchor: float
    """The best cell's ``t_anchor``, to 15 significant digits."""
    C: float
    """The amplitude of the seasonal oscillation, as given."""
    ts: float
    """The onset of the seasonal oscillation, as given."""
    phiL: float
    """The growth performance index ``log10(K) + 2 log10(Linf)``."""
    Rn_max: float
    """The best score in ``score_mat``."""
    par: GrowthPar
    """R's ``par``: ``Linf``, ``K``, ``t_anchor``, ``C``, ``ts`` and ``phiL``."""
    ncohort: int
    """The number of cohorts of :func:`fit_curves` at ``par``."""
    agemax: float
    """The oldest relative age of :func:`fit_curves` at ``par``."""
    score_mat: npt.NDArray[np.float64]
    """Each cell's score, ``round(10^(ESP/ASP) / 10, 3)``: a row per ``K``, a column per
    ``Linf``."""
    linfs: npt.NDArray[np.float64]
    """The ``Linf`` of each column."""
    ks: npt.NDArray[np.float64]
    """The ``K`` of each row."""
    linf_names: list[str]
    """R's ``colnames(score_mat)``: ``as.character(Linfs)``."""
    k_names: list[str]
    """R's ``rownames(score_mat)``: the ``K`` values rounded to 2 decimals."""
    best: tuple[int, int]
    """The best cell, ``(row, column)`` from 0: the first in column-major order of the ties."""
    esp_mat: npt.NDArray[np.float64]
    """Each cell's explained sum of peaks (R's internal ``ESP_list_L``)."""
    t_anchor_mat: npt.NDArray[np.float64]
    """Each cell's ``t_anchor`` (R's internal ``ESP_tanch_L``)."""
    cancelled: bool
    """Whether ``progress`` stopped the fit: the cells not reached are NaN."""


class SaProgress(TypedDict):
    """What :func:`fit_sa`'s ``progress`` callback gets, after each temperature step."""

    iter: int
    """GenSA's step, from 1."""
    maxit: int
    """The most steps the fit runs."""
    temperature: float
    """The temperature of the step."""
    evaluations: int
    """Evaluations of the score so far."""
    Rn_max: float
    """The best score so far."""
    par: GrowthPar
    """Its parameters: ``Linf``, ``K``, ``t_anchor``, and ``C`` and ``ts`` when seasonalised."""


class SaFit(TypedDict):
    """What :func:`fit_sa` returns: TropFishR's ``ELEFAN_SA`` estimates, and the run."""

    Linf: float
    """The asymptotic length."""
    K: float
    """The growth coefficient, per year."""
    t_anchor: float
    """The time of year (0 to 1) at which the cohorts have length 0."""
    C: float
    """The amplitude of the seasonal oscillation; 0 when not ``seasonalised``."""
    ts: float
    """The onset of the seasonal oscillation; 0 when not ``seasonalised``."""
    phiL: float
    """The growth performance index ``log10(K) + 2 log10(Linf)``."""
    Rn_max: float
    """The best score (``fESP``)."""
    par: GrowthPar
    """R's ``par``: ``Linf``, ``K``, ``t_anchor``, ``C`` and ``ts`` when seasonalised, ``phiL``."""
    ncohort: int
    """The number of cohorts of :func:`fit_curves` at ``par``."""
    agemax: float
    """The oldest relative age of :func:`fit_curves` at ``par``."""
    seasonalised: bool
    """Whether ``C`` and ``ts`` were fitted."""
    seed: int
    """The seed of GenSA's generator."""
    iter: int
    """GenSA's step when the run stopped."""
    stop: Literal["maxit", "sa_time", "nb_stop_improvement", "max_call", "cancelled"]
    """Why the run stopped."""
    score_trace: npt.NDArray[np.float64]
    """The score of every evaluation, in order: the data of R's score graph (``plot.score``)."""


class BootGenerationProgress(TypedDict):
    """What :func:`fit_ga_boot`'s ``progress`` gets once per generation of each resample."""

    kind: Literal["generation"]
    """Which of the two this is."""
    resample: int
    """The resample, from 1 (R's ``x``)."""
    nresamp: int
    """The number of resamples."""
    iter: int
    """The generation, from 1."""
    maxiter: int
    """The most generations each fit runs."""
    best_fitness: float
    """The best score (``fESP``) of this generation."""
    mean_fitness: float
    """The mean score of this generation."""
    run: int
    """How many generations so far had the best score; the fit stops when it reaches ``run``."""


class BootFit(TypedDict):
    """One resample's fit: a row of :func:`fit_ga_boot`'s result."""

    Linf: float
    """The asymptotic length."""
    K: float
    """The growth coefficient, per year."""
    t_anchor: float
    """The time of year (0 to 1) at which the cohorts have length 0."""
    C: float
    """The amplitude of the seasonal oscillation; 0 when not ``seasonalised``."""
    ts: float
    """The onset of the seasonal oscillation; 0 when not ``seasonalised``."""
    phiL: float
    """The growth performance index ``log10(K) + 2 log10(Linf)``."""
    agemax: float
    """The oldest relative age of :func:`fit_curves` at the estimates."""
    seed: int
    """The resample's seed, ``seed + x``."""
    Rn_max: float
    """The best score (``fESP``), unrounded."""
    ncohort: int
    """The number of cohorts of :func:`fit_curves` at the estimates."""
    iter: int
    """The generations run."""
    stop: Literal["run", "max_fitness", "maxiter"]
    """Why the genetic algorithm stopped."""


class BootResampleProgress(TypedDict):
    """What :func:`fit_ga_boot`'s ``progress`` gets once per resample, when it is done."""

    kind: Literal["resample"]
    """Which of the two this is."""
    resample: int
    """The resample, from 1 (R's ``x``)."""
    nresamp: int
    """The number of resamples."""
    fit: BootFit
    """Its fit."""


BootProgress = BootGenerationProgress | BootResampleProgress
"""What :func:`fit_ga_boot`'s ``progress`` gets: a generation, or a resample's fit."""


class BootRaw(TypedDict, total=False):
    """R's ``bootRaw``: the estimates of each resample, a float64 array each."""

    Linf: npt.NDArray[np.float64]
    """The asymptotic length."""
    K: npt.NDArray[np.float64]
    """The growth coefficient, per year."""
    t_anchor: npt.NDArray[np.float64]
    """The time of year (0 to 1) at which the cohorts have length 0."""
    C: npt.NDArray[np.float64]
    """The amplitude of the seasonal oscillation; only when seasonalised."""
    ts: npt.NDArray[np.float64]
    """The onset of the seasonal oscillation; only when seasonalised."""
    phiL: npt.NDArray[np.float64]
    """The growth performance index."""
    agemax: npt.NDArray[np.float64]
    """The oldest relative age of :func:`fit_curves` at the estimates."""


class GaBoot(TypedDict):
    """What :func:`fit_ga_boot` returns: TropFishR's ``ELEFAN_GA_boot`` result without its
    summary (:func:`boot_summary`), and the runs."""

    boot_raw: BootRaw
    """R's ``bootRaw``: the estimates of each resample."""
    seed: npt.NDArray[np.int64]
    """R's ``seed``: each resample's seed, ``base_seed + x``."""
    Rn_max: npt.NDArray[np.float64]
    """Each fit's score, unrounded (:func:`boot_summary` rounds it, as R returns it)."""
    seasonalised: bool
    """Whether ``C`` and ``ts`` were fitted."""
    base_seed: int
    """The seed of the run, the one given or the one drawn: resample ``x`` used
    ``base_seed + x``."""
    cancelled: bool
    """Whether ``progress`` stopped the run before its last resample."""
    ncohort: npt.NDArray[np.int64]
    """Each fit's number of cohorts."""
    iter: npt.NDArray[np.int64]
    """The generations each fit ran."""
    stop: list[Literal["run", "max_fitness", "maxiter"]]
    """Why each fit's genetic algorithm stopped."""


class BootDensity(TypedDict):
    """The kernel density of :func:`boot_summary` (R's internal ``fhat``)."""

    H: npt.NDArray[np.float64]
    """The bandwidth matrix of ``ks::Hpi``, a row and a column per parameter."""
    estimate: npt.NDArray[np.float64]
    """The density at each resample."""
    max_index: int
    """The resample with the highest density, from 0: ``max_den``."""
    in_ci: npt.NDArray[np.bool_]
    """Whether each resample is in the multivariate confidence region."""


class BootSummary(TypedDict):
    """What :func:`boot_summary` returns: TropFishR's ``bootSummary``, besides ``bootRaw`` and
    ``seed``."""

    names: list[str]
    """The names of the values: the parameters, then ``phiL`` and ``agemax``."""
    Rn_max: npt.NDArray[np.float64]
    """Each resample's score, rounded to 3 decimals (R's ``Rn_max``)."""
    max_den: dict[str, float]
    """R's ``maxDen``: the estimates of the resample of highest density; NaN when the density
    could not be estimated (but a given ``agemax``)."""
    median: dict[str, float]
    """R's ``median``."""
    ci: dict[str, tuple[float, float]]
    """R's ``CI``: the univariate confidence intervals, ``(lo, up)``."""
    multi_ci: dict[str, tuple[float, float]]
    """R's ``multiCI``: the range of the resamples in the multivariate confidence region; NaN
    when the density could not be estimated."""
    density: BootDensity | None
    """The kernel density, or ``None`` when it could not be estimated."""
    warning: str | None
    """R's warning when the density could not be estimated, word for word; else ``None``."""


class SaBootIterationProgress(SaProgress):
    """What :func:`fit_sa_boot`'s ``progress`` gets after each temperature step of each
    resample: :func:`fit_sa`'s progress, with the resample."""

    kind: Literal["iteration"]
    """Which of the two this is."""
    resample: int
    """The resample, from 1 (R's ``x``)."""
    nresamp: int
    """The number of resamples."""


class SaBootFit(TypedDict):
    """One resample's fit: a row of :func:`fit_sa_boot`'s result."""

    Linf: float
    """The asymptotic length."""
    K: float
    """The growth coefficient, per year."""
    t_anchor: float
    """The time of year (0 to 1) at which the cohorts have length 0."""
    C: float
    """The amplitude of the seasonal oscillation; 0 when not ``seasonalised``."""
    ts: float
    """The onset of the seasonal oscillation; 0 when not ``seasonalised``."""
    phiL: float
    """The growth performance index ``log10(K) + 2 log10(Linf)``."""
    agemax: float
    """The oldest relative age of :func:`fit_curves` at the estimates."""
    seed: int
    """The resample's seed, ``seed + x``."""
    Rn_max: float
    """The best score (``fESP``), unrounded."""
    ncohort: int
    """The number of cohorts of :func:`fit_curves` at the estimates."""
    evaluations: int
    """The evaluations of the score in the annealing."""
    iter: int
    """GenSA's step when the annealing stopped."""
    stop: Literal["maxit", "sa_time", "max_call"]
    """Why the annealing stopped."""


class SaBootResampleProgress(TypedDict):
    """What :func:`fit_sa_boot`'s ``progress`` gets once per resample, when it is done."""

    kind: Literal["resample"]
    """Which of the two this is."""
    resample: int
    """The resample, from 1 (R's ``x``)."""
    nresamp: int
    """The number of resamples."""
    fit: SaBootFit
    """Its fit."""


SaBootProgress = SaBootIterationProgress | SaBootResampleProgress
"""What :func:`fit_sa_boot`'s ``progress`` gets: a temperature step, or a resample's fit."""


class SaBoot(TypedDict):
    """What :func:`fit_sa_boot` returns: TropFishR's ``ELEFAN_SA_boot`` result without its
    summary (:func:`boot_summary`), and the runs."""

    boot_raw: BootRaw
    """R's ``bootRaw``: the estimates of each resample."""
    seed: npt.NDArray[np.int64]
    """R's ``seed``: each resample's seed, ``base_seed + x``."""
    Rn_max: npt.NDArray[np.float64]
    """Each fit's score, unrounded (:func:`boot_summary` rounds it, as R returns it)."""
    seasonalised: bool
    """Whether ``C`` and ``ts`` were fitted."""
    base_seed: int
    """The seed of the run, the one given or the one drawn: resample ``x`` used
    ``base_seed + x``."""
    cancelled: bool
    """Whether ``progress`` stopped the run before its last resample."""
    ncohort: npt.NDArray[np.int64]
    """Each fit's number of cohorts."""
    evaluations: npt.NDArray[np.int64]
    """The evaluations of the score in each fit's annealing."""
    iter: npt.NDArray[np.int64]
    """GenSA's step when each fit's annealing stopped."""
    stop: list[Literal["maxit", "sa_time", "max_call"]]
    """Why each fit's annealing stopped."""

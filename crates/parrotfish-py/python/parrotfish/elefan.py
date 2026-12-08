"""ELEFAN (Electronic LEngth Frequency ANalysis): growth parameters from length-frequency data.

Ports TropFishR's ``lfqRestructure`` (:func:`restructure`), the score of growth curves
``lfqFitCurves`` (:func:`fit_curves`), and its three fits: the response surface analysis and
K-scan ``ELEFAN`` (:func:`fit_rsa`), the genetic algorithm ``ELEFAN_GA`` (:func:`fit_ga`) and
the simulated annealing ``ELEFAN_SA`` (:func:`fit_sa`).

Growth parameters go in and come out by TropFishR's names: ``Linf``, ``K``, ``t_anchor``,
``C``, ``ts`` and ``phiL``, as in R's ``par`` lists.
"""

from typing import Literal, TypedDict

import numpy as np
import numpy.typing as npt

from parrotfish._core import fit_curves, fit_ga, fit_rsa, fit_sa, restructure

__all__ = [
    "CurveFit",
    "Curves",
    "GaFit",
    "GaProgress",
    "GrowthPar",
    "Restructured",
    "RsaFit",
    "RsaProgress",
    "SaFit",
    "SaProgress",
    "fit_curves",
    "fit_ga",
    "fit_rsa",
    "fit_sa",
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

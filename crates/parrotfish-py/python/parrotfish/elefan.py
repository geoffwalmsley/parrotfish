"""ELEFAN (Electronic LEngth Frequency ANalysis): growth parameters from length-frequency data.

Ports TropFishR's ``lfqRestructure`` (:func:`restructure`), the score of growth curves
``lfqFitCurves`` (:func:`fit_curves`) and the genetic-algorithm fit ``ELEFAN_GA``
(:func:`fit_ga`). ``ELEFAN`` (response surface analysis) and ``ELEFAN_SA`` (simulated
annealing) come later, as ``fit_rsa`` and ``fit_sa``.

Growth parameters go in and come out by TropFishR's names: ``Linf``, ``K``, ``t_anchor``,
``C``, ``ts`` and ``phiL``, as in R's ``par`` lists.
"""

from typing import Literal, TypedDict

import numpy as np
import numpy.typing as npt

from parrotfish._core import fit_curves, fit_ga, restructure

__all__ = [
    "CurveFit",
    "Curves",
    "GaFit",
    "GaProgress",
    "GrowthPar",
    "Restructured",
    "fit_curves",
    "fit_ga",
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

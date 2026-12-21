"""Mortality: natural mortality from empirical formulas, and total mortality from catch curves.

Ports TropFishR's ``M_empirical`` (:func:`m_empirical`), natural mortality M from life-history
parameters with twelve empirical formulas, and ``catchCurve``: total mortality Z from the
length-converted catch curve (:func:`catch_curve`) and from the catch curve of age composition
data (:func:`catch_curve_age`), both with the selection ogive; and ``catchCurve(boot = )``, the
catch curve of each resample of a bootstrapped growth analysis (:func:`catch_curve_boot`);
``Z_BevertonHolt``, total mortality from the mean length (:func:`z_beverton_holt`) or age
(:func:`z_beverton_holt_age`) of the catch; ``powell_wetherall``, ``Linf`` and Z/K from the
mean length above each length (:func:`powell_wetherall`); ``Z_CPUE``, total mortality from catch
per unit of effort by age (:func:`z_cpue`); and ``MstochThen``, natural mortality of Then et al.'s
growth-based model for each resample of a bootstrapped growth analysis (:func:`m_stoch_then`).

The life-history parameters keep TropFishR's names (``Linf``, ``K_l``, ``GSI``, ...), as do the
mortality and selection symbols of the results (``M``, ``Z``, ``FM``, ``L50``, ``Sobs``, ...);
point and column numbers (``reg_int``, ``catch_columns``) count from 1, as in R.
"""

from typing import Literal, TypedDict

import numpy as np
import numpy.typing as npt

from parrotfish._core import (
    catch_curve,
    catch_curve_age,
    catch_curve_boot,
    m_empirical,
    m_stoch_then,
    powell_wetherall,
    z_beverton_holt,
    z_beverton_holt_age,
    z_cpue,
)

__all__ = [
    "CatchCurve",
    "CatchCurveBoot",
    "CatchCurvePar",
    "MEstimates",
    "MStochThen",
    "PowellWetherall",
    "Rebinned",
    "RegressionLine",
    "RegressionPoints",
    "SelectionOgive",
    "SizeDependentM",
    "ZBevertonHolt",
    "ZBevertonHoltAge",
    "ZBevertonHoltPar",
    "ZCpue",
    "ZCpueMatrix",
    "ZCpueZ",
    "catch_curve",
    "catch_curve_age",
    "catch_curve_boot",
    "m_empirical",
    "m_stoch_then",
    "powell_wetherall",
    "z_beverton_holt",
    "z_beverton_holt_age",
    "z_cpue",
]


class MEstimates(TypedDict):
    """What :func:`m_empirical` returns without ``"Gislason"``: R's one-column matrix ``M``."""

    names: list[str | None]
    """The row names, such as ``"Pauly (1980) - Length Equation"``; ``None`` for the rows R
    adds for duplicated methods."""
    M: npt.NDArray[np.float64]
    """The estimates of M, per year, one per row; NaN where R's is ``NA`` (Gunderson and
    Dygert's, the duplicated methods' rows, and a missing input)."""


class SizeDependentM(TypedDict):
    """What :func:`m_empirical` returns with ``"Gislason"``: R's data frame, M at each length."""

    Bl: npt.NDArray[np.float64]
    """The body lengths, as given."""
    Ml: npt.NDArray[np.float64]
    """M at each body length, per year."""


class CatchCurvePar(TypedDict, total=False):
    """The growth parameters :func:`catch_curve` takes, by TropFishR's names.

    ``Linf`` and ``K`` are required; the others default to 0 when left out (or ``None``).
    """

    Linf: float
    """The asymptotic length."""
    K: float
    """The growth coefficient, per year."""
    t0: float
    """The theoretical age at length 0. Default 0."""
    C: float
    """The amplitude of the seasonal oscillation. Default 0 (none)."""
    ts: float
    """The onset of the seasonal oscillation. Default 0."""
    t_anchor: float
    """Ignored, as by R's ``catchCurve``: an ELEFAN fit's ``par`` can be passed as it is."""
    phiL: float
    """Ignored: the growth performance index of an ELEFAN fit's ``par``."""


class RegressionLine(TypedDict):
    """A regression line of the catch curve and the mortality it gives."""

    reg_int: list[int]
    """The points of the line, counted from 1 (R's ``reg_int``): the first and the last, sorted;
    for ``auto``, R's ``which()`` of the highest point plus 1 and of the last point above 0.2,
    the first two of which make the line (more than two on ties)."""
    intercept: float
    """``summary(lm)$coefficients[1]``: the intercept."""
    slope: float
    """``summary(lm)$coefficients[2]``: the slope (the intercept's standard error when the slope
    cannot be estimated, as R indexes the matrix)."""
    se_slope: float
    """``summary(lm)$coefficients[4]``: the slope's standard error."""
    r_squared: float
    """``summary(lm)$r.squared``."""
    df_residual: int
    """The residual degrees of freedom."""
    Z: float
    """Total mortality, per year: ``abs(slope)``, times ``K`` for the cumulative catch curve of
    length data."""
    se: float
    """The standard error of ``Z``."""
    confidence_int: tuple[float, float]
    """R's ``confidenceInt``: ``abs(slope)`` minus and plus ``abs(se_slope) * qt(0.975, df)``
    (not times ``K``, as in R)."""
    FM: float | None
    """Fishing mortality ``Z - M``, with ``M``; else ``None``."""


class SelectionOgive(TypedDict):
    """The selection ogive (``calc_ogive=True``), from the points before the regression line."""

    intercept: float
    """The intercept of the last regression line (R keeps the loop's last)."""
    T1: float
    """The intercept of the regression of ``ln_1_S_1`` on the ages."""
    T2: float
    """The absolute value of that regression's slope."""
    Sobs: npt.NDArray[np.float64]
    """The observed selection of each point before the line."""
    ln_1_S_1: npt.NDArray[np.float64]
    """``log(1/Sobs - 1)``, NaN where not finite."""
    Sest: npt.NDArray[np.float64]
    """The estimated selection of each point, ``1/(1 + exp(T1 - T2 * x))``."""
    t50: float
    """The age at first capture (50% selected): ``T1/T2``."""
    t75: float
    """The age at which 75% are selected."""
    t95: float
    """The age at which 95% are selected."""
    L50: float | None
    """The length at first capture: the length at ``t50``; ``None`` for age data (R has no
    growth parameters)."""
    L75: float | None
    """The length at ``t75``; ``None`` for age data."""
    L95: float | None
    """The length at ``t95``; ``None`` for age data."""
    warning: str | None
    """R's warning when the ogive could not be estimated (fewer than two classes for its
    regression): the selection parameters are then NaN. Else ``None``."""


class Rebinned(TypedDict):
    """The length classes and catch after re-binning (``bin_size``): R's result's ``midLengths``
    and ``catch``."""

    mid_lengths: npt.NDArray[np.float64]
    """The mid-lengths of the new classes."""
    catch: npt.NDArray[np.float64]
    """The catch of each new class: a vector if the catch was one, else a row per class."""


class CatchCurve(TypedDict):
    """What :func:`catch_curve` and :func:`catch_curve_age` return."""

    x: npt.NDArray[np.float64]
    """The points' x: R's ``t_midL`` (``ln_Linf_L`` for the cumulative catch curve); for age
    data ``tplusdt_2`` (or ``classes.num`` for the constant parameter system)."""
    y: npt.NDArray[np.float64]
    """The points' y: R's ``lnC_dt`` (``lnC`` for the cumulative catch curve and the constant
    parameter system)."""
    lines: list[RegressionLine]
    """The regression lines, in the order given."""
    ogive: SelectionOgive | None
    """The selection ogive, with ``calc_ogive``; else ``None``."""
    rebinned: Rebinned | None
    """The re-binned classes and catch, with ``bin_size``; else ``None``."""


class RegressionPoints(TypedDict):
    """The points of one resample's regression (R's ``misc$datcc``)."""

    x: npt.NDArray[np.float64]
    """The points' x (``t_midL``, or ``ln_Linf_L`` for the cumulative catch curve)."""
    y: npt.NDArray[np.float64]
    """The points' y (``lnC_dt``, or ``lnC``)."""


class CatchCurveBoot(TypedDict):
    """What :func:`catch_curve_boot` returns: what TropFishR's ``catchCurve(boot = )`` adds to
    the boot object."""

    Z: npt.NDArray[np.float64]
    """Each resample's total mortality (``bootRaw$Z``); NaN where skipped."""
    FM: npt.NDArray[np.float64] | None
    """Each resample's ``Z - M`` (``bootRaw$FM``), with ``nat_mort``; else ``None``."""
    L50: npt.NDArray[np.float64] | None
    """Each resample's length at first capture (``bootRaw$L50``), with ``calc_ogive``; else
    ``None``."""
    L75: npt.NDArray[np.float64] | None
    """``bootRaw$L75``, as ``L50``."""
    max_den: dict[str, float]
    """R's ``maxDen`` of ``Z`` (and ``FM``, ``L50``, ``L75``): the mode of the kernel density."""
    median: dict[str, float]
    """R's ``median`` of each."""
    ci: dict[str, tuple[float, float]]
    """R's ``CI`` of each, ``(lo, up)``."""
    intercept: npt.NDArray[np.float64]
    """Each resample's regression intercept (``misc$intsCC``)."""
    points: list[RegressionPoints]
    """Each resample's regression points (``misc$datcc``); empty when skipped."""
    knife_edge: npt.NDArray[np.bool_] | None
    """Whether each resample's selection was taken as knife-edge (``misc$knifeEdge``), with
    ``calc_ogive``; else ``None``."""
    regint: tuple[float, float]
    """The range of every regression's x (``misc$regint``); NaN without any."""
    reg_int: list[tuple[int, int] | None]
    """Each resample's first and last regression point, counted from 1; ``None`` when skipped
    before they were chosen."""
    skip: list[
        Literal[
            "catch curve failed", "no descending limb found", "regression failed", "positive slope"
        ]
        | None
    ]
    """Why each resample was skipped (R's warning counts them), or ``None``."""
    no_ogive: int
    """The resamples whose selection ogive could not be estimated (R warns)."""
    non_integer_catch: bool
    """Whether the catch has counts that are not whole numbers (R warns)."""


class ZBevertonHoltPar(TypedDict, total=False):
    """The growth parameters :func:`z_beverton_holt` takes (R: ``param$Linf``, ``param$K``).

    ``Linf`` and ``K`` are required. ``t0``, ``C``, ``ts``, ``t_anchor`` and ``phiL`` are
    ignored, as R does not read them, so the ``par`` of an ELEFAN fit can be passed as it is.
    """

    Linf: float
    """The asymptotic length."""
    K: float
    """The growth coefficient, per year."""
    t0: float
    """Ignored."""
    C: float
    """Ignored."""
    ts: float
    """Ignored."""
    t_anchor: float
    """Ignored."""
    phiL: float
    """Ignored."""


class ZBevertonHolt(TypedDict):
    """What :func:`z_beverton_holt` returns: the three values TropFishR's ``Z_BevertonHolt``
    adds to ``param`` for length data."""

    Lmean: float
    """The mean length of the catch from the class nearest ``Lprime_tprime`` on."""
    Lprime: float
    """``Lprime_tprime`` less half the width of the first class."""
    Z: float
    """Total mortality, per year: ``K (Linf - Lmean) / (Lmean - Lprime)``."""


class ZBevertonHoltAge(TypedDict):
    """What :func:`z_beverton_holt_age` returns: the three values TropFishR's
    ``Z_BevertonHolt`` adds to ``param`` for age data."""

    tmean: float
    """The mean age of the catch from the age nearest ``Lprime_tprime`` on."""
    tprime: float
    """``Lprime_tprime`` less half the step of the first age."""
    Z: float
    """Total mortality, per year: ``1 / (tmean - tprime)``."""


class PowellWetherall(TypedDict):
    """What :func:`powell_wetherall` returns: the values TropFishR's ``powell_wetherall`` adds
    to ``param``, and the regression line its plot draws."""

    Lmean_Lprime: npt.NDArray[np.float64]
    """The mean length of the catch from each class on, less ``Lprime``; NaN where the mean is
    missing. One per length class."""
    Lprime: npt.NDArray[np.float64]
    """Each class's mid-length less half the width of the first class."""
    Linf_est: float
    """``Linf``: ``-a/b``, from the line's intercept ``a`` and slope ``b``."""
    se_Linf: float
    """The standard error of ``Linf_est``."""
    confidenceInt_Linf: tuple[float, float]
    """The 95% confidence interval of ``Linf_est``."""
    ZK: float
    """Z/K: ``-(1 + b)/b``."""
    se_ZK: float
    """The standard error of ``ZK``: that of the slope."""
    confidenceInt_ZK: tuple[float, float]
    """The 95% confidence interval of ``ZK``."""
    intercept: float
    """``summary(lm)$coefficients[1]``: the line's intercept ``a``."""
    slope: float
    """``summary(lm)$coefficients[2]``: the line's slope ``b``."""
    r_squared: float
    """``summary(lm)$r.squared``."""
    df_residual: int
    """The residual degrees of freedom."""


class ZCpueMatrix(TypedDict):
    """What :func:`z_cpue` returns with the standard method: R's ``Z_mat``."""

    Z_mat: dict[str, list[str] | npt.NDArray[np.float64]]
    """R's data frame, its columns in R's order: ``cohort``, the labels of the rows (all but the
    last cohort), then Z per cohort from the second, named by its label: row ``k`` of the column
    of age group ``i`` is Z between age groups ``k`` and ``i``, NaN below the diagonal. A label
    met twice overwrites its column, and a label ``"cohort"`` the cohort column (with Z), as in
    R."""


class ZCpueZ(TypedDict):
    """What :func:`z_cpue` returns with Heincke's or Robson and Chapman's method."""

    Z: float
    """Total mortality, per year."""


ZCpue = ZCpueMatrix | ZCpueZ
"""What :func:`z_cpue` returns: ``Z_mat`` with the standard method, else ``Z``."""


class MStochThen(TypedDict):
    """What :func:`m_stoch_then` returns: what TropFishR's ``MstochThen`` adds to the boot
    object."""

    M_Then: npt.NDArray[np.float64]
    """Each resample's natural mortality (``bootRaw$M_Then``); NaN where its ``Linf`` or ``K``
    is."""
    max_den: dict[Literal["M_Then"], float]
    """R's ``maxDen`` of ``M_Then``: the mode of the kernel density."""
    median: dict[Literal["M_Then"], float]
    """R's ``median`` of ``M_Then``."""
    ci: dict[Literal["M_Then"], tuple[float, float]]
    """R's ``CI`` of ``M_Then``, ``(lo, up)``."""

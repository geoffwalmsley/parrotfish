"""Prediction models: the yield, biomass and value a stock gives under other fishing
mortalities and gear.

Ports TropFishR's ``predict_mod``: Beverton and Holt's yield per recruit, ``type = "ypr"``
(:func:`predict_mod_ypr`), and Thompson and Bell's model, ``type = "ThompBell"``
(:func:`predict_mod_thomp_bell`), which simulates the stock (``stock_sim``) under each fishing
mortality. Not ported: ``boot`` and the plot.

The arguments keep TropFishR's names, with ``_`` for R's ``.`` (``curr_E``, ``curr_Lc``) and in
snake case where R's are in camel case (``mid_lengths``, ``mean_weight``); the results keep
R's names, with ``_`` for R's ``.`` (``Y_R_rel``, ``mat_FM_Lc_com_Y``, ``curr_YPR``).
"""

from typing import Literal, TypedDict

import numpy as np
import numpy.typing as npt

from parrotfish._core import predict_mod_boot, predict_mod_thomp_bell, predict_mod_ypr

__all__ = [
    "PredictModBoot",
    "PredictModBootMaturity",
    "PredictModThompBell",
    "PredictModThompBellFm",
    "PredictModThompBellGrid",
    "PredictModYpr",
    "StockPar",
    "StockParam",
    "ThompBellCurrents",
    "ThompBellFmRefPoints",
    "ThompBellRefPoints",
    "YprCurrents",
    "YprParam",
    "YprRefPoints",
    "YprRun",
    "predict_mod_boot",
    "predict_mod_thomp_bell",
    "predict_mod_ypr",
]


class YprParam(TypedDict, total=False):
    """``param`` of :func:`predict_mod_ypr`, by TropFishR's names. ``K`` and ``M`` are
    required; a key left out (or ``None``) is missing (R's ``NULL``), NaN is R's ``NA``."""

    K: float
    """The growth coefficient, per year."""
    M: float
    """Natural mortality, per year."""
    Linf: float | None
    """The asymptotic length."""
    Winf: float | None
    """The asymptotic weight (``a * Linf^b`` when ``Linf``, ``a`` and ``b`` are given)."""
    t0: float | None
    """The age at length 0."""
    a: float | None
    """The length-weight relationship ``W = a L^b``: ``a``, in kg (or g with ``LW_unit="g"``)."""
    b: float | None
    """The length-weight relationship's ``b``."""
    tr: float | None
    """The age at recruitment."""
    Lr: float | None
    """The length at recruitment."""
    tc: float | None
    """An age at first capture, before those of ``tc_change``."""
    Lc: float | None
    """A length at first capture, before those of ``Lc_change``."""
    mid_lengths: npt.ArrayLike | None
    """The length classes of the selection ogive (R: ``midLengths``)."""


class StockPar(TypedDict, total=False):
    """``param$par`` of :func:`predict_mod_thomp_bell`: read before ``param``'s elements."""

    FM: float | npt.ArrayLike | None
    Z: float | npt.ArrayLike | None
    M: float | npt.ArrayLike | None
    Linf: float | None
    K: float | None
    t0: float | None
    tc: float | None
    Lc: float | None
    Lmat: float | None
    wmat: float | None
    a: float | None
    b: float | None


class StockParam(TypedDict, total=False):
    """``param`` of :func:`predict_mod_thomp_bell`: the stock, by TropFishR's names. One of
    ``age`` and ``mid_lengths`` is required; a key left out (or ``None``) is missing (R's
    ``NULL``), NaN is R's ``NA``."""

    age: npt.ArrayLike | None
    """The age classes: numbers, or strings such as ``"7+"`` (the text up to a ``+``)."""
    mid_lengths: npt.ArrayLike | None
    """The mid-lengths of the length classes (R: ``midLengths``)."""
    mean_weight: npt.ArrayLike | None
    """The mean weight of each age class (R: ``meanWeight``)."""
    mean_value: npt.ArrayLike | None
    """The value per weight of each class (R: ``meanValue``)."""
    FM: float | npt.ArrayLike | None
    """The fishing mortality of each class."""
    Z: float | npt.ArrayLike | None
    """The total mortality of each class, read when ``M`` is missing."""
    M: float | npt.ArrayLike | None
    """Natural mortality: one value, or one per class."""
    Linf: float | None
    K: float | None
    t0: float | None
    tc: float | None
    """An age at first capture, before those of ``tc_change``."""
    Lc: float | None
    """A length at first capture, before those of ``Lc_change``."""
    Lmat: float | None
    """The length at 50% maturity."""
    wmat: float | None
    """The width of the maturity ogive (``L75 - L25``)."""
    a: float | None
    b: float | None
    par: StockPar | None
    """R's ``param$par``."""


class YprRun(TypedDict):
    """A run of :func:`predict_mod_ypr`, for one length or age at first capture: a column
    per name, one value per fishing mortality; ``None`` for a column R's data frame lacks."""

    FM: npt.NDArray[np.float64]
    E: npt.NDArray[np.float64]
    Ty: npt.NDArray[np.float64] | None
    Ly: npt.NDArray[np.float64] | None
    Wy: npt.NDArray[np.float64] | None
    Y_R_rel: npt.NDArray[np.float64]
    B_R_rel: npt.NDArray[np.float64]
    Y_R: npt.NDArray[np.float64] | None
    B_R: npt.NDArray[np.float64] | None
    B_R_percent: npt.NDArray[np.float64] | None


class YprRefPoints(TypedDict):
    """R's ``df_Es`` of :func:`predict_mod_ypr`: a column per name, a row per run."""

    Lc: npt.NDArray[np.float64]
    tc: npt.NDArray[np.float64]
    F01: npt.NDArray[np.float64]
    Fmax: npt.NDArray[np.float64]
    F05: npt.NDArray[np.float64] | None
    """``None`` where R has no biomass (no ``Winf``)."""
    E01: npt.NDArray[np.float64]
    Emax: npt.NDArray[np.float64]
    E05: npt.NDArray[np.float64] | None


class YprCurrents(TypedDict):
    """R's ``currents`` of :func:`predict_mod_ypr`."""

    curr_Lc: float
    curr_tc: float
    curr_E: float
    curr_F: float
    curr_YPR: float
    curr_YPR_rel: float
    curr_BPR: float
    curr_BPR_rel: float


class PredictModYpr(TypedDict):
    """What :func:`predict_mod_ypr` returns: what R's ``predict_mod`` adds to ``param``."""

    FM_change: npt.NDArray[np.float64]
    """The fishing mortalities used (from ``E_change``, or the default)."""
    Lc: npt.NDArray[np.float64]
    """The lengths at first capture of the runs."""
    tc: npt.NDArray[np.float64]
    """The ages at first capture of the runs."""
    list_Lc_runs: list[YprRun]
    """A run per length or age at first capture."""
    df_Es: YprRefPoints
    """The reference points of each run."""
    currents: YprCurrents | None
    """The current state, with ``curr_E`` and ``curr_Lc``."""


class ThompBellCurrents(TypedDict):
    """R's ``currents`` of :func:`predict_mod_thomp_bell`: R's data frame has a row per value
    of ``curr_F``, the other columns repeated."""

    curr_Lc: float
    curr_tc: float
    curr_E: float
    curr_F: npt.NDArray[np.float64]
    """``M curr_E / (1 - curr_E)``, one per value of ``M``."""
    curr_C: float
    curr_Y: float
    curr_V: float
    curr_B: float
    curr_SSB: float
    curr_SPR: float


class ThompBellRefPoints(TypedDict):
    """R's ``df_Es`` of the grid: a column per name, a row per length at first capture."""

    Lc: npt.NDArray[np.float64]
    tc: npt.NDArray[np.float64]
    F01: npt.NDArray[np.float64]
    Fmax: npt.NDArray[np.float64]
    F05: npt.NDArray[np.float64]
    E01: npt.NDArray[np.float64]
    Emax: npt.NDArray[np.float64]
    E05: npt.NDArray[np.float64]


class PredictModThompBellGrid(TypedDict):
    """What :func:`predict_mod_thomp_bell` returns with ``Lc_change`` or ``tc_change``. The
    matrices have a row per fishing mortality and a column per length at first capture."""

    branch: Literal["grid"]
    FM_change: npt.NDArray[np.float64]
    E_change: npt.NDArray[np.float64]
    Lc_change: npt.NDArray[np.float64] | None
    tc_change: npt.NDArray[np.float64] | None
    Lc: npt.NDArray[np.float64]
    """The lengths at first capture of the matrices' columns (their names in R)."""
    Lt: npt.NDArray[np.float64]
    sel: npt.NDArray[np.float64]
    mat_FM_Lc_com_C: npt.NDArray[np.float64]
    mat_FM_Lc_com_Y: npt.NDArray[np.float64]
    mat_FM_Lc_com_V: npt.NDArray[np.float64]
    mat_FM_Lc_com_B: npt.NDArray[np.float64]
    mat_FM_Lc_com_SSB: npt.NDArray[np.float64]
    mat_FM_Lc_com_SPR: npt.NDArray[np.float64]
    df_Es: ThompBellRefPoints
    currents: ThompBellCurrents | None


class ThompBellFmRefPoints(TypedDict):
    """R's ``df_Es`` with ``FM_change`` only: a single row. ``Lc`` and ``tc`` are ``None`` where R's
    data frame lacks them; NaN is R's ``NA``."""

    Lc: float | None
    tc: float | None
    F01: float
    Fmax: float
    F05: float
    F04: float
    E01: float
    Emax: float
    E05: float
    E04: float
    YPR_F01: float
    YPR_Fmax: float
    YPR_F05: float
    YPR_F04: float
    BPR_F01: float
    BPR_Fmax: float
    BPR_F05: float
    BPR_F04: float
    SPR_F01: float
    SPR_Fmax: float
    SPR_F05: float
    SPR_F04: float


class PredictModThompBellFm(TypedDict):
    """What :func:`predict_mod_thomp_bell` returns without ``Lc_change`` or ``tc_change``: the
    totals of each fishing mortality, the reference points and the current state."""

    branch: Literal["FM_change"]
    FM_change: npt.NDArray[np.float64]
    E_change: npt.NDArray[np.float64]
    totC: npt.NDArray[np.float64]
    totY: npt.NDArray[np.float64]
    totV: npt.NDArray[np.float64]
    meanB: npt.NDArray[np.float64]
    meanSSB: npt.NDArray[np.float64] | None
    """For length data; ``None`` for age data."""
    SPR: npt.NDArray[np.float64] | None
    """For length data; ``None`` for age data."""
    df_Es: ThompBellFmRefPoints
    spr_spline_error: str | None
    """The message of the error R's ``try()`` keeps from the spline of the SPR, R's
    ``SPR_F*`` then NaN here (R keeps the message there); or ``None``."""
    currents: ThompBellCurrents | None


PredictModThompBell = PredictModThompBellGrid | PredictModThompBellFm
"""What :func:`predict_mod_thomp_bell` returns: ``branch`` says which of R's two lists."""


class PredictModBootMaturity(TypedDict, total=False):
    """The columns :func:`predict_mod_boot` adds only for Thompson and Bell with ``Lmat`` and
    ``wmat`` (R drops them otherwise), a value per resample, NaN where skipped."""

    SPR: npt.NDArray[np.float64]
    """The spawning potential ratio at the current fishing mortality (``approx()``); NaN
    outside ``FM_change``."""
    F04: npt.NDArray[np.float64]
    """The fishing mortality at an SPR of 0.4."""
    FF04: npt.NDArray[np.float64]
    """``FMcurr / F04``."""


class PredictModBoot(PredictModBootMaturity):
    """What :func:`predict_mod_boot` returns: what TropFishR's ``predict_mod(boot = )`` adds to
    the boot object (the ``bootRaw`` columns, their ``maxDen``, ``median`` and ``CI``, and
    ``misc``), and R's warnings."""

    F01: npt.NDArray[np.float64]
    """Each resample's ``F01`` (``bootRaw$F01``); NaN where skipped."""
    Fmax: npt.NDArray[np.float64]
    """Each resample's ``Fmax``."""
    F05: npt.NDArray[np.float64]
    """Each resample's ``F05``; NaN for ypr without ``a`` and ``b``."""
    FF01: npt.NDArray[np.float64]
    """``FMcurr / F01``."""
    FFmax: npt.NDArray[np.float64]
    """``FMcurr / Fmax``."""
    FF05: npt.NDArray[np.float64]
    """``FMcurr / F05``."""
    columns: list[str]
    """The names of the columns added to ``bootRaw``, in R's order."""
    max_den: dict[str, float]
    """R's ``maxDen`` of each column: the mode of the kernel density."""
    median: dict[str, float]
    """R's ``median`` of each."""
    ci: dict[str, tuple[float, float]]
    """R's ``CI`` of each, ``(lo, up)``."""
    FMcurr: npt.NDArray[np.float64]
    """Each resample's current fishing mortality (its ``FM``, or the largest finite fishing
    mortality at length of its VPA); NaN when skipped before it was set."""
    skip: list[
        Literal[
            "FM not available or <= 0",
            "M not available",
            "prediction model failed",
            "selectivity not available or invalid",
            "VPA estimates not available",
        ]
        | None
    ]
    """Why each resample was skipped (R's warning counts them), or ``None``."""
    FM_change: npt.NDArray[np.float64] | None
    """R's ``misc$FM_change``: the fishing mortalities of the last resample not skipped;
    ``None`` (R's ``NULL``) when every one was."""
    totY: list[npt.NDArray[np.float64] | None]
    """R's ``misc$totY``: each resample's yield at each fishing mortality (Thompson and Bell's
    ``totY``, ypr's ``Y_R``, or ``Y_R.rel`` without ``a`` and ``b``); ``None`` where skipped."""
    meanB: list[npt.NDArray[np.float64] | None]
    """R's ``misc$meanB``: each resample's biomass (``meanB``, ``B_R`` or ``B_R.rel``)."""
    predType: Literal["ypr", "ThompBell"]
    """R's ``misc$predType``."""
    warnings: list[str]
    """R's warnings, word for word and in R's order: ``approx()``'s ``"collapsing to unique 'x'
    values"`` for each resample whose fishing mortalities it collapsed, then how many
    resamples were skipped."""

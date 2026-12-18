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

from parrotfish._core import predict_mod_thomp_bell, predict_mod_ypr

__all__ = [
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
    "predict_mod_thomp_bell",
    "predict_mod_ypr",
]

Values = npt.NDArray[np.float64]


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

    FM: Values
    E: Values
    Ty: Values | None
    Ly: Values | None
    Wy: Values | None
    Y_R_rel: Values
    B_R_rel: Values
    Y_R: Values | None
    B_R: Values | None
    B_R_percent: Values | None


class YprRefPoints(TypedDict):
    """R's ``df_Es`` of :func:`predict_mod_ypr`: a column per name, a row per run."""

    Lc: Values
    tc: Values
    F01: Values
    Fmax: Values
    F05: Values | None
    """``None`` where R has no biomass (no ``Winf``)."""
    E01: Values
    Emax: Values
    E05: Values | None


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

    FM_change: Values
    """The fishing mortalities used (from ``E_change``, or the default)."""
    Lc: Values
    """The lengths at first capture of the runs."""
    tc: Values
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
    curr_F: Values
    """``M curr_E / (1 - curr_E)``, one per value of ``M``."""
    curr_C: float
    curr_Y: float
    curr_V: float
    curr_B: float
    curr_SSB: float
    curr_SPR: float


class ThompBellRefPoints(TypedDict):
    """R's ``df_Es`` of the grid: a column per name, a row per length at first capture."""

    Lc: Values
    tc: Values
    F01: Values
    Fmax: Values
    F05: Values
    E01: Values
    Emax: Values
    E05: Values


class PredictModThompBellGrid(TypedDict):
    """What :func:`predict_mod_thomp_bell` returns with ``Lc_change`` or ``tc_change``. The
    matrices have a row per fishing mortality and a column per length at first capture."""

    branch: Literal["grid"]
    FM_change: Values
    E_change: Values
    Lc_change: Values | None
    tc_change: Values | None
    Lc: Values
    """The lengths at first capture of the matrices' columns (their names in R)."""
    Lt: Values
    sel: Values
    mat_FM_Lc_com_C: npt.NDArray[np.float64]
    mat_FM_Lc_com_Y: npt.NDArray[np.float64]
    mat_FM_Lc_com_V: npt.NDArray[np.float64]
    mat_FM_Lc_com_B: npt.NDArray[np.float64]
    mat_FM_Lc_com_SSB: npt.NDArray[np.float64]
    mat_FM_Lc_com_SPR: npt.NDArray[np.float64]
    df_Es: ThompBellRefPoints
    currents: ThompBellCurrents | None


ThompBellFmRefPoints = TypedDict(
    "ThompBellFmRefPoints",
    {
        "Lc": float | None,
        "tc": float | None,
        "F01": float,
        "Fmax": float,
        "F05": float,
        "F04": float,
        "E01": float,
        "Emax": float,
        "E05": float,
        "E04": float,
        "YPR_F01": float,
        "YPR_Fmax": float,
        "YPR_F05": float,
        "YPR_F04": float,
        "BPR_F01": float,
        "BPR_Fmax": float,
        "BPR_F05": float,
        "BPR_F04": float,
        "SPR_F01": float,
        "SPR_Fmax": float,
        "SPR_F05": float,
        "SPR_F04": float,
    },
)
"""R's ``df_Es`` with ``FM_change`` only: a single row. ``Lc`` and ``tc`` are ``None`` where R's
data frame lacks them; NaN is R's ``NA``."""


class PredictModThompBellFm(TypedDict):
    """What :func:`predict_mod_thomp_bell` returns without ``Lc_change`` or ``tc_change``: the
    totals of each fishing mortality, the reference points and the current state."""

    branch: Literal["FM_change"]
    FM_change: Values
    E_change: Values
    totC: Values
    totY: Values
    totV: Values
    meanB: Values
    meanSSB: Values | None
    """For length data; ``None`` for age data."""
    SPR: Values | None
    """For length data; ``None`` for age data."""
    df_Es: ThompBellFmRefPoints
    spr_spline_error: str | None
    """The message of the error R's ``try()`` keeps from the spline of the SPR, R's
    ``SPR_F*`` then NaN here (R keeps the message there); or ``None``."""
    currents: ThompBellCurrents | None


PredictModThompBell = PredictModThompBellGrid | PredictModThompBellFm
"""What :func:`predict_mod_thomp_bell` returns: ``branch`` says which of R's two lists."""

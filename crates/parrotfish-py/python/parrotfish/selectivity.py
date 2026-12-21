"""Selectivity: the fraction of each length the gear retains.

Ports TropFishR's ``select_ogive`` (:func:`select_ogive`): the knife-edge and trawl ogives and
the lognormal and normal gillnet curves of Millar and Holst (1997), from a few parameters; and
``select`` (:func:`select`): selectivity from an experiment with two gillnets of different mesh
sizes (Holt's method) or a covered trawl codend.

The parameters keep TropFishR's names (``L50``, ``L75``, ``Lc``, ``select_p1``, ...), in snake
case where R's are in camel case (``selec_type``, ``mesh_sizes``), and with ``_`` for R's ``.``
(``classes_num``, ``stand_dev``).
"""

from typing import Literal, TypedDict

import numpy as np
import numpy.typing as npt

from parrotfish._core import select, select_ogive

__all__ = [
    "Select",
    "SelectGillnet",
    "SelectTrawlNet",
    "SelectivityList",
    "select",
    "select_ogive",
]


class SelectivityList(TypedDict, total=False):
    """The selectivity parameters :func:`select_ogive` takes: R's ``s_list``.

    ``selec_type`` is required; each curve reads only its own parameters. A key left out (or
    ``None``) is missing from R's list; NaN is R's ``NA``.
    """

    selec_type: Literal["knife_edge", "trawl_ogive", "lognormal", "normal_fixed"]
    """The curve, by TropFishR's name (R: ``selecType``)."""
    Lc: float | None
    """The length at first capture: ``L50`` when there is no ``L50``."""
    L50: float | None
    """The length at 50% retention, for the knife edge and the trawl ogive."""
    L75: float | None
    """The length at 75% retention, for the trawl ogive."""
    mesh_sizes: npt.ArrayLike | None
    """The mesh sizes (R: ``meshSizes``), for the gillnet curves: the lognormal curve reads the
    first two, the normal curve the first."""
    select_p1: float | None
    """Mu of the lognormal curve; the selection factor of the normal curve."""
    select_p2: float | None
    """Sigma of either gillnet curve."""
    tc: float | None
    """The age at first capture: ignored, as by R's ``select_ogive``."""


class SelectGillnet(TypedDict):
    """What :func:`select` returns for gillnets: what TropFishR's ``select`` adds to ``param``."""

    type: Literal["gillnet"]
    """``param$type``."""
    classes_num: npt.NDArray[np.float64]
    """R's ``classes.num``: the mid-lengths as numbers (the text up to a ``+``)."""
    SNet1: npt.NDArray[np.float64]
    """The selection curve of net 1 at each length."""
    SNet2: npt.NDArray[np.float64]
    """The selection curve of net 2."""
    lnNet2_Net1: npt.NDArray[np.float64]
    """``log(net 2 / net 1)``, NaN where either catch is 0."""
    linear_mod: tuple[float, float]
    """The intercept and slope of ``lm(lnNet2_Net1 ~ classes.num)`` (R returns the model)."""
    LmNet1: float
    """The optimum length of net 1, ``SF`` times its mesh size."""
    LmNet2: float
    """The optimum length of net 2."""
    SF: float
    """The selection factor, ``-2a / (b (m1 + m2))``."""
    stand_dev: float
    """R's ``stand.dev``, the common spread: ``sqrt(SF (m2 - m1) / b)``, NaN when that is
    negative."""


class SelectTrawlNet(TypedDict):
    """What :func:`select` returns for trawl nets: what TropFishR's ``select`` adds to
    ``param``."""

    type: Literal["trawl_net"]
    """``param$type``."""
    classes_num: npt.NDArray[np.float64]
    """R's ``classes.num``: the mid-lengths as numbers (the text up to a ``+``)."""
    SLobs: npt.NDArray[np.float64]
    """The fraction retained in the codend, ``codend / (codend + cover)``."""
    SLest: npt.NDArray[np.float64]
    """The fitted logistic curve, ``1 / (1 + exp(S1 - S2 classes_num))``."""
    lnSL: npt.NDArray[np.float64]
    """``log(1/SLobs - 1)``: NaN from the first length retained in full on, and where
    infinite."""
    linear_mod: tuple[float, float]
    """The intercept and slope of ``lm(lnSL ~ classes.num)`` (R returns the model)."""
    S1: float
    """The intercept, as R reads it from ``summary(lm)``."""
    S2: float
    """``abs()`` of the slope, as R reads it from ``summary(lm)``."""
    L25: float
    """``(S1 - log(3)) / S2``."""
    L50: float
    """``S1 / S2``."""
    L75: float
    """``(S1 + log(3)) / S2``."""
    SF: float
    """The selection factor, ``L50`` over the codend's mesh size."""


Select = SelectGillnet | SelectTrawlNet
"""What :func:`select` returns: by ``type``."""

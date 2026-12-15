"""Selectivity: the fraction of each length the gear retains.

Ports TropFishR's ``select_ogive`` (:func:`select_ogive`): the knife-edge and trawl ogives and
the lognormal and normal gillnet curves of Millar and Holst (1997), from a few parameters.

The parameters keep TropFishR's names (``L50``, ``L75``, ``Lc``, ``select_p1``, ...), in snake
case where R's are in camel case (``selec_type``, ``mesh_sizes``).
"""

from typing import Literal, TypedDict

import numpy.typing as npt

from parrotfish._core import select_ogive

__all__ = ["SelectivityList", "select_ogive"]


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

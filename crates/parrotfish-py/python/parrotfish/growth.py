"""Growth: the von Bertalanffy growth function (VBGF).

Ports TropFishR's ``VBGF``: length at age (:func:`vbgf`, ``VBGF(param, t = t)``) and age at
length (:func:`age_at_length`, ``VBGF(param, L = L)``), for the generalised, seasonalised VBGF
of Somers (1988).

The parameters go in by TropFishR's names, as R's ``param`` list: ``Linf``, ``K``, ``t0``,
``t_anchor``, ``C``, ``ts`` and ``D``; the ``par`` of an ELEFAN fit can be passed as it is.
"""

from typing import TypedDict

from parrotfish._core import age_at_length, vbgf

__all__ = ["VbgfPar", "age_at_length", "vbgf"]


class VbgfPar(TypedDict, total=False):
    """The parameters of the VBGF by TropFishR's names: R's ``param`` list.

    ``Linf`` and ``K`` are required; the others take R's defaults when left out (or ``None``).
    """

    Linf: float
    """The asymptotic length."""
    K: float
    """The growth coefficient, per year."""
    t0: float
    """The theoretical age at length 0. Default 0."""
    t_anchor: float
    """ELEFAN's anchor, the time of year a cohort has length 0; replaces ``t0``."""
    C: float
    """The amplitude of the seasonal oscillation. Default 0 (none)."""
    ts: float
    """The onset of the seasonal oscillation, relative to ``t0``. Default 0."""
    D: float
    """The surface factor. Default 1 (the special VBGF)."""
    phiL: float
    """Ignored: the growth performance index of an ELEFAN fit's ``par``."""

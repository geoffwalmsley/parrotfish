"""Surplus production models: the catch and effort of a fishery over the years.

Ports TropFishR's ``prod_mod`` (:func:`prod_mod`): Schaefer's and Fox's equilibrium surplus
production models, MSY, the effort at MSY and the virgin biomass index from a linear regression
of the catch per unit of effort (or its logarithm) on the effort.

The arguments and the results keep TropFishR's names (``Y``, ``f``, ``CPUE``, ``Schaefer_MSY``,
``Fox_fMSY``, ...).
"""

from typing import TypedDict

import numpy as np
import numpy.typing as npt

from parrotfish._core import prod_mod

__all__ = ["ProdMod", "prod_mod"]


class ProdMod(TypedDict):
    """What :func:`prod_mod` returns: TropFishR's list of class ``prod_mod``, without the plot."""

    year: npt.NDArray[np.float64]
    """``data$year``, as given."""
    Y: npt.NDArray[np.float64]
    """``data$Y``, the catch in weight of each year."""
    f: npt.NDArray[np.float64]
    """``data$f``, or ``Y / CPUE`` without it."""
    CPUE: npt.NDArray[np.float64]
    """``data$CPUE``, or ``Y / f`` without it."""
    Schaefer_lm: tuple[float, float]
    """``(a, b)`` of ``lm(CPUE ~ f)``, as R reads them from ``summary(lm)$coefficients``: ``b``
    is the intercept's standard error when the slope cannot be estimated."""
    Fox_lm: tuple[float, float]
    """``(a, b)`` of ``lm(log(CPUE) ~ f)``, read as ``Schaefer_lm``."""
    Schaefer_MSY: float
    """``-0.25 a^2 / b``."""
    Schaefer_fMSY: float
    """``-0.5 a / b``."""
    Schaefer_Bv: float
    """Schaefer's ``a``, the CPUE at no effort."""
    ln_CPUE: npt.NDArray[np.float64]
    """``log(CPUE)``: NaN for a negative CPUE."""
    Fox_MSY: float
    """``-(1/b) exp(a - 1)``."""
    Fox_fMSY: float
    """``-1/b``."""
    Fox_Bv: float
    """``exp(a)`` of Fox's ``a``, the CPUE at no effort."""

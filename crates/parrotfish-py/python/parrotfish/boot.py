"""What the bootstrap functions share: the univariate summary of bootstrapped estimates.

Ports TropFishR's internal ``bootUniSummary`` (:func:`boot_uni_summary`), the mode of the kernel
density, the median and the confidence interval of an estimate over the resamples, with which
:func:`parrotfish.mortality.catch_curve_boot` summarises Z, FM, ``L50`` and ``L75``. The
bootstrapped fits are :func:`parrotfish.elefan.fit_ga_boot` and
:func:`parrotfish.elefan.fit_sa_boot`, and the resampling :func:`parrotfish.lfq_resample`.
"""

from typing import TypedDict

from parrotfish._core import boot_uni_summary

__all__ = ["BootUniSummary", "boot_uni_summary"]


class BootUniSummary(TypedDict):
    """What :func:`boot_uni_summary` returns: R's ``bootUniSummary``."""

    max_den: float
    """R's ``maxDen``: the mode of the kernel density of the finite values; the value when they
    are all the same; NaN without a finite value or when ``ks::kde`` stops."""
    median: float
    """The median of the finite values; NaN without one."""
    ci: tuple[float, float]
    """The confidence interval, ``(lo, up)``: ``quantile()`` (type 7) of the finite values."""

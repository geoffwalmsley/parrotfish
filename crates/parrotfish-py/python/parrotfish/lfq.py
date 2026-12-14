"""Length-frequency data: making it from individual measurements, and changing it.

Ports TropFishR's ``lfqCreate`` (:func:`lfq_create`), which bins individual length
measurements into an :class:`~parrotfish.LfqData`, and ``lfqModify`` (:func:`lfq_modify`),
which subsets, re-bins and aggregates one, and ``lfqResample`` (:func:`lfq_resample`), which
resamples one for the bootstrap. :func:`read_measurements_csv` reads measurements in the long CSV
layout. All are also at the top level, ``parrotfish.lfq_create``.
"""

from typing import TypedDict

import numpy as np
import numpy.typing as npt

from parrotfish._core import (
    LfqData,
    lfq_create,
    lfq_modify,
    lfq_resample,
    read_measurements_csv,
    read_measurements_csv_text,
)

__all__ = [
    "LfqData",
    "Measurements",
    "lfq_create",
    "lfq_modify",
    "lfq_resample",
    "read_measurements_csv",
    "read_measurements_csv_text",
]


class Measurements(TypedDict):
    """What :func:`read_measurements_csv` returns: the arguments of :func:`lfq_create`."""

    lengths: npt.NDArray[np.float64]
    """The length of each measurement (R: the ``Lname`` column); NaN where missing."""
    dates: npt.NDArray[np.datetime64]
    """The sampling date of each measurement (R: the ``Dname`` column), ``datetime64[D]``;
    ``NaT`` where missing."""
    frequencies: npt.NDArray[np.float64] | None
    """How many fish each measurement stands for (R: the ``Fname`` column), or ``None``
    without a ``frequency`` column."""

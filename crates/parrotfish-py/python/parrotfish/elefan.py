"""ELEFAN (Electronic LEngth Frequency ANalysis): growth parameters from length-frequency data.

Ports TropFishR's ``lfqRestructure`` (:func:`restructure`); the score of growth curves
(``lfqFitCurves``) and the optimisers (``ELEFAN_GA``, ``ELEFAN_SA``) come later.
"""

from typing import TypedDict

import numpy as np
import numpy.typing as npt

from parrotfish._core import restructure

__all__ = ["Restructured", "restructure"]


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

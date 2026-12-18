"""Virtual population analysis: the numbers and fishing mortality of each age or length class.

Ports TropFishR's ``VPA``: the age-based VPA and Pope's cohort analysis of age composition data
(:func:`vpa_age`), and the length-based VPA and Jones' length-based cohort analysis of
length-frequency data (:func:`vpa_length`); ``VPA`` with ``boot`` (:func:`vpa_boot`), the
length-based VPA of each resample of a bootstrapped assessment; and ``lfqRaise``
(:func:`lfq_raise`), which raises the sampled numbers of fish to the total landings, as
``vpa_length`` does itself given ``landings``.

The arguments keep TropFishR's names, in snake case where R's are in camel case
(``catch_cor_fac``, ``terminal_F``, ``sample_weight``, ``raise_by``, ``nat_mort``,
``year_sel``); the results keep R's
names (``FM_calc``, ``survivors_L1``, ``annualMeanNr``, ``sampleWeight``, ...), with ``_`` for
R's ``.`` (``classes_num``, ``catch_cohort``). Column numbers (``catch_columns``) count from 1,
as in R. R's warnings and printed messages are returned as ``warnings`` and ``messages``, not
raised as Python warnings.
"""

from typing import Literal, TypedDict

import numpy as np
import numpy.typing as npt

from parrotfish._core import lfq_raise, vpa_age, vpa_boot, vpa_length

__all__ = [
    "FmVecVpa",
    "Raised",
    "Raising",
    "Vpa",
    "VpaBoot",
    "VpaPar",
    "lfq_raise",
    "vpa_age",
    "vpa_boot",
    "vpa_length",
]


class VpaPar(TypedDict, total=False):
    """The parameters :func:`vpa_age` and :func:`vpa_length` take (R: ``param$par``, or
    ``param``), by TropFishR's names.

    A key left out (or ``None``) is missing, R's ``NULL``: ``VPA`` stops without ``M``, ``a``
    and ``b`` (for age data too), and the length-based VPA without ``Linf`` and ``K``. NaN is
    R's ``NA``.
    """

    M: float | npt.ArrayLike | None
    """Natural mortality, per year: a number, or one per class (else the first is used, with
    R's message)."""
    a: float | None
    """The length-weight relationship ``W = a L^b``: ``a``, in kg (or g with ``LW_unit="g"``)."""
    b: float | None
    """The length-weight relationship's ``b``."""
    Linf: float | None
    """The asymptotic length (length data; read but not used for age data)."""
    K: float | None
    """The growth coefficient, per year (length data; read but not used for age data)."""
    t0: float | None
    """Ignored: R reads it but does not use it."""
    C: float | None
    """Ignored, as ``t0``."""
    ts: float | None
    """Ignored, as ``t0``."""
    t_anchor: float | None
    """Ignored: an ELEFAN fit's ``par`` can be passed as it is."""
    phiL: float | None
    """Ignored, as ``t_anchor``."""


class Raising(TypedDict):
    """The raising table (R: ``lfq$raising``, a data frame): one value per sample or year, in
    the order of ``group``."""

    by: Literal["sample", "year"]
    """What the rows are: the name of R's first column."""
    group: list[str]
    """R's first column: the samples' dates (``YYYY-MM-DD``; their numbers ``"1"``, ``"2"``,
    ... when the data has no date for each sample), or the years, sorted."""
    landings: npt.NDArray[np.float64]
    """The landings, kg."""
    sampleWeight: npt.NDArray[np.float64]
    """The weight of the sample(s), kg: measured, or estimated."""
    estimated: bool
    """Whether the sample weights were estimated from the length-weight relationship (R's
    column repeats it in every row)."""
    factor: npt.NDArray[np.float64]
    """The raising factor, ``landings / sampleWeight``; 0 where the sample has no weight."""


class Raised(TypedDict):
    """What :func:`lfq_raise` returns: the raised catch and the raising table."""

    catch: npt.NDArray[np.float64]
    """The raised catch (R: ``lfq$catch``), numbers of fish: 1-dimensional for a catch vector,
    else 2-dimensional, a row per length class and a column per sample; NaN where missing."""
    raising: Raising
    """R's ``lfq$raising``."""


class Vpa(TypedDict):
    """What :func:`vpa_age` and :func:`vpa_length` return: the outputs TropFishR's ``VPA`` adds
    to ``param``, one value per class, and R's warnings and messages."""

    classes_num: npt.NDArray[np.float64]
    """R's ``classes.num``: the ages or mid-lengths as numbers (the text up to a ``+``)."""
    catch_cohort: npt.NDArray[np.float64] | None
    """R's ``catch.cohort`` (age data): the catch used, before ``catch_cor_fac`` and
    ``catch_unit``; ``None`` for length data."""
    catch_numbers: npt.NDArray[np.float64]
    """The catch in numbers (for age data ``plot_mat``'s ``catch`` row)."""
    FM_calc: npt.NDArray[np.float64]
    """The fishing mortality of each class, per year."""
    Z: npt.NDArray[np.float64]
    """Total mortality, ``M + FM_calc``."""
    survivors_L1: npt.NDArray[np.float64]
    """The numbers entering each class."""
    survivors_L2: npt.NDArray[np.float64]
    """The numbers leaving each class (0 for the last)."""
    annualMeanNr: npt.NDArray[np.float64]
    """The mean number in each class over the year."""
    natLoss: npt.NDArray[np.float64]
    """The numbers dying of natural causes in each class."""
    meanBodyWeight: npt.NDArray[np.float64] | None
    """The mean body weight of each class, kg (length data; else ``None``)."""
    meanBiomassTon: npt.NDArray[np.float64] | None
    """The mean biomass of each class, tonnes (length data; else ``None``)."""
    yieldTon: npt.NDArray[np.float64] | None
    """The yield of each class, tonnes (length data; else ``None``)."""
    raising: Raising | None
    """With ``landings``, the raising table (R: ``raising``); else ``None``."""
    warnings: list[str]
    """R's warnings, word for word and in R's order (such as ``"You did not specify
    catch_unit. ..."``, or one ``"NA/NaN replaced by maximum positive value"`` per evaluation
    of ``optimise()``)."""
    messages: list[str]
    """What R prints (``writeLines``), word for word and in R's order; two of R's messages
    have two lines."""


class FmVecVpa(TypedDict):
    """The fishing mortality at length of one resample of :func:`vpa_boot` (an element of R's
    ``misc$FMvecVPA``, a data frame)."""

    midLengths: npt.NDArray[np.float64]
    """The length classes of the resample's VPA, the last one its plus group."""
    FM: npt.NDArray[np.float64]
    """``FM_calc`` of each class, per year."""


class VpaBoot(TypedDict):
    """What :func:`vpa_boot` returns: what TropFishR's ``VPA(boot = )`` adds to the boot
    object, and R's warnings."""

    N: npt.NDArray[np.float64]
    """Each resample's stock numbers (``bootRaw$N``), the sum of its ``annualMeanNr``; NaN
    where skipped."""
    B: npt.NDArray[np.float64]
    """Each resample's stock biomass in tonnes (``bootRaw$B``), the sum of its
    ``meanBiomassTon``; NaN where skipped."""
    max_den: dict[str, float]
    """R's ``maxDen`` of ``N`` and ``B``: the mode of the kernel density."""
    median: dict[str, float]
    """R's ``median`` of each."""
    ci: dict[str, tuple[float, float]]
    """R's ``CI`` of each, ``(lo, up)``."""
    FMvecVPA: list[FmVecVpa | None]
    """Each resample's fishing mortality at length (R's ``misc$FMvecVPA``); ``None`` where
    skipped."""
    plus_group: list[bool | None]
    """Whether each resample's last class became a plus group at its ``Linf``; ``None`` when
    it was skipped before its data was made."""
    skip: list[Literal["M not available", "FM not available or <= 0", "VPA failed"] | None]
    """Why each resample was skipped (R's warning counts them), or ``None``."""
    non_integer_catch: bool
    """Whether the catch has counts that are not whole numbers (R warns)."""
    warnings: list[str]
    """R's warnings, word for word and in R's order: ``checkSampledLfq``'s for counts that are
    not whole numbers, each resample's ``VPA`` warnings, and how many resamples were
    skipped."""

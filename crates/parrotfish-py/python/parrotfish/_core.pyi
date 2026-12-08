# Types of the native module parrotfish._core (crates/parrotfish-py/src/*.rs, whose doc
# comments are the docstrings). Keep in step with the Rust.

import os
from collections.abc import Callable, Mapping
from datetime import date
from typing import IO, Any, Literal, final

import numpy as np
import numpy.typing as npt

from parrotfish.elefan import (
    CurveFit,
    GaFit,
    GaProgress,
    Restructured,
    RsaFit,
    RsaProgress,
    SaFit,
    SaProgress,
)

__all__ = [
    "LfqData",
    "ParrotfishError",
    "__version__",
    "fit_curves",
    "fit_ga",
    "fit_rsa",
    "fit_sa",
    "restructure",
]

__version__: str

class ParrotfishError(ValueError): ...

@final
class LfqData:
    def __new__(
        cls, mid_lengths: npt.ArrayLike, dates: npt.ArrayLike, catch: npt.ArrayLike
    ) -> LfqData: ...
    @classmethod
    def from_csv(cls, source: str | os.PathLike[str] | IO[str] | IO[bytes]) -> LfqData: ...
    @classmethod
    def from_csv_text(cls, text: str) -> LfqData: ...
    @classmethod
    def from_pandas(cls, frame: Any) -> LfqData: ...
    @property
    def mid_lengths(self) -> npt.NDArray[np.float64]: ...
    @property
    def dates(self) -> npt.NDArray[np.datetime64]: ...
    @property
    def catch(self) -> npt.NDArray[np.float64]: ...
    @property
    def n_lengths(self) -> int: ...
    @property
    def n_samples(self) -> int: ...

def restructure(lfq: LfqData, ma: int = 5, addl_sqrt: bool = False) -> Restructured: ...
def fit_curves(
    lfq: LfqData,
    par: Mapping[str, float | None] | None = None,
    *,
    agemax: float | None = None,
    flagging_out: bool = True,
    ma: int = 5,
    addl_sqrt: bool = False,
) -> CurveFit: ...
def fit_ga(
    lfq: LfqData,
    *,
    seasonalised: bool = False,
    low_par: Mapping[str, float | None] | None = None,
    up_par: Mapping[str, float | None] | None = None,
    pop_size: int = 100,
    maxiter: int = 200,
    run: int = 50,
    pmutation: float = 0.1,
    pcrossover: float = 0.8,
    elitism: int | None = None,
    ma: int = 5,
    addl_sqrt: bool = False,
    agemax: float | None = None,
    flagging_out: bool = True,
    seed: int | None = None,
    progress: Callable[[GaProgress], object] | None = None,
) -> GaFit: ...
def fit_rsa(
    lfq: LfqData,
    *,
    linf_fix: float | None = None,
    linf_range: npt.ArrayLike | None = None,
    k_range: npt.ArrayLike | None = None,
    C: float = 0.0,
    ts: float = 0.0,
    ma: int = 5,
    addl_sqrt: bool = False,
    agemax: float | None = None,
    flagging_out: bool = True,
    method: Literal["optimise", "cross"] = "optimise",
    cross_date: date | str | np.datetime64 | None = None,
    cross_mid_length: float | None = None,
    cross_max: bool = False,
    progress: Callable[[RsaProgress], object] | None = None,
) -> RsaFit: ...
def fit_sa(
    lfq: LfqData,
    *,
    seasonalised: bool = False,
    init_par: Mapping[str, float | None] | None = ...,
    low_par: Mapping[str, float | None] | None = None,
    up_par: Mapping[str, float | None] | None = None,
    sa_time: float | None = 60.0,
    maxit: int | None = None,
    nb_stop_improvement: int | None = None,
    sa_temp: float = 1e5,
    ma: int = 5,
    addl_sqrt: bool = False,
    agemax: float | None = None,
    flagging_out: bool = True,
    seed: int = 100377,
    progress: Callable[[SaProgress], object] | None = None,
) -> SaFit: ...

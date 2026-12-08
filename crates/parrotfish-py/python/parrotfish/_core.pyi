# Types of the native module parrotfish._core (crates/parrotfish-py/src/*.rs, whose doc
# comments are the docstrings). Keep in step with the Rust.

import os
from collections.abc import Callable, Mapping
from typing import IO, Any, final

import numpy as np
import numpy.typing as npt

from parrotfish.elefan import CurveFit, GaFit, GaProgress, Restructured

__all__ = ["LfqData", "ParrotfishError", "__version__", "fit_curves", "fit_ga", "restructure"]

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

# Types of the native module parrotfish._core (crates/parrotfish-py/src/*.rs, whose doc
# comments are the docstrings). Keep in step with the Rust.

import os
from typing import IO, Any, final

import numpy as np
import numpy.typing as npt

from parrotfish.elefan import Restructured

__all__ = ["LfqData", "ParrotfishError", "__version__", "restructure"]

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

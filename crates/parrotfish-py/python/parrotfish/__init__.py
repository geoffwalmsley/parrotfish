"""Length-based fish stock assessment (ELEFAN and more), a Rust port of the R package TropFishR.

Every function names the TropFishR function it ports and is tested against TropFishR's own
output. The data are an :class:`LfqData` (TropFishR's ``lfq`` object), which
:func:`lfq_create` makes from individual measurements and :func:`lfq_modify` changes
(:mod:`parrotfish.lfq`); each family of methods has a submodule:

- :mod:`parrotfish.growth`: the von Bertalanffy growth function.
- :mod:`parrotfish.elefan`: ELEFAN, growth parameters from length-frequency data.
- :mod:`parrotfish.mortality`: natural mortality from empirical formulas, and total mortality
  from catch curves.

Invalid input, and the cases where TropFishR stops, raise :class:`ParrotfishError`, a
``ValueError``.
"""

from parrotfish import elefan, growth, lfq, mortality
from parrotfish._core import (
    LfqData,
    ParrotfishError,
    __version__,
    lfq_create,
    lfq_modify,
    read_measurements_csv,
    read_measurements_csv_text,
)
from parrotfish.lfq import Measurements

__all__ = [
    "LfqData",
    "Measurements",
    "ParrotfishError",
    "__version__",
    "elefan",
    "growth",
    "lfq",
    "lfq_create",
    "lfq_modify",
    "mortality",
    "read_measurements_csv",
    "read_measurements_csv_text",
]

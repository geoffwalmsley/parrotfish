"""Length-based fish stock assessment (ELEFAN and more), a Rust port of the R package TropFishR.

Every function names the TropFishR function it ports and is tested against TropFishR's own
output. The data are an :class:`LfqData` (TropFishR's ``lfq`` object); each family of methods
has a submodule:

- :mod:`parrotfish.elefan`: ELEFAN, growth parameters from length-frequency data.

Invalid input, and the cases where TropFishR stops, raise :class:`ParrotfishError`, a
``ValueError``.
"""

from parrotfish import elefan
from parrotfish._core import LfqData, ParrotfishError, __version__

__all__ = ["LfqData", "ParrotfishError", "__version__", "elefan"]

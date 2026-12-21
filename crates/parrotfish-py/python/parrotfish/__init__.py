"""Length-based fish stock assessment (ELEFAN and more), a Rust port of the R package TropFishR.

Every function names the TropFishR function it ports and is tested against TropFishR's own
output. The data are an :class:`LfqData` (TropFishR's ``lfq`` object), which
:func:`lfq_create` makes from individual measurements and :func:`lfq_modify` changes
(:mod:`parrotfish.lfq`); each family of methods has a submodule:

- :mod:`parrotfish.growth`: the von Bertalanffy growth function.
- :mod:`parrotfish.elefan`: ELEFAN, growth parameters from length-frequency data.
- :mod:`parrotfish.mortality`: natural mortality from empirical formulas, and total mortality
  from catch curves, the mean length or age, and the Powell-Wetherall plot.
- :mod:`parrotfish.selectivity`: selection curves, the fraction of each length the gear retains,
  and selectivity from gillnet and covered codend experiments.
- :mod:`parrotfish.vpa`: virtual population analysis and cohort analysis, the numbers and
  fishing mortality of each age or length class.
- :mod:`parrotfish.prediction`: the yield, biomass and value of a stock under other fishing
  mortalities and gear (yield per recruit, Thompson and Bell).
- :mod:`parrotfish.production`: Schaefer's and Fox's surplus production models.
- :mod:`parrotfish.boot`: the univariate summary of bootstrapped estimates.

Invalid input, and the cases where TropFishR stops, raise :class:`ParrotfishError`, a
``ValueError``.
"""

from parrotfish import (
    boot,
    elefan,
    growth,
    lfq,
    mortality,
    prediction,
    production,
    selectivity,
    vpa,
)
from parrotfish._core import (
    LfqData,
    ParrotfishError,
    __version__,
    lfq_create,
    lfq_modify,
    lfq_resample,
    read_measurements_csv,
    read_measurements_csv_text,
)
from parrotfish.lfq import Measurements

__all__ = [
    "LfqData",
    "Measurements",
    "ParrotfishError",
    "__version__",
    "boot",
    "elefan",
    "growth",
    "lfq",
    "lfq_create",
    "lfq_modify",
    "lfq_resample",
    "mortality",
    "prediction",
    "production",
    "read_measurements_csv",
    "read_measurements_csv_text",
    "selectivity",
    "vpa",
]

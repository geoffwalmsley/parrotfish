# parrotfish

Length-based fish stock assessment for data-poor fisheries, in Python: a Rust port of the R
package [TropFishR](https://github.com/tokami/TropFishR). It estimates growth from
length-frequency data (ELEFAN), then mortality, selectivity, stock size and yield. No R needed.

Every function is tested against TropFishR's own output, and nearly every value is identical to
the last bit, seeded genetic algorithm runs included.
[TECHNICAL.md](https://github.com/geoffwalmsley/parrotfish/blob/main/TECHNICAL.md) lists every
difference.

```sh
pip install parrotfish
```

Wheels are for Python 3.10 and later on Linux, macOS and Windows. To fit growth curves without
installing anything, use the [web app](https://parrotfish.pages.dev), which runs in your browser
and uploads nothing.

## Example

Growth and natural mortality from a year of simulated length measurements, whose true values are
`Linf` = 60 cm and `K` = 0.5 per year:

```python
import numpy as np
import parrotfish
from parrotfish.elefan import fit_ga
from parrotfish.mortality import m_empirical

# 200 fish a month, from yearly cohorts born in January
rng = np.random.default_rng(1)
lengths, dates = [], []
for month in range(12):
    age = rng.geometric(0.6, size=200) - 1 + (month + 0.5) / 12
    lengths.append(60 * (1 - np.exp(-0.5 * age)) * rng.normal(1, 0.05, size=200))
    dates.append(np.repeat(np.datetime64(f"2024-{month + 1:02}-15"), 200))

# One length and one date per fish; or LfqData.from_csv for a table of counts
lfq = parrotfish.lfq_create(np.concatenate(lengths), np.concatenate(dates), bin_size=2)

fit = fit_ga(
    lfq,
    low_par={"Linf": 50, "K": 0.2, "t_anchor": 0},
    up_par={"Linf": 75, "K": 1.0, "t_anchor": 1},
    ma=5,
    maxiter=50,
    seed=1,
)
print(fit["Linf"], fit["K"], fit["Rn_max"])  # 58.34, 0.529 and the score, 0.650
print(m_empirical("Then_growth", Linf=fit["Linf"], K_l=fit["K"])["M"])  # [0.676]
```

## What is in it

| Module | TropFishR's functions |
| --- | --- |
| `parrotfish` | `lfqCreate`, `lfqModify`, `lfqResample`, and reading CSV files |
| `parrotfish.elefan` | `lfqRestructure`, `lfqFitCurves`, `ELEFAN`, `ELEFAN_GA`, `ELEFAN_SA`, and their bootstraps |
| `parrotfish.growth` | `VBGF` |
| `parrotfish.mortality` | `M_empirical`, `MstochThen`, `catchCurve`, `Z_BevertonHolt`, `Z_CPUE`, `powell_wetherall` |
| `parrotfish.selectivity` | `select_ogive`, `select` |
| `parrotfish.vpa` | `VPA`, `lfqRaise` |
| `parrotfish.prediction` | `predict_mod` (yield per recruit, Thompson and Bell) |
| `parrotfish.production` | `prod_mod` (Schaefer and Fox) |

The [repository's README](https://github.com/geoffwalmsley/parrotfish#example) has an example of
each, and every function's docstring names the R function it ports. R's plots are not ported.

## Licence and credit

GPL-3.0, as TropFishR, of which this is a derivative work. The methods and their R code are by
TropFishR's authors: please cite them (Mildenberger, Taylor and Wolff, 2017, *TropFishR: an R
package for fisheries analysis with length-frequency data*, Methods in Ecology and Evolution
8(11), 1520-1527, <https://doi.org/10.1111/2041-210X.12791>).

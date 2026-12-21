# R reference

Runs TropFishR in Docker, so no local R install is needed, and writes the outputs the Rust
parity tests compare against (`crates/parrotfish-core/tests/parity.rs`).

```sh
./reference/run_r_reference.sh                     # build the image, run every case in cases/
./reference/run_r_reference.sh mock_ma3 vbgf_d2    # only the named cases, of any family
./reference/fetch_tropfishr.sh                     # clone the R source to reference/TropFishR, to read it
./reference/simulate_measurements.sh               # simulate the lfqcreate measurements in input/
```

## What is pinned

| What | Where | Value |
| --- | --- | --- |
| TropFishR | [`TROPFISHR_COMMIT`](TROPFISHR_COMMIT) | `f64e2c1` (2026-12-09, version 1.7.8, the GitHub development version) |
| R | [`r/Dockerfile`](r/Dockerfile) | 4.6.1 (`rocker/r-ver:4.6.1`, Ubuntu 24.04) |
| BLAS and LAPACK | [`r/Dockerfile`](r/Dockerfile) | Ubuntu's reference (netlib) BLAS and LAPACK 3.12.0, in place of the image's OpenBLAS, so `lm()` gives the same bits on every machine (`TECHNICAL.md`, "Linear algebra") |
| TropFishR's CRAN dependencies | [`r/Dockerfile`](r/Dockerfile) | Posit Package Manager snapshot of 2026-11-16 |
| Platform | [`run_r_reference.sh`](run_r_reference.sh) | `linux/amd64` (80-bit long double), override with `PLATFORM` |
| Image tag | [`run_r_reference.sh`](run_r_reference.sh) | `parrotfish-r-ref:<commit>-<platform>-<context>`, where `<context>` hashes `r/` (the Dockerfile and the R scripts): checkouts with different R files, such as worktrees running cases at the same time, build and run their own images |

The port follows the development version, not CRAN's release, because it has fixes the port
should have (for example `lfqRestructure`'s `addl.sqrt`, upstream commit `7ef59e4`). The image
installs TropFishR from a `git` checkout of the pinned commit. Each run writes
`output/provenance.txt` (R version, platform, TropFishR commit, CRAN snapshot, BLAS and LAPACK) and
`output/r-package-versions.csv`; a parity test checks the outputs come from the pinned commit.

Moving the pin is a change of its own: read `git -C reference/TropFishR diff <old> <new> -- R/`
for every ported function, rerun every case, and record the changes in `TECHNICAL.md`.

## Cases

The cases come in families, one per TropFishR function. Each family has a cases file,
`cases/<family>.csv`, with one row per call of the function and the function's arguments as
columns; a runner in `RUNNERS` of [`r/run_reference.R`](r/run_reference.R); and a comparison in
`FAMILIES` of `crates/parrotfish-core/tests/parity.rs`. Its outputs go to
`output/<family>/<case>/`. Case names are unique across families, so the command line names
cases without their family. Every cases file has a `case` column (the name) and a `covers`
column (why the case exists: the example, test or R behaviour it exercises).

| Family | Cases file | TropFishR | Rust |
| --- | --- | --- | --- |
| `restructure` | [`cases/restructure.csv`](cases/restructure.csv) | `lfqRestructure` | `parrotfish_core::elefan::lfq_restructure` |
| `vbgf` | [`cases/vbgf.csv`](cases/vbgf.csv) | `VBGF` (length at age) | `parrotfish_core::growth::length_at_age` |
| `date2yeardec` | [`cases/date2yeardec.csv`](cases/date2yeardec.csv) | `date2yeardec` | `parrotfish_core::date_to_year_decimal` |
| `mempirical` | [`cases/mempirical.csv`](cases/mempirical.csv) | `M_empirical` | `parrotfish_core::mortality::m_empirical` |
| `rrandom` | [`cases/rrandom.csv`](cases/rrandom.csv) | R's `set.seed`, `runif`, `rnorm`, `sample`; GA 3.2.5's operators and `ga()` | `parrotfish_core::rrandom::RRng`; `parrotfish_core::ga` |
| `fitcurves` | [`cases/fitcurves.csv`](cases/fitcurves.csv) | `lfqFitCurves` (after `lfqRestructure`) | `parrotfish_core::elefan::FitCurvesData::fit` |
| `lfqcreate` | [`cases/lfqcreate.csv`](cases/lfqcreate.csv) | `lfqCreate` | `parrotfish_core::lfq::lfq_create` |
| `elefan_ga` | [`cases/elefan_ga.csv`](cases/elefan_ga.csv) | `ELEFAN_GA` (GA 3.2.5's `ga()`) | `parrotfish_core::elefan::elefan_ga`, on `parrotfish_core::ga::ga` |
| `optimise` | [`cases/optimise.csv`](cases/optimise.csv) | R's `optimize()` (stats) | `parrotfish_core::roptim::optimize` |
| `ascharacter` | [`cases/ascharacter.csv`](cases/ascharacter.csv) | R's `as.character()` and `as.numeric()` of doubles | `parrotfish_core::rformat::as_character`, `as_numeric` |
| `elefan` | [`cases/elefan.csv`](cases/elefan.csv) | `ELEFAN` | `parrotfish_core::elefan::elefan_with` |
| `lfqmodify` | [`cases/lfqmodify.csv`](cases/lfqmodify.csv) | `lfqModify` | `parrotfish_core::lfq::lfq_modify` |
| `ageatlength` | [`cases/ageatlength.csv`](cases/ageatlength.csv) | `VBGF` (age at length, `L = `) | `parrotfish_core::growth::age_at_length` |
| `catchcurve` | [`cases/catchcurve.csv`](cases/catchcurve.csv) | `catchCurve` (length-frequency and age data) | `parrotfish_core::mortality::catch_curve`, `catch_curve_age` |
| `gensa` | [`cases/gensa.csv`](cases/gensa.csv) | GenSA 1.1.15's `GenSA()`, on test functions | `parrotfish_core::gensa::gensa` |
| `elefansa` | [`cases/elefansa.csv`](cases/elefansa.csv) | `ELEFAN_SA` (GenSA 1.1.15's `GenSA()`) | `parrotfish_core::elefan::elefan_sa`, on `parrotfish_core::gensa::gensa` |
| `lfqresample` | [`cases/lfqresample.csv`](cases/lfqresample.csv) | `lfqResample` (after `set.seed`) | `parrotfish_core::lfq::lfq_resample`, `lfq_resample_seeds` |
| `elefan_ga_boot` | [`cases/elefan_ga_boot.csv`](cases/elefan_ga_boot.csv) | `ELEFAN_GA_boot` | `parrotfish_core::elefan::elefan_ga_boot`; its summary `ElefanGaBoot::summary` |
| `tdist` | [`cases/tdist.csv`](cases/tdist.csv) | R's `pt`, `qt` and `pbeta` (stats), which `catchCurve` rests on | `parrotfish_core::rstats::pt`, `qt`, `pbeta` |
| `bootsummary` | [`cases/bootsummary.csv`](cases/bootsummary.csv) | TropFishR's internal `bootSummary` (ks 1.15.3's `Hpi` and `kde`) on given estimates | `parrotfish_core::elefan::boot_summary` |
| `catchcurve_boot` | [`cases/catchcurve_boot.csv`](cases/catchcurve_boot.csv) | `catchCurve(param, boot = )` (`catchCurve_boot`, `ccAutoRegInt`) | `parrotfish_core::mortality::catch_curve_boot` |
| `bootunisummary` | [`cases/bootunisummary.csv`](cases/bootunisummary.csv) | TropFishR's internal `bootUniSummary` (ks 1.15.3's univariate `kde`, KernSmooth 2.23-26's `dpik`) on given vectors | `parrotfish_core::boot::boot_uni_summary`, `kde_1d` |
| `selectogive` | [`cases/selectogive.csv`](cases/selectogive.csv) | `select_ogive` | `parrotfish_core::selectivity::select_ogive` |
| `zbevertonholt` | [`cases/zbevertonholt.csv`](cases/zbevertonholt.csv) | `Z_BevertonHolt` (length-frequency and age data) | `parrotfish_core::mortality::z_beverton_holt`, `z_beverton_holt_age` |
| `zcpue` | [`cases/zcpue.csv`](cases/zcpue.csv) | `Z_CPUE` (standard, Heincke, Robson and Chapman) | `parrotfish_core::mortality::z_cpue` |
| `mstochthen` | [`cases/mstochthen.csv`](cases/mstochthen.csv) | `MstochThen` (with `checkBoot` and `bootAddPars`), and TropFishR's internal data `thenBoot` | `parrotfish_core::mortality::m_stoch_then`, `then_boot` |
| `powellwetherall` | [`cases/powellwetherall.csv`](cases/powellwetherall.csv) | `powell_wetherall` (with `reg_int`) | `parrotfish_core::mortality::powell_wetherall` |
| `vpa` | [`cases/vpa.csv`](cases/vpa.csv) | `VPA` (age and length data, with and without `landings`; without `boot`) | `parrotfish_core::vpa::vpa_age`, `vpa_length` |
| `predictmod_ypr` | [`cases/predictmod_ypr.csv`](cases/predictmod_ypr.csv) | `predict_mod(type = "ypr")` (with `ypr` and `ypr_sel`) | `parrotfish_core::prediction::predict_mod_ypr` |
| `lfqraise` | [`cases/lfqraise.csv`](cases/lfqraise.csv) | `lfqRaise` | `parrotfish_core::vpa::lfq_raise` |
| `smoothspline` | [`cases/smoothspline.csv`](cases/smoothspline.csv) | R's `smooth.spline(x, y, spar = )` and `predict()` of it (stats), which `predict_mod`'s Thompson and Bell model rests on | `parrotfish_core::rstats::smooth_spline`, `SmoothSpline::predict` |
| `stocksim` | [`cases/stocksim.csv`](cases/stocksim.csv) | `stock_sim` | `parrotfish_core::prediction::stock_sim` |
| `predictmod_tb_grid` | [`cases/predictmod_tb_grid.csv`](cases/predictmod_tb_grid.csv) | `predict_mod(type = "ThompBell")` with `Lc_change` or `tc_change` (with `stock_sim` and `select_ogive`) | `parrotfish_core::prediction::predict_mod_thomp_bell` |
| `vpa_boot` | [`cases/vpa_boot.csv`](cases/vpa_boot.csv) | `VPA(param, boot = )` (`VPA_boot`, with `bootLfq`, `lfqRaise` and `lfqModify`'s plus group) | `parrotfish_core::vpa::vpa_boot` |
| `predictmod_tb_fm` | [`cases/predictmod_tb_fm.csv`](cases/predictmod_tb_fm.csv) | `predict_mod(type = "ThompBell")` with `FM_change` only (with `stock_sim`, `select_ogive` and `smooth.spline`) | `parrotfish_core::prediction::predict_mod_thomp_bell` |
| `prodmod` | [`cases/prodmod.csv`](cases/prodmod.csv) | `prod_mod` (Schaefer and Fox) | `parrotfish_core::production::prod_mod` |
| `select` | [`cases/select.csv`](cases/select.csv) | `select` (gillnet and trawl experiments) | `parrotfish_core::selectivity::select` |
| `recruitment` | [`cases/recruitment.csv`](cases/recruitment.csv) | `recruitment` (the seasonal recruitment pattern) | `parrotfish_core::growth::recruitment` |

To add a family: write its cases file, add its runner to `RUNNERS` and its comparison to
`FAMILIES`. The R script stops if a cases file has no runner, and a parity test fails if it has
no comparison.

### restructure

| Column | Meaning |
| --- | --- |
| `source` | `data:<name>`: a TropFishR data set; `csv:<file>`: a file in `input/`, in the wide CSV layout; `expr:<R>`: an R expression giving an `lfq` list (TropFishR attached), such as `lfqModify(synLFQ5, Lmin = 23.5)` |
| `MA`, `addl_sqrt` | The arguments (`addl_sqrt` is `TRUE` or `FALSE`) |

Cases cover every `MA` the TropFishR examples, vignettes and tests use (5, 7, 9, 11, 15), the
data sets they use (`alba`, `synLFQ4` to `synLFQ8`), `addl.sqrt`, both ways `lfqRestructure`
stops, and the hand-checked mock data of the unit tests (`input/mock.csv`, derived in
`TECHNICAL.md`, "lfqRestructure").

### vbgf

| Column | Meaning |
| --- | --- |
| `Linf`, `K`, `t0`, `t_anchor`, `C`, `ts`, `D` | The `param` list. An empty cell leaves the parameter out, so R's default applies; `NA` passes NA |
| `t` | The ages: an R expression, such as `seq(0, 6, 0.1)` |

Cases cover the examples and tests of `VBGF.R`, R's defaults, the parameters of the
`lfqRestructure` example and of `synLFQ4` and `synLFQ7`, decimal-year ages and anchors as
`lfqFitCurves` passes them, `t_anchor` replacing `t0`, `D` values that reach each branch of R's
`^`, ages where R's `exp()` and `sin()` take their shortcuts (one age, and several), missing and
infinite ages, and the two ways `VBGF` stops for length at age.

### date2yeardec

| Column | Meaning |
| --- | --- |
| `dates` | The dates: an R expression giving a `Date` vector, such as `seq(as.Date('1999-12-25'), as.Date('2001-01-07'), by = 'day')` |

Cases cover the dates of TropFishR's tests, every day of a common and a leap year, the year
ends and leap days of 1900, 2000 and 2100 (century years that are and are not leap years), and
the sampling dates of the data sets.

### mempirical

| Column | Meaning |
| --- | --- |
| `method` | The methods: an R expression, such as `c('Pauly_Linf', 'Hoenig')` |
| `Linf`, `Winf`, `K_l`, `K_w`, `temp`, `tmax`, `tm50`, `GSI`, `Wdry`, `Wwet` | The scalar inputs, as R expressions (`80`, `alba_boot$bootRaw$Linf[1]`). An empty cell leaves the argument `NULL`; `NA` passes NA |
| `Bl` | The body lengths: an R expression, such as `seq(1, 100, 0.25)`; empty for `NULL` |
| `schooling` | `TRUE` or `FALSE`; empty for R's default, `FALSE` |

Cases cover the example and tests of `M_empirical` (the bootstrap tests through single calls
with the parameters of `alba_boot`'s resamples), every method with three sets of inputs, the
methods named out of R's order, duplicated methods, `schooling`, Gislason alone, with one body
length, with no body lengths and with other methods, NA, zero and negative inputs, no methods,
and every way `M_empirical` stops.

### rrandom

Each case calls `set.seed(seed)`, then one function (`call`), and R writes what it returned and
the generator's state after it.

| Column | Meaning |
| --- | --- |
| `seed` | The seed of `set.seed` |
| `call` | `set.seed` (nothing more), `runif`, `rnorm`, `sample` (`sample.int(n, size, replace)`), `sample_prob` (`sample.int(length(prob), size, replace, prob)`), the GA operators `ga_population`, `ga_crossover` (parents 3 and 7), `ga_mutation` (each parent), `ga_selection`, or a whole `ga` run |
| `n`, `size`, `replace`, `min`, `max` | The arguments of `runif` (`n`, `min`, `max`; R's defaults when empty), `rnorm` (`n`) and `sample` |
| `prob` | An R expression of the probabilities |
| `fitness` | For `ga`, the name of a fitness function in `RRANDOM_FITNESS` of `r/run_reference.R`; for `ga_selection`, an R expression of the fitness values |
| `lower`, `upper`, `popSize` | R expressions of the bounds, and the population size: the GA operators take the population of `ga(..., seed = 1, maxiter = 1)` with these |
| `maxiter`, `run`, `pmutation` | The other arguments of a `ga` run; the rest are `ELEFAN_GA`'s (`pcrossover = 0.8`, `elitism = max(1, round(popSize * 0.05))`) |

Cases cover `set.seed` for eight seeds (the whole state for 1111) and the seed R rejects, a
2000-draw stream, `runif` with equal and reversed bounds, the draws of `rnorm(10)` that `ga()`
hides, `sample` with replacement from 1 to 3e9 values (and 2^49 + 1, where R's `log2` rounds),
without replacement (with the hash for `n > 1e7`), with `prob` (ties, a catch vector, Walker's
alias method), the ways `sample` stops (bar a size above 2^31 - 1), GA's four C++ operators (ties, negative and equal
fitness, Rcpp's Walker alias method at popSize 250), and four whole `ga()` runs: the `ELEFAN_GA`
example's settings, its defaults (on plateaus, and smooth), and `ELEFAN_GA_boot`'s defaults.

### fitcurves

Each case restructures the data, then scores one or more parameter sets with `lfqFitCurves`.

| Column | Meaning |
| --- | --- |
| `source`, `MA`, `addl_sqrt` | The data and the `lfqRestructure` arguments, as for `restructure` |
| `par` | An R expression giving `lfqFitCurves`'s `par` list, or a list of such lists, evaluated with the data as `lfq`. `random_par(lfq, n, seed)` draws `n` sets as TropFishR's tests do (`Linf` 0.8 to 1.4 times the largest mid-length, `K` 0.2 to 1.5, `t_anchor`, `C` and `ts` uniform on 0 to 1) |
| `agemax` | `agemax`; empty for R's default (`NULL`) |
| `flagging_out` | `flagging.out`: `TRUE` or `FALSE` |

Cases cover the documented example and TropFishR's tests (the true and a wrong curve of
`synLFQ5`; random parameter sets on `alba`, `synLFQ4`, `synLFQ5`, `synLFQ7`, `synLFQ8` and the
truncated `synLFQ5`, with and without `flagging.out`; 642 random sets in all), `addl.sqrt`, the
hand-worked mock data, a given and a fractional `agemax`, anchors on sampling times and outside
0 to 1, no cohort at all, negative lengths, unordered and repeated dates, uneven length classes,
a length on a bin limit, no positive peak (`ASP = 0`), and the five ways it stops.

### lfqcreate

| Column | Meaning |
| --- | --- |
| `source` | `csv:<file>`: measurements in `input/`, in the long CSV layout (`date,length[,frequency]`); `extdata:<file>`: an example file of TropFishR's vignette "Length-frequency data" (`lfq1.csv`, `lfq2.csv`), read as the vignette reads it |
| `frequency` | `TRUE` passes the `frequency` column as `Fname`; `FALSE` leaves it out, so each measurement counts once |
| `bin_size`, `Lmin`, `length_unit`, `aggregate_dates` | The arguments; an empty cell leaves the argument out, so R's default applies |
| `plus_group` | A mid-length, passed as `plus_group = c(TRUE, <mid-length>)`; empty for no plus group |

The `lfqcreate_*.csv` files in `input/` are simulated in R with fixed seeds by
[`r/simulate_measurements.R`](r/simulate_measurements.R) (run it with
`./simulate_measurements.sh`, which uses the same image): the example of `lfqCreate.R`, the raw
data of TropFishR's tests (and its mm and m versions), and cohorts growing by a VBGF, in cm and in
m, with frequencies, unsorted rows, zero and missing lengths and missing dates. The others
(`lfqcreate_boundaries.csv`, `lfqcreate_digits.csv`, `lfqcreate_seq_fuzz.csv`,
`lfqcreate_long_double.csv` and the inputs on which R stops) are written by hand. The files are committed; rerun the script only to add or
change a data set.

Cases cover the example and tests of `lfqCreate.R`, the vignette's files, every argument, bin
sizes that are not exact in binary (0.1, 0.3, 0.7) with lengths on their breaks, lengths in mm
and m, `seq()`'s fuzz, lengths and plus groups that R rounds to 15 significant digits, lengths
and plus groups where R's long-double `as.character()` and `as.numeric()` differ from correct
rounding, missing frequencies, and every way `lfqCreate` stops.

### elefan_ga

Each case calls `ELEFAN_GA(lfq, ..., parallel = FALSE, monitor = FALSE, plot = FALSE,
plot.score = FALSE)` with the arguments given; an empty cell leaves the argument out, so R's
default applies. A trace on exit reads `ga()`'s result (`fit`) and the bounds (`min`, `max`)
from `ELEFAN_GA`'s frame; it draws nothing.

| Column | Meaning |
| --- | --- |
| `source` | The data, as for `restructure` |
| `seasonalised`, `addl_sqrt`, `flagging_out` | `TRUE` or `FALSE` |
| `low_par`, `up_par` | R expressions giving the bounds lists, evaluated with the data as `lfq` (so `powell_wetherall(lfq, ...)$confidenceInt_Linf[1]` works, as in the ELEFAN vignette) |
| `popSize`, `maxiter`, `run`, `pmutation`, `pcrossover`, `elitism`, `MA`, `agemax`, `seed` | The numeric arguments |

Cases cover the documented example (`synLFQ4`, seasonalised, seed 1111) and two more seeds, the
ELEFAN vignette's runs (`alba` with `powell_wetherall`'s `Linf` bounds, not seasonalised and
seasonalised, seeds 1 to 4; `synLFQ4` with `popSize = 60`), TropFishR's defaults on `alba` and
`synLFQ5`, a parameter fixed by `low_par == up_par`, partial bounds with `addl.sqrt`, a given
`agemax`, `flagging.out = FALSE` and `popSize = 50` (elitism `round(2.5) = 2`), an odd
`popSize` with a given elitism and a negative seed, `elitism = 0` with `pmutation = 0`,
`pcrossover = 0`, `maxiter = 1`, and four ways `ga()` stops. R takes about 55 s for all of them
(emulated x86_64 on Apple Silicon), 22 s of it for the defaults on `synLFQ5`.

### optimise

| Column | Meaning |
| --- | --- |
| `f` | The name of a function in `OPTIMISE_FUNCTIONS` of `r/run_reference.R` (`+ - * /`, `abs` and `floor` only, so Rust computes the same values); the parity test has the same functions |
| `lower`, `upper` | R expressions of the interval |
| `maximum` | `TRUE` or `FALSE` |
| `tol` | An R expression; empty for R's default, `.Machine$double.eps^0.25` |

Cases cover ELEFAN's call (`maximum = TRUE`, `tol = 0.001`), smooth, kinked, stepped (ties, as
ELEFAN's score has), flat and multi-modal functions, minima at the ends, non-finite values (which
`optimize` replaces), a wide interval, and the five cases where `optimize` stops.

### ascharacter

| Column | Meaning |
| --- | --- |
| `x` | An R expression giving doubles |

Cases cover 2000 uniform numbers (as `t_anchor` is), ELEFAN's grids, numbers whose 15-digit
rounding or whose reading back R's `long double` arithmetic gets other than correctly rounded
(found in 400000 numbers, and picked out of the same stream by index), powers of ten and of two
in fixed and scientific notation, zeros, rounding up to the next power of ten, `Inf`, `NaN` and
`NA`.

### elefan

| Column | Meaning |
| --- | --- |
| `source`, `MA`, `addl_sqrt` | The data and the `lfqRestructure` arguments, as for `restructure` |
| `Linf_fix`, `Linf_range`, `K_range`, `C`, `ts`, `agemax` | R expressions, evaluated with the data as `lfq`; empty for R's default |
| `flagging_out`, `cross_max` | `TRUE` or `FALSE` |
| `method` | `optimise` or `cross` |
| `cross_date`, `cross_midLength` | R expressions (`lfq$dates[3]`); empty for `NULL` |

Cases cover the four examples of `ELEFAN.R`, TropFishR's tests (`test-ELEFAN.R`) and the
vignette's response surface, the default `K_range` and `Linf_range`, seasonal curves with both
methods (and a `cross.date` and `cross.midLength` off the samples and mid-lengths), a given
`agemax` with `flagging.out = FALSE` and `addl.sqrt`, `Linf_fix` with `Linf_range`, ties on the
hand-worked mock data, a flat score, a single cell, and the five ways it stops. Each runs in a
few seconds in the image, so the default grid of 11 `Linf` by 100 `K` is covered by the default
`K_range` in a K-scan and the default `Linf_range` with three `K`, not by one case of 1100 cells.

### lfqmodify

| Column | Meaning |
| --- | --- |
| `source` | The data, as for `restructure`: `data:<name>` or `csv:<file>` (the wide layout) |
| `bin_size`, `aggregate`, `plus_group`, `minDate`, `maxDate`, `Lmin`, `Lmax` | The arguments (`minDate`, `maxDate` as `YYYY-MM-DD`; `plus_group` a mid-length); an empty cell leaves the argument out, so R's default applies |
| `years` | An R expression, such as `c(2015, 2017)`; empty for R's default, `NA` |

The `lfqmodify_*.csv` files in `input/` are written by hand: fractional counts with a missing
one and samples out of order (`lfqmodify_fractions.csv`), one sample, two samples of one date,
a negative mid-length, only zeros, only zeros and a missing count, mid-lengths 0.1 apart
(`lfqmodify_inexact.csv`), and a mid-length R reads one ulp off the nearest double
(`lfqmodify_long_double.csv`).

Cases cover the examples and tests of `lfqModify.R` and the calls of the vignettes (`synLFQ4`,
`synLFQ5`, `synLFQ7`), `alba` and the four years of `synLFQ8`; each argument alone and in
combinations; bin sizes equal to the width of the classes, not a multiple of it and not exact
in binary; every branch of the plus group (the first, the next to last and the last class, a
value R rounds to 15 significant digits, one that is not a mid-length); missing counts with and
without `minDate`; samples out of order and of one date; the paths R takes once it has dropped
the catch to a vector (one sample, one length class); subsets that leave nothing; and every
way `lfqModify` stops.

### ageatlength

| Column | Meaning |
| --- | --- |
| `Linf`, `K`, `t0`, `t_anchor`, `C`, `ts`, `D` | The `param` list, as for `vbgf` |
| `L` | The lengths: an R expression, such as `seq(1, 79, 0.5)` |

Cases cover the closed form (`C = 0`, `D = 1`) and the lookup table (`C` between 0 and 1, `C =
1`, `C` above 1 with its closest-length search and ties, negative `C`, `D = 1/3`), one length
and several, `t_anchor`, `ts`, `catchCurve`'s lower lengths of `goatfish` (some above `Linf`), negative, missing
and infinite lengths, none below `Linf`, lengths near `Linf`, and the ways `VBGF` stops for age
at length: no lengths, a missing first length, a missing `Linf`, an unsorted lookup table (`D =
0.5`, `D = 0.7`) and `seq()`'s wrong sign.

### catchcurve

| Column | Meaning |
| --- | --- |
| `source` | An R expression giving the data (a list with `midLengths`, `catch` and the growth parameters, or `par`; or with `age` and `catch`, as `whiting` and `synCAA2`), evaluated with TropFishR attached; `make_length_catch()`, `cc_lfq7()` and `cc_vignette()` in `r/run_reference.R` build the data of TropFishR's tests and vignette |
| `catch_columns`, `reg_int` | R expressions of the arguments, such as `1:2` and `list(c(16, 21), c(9, 15))`; empty for R's defaults (`NA`, `NULL`) |
| `cumulative`, `calc_ogive`, `auto` | `TRUE` or `FALSE` |
| `reg_num` | `reg_num`; empty for R's default, 1 |
| `binSize` | An R expression of `binSize`, such as `4` or `NA_real_`; empty for R's default, `NA` (and then left out of `options.csv`). With it, R also writes `rebinned.csv`: the result's re-binned `midLengths` and `catch` |

`plot` is always `FALSE`; `auto = TRUE` stands in for `identify()` in the examples that call it.
Cases cover the examples of `catchCurve.R` (`synLFQ3` with the selection ogive, `goatfish`,
cumulative), TropFishR's tests (the length-converted and cumulative catch curves recovering Z,
`reg_int` in either order, seasonal growth with `auto`, summed columns) and the tutorial vignette
(seasonal growth, a plus group, the selection ogive); one, summed and reordered catch columns,
missing catches, two regression lines with the selection ogive (including `grep()`'s match of 3
in 13), the ogive from the first point, `M` in the data, `auto` with ties, downwards and with no
residual degrees of freedom, mid-lengths R rounds to 15 digits or writes as `1e+05` (which it reads back as NA), and every way `catchCurve` stops
for length data, in `lm()` and `seq()` included. The `catchcurve_binsize_*` cases cover
`binSize`: TropFishR's test (synLFQ7 at 4 cm), a vector and a matrix at 2 and 4 cm (cumulative,
one column, summed columns with the ogive), fractional catches (`rowsum()`'s double sums),
`seq()`'s fuzz at 0.3, a missing catch, mid-lengths out of order, `binSize = NA`, and each way
the re-binning stops. The `catchcurve_age_*` cases cover age data: the examples (`whiting` with
`catch_columns = 1` and without, `synCAA2` cumulative), `reg_int`, summed columns, the cumulative
constant parameter system of a data frame and of a matrix, age labels (`"5+"`, `"+6"`), a cohort
shorter than the ages, a class without catch, the selection ogive (of a catch column, of the
constant parameter system, and with too few points), and each way it stops. The
`catchcurve_ogive_not_estimated`, `catchcurve_age_ogive_not_estimated` and
`catchcurve_age_ogive_sobs_one` cases cover the selection ogive that TropFishR f64e2c1 fixed:
too few points (R warns, the selection parameters are NA) and `Sobs` of exactly 1.

### gensa

| Column | Meaning |
| --- | --- |
| `fn` | A test function of `GENSA_FN` in `r/run_reference.R` (`quad2`, `quad5`, `rosen3`, `quad_out`, `step2`), written with `+ - * /` and `floor` only, so that Rust computes the same values |
| `par`, `lower`, `upper` | R expressions |
| `maxit`, `temperature`, `nb_stop_improvement`, `max_call` | GenSA's controls; an empty cell leaves GenSA's default |

GenSA 1.1.15 ignores `control$seed` (its engine always starts from -100377), so every case is
deterministic. Cases cover smooth functions in 2 and 5 dimensions, Rosenbrock, a minimum
outside the box, a piecewise-constant function, re-annealing, `nb.stop.improvement`,
`max.call`, a start outside the bounds and `maxit = 1`. R takes a second for all of them.

### elefansa

Each case calls `ELEFAN_SA(lfq, ..., SA_time = NULL, verbose = FALSE, plot.score = FALSE)` with
`maxit` and the arguments given; an empty cell leaves the argument out, so R's default applies.
A trace on `lfqFitCurves`'s exit records every evaluation of the score.

| Column | Meaning |
| --- | --- |
| `source` | The data, as for `restructure` |
| `MA`, `maxit`, `nb_stop_improvement`, `SA_temp`, `agemax` | The numeric arguments |
| `addl_sqrt`, `seasonalised`, `flagging_out` | `TRUE` or `FALSE` |
| `init_par`, `low_par`, `up_par` | R expressions giving the lists; `NULL` passes `NULL` |
| `starts` | Empty for one run; otherwise an R expression of seeds `s`, each a run from starting values drawn with `set.seed(s)` and `runif(1, low, up)` per parameter (Linf, K, t_anchor, then C and ts), within `ELEFAN_SA`'s bounds |

Cases cover TropFishR's defaults on `synLFQ5` and `alba` (where the default `Linf = 50` starts
outside the bounds), `init_par = NULL`, the documented example (`synLFQ4`, seasonalised,
`MA = 11`), the test's bounds and `nb.stop.improvement`, `addl.sqrt`, `agemax` and
`flagging.out = FALSE`, a low `SA_temp` (re-annealing), `maxit = 1` and three ways R stops; and
20 runs from random starts at `maxit = 1000` on `synLFQ5`, `alba` and `synLFQ4`, for the
statistical acceptance of #10 (TECHNICAL.md, "ELEFAN_SA"). R takes about 15 minutes for the
60 runs (emulated x86_64 on Apple Silicon).

### lfqresample

| Column | Meaning |
| --- | --- |
| `source` | The data, as for `restructure` (`data:`, `csv:` or `expr:`) |
| `seed` | `set.seed(seed)` before the call; empty with `boot_seeds` |
| `sampSize` | `sampSize`; empty for R's default, `NA` |
| `boot_seeds` | An R expression of seeds, passed as `boot = list(seed = ...)`; empty for none |

Cases cover the example of `lfqResample.R` (`alba`), `synLFQ4` (84819 fish), `sampSize`
(also 2.5, which rounds to 2), fractional counts whose sums round half to even, a sample with
more than 200 large probabilities (Walker's alias method), uneven length classes, two length
classes (`hist()`'s fuzz from the range of the draws), samples out of order and of one date with
a negative seed, `boot`'s seeds, bin limits that differ in the last bit, and every way
`lfqResample` stops (a missing count with and without `sampSize`, a sample of zeros, one length
class).

### elefan_ga_boot

Each case calls `ELEFAN_GA_boot(lfq, ...)` with the arguments given; an empty cell leaves the
argument out, so R's default applies. Traces read `bootSummary`'s argument (the unrounded fits)
and, with `parallel = FALSE`, each resample's data and its `ELEFAN_GA` run; they draw nothing.

| Column | Meaning |
| --- | --- |
| `source`, `seasonalised`, `low_par`, `up_par`, `popSize`, `maxiter`, `run`, `pmutation`, `pcrossover`, `elitism`, `MA`, `addl_sqrt`, `agemax`, `flagging_out`, `seed` | As for `elefan_ga` (the bounds are evaluated with the data as `lfq`) |
| `nresamp`, `bin_size` | The numeric arguments |
| `parallel` | `TRUE` runs on a cluster of 2 workers (`no_cores = 2`) |

Cases cover the documented example (`alba`, 20 resamples) and its parallel version,
`ELEFAN_GA_boot`'s defaults on `alba` (6 resamples), seasonalised fits on `synLFQ4`, `bin_size`,
`addl.sqrt` with a given `agemax`, `elitism` and `pcrossover`, `flagging.out = FALSE`, partial
bounds and a negative seed, a fixed `t_anchor`, and the ways it stops: a seed above 2^31 - 1 at
the second resample, `nresamp = 0`, and a sample of zeros. R takes about 15 s for all of them
(emulated x86_64 on Apple Silicon).

### tdist

Each case calls one function on every combination of the values of `x`, `a` and `b`
(`expand.grid`, `x` varying fastest), and R writes the inputs and results to `values.csv`.

| Column | Meaning |
| --- | --- |
| `fun` | `pt`, `qt` or `pbeta` |
| `x` | An R expression of the first argument: `q` for `pt`, `p` for `qt`, `x` for `pbeta` |
| `a` | An R expression of `df` for `pt` and `qt`, of `shape1` for `pbeta` |
| `b` | An R expression of `shape2` for `pbeta`; empty for `pt` and `qt` |
| `lower_tail`, `log_p` | `TRUE` or `FALSE` |

Cases cover `pt` for whole degrees of freedom (both tails, near and far from 0), the t values
`summary.lm` meets at catchCurve's residual degrees of freedom, fractional degrees of freedom
down to `1e-10`, large ones across `4e5` (where R once took a normal approximation) to `Inf`,
`log.p`, `x^2 > 1e100 n` (Abramowitz and Stegun 26.5.4 with `lbeta`) and the edges (NaN, NA,
infinite `x`, `n <= 0`); `qt(0.975, df)` for `df` 1 to 1000 (catchCurve's call), every branch of
`qt.c` (`df` near 1 and 2, Hill's two approximations, `df < 1`, `df > 1e20`, `log.p` with `P`
underflowing) in both tails, and the edges; and `pbeta` over a grid that reaches every branch of
TOMS 708's `bratio` (tiny `a` and `b`, `fpser`, `apser`, `bpser`, `bup`, `bgrat`, `bfrac`,
`basym`), on the log scale too, and its limits (point masses at 0, 1 and 1/2).

### bootsummary

Each case calls `TropFishR:::bootSummary(res, ...)` on estimates given as an R expression, so
the summary is tested on more resamples than the `elefan_ga_boot` cases can afford to fit. It
draws no random numbers.

| Column | Meaning |
| --- | --- |
| `source` | `data:alba_boot` (TropFishR's `alba_boot`: its `bootRaw`, `seed` and `Rn_max`), or `expr:` and an R expression of the rows of `res` (`Linf`, `K`, `t_anchor`, (`C`, `ts`,) `phiL`, `agemax`, `seed`, `Rn_max`); `make_boot_raw(par)` adds `phiL`, `agemax`, the seeds and random scores to a data frame of parameters |
| `CI`, `agemax` | `bootSummary`'s arguments; an empty cell leaves R's default (95, `NULL`) |

Cases cover `alba_boot` (200 resamples) with the defaults and with `CI = 90` and a given
`agemax`, `t_anchor` around the turn of the year and spread over the year (`unwrapCircular`),
seasonalised estimates with `ts` around the turn of the year, tied densities (repeated
resamples), the fewest resamples with a density (4 of 3 parameters), and the fallbacks: a
parameter with one value, no more resamples than parameters, a missing and an infinite
estimate (`chol()` stops), and 1001 resamples of 5 parameters (`ks::kde` stops: no binned
estimation for more than 4 dimensions). R takes about
1 s for all but the last (emulated x86_64 on Apple Silicon); the last computes `Hpi` on 1001
rows before `kde` stops.

### catchcurve_boot

Each case runs `catchCurve(param, boot = boot, ..., plot = FALSE)`, which resamples the data
again from each resample's seed: no growth fit is run, so any `lfqBoot` object will do.

| Column | Meaning |
| --- | --- |
| `source` | The data passed as `param`, as for `elefan_ga_boot` (`data:alba`, or `expr:` and an R expression of an `lfq` object) |
| `boot` | An R expression of the `lfqBoot` object: `cc_boot(alba_boot, rows)` takes rows of TropFishR's `alba_boot` (all without `rows`); a `{...}` block can add columns (`M` for `natMort`, `C` and `ts`); `structure(list(bootRaw = data.frame(Linf, K), seed), class = 'lfqBoot')` makes one by hand |
| `cumulative`, `calc_ogive`, `reg_int`, `agerange`, `natMort`, `robustReg`, `yearSel`, `yearCombine`, `binSize`, `CI` | `catchCurve`'s arguments (`reg_int`, `agerange` and `yearSel` as R expressions, `natMort` a column name); an empty cell leaves R's default |

Cases cover `alba` with 3 to 40 resamples of `alba_boot` and all 200 with `robustReg` (which
drops a point in 22 of them), `agerange`, `natMort` (FM at most 0 in 12 of 20; R warns) with
`CI = 90`, `reg_int` from the first class (knife-edge selection), the cumulative catch curve with
and without `reg_int` (never an estimate), `yearSel` of one year and of both with `yearCombine`,
`binSize`, `C` and `ts` in `bootRaw`, a boot made by hand whose resamples are skipped for each
reason, one-sample data with a failed selection ogive and with knife-edge selection, and the
stops: several years without `yearCombine`, a `yearSel` not in the data, `calc_ogive` with
`cumulative`, and `binSize` with one sample.

### vpa

Each case calls `VPA(param, ...)` with `plot = FALSE` on age or length-frequency data given as
an R expression, without `boot`.

| Column | Meaning |
| --- | --- |
| `source` | An R expression of the `param` list: `whiting`, `hake`, a `local({...})` block that changes one, or a `list(age = , ...)` or `list(midLengths = , ...)` by hand |
| `catch_columns`, `catch_unit`, `catch_corFac`, `terminalF`, `terminalE`, `analysis_type`, `algorithm`, `plus_group`, `LW_unit`, `landings`, `sampleWeight`, `raiseBy` | `VPA`'s arguments, as R expressions; an empty cell leaves R's default |

`vpa_synlfq7()` (in `run_reference.R`) is the data of `VPA`'s example with landings and
`test-lfqRaise.R`: `synLFQ7` with its growth, mortality and length-weight parameters (`a` in g)
and a plus group below `Linf`. The cases with landings cover that example (VPA and CA),
`test-lfqRaise.R`'s calls, `raiseBy = "year"`, measured sample weights, `catch_corFac`, landings
of 0, two years (with and without `catch_columns`), `hake`'s catch vector, catch matrices and
data frames without dates, fewer dates than samples, and the stops.

Cases cover `VPA`'s four examples and `test-VPA.R`'s calls, the real cohort of a data frame and
a matrix, several catch columns, the old algorithm, `plus_group = FALSE`, `terminalF` and both
terminal values, `catch_corFac`, every `catch_unit`, `M` per class or of another length,
parameters in `par`, R's partial match of `res$a` to `res$age`, a single class, missing catches,
cohorts longer and shorter than the ages, `M = 0`, F above 10, classes above `Linf`, mid-lengths
through 15 digits, and every stop.

### lfqraise

Each case calls `lfqRaise(lfq, landings, sampleWeight, by, a, b, LW_unit)`.

| Column | Meaning |
| --- | --- |
| `source` | An R expression of the lfq list: `synLFQ7` with `par`, `lfq_toy()` (in `run_reference.R`: `test-lfqRaise.R`'s two samples), a `local({...})` block that changes one, or a `list(...)` by hand |
| `landings`, `sampleWeight`, `by`, `a`, `b`, `LW_unit` | `lfqRaise`'s arguments, as R expressions; an empty cell leaves R's default |

Cases cover `lfqRaise`'s two examples, `test-lfqRaise.R`'s calls and stops, named and unnamed
landings by sample and by year (in another order than the years), measured and estimated sample
weights, `a` and `b` from the arguments, `par` or the data, no dates or fewer than the samples,
a catch vector and data frame, a missing count, fractional `b` and landings (the long double
sums), and every stop but the one for data already raised.

### bootunisummary

Each case calls `TropFishR:::bootUniSummary(x, CI)` on a vector given as an R expression, and
`ks::kde()` of its finite values again, to write the density it takes the mode of. It draws no
random numbers (the simulated vectors set their own seeds).

| Column | Meaning |
| --- | --- |
| `x` | An R expression of the vector (non-finite values kept: `bootUniSummary` drops them) |
| `CI` | `bootUniSummary`'s argument; an empty cell leaves R's default (95) |

Cases cover constant values (with non-finite ones among them), no finite value, two and three
values (`CI = 90`), more than half the values the same (`dpik`'s scale is zero and `kde`
stops), non-finite values among others, simulated samples (normal, bimodal, skewed, rounded to
one decimal, a small spread far from 0), `alba_boot`'s 200 `Linf` and `K`, and Z and `L50` of
`catchCurve` on `alba` with `alba_boot`.

### selectogive

Each case calls `select_ogive(s_list, Lt, Lc)`.

| Column | Meaning |
| --- | --- |
| `s_list` | An R expression of the parameter list (`selecType`, `Lc`, `L50`, `L75`, `meshSizes`, `select_p1`, `select_p2`) |
| `Lt` | An R expression of the lengths |
| `Lc` | An R expression of the `Lc` argument; an empty cell leaves R's default (`NA`) |

Cases cover the four curves of the `@examples` on `seq(5, 50, 0.01)`, the calls of
`test-selectivity.R` (the trawl ogive's quartiles and a new `Lc`, the knife edge with and without
`Lc`, an unknown curve), `L50` over `Lc` in the list, a new `Lc` for each curve, lengths within
`as.character()`'s rounding of `L50`, missing, infinite, zero and negative lengths, `L75` equal
to and below `L50`, one and three mesh sizes, a zero sigma, NA parameters, one length (C's
`exp()`), no lengths, and every parameter missing from the list.

### zbevertonholt

Each case calls `Z_BevertonHolt(param, catch_columns, Lprime_tprime)`.

| Column | Meaning |
| --- | --- |
| `source` | An R expression of `param`: a data set (`synLFQ2`) or a list |
| `catch_columns` | An R expression; an empty cell leaves R's default (`NA`) |
| `Lprime_tprime` | An R expression |

Cases cover the two `@examples` (`synLFQ2`, `synCAA1`), `test-mortality.R`'s stop without
`catch_columns`, one and several columns (with missing catches), a catch vector, an integer
catch (`synLFQ5`), `Lprime_tprime` at a tie, off the classes, below and above them, missing
mid-lengths and catches, `1e+05`, unsorted classes, a single class, NA growth parameters, age
labels with a plus group (`whiting`), the choice of `age` over `midAge` and of the length
branch over ages, and each way R stops.

### zcpue

Each case calls `Z_CPUE(param, method, omit_age1)`.

| Column | Meaning |
| --- | --- |
| `source` | An R expression of `param`: a data set (`synCPUE`) or a list of `cohort`, `age` and `CPUE` |
| `method` | `standard`, `Heincke`, `RobsonChapman` or another name; an empty cell leaves R's default (`"standard"`) |
| `omit_age1` | An R expression; an empty cell leaves R's default (`FALSE`) |

Cases cover the three `@examples` (`synCPUE`), the default arguments, each method with and
without `omit_age1`, `test-mortality.R`'s two tests (`500 * exp(-0.6 * age)`, whose matrix
rounds to 0.6 exactly), two age groups, ages with a plus group, at unequal steps, out of order,
equal, with blanks, not a number and a plus sign alone, duplicate cohort labels, a cohort
labelled `cohort`, numeric cohorts, zero, negative, small and NA CPUE, and the inputs Rust
rejects: one age group, one CPUE left after `omit_age1`, an unknown method (R returns `NULL`),
and fewer CPUE or cohorts than ages.

### mstochthen

Each case calls `MstochThen(boot, resid, seed, CI)`, but `mstochthen_then_boot`, which writes
`TropFishR:::thenBoot` (the table `MstochThen` draws from, which `parrotfish-core` embeds).

| Column | Meaning |
| --- | --- |
| `boot` | An R expression of the `lfqBoot` object: `alba_boot` (through `cc_boot` of `run_reference.R`, which can take its first rows) or one made by hand; empty for the `thenBoot` case |
| `resid` | `TRUE` or `FALSE`; an empty cell leaves R's default (`FALSE`) |
| `seed` | An R expression; an empty cell leaves R's default (`NULL`: `boot$seed`) |
| `CI` | An R expression; an empty cell leaves R's default (95) |

Cases cover the two `@examples` (`alba_boot`, with and without `resid`), with a `seed` and a
`CI` other than 95, `test-bootstrap-assessment.R`'s `boot15` (with `seed = 10` too), a negative
seed, missing `Linf` and `K` and a `K` of 0, one resample and none, other columns in `bootRaw`,
a `seed` that makes `boot$seed` unused (of the wrong length, or none), and each way R stops:
no `K`, no `Linf` and `K`, too few seeds, and `seed + x` past R's largest integer.

### powellwetherall

Each case calls `powell_wetherall(param, catch_columns, reg_int = reg_int)`, with the plot on a
null device (`pdf(NULL)`); the interactive choice of points (`identify()`) is not covered.

| Column | Meaning |
| --- | --- |
| `source` | An R expression of `param`: a data set (`alba`) or a list with `midLengths` and `catch` |
| `catch_columns` | An R expression; an empty cell leaves R's default (`NA`) |
| `reg_int` | An R expression of the two row numbers |

Cases cover `test-mortality.R` (`synLFQ3`), the ELEFAN vignette (`alba`), the `@examples`'
`synLFQ5` (with a `reg_int`), a catch vector (with `catch_columns` ignored), one and several
columns of a matrix and of a data frame (with missing catches), the whole matrix (one column, and
several, where `plot()` stops) and the whole data frame (R's data frame arithmetic), `reg_int`
reversed, past the last class, of two points and of one (where `abline()` stops), mid-lengths
read through `as.character` (`1e+05`), unsorted and missing, a single class, no catch in the
largest classes, every `Lprime` alike, an infinite mean, and each way R stops.

### predictmod_ypr

Each case calls `predict_mod(param, type = "ypr", ...)` with the arguments its cells give and
R's defaults for the rest (`plot = FALSE`).

| Column | Meaning |
| --- | --- |
| `param` | An R expression of `param`: a list of growth, mortality and length-weight parameters (`Linf`, `Winf`, `K`, `t0`, `M`, `a`, `b`, `tr`, `Lr`, `tc`, `Lc`, `midLengths`) |
| `FM_change`, `E_change`, `Lc_change`, `tc_change` | R expressions; an empty cell leaves R's default (`NA`, `NA`, `NULL`, `NULL`) |
| `s_list` | An R expression of the selection parameters, as in `selectogive`; an empty cell leaves R's default |
| `curr_E`, `curr_Lc` | R expressions of `curr.E` and `curr.Lc`; an empty cell leaves R's default |
| `Lmin`, `Lincr` | R expressions; an empty cell leaves R's default (`NA`) |
| `LW_unit` | The unit of `Winf` (`"g"`, `"kg"`, or another string); an empty cell leaves R's default |
| `FM_relative` | `TRUE` or `FALSE`; an empty cell leaves R's default (`FALSE`) |

Cases cover the four `@examples` with `type = "ypr"` (threadfin, ponyfish, swordfish and the
hake's ogive and exploitation rates), `tc` and `Lc` in `param` (which R keeps ahead of the new
ones), `tr` without `Lr`, `Winf` given and computed from `a` and `b`, a single and several
`tc_change`, `LW_unit = "g"` (knife edge and ogive) and an unknown unit, a knife-edge `s_list`
(which takes the ogive branch), an `s_list` of length one, the lognormal, normal-fixed and trawl
curves, `Lmin` and `Lincr` defaults, an ogive past `Linf`, mid-lengths read through
`as.character`, `FM_change` without a zero, with two zeros, with an `NA`, unsorted and single, a
single `E_change` (ignored), `E_change` above 1, both changes, the currents (knife edge, `curr.E`
alone, without `Linf`), `FM_relative`, missing `tr`/`Lr`, `tc`/`Lc` and `Winf`, `Lc` without
`Linf`, two length classes, `Lmin` above `Linf`, `tc_change` shorter than the runs, and each way R
stops.

### smoothspline

Each case calls `smooth.spline(x, y, spar = spar)` (R's stats, R 4.6.1), then `predict(fit, x =
newx, deriv = d)` for `d` from 0 to 4. It is how `predict_mod`'s Thompson and Bell model finds
its reference points (`R/predict_mod.R`, lines 760-767).

| Column | Meaning |
| --- | --- |
| `x` | An R expression of `x`. `ss_tb("<run>")` (in `run_reference.R`) is the Thompson and Bell output of a `predict_mod` run with `FM_change` alone: `shrimps` (`FM_change = seq(0.1, 20, 0.1)`) and `hake` (`seq(0.1, 3, 0.05)`), the two calls of the `@examples`, `shrimps30` (`seq(0.1, 3, 0.1)`), `hake_mat` (the same with `Lmat = 40` and `wmat = 8`) and `hake_ogive` (`seq(0, 2, 0.1)` with a trawl ogive) |
| `y` | An R expression of `y`, evaluated with `x`; `NULL` for `smooth.spline(x)`, as `predict_mod` calls it for data without `SPR` |
| `spar` | An R expression of `spar` |
| `newx` | An R expression of the points predicted at, evaluated with the `x` of the fit; an empty cell is `predict_mod`'s `seq(0, max(x, na.rm = TRUE), length.out = 500)` |

Cases cover `predict_mod`'s own splines (yield, biomass and `SPR` of the shrimps and the hake,
with the `NULL` and all-NaN `SPR` they give), `spar` from -1.5 to 3 and the values where R
warns or stops, ties in `x` (exact, within `tol`, `-0` and `0`), unsorted `x`, each branch of
`.nknots.smspl` (49, 50, 250, 1000 and 3300 unique `x`), four points, a straight line, a
constant and a zero `y`, each way `smooth.spline` stops (lengths, values that are not finite,
`tol`, too few unique `x`, `.Fortran`'s arguments, the leverages, the factorisation), and
`predict()` outside the data, at decreasing points, at NaN and at no point.

### stocksim

Each case calls `stock_sim(param, age_unit, stock_size_1, plus_group)` with the arguments its
cells give and R's defaults for the rest.

| Column | Meaning |
| --- | --- |
| `param` | An R expression of `param`: a list with `age` or `midLengths`, and `meanWeight`, `meanValue`, `FM`, `Z`, `M`, `Linf`, `K`, `Lmat`, `wmat`, `a`, `b`, or some of them in a list `par`. `shrimps` and `hake` are TropFishR's data; `lb_stock()` and `hake_par()` (in `run_reference.R`) the length-based stock of `tests/testthat/test-predict_mod.R` and the hake with its parameters in `par` |
| `age_unit`, `stock_size_1`, `plus_group` | R expressions; an empty cell leaves R's default (`"year"`, `NA`, `NA`) |

Cases cover the three `@examples` (the shrimps with and without a plus group, the hake), ages
in years and months, as text and through `as.character`, uneven ages, the plus group at the
first, second and last age and beyond, `M`, `Z`, both and `M` per class, a missing `meanWeight`
or `meanValue` (with a plus group too), a missing and a zero `FM`, length data with and without
`Lmat` and `wmat`, classes past `Linf`, `Linf` at a class limit, below every class, infinite and
missing, a missing `a`, `b` or `K`, the parameters in `par` (which wins over `param`'s, but not
for the mortalities), and each way R stops.

### predictmod_tb_grid

Each case calls `predict_mod(param, type = "ThompBell", hide.progressbar = TRUE, ...)` with
`Lc_change` or `tc_change` (the grid of fishing mortalities and lengths at first capture), the
other arguments its cells give and R's defaults for the rest (`plot = FALSE`).

| Column | Meaning |
| --- | --- |
| `param` | An R expression of `param`, as in `stocksim` |
| `FM_change`, `E_change`, `Lc_change`, `tc_change` | R expressions; an empty cell leaves R's default (`NA`, `NA`, `NULL`, `NULL`). The runner refuses a case without `Lc_change` and `tc_change` |
| `s_list` | An R expression of the selection parameters, as in `selectogive`; an empty cell leaves R's default |
| `curr_E`, `curr_Lc` | R expressions of `curr.E` and `curr.Lc`; an empty cell leaves R's default |
| `FM_relative` | `TRUE` or `FALSE`; an empty cell leaves R's default (`FALSE`) |
| `stock_size_1`, `age_unit`, `plus_group` | R expressions, passed on to `stock_sim`; an empty cell leaves R's default |
| `LW_unit` | The unit of `a` (`"g"`, `"kg"`, or another string); an empty cell leaves R's default |

Cases cover the `@examples`' hake with its ogive, the knife edge, `Lmat` and `wmat`, `tc_change`,
`Lc` and `tc` in `param` and in `par`, a single `Lc`, `Lc` and `tc` of different lengths, a
missing `Linf` or `K`, `E_change` (several, one, with `FM_change`), the default `FM_change`, two
and three of them, one missing, none of 0, `FM_relative`, a `param` without `FM`, `Z` without
`M`, `M` per class, the mortalities and `t0` in `par`, each selection curve, the currents (with
`curr.E` alone, with an ogive), `LW_unit`, classes past `Linf`, a missing `Lc_change`, `Lc` above
`Linf`, the stock size, small stocks whose rounded slopes decide `F01`, mid-lengths read through
`as.character`, VPA's output as `param`, age data (which always stops), and each way R stops.

### predictmod_tb_fm

Each case calls `predict_mod(param, type = "ThompBell", hide.progressbar = TRUE, ...)` without
`Lc_change` or `tc_change` (changes of the fishing mortality only, reference points on
`smooth.spline(spar = 0.4)`), the other arguments its cells give and R's defaults for the rest
(`plot = FALSE`).

| Column | Meaning |
| --- | --- |
| `param` | An R expression of `param`, as in `stocksim` |
| `FM_change`, `E_change` | R expressions; an empty cell leaves R's default (`NA`) |
| `s_list` | An R expression of the selection parameters, as in `selectogive`; an empty cell leaves R's default |
| `curr_E`, `curr_Lc` | R expressions of `curr.E` and `curr.Lc`; an empty cell leaves R's default |
| `FM_relative` | `TRUE` or `FALSE`; an empty cell leaves R's default (`FALSE`) |
| `stock_size_1`, `age_unit`, `plus_group` | R expressions, passed on to `stock_sim`; an empty cell leaves R's default |
| `LW_unit` | The unit of `a` (`"g"`, `"kg"`, or another string); an empty cell leaves R's default |

Cases cover the two `@examples` (shrimps in months, hake), `test-predict_mod.R`'s calls (unfished
biomass, rising yield, `F05`, `lb_stock` with `LW_unit = "g"`), age data with `plus_group`, `age_unit = "year"`,
`stock_size_1` and character age labels, `Lmat` and `wmat` (valid, one missing, `NA_real_`,
unreached so `SSB0 = 0`, and on age data), scalar `FM` with each selection curve and with `Lc` or
`tc`, a `param` without `FM`, `FM_relative`, `E_change` (several, single, with `FM_change`), the
default `FM_change`, `M` per class (`mean(nM, na.rm = TRUE)` in `E`) and `Z` without `M`,
parameters in `par`, `currents` (with `curr.E` alone, with `curr.Lc`, with `s_list` overwriting
`sel` and `curr.Lc` overwriting `s_list`, raw `midLengths`, age data stopping), `smooth.spline`
limits (3 and 4 unique `FM_change`, `NA`, constant, ties, decreasing), zero yield (`N01` `integer(0)`),
`df_Es` with and without `Lc`/`tc`, VPA's output as `param`, and every way R stops.

The R expressions of `t`, `dates` and `M_empirical`'s inputs are evaluated with TropFishR
attached (so `synLFQ4$dates` works), and R writes the values they gave, which the Rust test
reads: the two sides start from the same numbers whatever R's `seq()` or parser does.

### vpa_boot

Each case runs `VPA(param, boot = boot, ..., plot = FALSE)`, which calls `VPA_boot`: it makes
each resample again from its seed, so no growth fit is run and any `lfqBoot` object with `Linf`,
`K`, `FM` and a natural mortality will do.

| Column | Meaning |
| --- | --- |
| `source` | The data passed as `param`, as for `catchcurve_boot` (`data:alba`, or `expr:` and an R expression of an `lfq` object) |
| `a`, `b` | R expressions added to the data as `param$a` and `param$b`; an empty cell adds none |
| `boot` | An R expression of the `lfqBoot` object: `vb_chain(rows)` (in `run_reference.R`) is the chain of `test-bootstrap-assessment.R` on rows of `alba_boot` (the first 15 without `rows`): `M_empirical`'s `Then_growth`, a third of it as `M_low`, and `catchCurve` with `natMort = "M_low"`, `calc_ogive` and `yearCombine`; `vb_hand(Linf, K, M, FM)` makes one by hand, with the seeds 1, 2, ...; a `{...}` block can change either |
| `natMort` | The name of the natural mortality's column in `boot$bootRaw` (`M_low`, or `M` for `vb_hand`) |
| `catch_corFac`, `landings`, `sampleWeight`, `yearSel`, `binSize`, `CI` | `VPA`'s arguments, as R expressions; an empty cell leaves R's default |
| `catch_unit`, `LW_unit`, `raiseBy`, `analysis_type`, `algorithm`, `yearCombine` | `VPA`'s arguments, as they are (`'000`, `g`, `year`, `CA`, `old`, `TRUE`); an empty cell leaves R's default |

The R script reads each resample's skip reason by a `trace()` on the exit of `VPA_boot`, and the
`plus_group` it passes to `VPA` by a `trace()` on `VPA`.

Cases cover `test-bootstrap-assessment.R`'s two calls (with and without `landings`) and its
stop for landings with a `catch_unit`, all 200 resamples of `alba_boot` with `CI = 90`, the
cohort analysis, the old algorithm, `catch_unit` (thousands, kg, and an unknown unit, which
skips every resample), `catch_corFac` (one value, one per sample with a missing one, another
length, and 0, a catch of zeros), `LW_unit = "g"`, `yearSel` (with landings and a factor per
sample of the year), `binSize`, landings by year with names, measured sample weights and a
sample without landings, counts that are not whole numbers (R warns), one-sample data, a boot
made by hand that reaches every skip reason and every place of the plus group (the first class,
the last, none), a `Linf` below the first class, one class with a catch in weight (a warning
before `VPA` stops), every resample skipped (so nothing else stops R), and the stops: several
years without `yearCombine`, a `yearSel` not in the data, a missing `Linf`, data whose fish are
all in one length class, `binSize` with one sample, a plus group that
`lfqModify` does not find again (mid-lengths of more than 15 digits), landings of another
length, and no `a` and `b`. Not covered, because Rust cannot express them: `natMort = NULL`, a
`boot` of another class or without a column, `param` without `midLengths`, and data already
raised (`param$raising`).

## Outputs

`output/<family>/<case>/` holds the family's files below, and in every family:

| File | Content |
| --- | --- |
| `error.txt` | Instead of the results, R's message when the function stops |
| `warnings.txt` | Only when R warns |

`output/restructure/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | The data passed to R, in the wide layout (`NA` kept). The Rust test reads it, so both sides start from the same numbers |
| `rcounts.csv` | `lfq$rcounts`, the restructured scores |
| `peaks_mat.csv` | `lfq$peaks_mat`, the numbered peaks |
| `summary.csv` | `ASP`, `MA`, `addl_sqrt` |

`output/vbgf/<case>/`:

| File | Content |
| --- | --- |
| `param.csv` | The `param` list passed to `VBGF`, as `name,value` rows. The Rust test reads it |
| `t.csv` | The ages passed to `VBGF` (column `t`). The Rust test reads them |
| `Lt.csv` | The lengths at age (column `Lt`) |

`output/date2yeardec/<case>/`:

| File | Content |
| --- | --- |
| `yeardec.csv` | The dates (`YYYY-MM-DD`) and their decimal years (`date,yeardec`) |

`output/mempirical/<case>/`:

| File | Content |
| --- | --- |
| `method.csv` | The methods passed to `M_empirical` (column `method`). The Rust test reads them |
| `inputs.csv` | The scalar inputs passed, as `name,value` rows, and `schooling`. The Rust test reads them |
| `Bl.csv` | The body lengths passed (column `Bl`), if any. The Rust test reads them |
| `M.csv` | The matrix of estimates: its row names and values (`name,M`); `NA` for R's NA row names |
| `Ml.csv` | Instead of `M.csv` when R returns Gislason's data frame: `Bl,Ml` |

`output/rrandom/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | The arguments R used, as `name,value` rows (a vector repeats its name). The Rust test reads them |
| `state.csv` | `.Random.seed[-1]` after the call: the position, then the 624 words (column `state`) |
| `values.csv` | The draws of `runif`, the sample, or the GA's selected rows (column `value`) |
| `parents.csv` | `ga_crossover`, `ga_mutation`: the population they start from, a row per individual. The Rust test reads it |
| `population.csv`, `children.csv`, `mutants.csv` | The GA operators' results, a row per individual |
| `result.csv`, `summary_max.csv`, `fitness.csv`, `solution.csv`, `population.csv` | A `ga()` run: `iter` and `fitnessValue`, the best fitness of each generation, the final fitness, the solutions and the final population |

`output/fitcurves/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | The data passed to `lfqRestructure`, in the wide layout. The Rust test reads it and restructures it itself |
| `par.csv` | The parameter sets, one per row (`Linf,K,t_anchor,C,ts`; an empty cell was left out of `par`). The Rust test reads them |
| `scores.csv` | Per set: `agemax`, `ncohort`, the number of curve points, `ESP`, `fASP`, `fESP`, and the cells hit (`hit`, `lfqFitCurves`'s internal vector after flagging out, read by a trace on exit: `cell:count`, 1-based, column-major) |
| `Lt.csv` | For a case with one set: the curve points, `lfq$Lt` (`t,Lt,ct,rel_age`) |

`output/lfqcreate/<case>/`:

| File | Content |
| --- | --- |
| `measurements.csv` | The measurements passed to R, in the long layout (`NA` kept). The Rust test reads them |
| `options.csv` | The other arguments, R's defaults included, as `name,value` rows (`plus_group` is `FALSE` or the mid-length). The Rust test reads them |
| `catch.csv` | The result: `midLengths`, `dates` and `catch` in the wide layout |

`output/elefan_ga/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | The data passed to `ELEFAN_GA`, in the wide layout. The Rust test reads it |
| `args.csv` | The arguments passed (`name,value`): `low_<par>` and `up_<par>` for the entries of `low_par` and `up_par`, then the others given. The Rust test reads them |
| `bounds.csv` | The bounds `ga()` searched (`name,lower,upper`) |
| `par.csv` | `output$par` (`name,value`): `Linf`, `K`, `t_anchor`, `C` and `ts` if seasonalised, `phiL` |
| `result.csv` | `Rn_max`, `ncohort`, `agemax`, and `ga()`'s generations (`iter`) |
| `summary.csv` | The best and mean fitness of each generation (`fit@summary`: `max,mean`) |
| `solution.csv`, `population.csv`, `fitness.csv` | `fit@solution` (a row per solution), the last generation's population (a row per individual) and fitness |
| `state.csv` | `.Random.seed[-1]` after the call |

`output/optimise/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | `lower`, `upper`, `tol` and `maximum` (`name,value`). The Rust test reads them |
| `evals.csv` | Every point `optimize()` evaluated, in order (column `x`); the last is its extra call for `objective` |
| `result.csv` | `minimum` (or `maximum`) and `objective` (`name,value`) |

`output/ascharacter/<case>/`:

| File | Content |
| --- | --- |
| `values.csv` | `x`, `as.character(x)` and `as.numeric(as.character(x))` (`x,chr,num`) |

`output/elefan/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | The data passed to `ELEFAN`, in the wide layout. The Rust test reads it |
| `args.csv` | The arguments given, evaluated (`name,value`; a vector repeats its name; dates `YYYY-MM-DD`). The Rust test reads them |
| `evals.csv` | Every call of `lfqFitCurves`, read by a trace on exit (`Linf,K,t_anchor,agemax,ESP`): each evaluation of the score, cell by cell, then the final fit with the estimates. The traced run must give the same results as the plain one |
| `score_mat.csv` | `score_mat`, a row per `K`, with R's row and column names (`K`, then the `Linf` names) |
| `result.csv` | `par` (`Linf`, `K`, `t_anchor`, `C`, `ts`, `phiL`), `Rn_max`, `fESP`, `ncohort`, `agemax` and `ASP` (`name,value`) |

`output/lfqmodify/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | The data passed to `lfqModify`, in the wide layout (`NA` kept). The Rust test reads it |
| `options.csv` | The other arguments, R's defaults included, as `name,value` rows (`NA` for R's `NA`; `plus_group` is `FALSE` or the mid-length; `years` repeats its name). The Rust test reads them |
| `catch.csv` | The result: `midLengths`, `dates` and `catch` in the wide layout; a vector catch as one column (one sample) or one row (one length class) |
| `shape.txt` | Instead of `catch.csv`, when R returns no samples or no length classes, or a catch that fits neither: its number of counts, mid-lengths and dates |

`output/ageatlength/<case>/`:

| File | Content |
| --- | --- |
| `param.csv` | The `param` list passed to `VBGF`, as `name,value` rows. The Rust test reads it |
| `L.csv` | The lengths passed (column `L`). The Rust test reads them |
| `t.csv` | The ages at length (column `t`) |

`output/catchcurve/<case>/`:

| File | Content |
| --- | --- |
| `midlengths.csv` | The mid-lengths (column `length`). The Rust test reads them |
| `ages.csv` | Instead of `midlengths.csv`, for age data: column `age` for numeric ages (at full precision), or `label` for ages as text, as given (`7+`). The Rust test reads them |
| `catch.csv` | The catch: a column `catch` for a vector, `catch1`, `catch2`, ... for a matrix, `frame1`, `frame2`, ... for a data frame. The Rust test reads it |
| `param.csv` | The growth parameters `catchCurve` takes from length data (`Linf`, `K`, `t0`, `C`, `ts`; `NA` when missing; none for age data), and `M` if the data has a single one, as `name,value` rows. The Rust test reads them |
| `options.csv` | The other arguments, as `name,value` rows (`catch_columns` and a `reg_int` pair space-separated, lines separated by `;`). The Rust test reads them |
| `points.csv` | The points of the catch curve (`x,y`: `t_midL` and `lnC_dt`, or `ln_Linf_L` and `lnC`; for ages `tplusdt_2` or `classes.num`, and `lnC_dt` or `lnC`) |
| `lines.csv` | Per regression line: its first and last point, `summary.lm`'s `coefficients[1]`, `[2]` and `[4]`, `r.squared`, the residual degrees of freedom, `Z`, `se`, the confidence interval and `FM` |
| `ogive.csv` | With `calc_ogive`: `intercept`, `T1`, `T2`, `t50`, `t75`, `t95` and, for length data, `L50`, `L75`, `L95` (`name,value,r_name`; read by position, with the name R's result gives each, which the Rust test checks: up to TropFishR 15cf896 `catchCurve` renamed some) |
| `sobs.csv`, `sest.csv` | With `calc_ogive`: `Sobs` and `ln_1_S_1`; `Sest` |

`output/gensa/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | `fn`, `par`, `lower`, `upper` and the controls given (`name,value`; a vector repeats its name). The Rust test reads them |
| `trace.csv` | Every evaluation of `fn`, in order: the point (`x1`, `x2`, ...) and the value (`f`) |
| `result.csv` | GenSA's `value` and `counts` |
| `par.csv` | GenSA's `par` |

`output/elefansa/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | The data passed to `ELEFAN_SA`, in the wide layout. The Rust test reads it |
| `options.csv` | The other arguments (`name,value`; an empty value was not passed). The Rust test reads them |
| `par.csv` | `init_par`, `low_par` and `up_par` as passed (`which,Linf,K,t_anchor,C,ts`; an empty cell is not in the list). A list not passed, or passed as `NULL`, has no row: the case's `init_par` column says which |
| `runs.csv` | A row per run: the start's seed (empty for one run), the starting values `ELEFAN_SA` used, `par` (`Linf`, `K`, `t_anchor`, `C`, `ts`; empty when not fitted), `phiL`, `Rn_max`, `ncohort`, `agemax` and the number of evaluations of the score |
| `trace.csv` | For a case of one run: every evaluation of the score in order (`Linf,K,t_anchor,C,ts,fESP`), which is `ELEFAN_SA`'s `scoreTrace` |

`output/lfqresample/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | The data passed to `lfqResample`, in the wide layout (`NA` kept). The Rust test reads it |
| `options.csv` | `seed`, `sampSize` (`NA` for R's default) and the boot seeds (`boot_seed`, repeated), as `name,value` rows. The Rust test reads them |
| `catch.csv` | The resampled data, in the wide layout; `catch_<I>.csv`, one per boot seed |
| `state.csv` | `.Random.seed[-1]` after the call |

`output/elefan_ga_boot/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | The data passed to `ELEFAN_GA_boot`, in the wide layout. The Rust test reads it |
| `args.csv` | The arguments passed (`name,value`), as for `elefan_ga`, with `nresamp`, `bin_size` and `parallel`. The Rust test reads them |
| `resamples.csv` | A row per resample, as `fitOne` returns it (unrounded): `x`, `Linf`, `K`, `t_anchor`, (`C`, `ts`,) `phiL`, `agemax`, `seed`, `Rn_max` |
| `resample_<x>.csv` | Resample `x`'s data, `lfqResample`'s result, in the wide layout (`parallel = FALSE`) |
| `fits.csv` | Per resample: `ga()`'s generations, the number of solutions, and `ELEFAN_GA`'s `ncohort` (`parallel = FALSE`) |
| `state.csv` | Per resample: `.Random.seed[-1]` after its `ELEFAN_GA` (`x,state`; `parallel = FALSE`) |
| `boot.csv` | The rest of `ELEFAN_GA_boot`'s result (`what,name,value`): the rounded `Rn_max`, `maxDen`, `median`, `CI` and `multiCI`, compared with `ElefanGaBoot::summary` |

`output/bootsummary/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | The rows of `res`: `Linf`, `K`, `t_anchor`, (`C`, `ts`,) `phiL`, `agemax`, `seed`, `Rn_max`. The Rust test reads them |
| `args.csv` | `CI` and `agemax`, when given (`name,value`). The Rust test reads them |
| `boot.csv` | `bootSummary`'s result besides `bootRaw` and `seed`, as for `elefan_ga_boot` |
| `unwrapped.csv` | The estimates the density is of: `unwrapTimes()` of the parameters (`t_anchor` and `ts` unwrapped) |
| `kde.csv` | When `bootKde` succeeds: the bandwidth matrix (`H`, by column) and the density at each resample (`estimate`), as `what,index,value` rows |

`output/catchcurve_boot/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | The data passed as `param`, in the wide layout. The Rust test reads it |
| `boot.csv` | The columns of `boot$bootRaw` `catchCurve_boot` reads, a row per resample: `x`, `seed`, `Linf`, `K`, `C` and `ts` (`NA` unless `bootRaw` has both), `M` (the `natMort` column). The Rust test reads it |
| `options.csv` | The other arguments (`name,value`; `reg_int` and `agerange` as `a b`, `yearSel` repeated, an empty value R's default), and `seasonal` (whether `bootRaw` has `C` and `ts`). The Rust test reads them |
| `resamples.csv` | A row per resample: `x`, `Z`, `FM`, `L50`, `L75`, `intercept` (`misc$intsCC`), `knifeEdge`, `skip` (the reason, read by a `trace()` on exit of `catchCurve_boot`) and `from`, `to`: the points of the regression (`ccAutoRegInt`'s result by a `trace()`, or `reg_int`), 1-based |
| `datcc.csv` | `misc$datcc`: the points of each resample's regression (`x,i,px,py`) |
| `summary.csv` | `what,name,value`: `maxDen`, `median`, `CI_lo` and `CI_up` of `Z`, `FM`, `L50` and `L75`; `regint` (`lo`, `up`); `noOgive` |

`output/bootunisummary/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | `x`, the vector, non-finite values kept. The Rust test reads it |
| `args.csv` | `CI`, when given (`name,value`). The Rust test reads it |
| `summary.csv` | `what,value`: `maxDen`, `median`, `CI_lo`, `CI_up` |
| `kde.csv` | When `ks::kde()` of the finite values succeeds (they are not all the same): the bandwidth (`h`), the grid (`eval.points`) and the density on it (`estimate`), as `what,index,value` rows |
| `kde_error.txt` | Instead of `kde.csv`, when `kde` stops: its message |

`output/selectogive/<case>/`:

| File | Content |
| --- | --- |
| `s_list.csv` | The parameter list passed (`name,value`; a vector's values separated by blanks, `selecType` as text; an element missing from the list has no row). The Rust test reads it |
| `Lt.csv` | The lengths passed. The Rust test reads them |
| `Lc.csv` | The `Lc` argument, when the case gives one. The Rust test reads it |
| `sel.csv` | The selection of each length |

`output/zbevertonholt/<case>/`:

| File | Content |
| --- | --- |
| `midlengths.csv` or `ages.csv` | The classes, as in `catchcurve` (`ages.csv`: `age`, numeric, or `label`, text; R's `age`, else `midAge`). The Rust test reads them |
| `catch.csv` | The catch, as in `catchcurve`. The Rust test reads it |
| `param.csv` | `Linf` and `K` (length data), `Lprime_tprime` and `catch_columns` (`name,value`; the columns separated by blanks, `NA` for R's default, empty for `numeric(0)`). The Rust test reads it |
| `result.csv` | `Lmean`, `Lprime` and `Z` (or `tmean`, `tprime` and `Z`) as `name,value` |

`output/zcpue/<case>/`:

| File | Content |
| --- | --- |
| `cohort.csv` | The cohort labels, as `paste()` writes them. The Rust test reads them |
| `ages.csv` | The ages: `age`, numeric, or `label`, text as `as.character()` writes it (`5+`). The Rust test reads them |
| `cpue.csv` | The CPUE. The Rust test reads them |
| `param.csv` | `method` (R's default `standard` for an empty cell) and `omit_age1` (`TRUE` or `FALSE`) as `name,value`. The Rust test reads it |
| `Z_mat.csv` | Method `standard`: the data frame `Z_mat`, with R's column names as the header |
| `columns.csv` | Method `standard`: each column of `Z_mat` (`name`) and its `kind`: `Z` (a label of `paste(cohort[-1])`, so a column of Z) or `label` (the cohort column) |
| `result.csv` | Methods `Heincke` and `RobsonChapman`: `Z` as `name,value` |
| `null.txt` | When `Z_CPUE` returns `NULL` (a method `switch()` does not know) |

`output/mstochthen/<case>/`:

| File | Content |
| --- | --- |
| `coef.csv` | `mstochthen_then_boot` only: `thenBoot$coef`, the 2000 coefficient sets (`a,b,c`), in R's order. `crates/parrotfish-core/data/then_boot/` holds a copy, which the Rust test checks |
| `logres.csv` | `mstochthen_then_boot` only: `thenBoot$logres`, the 218 residuals; copied as `coef.csv` |
| `info.csv` | `mstochthen_then_boot` only: `thenBoot$coefFull` (`coefFull_a`, `_b`, `_c`) and `nobs`, as `name,value` |
| `reference.txt` | `mstochthen_then_boot` only: `thenBoot$reference` |
| `bootraw.csv` | `boot$bootRaw`: its columns, with R's names as the header. The Rust test reads it |
| `seed.csv` | `boot$seed` (`seed`; no rows for `NULL`). The Rust test reads it |
| `args.csv` | `resid`, `seed` (empty for R's default `NULL`) and `CI`, as `name,value`. The Rust test reads it |
| `resamples.csv` | A row per resample: `x`, `seed` (`set.seed`'s), `row` (of `thenBoot$coef`) and `res` (of `thenBoot$logres`, `NA` without `resid`), drawn again from the seed and checked to give R's value, and `M_Then` |
| `summary.csv` | `maxDen`, `median`, `CI_lo` and `CI_up` of `M_Then`, as `what,value` |

`output/powellwetherall/<case>/`:

| File | Content |
| --- | --- |
| `midlengths.csv` | The mid-lengths. The Rust test reads them |
| `catch.csv` | The catch, as in `catchcurve`. The Rust test reads it |
| `param.csv` | `catch_columns` and `reg_int` (`name,value`; numbers separated by blanks, `NA` for R's default, empty for `numeric(0)`). The Rust test reads it |
| `points.csv` | `Lprime` and `Lmean_Lprime`, a row per length class |
| `result.csv` | `Linf_est`, `se_Linf`, `confidenceInt_Linf_lo` and `_up`, `ZK`, `se_ZK`, `confidenceInt_ZK_lo` and `_up` as `name,value` |

`output/vpa/<case>/`:

| File | Content |
| --- | --- |
| `ages.csv` or `midlengths.csv` | The ages (`age` for numbers, `label` for text such as `7+`) or the mid-lengths. The Rust test reads them |
| `catch.csv` | The catch: `catch` for a vector, `catch1, ...` for a matrix, `frame1, ...` for a data frame. The Rust test reads it |
| `param.csv` | The parameters as `VPA` reads them (from `par`, else the data): `M` (a vector repeats its name), `a` (before `LW_unit`; `NA` for a value that is not a number, such as the ages `res$a` matches), `b`, `Linf`, `K`; a missing one has no row. The Rust test reads them |
| `options.csv` | The other arguments (`name,value`; `NA` when not given, `catch_columns` as `a b`). The Rust test reads them |
| `messages.txt` | What `VPA` prints (`writeLines`), when it prints |
| `results.csv` | `output,i,value`: `classes.num`, `catch.cohort` (age data), `catch_numbers` (for age data `plot_mat`'s `catch` row), `FM_calc`, `Z`, `survivors_L1`, `survivors_L2`, `annualMeanNr`, `natLoss`, and for length data `meanBodyWeight`, `meanBiomassTon`, `yieldTon` (the script checks `plot_mat` holds these) |
| `landings.csv`, `sampleweight.csv`, `dates.csv`, `raise.csv` | With landings only: the landings and `sampleWeight` (when given) as in `lfqraise`, the dates (`param$dates`, when the data has them) and `raiseBy` (`name,value`). The Rust test reads them |
| `raising.csv` | With landings only: `res$raising`, as in `lfqraise` |

`output/lfqraise/<case>/`:

| File | Content |
| --- | --- |
| `midlengths.csv`, `dates.csv` | The mid-lengths, and the dates (`date`, `YYYY-MM-DD`) when the data has them, of any length. The Rust test reads them |
| `catch.csv` | The catch, as in `vpa`. The Rust test reads it |
| `landings.csv`, `sampleweight.csv` | The landings, and `sampleWeight` when given: a column `value`, or `name,value` for a named vector. The Rust test reads them |
| `lw.csv` | `a` and `b` as `lfqRaise` takes them (the argument, else `lfq$par`'s, else `lfq`'s; before `LW_unit`; `name,value`, no row for `NULL`). The Rust test reads them |
| `options.csv` | `by` and `LW_unit` (`name,value`). The Rust test reads them |
| `raised.csv` | The raised catch, as `catch.csv` (`catch` for a vector, `catch1, ...` for a matrix) |
| `raising.csv` | `lfq$raising`: `sample` (or `year`), `landings`, `sampleWeight`, `estimated` (`TRUE`/`FALSE`), `factor` |

`output/predictmod_ypr/<case>/`:

| File | Content |
| --- | --- |
| `param.csv` | The elements of `param` the ypr model reads (`name,value`; a vector's values separated by blanks; an element missing from the list has no row). The Rust test reads it |
| `args.csv` | The other arguments given (`name,value`; `FM_change`, `E_change`, `Lc_change`, `tc_change`, `curr.E`, `curr.Lc`, `Lmin`, `Lincr`, `LW_unit`, `FM_relative`; vectors separated by blanks), and `s_list_length`, the length of `s_list` when given. The Rust test reads it |
| `s_list.csv` | `s_list`, when given, as in `selectogive`. The Rust test reads it |
| `FM_change.csv`, `Lc.csv`, `tc.csv` | The result's `FM_change`, `Lc` and `tc`: `predict_mod`'s own, the last element of each name (the result also has `param`'s `Lc` and `tc`, first) |
| `runs.csv` | `list_Lc_runs`: the run (1-based), then the data frame's columns (`FM`, `E`, `Ty`, `Ly`, `Wy`, `Y_R.rel`, `B_R.rel`, `Y_R`, `B_R`, `B_R.percent`, as R has them) |
| `df_Es.csv` | `df_Es`: `Lc` or `tc` (or both), then `F01`, `Fmax`, `F05`, `E01`, `Emax`, `E05`, as R has them |
| `currents.csv` | The `currents` data frame, when R returns one |

`output/smoothspline/<case>/`:

| File | Content |
| --- | --- |
| `x.csv`, `y.csv` | The `x` and `y` of the fit, as `xy.coords()` makes them: for `y = NULL`, the index 1, 2, ... and the `x` given. The Rust test reads them |
| `args.csv` | `spar` (`name,value`). The Rust test reads it |
| `fit.csv` | Per unique `x`: `x`, `y` (the fitted value), `w`, `yin` and `lev` |
| `scalars.csv` | `n`, `tol`, `df`, `lambda`, `ratio`, `spar`, `cv.crit`, `pen.crit`, `crit`, the fit's `nk`, `min` and `range`, and `errorI` (`iparms[["errorI"]]`: `NA` unless LINPACK's `dpbfa` failed) (`name,value`) |
| `knot.csv`, `coef.csv` | The fit's knots and B-spline coefficients (`fit$fit$knot`, `fit$fit$coef`) |
| `newx.csv` | The points predicted at. The Rust test reads them |
| `predict.csv` | `x`, then `predict(fit, x, deriv = 0)$y` to `deriv = 4` as `d0` to `d4` |
| `predict_error.txt` | R's message, instead of `predict.csv`, when `predict()` stops |

A case where `smooth.spline` stops has `x.csv`, `y.csv`, `args.csv` and `error.txt` only.

`output/stocksim/<case>/`:

| File | Content |
| --- | --- |
| `ages.csv` or `midlengths.csv` | `param$age` (column `age`, or `label` for text) or `param$midLengths` (column `length`). The Rust test reads it |
| `param.csv`, `par.csv` | The elements of `param`, and of `param$par` when there is one, that `stock_sim` and `predict_mod` read (`name,value`, a vector's values separated by spaces). The Rust test reads them |
| `args.csv` | `age_unit`, `stock_size_1` and `plus_group` (R's row index), those the case gives (`name,value`). The Rust test reads it |
| `shape.csv` | Which of `dt`, `N`, `dead`, `C`, `Y`, `B`, `SSB` and `V` the result has, and the length of each (`name,length`) |
| `results.csv` | Their values (`output,i,value`, `i` from 1): `stock_sim`'s own, the last element of each name |
| `totals.csv` | The `totals` data frame (`name,value`) |

`output/predictmod_tb_grid/<case>/`:

| File | Content |
| --- | --- |
| `ages.csv` or `midlengths.csv`, `param.csv`, `par.csv` | `param`, as for `stocksim`. The Rust test reads them |
| `args.csv` | The arguments the case gives (`name,value`), and `s_list_length`, the number of elements of `s_list`. The Rust test reads it |
| `s_list.csv` | The elements of `s_list` (`name,value`), as for `selectogive` |
| `FM_change.csv`, `E_change.csv`, `Lt.csv`, `sel.csv` | The result's vectors of those names: `predict_mod`'s own, the last element of each name |
| `Lc_change.csv`, `tc_change.csv` | The result's, when it is not `NULL` |
| `mat_C.csv`, `mat_Y.csv`, `mat_V.csv`, `mat_B.csv`, `mat_SSB.csv`, `mat_SPR.csv` | `mat_FM_Lc_com.C` and the others: a row per `FM_change`, a column per `Lc` (header `lc1`, `lc2`, ...) |
| `df_Es.csv` | `df_Es`: `Lc`, `tc`, `F01`, `Fmax`, `F05`, `E01`, `Emax`, `E05` |
| `currents.csv` | The `currents` data frame, when R returns one |

`output/predictmod_tb_fm/<case>/`:

| File | Content |
| --- | --- |
| `ages.csv` or `midlengths.csv`, `param.csv`, `par.csv` | `param`, as for `stocksim`. The Rust test reads them |
| `args.csv` | The arguments the case gives (`name,value`), and `s_list_length`, the number of elements of `s_list`. The Rust test reads it |
| `s_list.csv` | The elements of `s_list` (`name,value`), as for `selectogive` |
| `totals.csv` | The per-`FM_change` columns: `totC`, `totY`, `totV`, `meanB`, (for length data, `meanSSB` and `SPR`,) `FM_change` and `E_change` |
| `df_Es.csv` | `df_Es`: optional `Lc` and `tc`, then `F01`, `Fmax`, `F05`, `F04`, `E01`, `Emax`, `E05`, `E04`, `YPR_F*`, `BPR_F*`, `SPR_F*` (`try-error` where R keeps a character error object in `SPR_F*`) |
| `currents.csv` | The `currents` data frame, when R returns one |

A case where `stock_sim` or `predict_mod` stops has its inputs and `error.txt` only.

`output/vpa_boot/<case>/`:

| File | Content |
| --- | --- |
| `input.csv` | The data passed as `param`, in the wide layout. The Rust test reads it |
| `boot.csv` | The columns of `boot$bootRaw` `VPA_boot` reads, a row per resample: `x`, `seed`, `Linf`, `K`, `M` (the `natMort` column) and `FM`. The Rust test reads it |
| `options.csv` | The other arguments (`name,value`): `natMort` (the column's name), `a` and `b` as `VPA_boot` reads them (`param$par`'s, else `param`'s; no row when `NULL`), `catch_unit`, `catch_corFac` (its values separated by blanks), `LW_unit`, `analysis_type`, `algorithm`, `yearSel` (repeated), `yearCombine`, `binSize`, `CI`; an empty value is R's default `NA`. The Rust test reads them |
| `landings.csv`, `sampleweight.csv`, `raise.csv` | With `landings` only: the landings and the sample weights, as for `lfqraise`, and `raiseBy` (`name,value`). The Rust test reads them |
| `resamples.csv` | A row per resample: `x`, `N`, `B`, `plus_group` (what `VPA_boot` passed to `VPA`, by a `trace()`; `NA` when the resample was skipped before) and `skip` (the reason, by a `trace()` on exit of `VPA_boot`; `NA` if not skipped) |
| `fmvec.csv` | `misc$FMvecVPA`: each resample's mid-lengths and fishing mortality at length (`x,i,midLength,FM`) |
| `summary.csv` | `what,name,value`: `maxDen`, `median`, `CI_lo` and `CI_up` of `N` and `B` |
| `messages.txt` | What `VPA` prints for the resamples, when it prints (no case does) |

### prodmod

Each case calls `prod_mod(data, plot = FALSE)`.

| Column | Meaning |
| --- | --- |
| `source` | An R expression of `data`: a data set (`trawl_fishery_Java`), a data frame or a list of `year`, `Y`, and `f` or `CPUE` or both |

Cases cover the example and `test-selectivity.R`'s two tests (the same call on
`trawl_fishery_Java`), the data as a list, CPUE only, `f` and `CPUE` both given, a small data
set, NA yield, effort and CPUE, zero and infinite effort, zero and negative CPUE, two years,
one year, every effort alike, every yield NA, neither `f` nor `CPUE`, and fewer efforts than
yields (Rust rejects).

| File | Content |
| --- | --- |
| `input.csv` | The data passed (`name,value`; a column repeats its name, in the order `year`, `Y`, `f`, `CPUE`; a column the data lack has no row). The Rust test reads it |
| `vectors.csv` | `year`, `Y`, `f`, `CPUE` and `ln_CPUE` of the result, a row per year |
| `result.csv` | `name,value`: `Schaefer_a`, `Schaefer_b`, `Fox_a`, `Fox_b` (`Schaefer_lm` and `Fox_lm`), `Schaefer_MSY`, `Schaefer_fMSY`, `Schaefer_Bv`, `Fox_MSY`, `Fox_fMSY`, `Fox_Bv` |

### select

Each case calls `select(param, plot = FALSE)`.

| Column | Meaning |
| --- | --- |
| `source` | An R expression of `param`: a data set (`tilapia`, `bream`), one changed with `within()`, or a list of `midLengths`, `type`, `CatchPerNet_mat` and `meshSizes` |

Cases cover the examples and `test-selectivity.R`'s two tests (`tilapia`, gillnet; `bream`,
trawl), zero, NA and negative catches, the nets swapped (a negative `s2`), plus-group labels and
a `+` alone, a third net, one mesh size, one log ratio left, one length class, trawl data with
no retention of 1, several, a retention of 0, a class with no fish, lengths out of order and a
retention falling with length, and R's stops (no `midLengths` or none at all, no `type`, an
unknown `type`, one column, fewer rows than classes, no log ratio left, an infinite length),
and the inputs Rust rejects (an empty label, no `meshSizes`).

### recruitment

Each case calls `recruitment(param, tsample, catch_column, plot = FALSE)`.

| Column | Meaning |
| --- | --- |
| `source` | An R expression of `param`: `rec_dat()` (the first example's list), `rec_syn4()` (`synLFQ4` with the second example's `Linf`, `K` and `t0`), one changed with `within()`, or a list |
| `tsample` | An R expression of `tsample`; `rec_yday(lfq)` is the example's day of the year / 365 of the sampling dates |
| `catch_column` | An R expression of `catch_column`; empty for R's default `NA` |

Cases cover both examples (a catch vector; `synLFQ4`'s matrix of 25 samples), no `t0` (no
`months_abb`), the seasonal and generalised VBGF (`C`, `ts`, `D`, `D = 2`), the parameters as
vectors (`ifelse()` takes the first element), one catch column, a `tsample` recycled over the
length classes of one set, a matrix of one column, a data frame, more sampling times than sets,
lengths at and above `Linf`, a month 13 (`sin(2*pi)` is not 0) and every length in it, zero and NA catches, plus-group
labels, several lengths summed in one month in long double, a catch recycling the classes, and
R's stops (no month in a set: every length above `Linf`, too few sampling times, `tsample` NA;
`catch_column` of two columns, of a vector and beyond the matrix; fewer catches than classes; no
`Linf`).

| File | Content |
| --- | --- |
| `param.csv` | `Linf`, `K`, `t0`, `D`, `C` and `ts` as `param` has them (`name,value`; several values separated by blanks); no row for one it lacks. The Rust test reads it |
| `midlengths.csv` | `param$midLengths`: a column `length` of numbers, or `label` of text. The Rust test reads it |
| `catch.csv` | `param$catch`: `catch` (a vector), `catch1`, ... (a matrix) or `frame1`, ... (a data frame), a row per class. The Rust test reads it |
| `tsample.csv` | `tsample`, a column `value`. The Rust test reads it |
| `args.csv` | `catch_column` (`name,value`; values separated by blanks); no row for R's `NA`. The Rust test reads it |
| `shape.csv` | `vectors` (`TRUE` when `ti`, `tS_frac`, `cor_months` and `all_recruits` are vectors: one set) and `months_abb` (`TRUE` when the result has it) |
| `ti.csv`, `ts_frac.csv`, `cor_months.csv` | `ti`, `tS_frac` and `cor_months`: `set1`, `set2`, ..., a row per catch |
| `months.csv` | A row per month: `month`, `months_abb` (when given), `all1`, `all2`, ... (`all_recruits` of each set), `mean_recruits` and `per_recruits` |

| File | Content |
| --- | --- |
| `midlengths.csv` | `param$midLengths`: a column `length` of numbers, or `label` of text (as `as.character()` writes it); no file when `NULL`. The Rust test reads it |
| `catch.csv` | `param$CatchPerNet_mat`: `catch1`, `catch2`, ..., a row per length class. The Rust test reads it |
| `param.csv` | `type` and `meshSizes` (separated by blanks) (`name,value`); no row when `NULL`. The Rust test reads it |
| `vectors.csv` | Gillnet: `classes.num`, `SNet1`, `SNet2`, `lnNet2_Net1`; trawl: `classes.num`, `SLobs`, `SLest`, `lnSL`; a row per length class |
| `result.csv` | `name,value`: `lm_a` and `lm_b` (`coef(linear_mod)`), then `LmNet1`, `LmNet2`, `SF`, `stand.dev` (gillnet) or `S1`, `S2`, `L25`, `L50`, `L75`, `SF` (trawl) |
| `lengths.csv` | Instead of the two, when the results are not one value per class and one per scalar (no `meshSizes`): the length of each (`name,length`) |

Numbers are written with `%.17g`, which round-trips every double exactly; missing values as `NA`,
computed NaN as `NaN`, infinities as `Inf` and `-Inf`. The wide layout is a header of `length` and
the sampling dates (`YYYY-MM-DD`), then one row per length class: its mid-length and one value per
date.

The outputs are committed so the tests run without Docker. Never edit them by hand, and only
commit a rerun when the R outputs are meant to change (new cases, a new pinned commit), never to
make a failing test pass.

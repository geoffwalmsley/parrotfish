# parrotfish technical notes

parrotfish ports the length-based stock assessment methods of the R package
[TropFishR](https://github.com/tokami/TropFishR) to Rust (`parrotfish-core`), with Python
(`parrotfish-py`) and WebAssembly (`parrotfish-wasm`) bindings, starting with ELEFAN. TropFishR's
R source at the commit in `reference/TROPFISHR_COMMIT` is the specification. This file describes
the code as it is, how it is tested against R, and every difference between the Rust and R
results or behaviour.

## Status

| TropFishR | Rust | Status | Parity with R |
| --- | --- | --- | --- |
| `lfqRestructure` | `parrotfish_core::elefan::lfq_restructure` | Ported | 18/18 reference cases; every score bit-identical to R |
| `VBGF` | `parrotfish_core::growth::length_at_age` | Ported: length at age (not weight, `L0`, `na.rm`) | 26/26 reference cases; every length bit-identical to R (x86_64 Linux, aarch64 macOS, wasm32) |
| `VBGF(param, L = L)` | `parrotfish_core::growth::age_at_length` | Ported: age at length, with the lookup table for `C != 0` or `D != 1` | 27/27 reference cases; every age bit-identical to R (x86_64 Linux, aarch64 macOS, wasm32) |
| `date2yeardec` (for `Date`) | `parrotfish_core::date_to_year_decimal` | Ported | 6/6 reference cases (1981 dates); every value bit-identical to R |
| `M_empirical` (without `boot`) | `parrotfish_core::mortality::m_empirical` | Ported: every method | 33/33 reference cases; every estimate bit-identical to R |
| `Z_BevertonHolt` | `parrotfish_core::mortality::z_beverton_holt`, `z_beverton_holt_age` | Ported: length and age data, `catch_columns` | 39/39 reference cases (87 values); every value bit-identical to R (x86_64 Linux, aarch64 macOS, wasm32) |
| `Z_CPUE` | `parrotfish_core::mortality::z_cpue` | Ported (#151): the standard method (`Z_mat`), Heincke's and Robson and Chapman's, `omit_age1` (#155: Python `parrotfish.mortality.z_cpue`, JavaScript `zCpue`) | 44/44 reference cases (247 values); every value bit-identical to R (aarch64 macOS; x86_64 Linux in CI) |
| `MstochThen`, with `checkBoot`, `bootAddPars` and `bootUniSummary`; TropFishR's internal data `thenBoot` | `parrotfish_core::mortality::m_stoch_then`, `then_boot`; `parrotfish_core::boot::check_boot` | Ported (#153): `resid`, `seed`, `CI`, each resample's `M_Then` and its `maxDen`, median and `CI`; `thenBoot` embedded from R's output, as doubles (#166; #155: Python `parrotfish.mortality.m_stoch_then`, JavaScript `mStochThen`) | 20/20 reference cases (7345 values, 6218 of them the embedded `thenBoot`); every value bit-identical to R (aarch64 macOS; x86_64 Linux in CI) |
| `powell_wetherall` | `parrotfish_core::mortality::powell_wetherall` | Ported with `reg_int` and `catch_columns` (not the interactive `identify()` choice, nor the plot) | 38/38 reference cases (1038 values); every value bit-identical to R (x86_64 Linux, aarch64 macOS, wasm32) |
| R's generator: `set.seed`, `runif`, `rnorm`'s draws, `sample`; Rcpp's `sample` | `parrotfish_core::rrandom::RRng` | Ported (Mersenne-Twister, Inversion, Rejection) | 51/51 reference cases, with GA's operators and four whole `GA::ga()` runs (through `parrotfish_core::ga`); every value and generator state bit-identical to R |
| `lfq` object | `parrotfish_core::LfqData` | Ported (`midLengths`, `dates`, `catch`) | Read from each case's `input.csv` |
| `lfqCreate` | `parrotfish_core::lfq::lfq_create` | Ported, with `plus_group = c(TRUE, <mid-length>)` (not the interactive plus group, `species`, `stock`, `comment`, `plot`) | 37/37 reference cases (47914 values); every mid-length, date and count bit-identical to R |
| `lfqModify` | `parrotfish_core::lfq::lfq_modify` | Ported: `bin_size`, `aggregate`, a numeric `plus_group`, `minDate`, `maxDate`, `years`, `Lmin`, `Lmax` (not `par`, `vectorise_catch`, `lfq2`, the interactive and `"Linf"` plus groups) | 73/73 reference cases (13200 values); every mid-length, date and count bit-identical to R |
| `catchCurve` | `parrotfish_core::mortality::catch_curve`, `catch_curve_age` | Ported: the length-converted and cumulative catch curves, `reg_int`, `reg_num`, `auto`, `catch_columns`, `binSize` (`rebinCatch`), the selection ogive and its warning, `FM`; the age-based, cumulative and constant-parameter-system catch curves of age data (#51), with the selection ogive (#81); `boot` below (not `identify()`, the plot) | 85/85 reference cases (4977 values); every value bit-identical to R (x86_64 Linux, aarch64 macOS, wasm32) |
| `lm(y ~ x)`, `summary.lm` (R's stats) | `parrotfish_core::rstats::lm_line` | Ported for a straight line: LINPACK's QR with R's pivoting, the reference BLAS | Through `catchCurve`'s, `powell_wetherall`'s, `prod_mod`'s and `select`'s cases; fits bit-identical to R with the reference BLAS |
| `pt`, `qt`, `pbeta` (R's stats) | `parrotfish_core::rstats::pt`, `qt`, `pbeta` | Ported with every argument (`lower.tail`, `log.p`, any `df`): `pbeta` is TOMS 708's `bratio` (`toms708.c`) | 21/21 reference cases (19175 values); every value bit-identical to R (x86_64 Linux, aarch64 macOS) |
| `smooth.spline(x, y, spar = )` and `predict()` of it (R's stats) | `parrotfish_core::rstats::smooth_spline`, `SmoothSpline::predict` | Ported for a given `spar`: default weights, R's own knots (`.nknots.smspl`), ties in `x`, the leverages, `df` and the criteria, every `deriv`, R's stops (not the search for `spar`, `w`, `df`, `lambda`, `cv = TRUE`, `all.knots`, `nknots`); #122 will call it for `predict_mod`'s Thompson and Bell reference points | 59/59 reference cases (142438 values); every value bit-identical to R (x86_64 Linux, aarch64 macOS) |
| `lfqFitCurves` | `parrotfish_core::elefan::FitCurvesData::fit`, `score`, `lfq_fit_curves` | Ported, without plotting (`draw`) | 38/38 reference cases (659 parameter sets); every cell hit identical to R; every score, length and relative age bit-identical to R (x86_64 Linux, aarch64 macOS, wasm32) |
| `GA::ga()` (GA 3.2.5, real-valued, default operators) | `parrotfish_core::ga::ga` | Ported: what `ELEFAN_GA` uses (no binary or permutation types, `suggestions`, `optim`, `parallel`); `ga_parallel` evaluates each generation in parallel with the same results | Four whole runs in `rrandom` (above) and every `ELEFAN_GA` case: populations, solutions and generator state bit-identical to R |
| `ELEFAN_GA` | `parrotfish_core::elefan::elefan_ga`, `elefan_ga_with_rng` | Ported, with `parallel = FALSE` and without plots | 21/21 reference cases: estimates, bounds, solutions, last population and generator state bit-identical to R; `Rn_max`, `phiL` and the fitness per generation bit-identical too |
| `ELEFAN` | `parrotfish_core::elefan::elefan`, `elefan_with`, `elefan_with_progress` | Ported, without plotting; the progress bar is a hook per cell (`elefan_with_progress`) | 25/25 reference cases (6807 fits): every fit, score and estimate bit-identical to R (x86_64 Linux, aarch64 macOS; wasm32 for the values JavaScript gets) |
| R's `optimize` (stats) | `parrotfish_core::roptim::optimize` | Ported (`Brent_fmin`) | 22/22 reference cases; every point evaluated and every result bit-identical to R |
| R's `as.character` and `as.numeric` of doubles | `parrotfish_core::rformat::as_character`, `as_numeric` | Ported, with x86_64's `long double` arithmetic | 6/6 reference cases (2778 numbers); every string and number bit-identical to R |
| GenSA's `GenSA()` (GenSA 1.1.15) | `parrotfish_core::gensa::gensa` | Ported: what `ELEFAN_SA` uses (`smooth`, `high.dim`; not `threshold.stop`, a constraint function, `simple.function`), with its L-BFGS-B | 10/10 reference cases: every point evaluated, the value, `par` and the count bit-identical to R (x86_64 Linux, aarch64 macOS) |
| `ELEFAN_SA` | `parrotfish_core::elefan::elefan_sa`, `elefan_sa_with` | Ported, without plots and messages | 15/15 reference cases: with GenSA's seed, every score evaluated and every estimate bit-identical to R (x86_64 Linux, aarch64 macOS, wasm32). Accepted by outcome over 60 R runs (see "ELEFAN_SA", "Acceptance") |
| `lfqResample` | `parrotfish_core::lfq::lfq_resample`, `lfq_resample_seeds` | Ported (`sampSize`, `boot`'s seeds; not `lfq$raising`) | 15/15 reference cases (10840 values); every resampled count and generator state bit-identical to R |
| `ELEFAN_GA_boot` | `parrotfish_core::elefan::elefan_ga_boot`, `elefan_ga_boot_resample`; the summary `ElefanGaBoot::summary` | Ported: the fits of the resamples (`bootRaw`, `seed`, `Rn_max`) and the summary (`maxDen`, `median`, `CI`, `multiCI`, `bootSummary` below), without `outfile` and the cluster | 10/10 reference cases (43216 values): each resample's data, estimates, generations and generator state, and the summary's `maxDen` and `multiCI`, `phiL`, `Rn_max`, `median` and `CI` bit-identical to R |
| `ELEFAN_SA_boot` | `parrotfish_core::elefan::elefan_sa_boot`, `elefan_sa_boot_with`, `elefan_sa_boot_resample`, `ElefanSaBootRun` (a step at a time); the summary `ElefanSaBoot::summary` | Ported: the fits of the resamples and the summary, without `outfile` and the cluster | 9/9 reference cases (33363 values): with GenSA's seed, each resample's data, generator state, every score of the first resample's search, the estimates and the summary bit-identical to R (x86_64 Linux, aarch64 macOS) |
| `bootSummary` (internal), with `unwrapCircular` and `bootKde` | `parrotfish_core::elefan::boot_summary`, `unwrap_circular` | Ported, with ks's binned estimators for more than 1000 resamples without seasonality (#71) | 14/14 reference cases (12247 values; 13/13 and 8908 by default, `bootsummary_binned3_blocks` with `PARROTFISH_FULL_PARITY=1`): `maxDen`, `multiCI`, the unwrapped times and R's warnings identical; `median`, `CI` and `phiL` bit-identical; the bandwidth matrix and the densities within 2.2e-11 (`KDE`) |
| ks 1.15.3's `Hpi(x, nstage = 1)` and `kde(x, H, eval.points = x)`; mvtnorm's `dmvnorm` | `parrotfish_core::ks` (crate-private) | Ported: the path `bootKde` takes (3 or 5 columns, no derivatives; exact, and binned for more than 1000 rows of 3 columns) | Through `bootSummary`'s cases (`KDE` tier) |
| ks 1.15.3's univariate `kde(x)` (binned, on its grid of 401) with KernSmooth 2.23-26's `dpik`; R's `fft()` (stats) | `parrotfish_core::boot::kde_1d`; `kernsmooth` and `rstats::fft` (crate-private) | Ported: the path `bootUniSummary` takes (no derivatives, default grid, `binned = TRUE`); `fft()` of vectors and arrays whose dimensions are powers of two | Through `bootUniSummary`'s and `bootSummary`'s cases: bandwidth, grid and density bit-identical to R on x86_64 Linux; `fft()` of arrays by unit tests against R |
| `bootUniSummary` (internal) | `parrotfish_core::boot::boot_uni_summary`, `BootUniSummary` | Ported: `maxDen` (the mode of `ks::kde()`), `median`, `CI` | 16/16 reference cases (9701 values); every value bit-identical to R (x86_64 Linux, aarch64 macOS) |
| R's `optim(method = "BFGS")` (stats) | `parrotfish_core::roptim::optim_bfgs` | Ported (`vmmin`, `fmingr`'s central differences) | Unit tests: Rosenbrock, a quadratic and R's stops, every result and count bit-identical to R |
| `catchCurve(boot = )`: `catchCurve_boot`, `ccAutoRegInt`, with `bootLfq`, `bootGrowthPar` and `bootUniSummary` | `parrotfish_core::mortality::catch_curve_boot`, `cc_auto_reg_int` | Ported: every argument (`cumulative`, `calc_ogive`, `reg_int`, `agerange`, `natMort`, `robustReg`, `yearSel`, `yearCombine`, `binSize`, `CI`), each resample's Z, FM, `L50`, `L75`, intercept, points and skip reason, and `maxDen`, the medians and `CI` (`bootUniSummary`; not the plot) | 21/21 reference cases (6291 values): every regression interval, skip reason and knife-edge selection identical; every value bit-identical to R (x86_64 Linux, aarch64 macOS, wasm32) |
| `select_ogive` | `parrotfish_core::selectivity::select_ogive` | Ported: the four curves (`knife_edge`, `trawl_ogive`, `lognormal`, `normal_fixed`), `Lc` | 49/49 reference cases (18657 values); every value bit-identical to R on x86_64 Linux, aarch64 macOS and wasm32 |
| `prod_mod` | `parrotfish_core::production::prod_mod` | Ported (#157): Schaefer's and Fox's equilibrium models, `f` or `CPUE` or both (not the plot; #161: Python `parrotfish.production.prod_mod`, JavaScript `prodMod`) | 18/18 reference cases (490 values); every value bit-identical to R (aarch64 macOS, wasm32) |
| `select` | `parrotfish_core::selectivity::select` | Ported (#158): the gillnet (Holt's method) and covered-codend trawl experiments, mid-lengths as numbers or labels with a plus group (not the plot; #161: Python `parrotfish.selectivity.select`, JavaScript `select`) | 32/32 reference cases (850 values); every value bit-identical to R (aarch64 macOS, wasm32) |
| `recruitment` | `parrotfish_core::growth::recruitment` | Ported (#162): the time at length zero of each length class, its month, the catch per month of each catch set, their mean and percentages, `catch_column` (not the plot; no bindings yet) | 28/28 reference cases (8139 values); every value bit-identical to R (aarch64 macOS) |
| `VPA` (without `boot`), with `checkTerminal` and `lwUnitA` | `parrotfish_core::vpa::vpa_age`, `vpa_length` | Ported: the age-based VPA and Pope's cohort analysis, the length-based VPA and Jones' cohort analysis, both algorithms, the real cohort, `catch_columns`, `catch_unit`, `catch_corFac`, `terminalF`/`terminalE`, `plus_group`, `LW_unit`, `landings`, `sampleWeight` and `raiseBy` (#109, `VpaOptions::landings`), R's warnings and messages (`boot` below; not the plot) | 114/114 reference cases (13984 values); every value bit-identical to R on x86_64 Linux, aarch64 macOS and wasm32 (#111, #134) |
| `VPA(boot = )`: `VPA_boot`, with `bootLfq`, `bootGrowthPar`, `bootUniSummary`, `bootSkipWarning` and `checkSampledLfq` | `parrotfish_core::vpa::vpa_boot` | Ported: every argument (`natMort`, `catch_unit`, `catch_corFac`, `LW_unit`, `landings`, `sampleWeight`, `raiseBy`, `analysis_type`, `algorithm`, `yearSel`, `yearCombine`, `binSize`, `CI`), each resample's N, B, fishing mortality at length, plus group, skip reason and warnings, and `maxDen`, median and `CI` (`bootUniSummary`; not the plot) | 36/36 reference cases (8736 values): every skip reason, plus group, length-class count and warning identical; every value bit-identical to R on aarch64 macOS and wasm32 (#140: Python `vpa_boot`, JavaScript `vpaBoot`) |
| `lfqRaise` | `parrotfish_core::vpa::lfq_raise` | Ported: `by = "sample"` and `"year"` (named or not), measured or estimated sample weights, `a`, `b`, `LW_unit`, the raising table, every `stop()` but the one for data already raised | 38/38 reference cases (2297 values); every value bit-identical to R on x86_64 Linux, aarch64 macOS and wasm32 (#134) |
| `predict_mod(type = "ypr")`, with `ypr`, `ypr_sel` and `lwUnitA` | `parrotfish_core::prediction::predict_mod_ypr` | Ported: Beverton and Holt's yield per recruit, `FM_change` or `E_change`, `Lc_change` or `tc_change`, knife edge or `s_list`, `curr.E`/`curr.Lc`, `LW_unit` (`type = "ThompBell"` and `boot` are below; not the plot, the progress bar and the messages) | 49/49 reference cases (50159 values); every value bit-identical to R (x86_64 Linux, aarch64 macOS) |
| `stock_sim` | `parrotfish_core::prediction::stock_sim` | Ported: age data (`age_unit`, `stock_size_1`, `plus_group`) and length data (the plus group at `Linf`, the spawning stock biomass from `Lmat` and `wmat`), the parameters in `param` or `param$par` | 52/52 reference cases (4316 values); every value bit-identical to R (x86_64 Linux, aarch64 macOS) |
| `predict_mod(type = "ThompBell")` with `Lc_change` or `tc_change`, with `stock_sim`, `select_ogive` and `lwUnitA` | `parrotfish_core::prediction::predict_mod_thomp_bell` | Ported: the set-up of both branches, the grid of `FM_change` (or `E_change`) and lengths at first capture, `FM_relative`, knife edge or `s_list`, the reference points, `curr.E`/`curr.Lc`, `LW_unit` (`boot` below; not the plot, the progress bar and the messages) | 71/71 reference cases (27917 values); the reference points identical, and every value bit-identical to R but one yield, one unit in the last place off (x86_64 Linux, aarch64 macOS; see "Summation") |
| `predict_mod(type = "ThompBell")` with `FM_change` only, with `stock_sim`, `select_ogive`, `smooth.spline` and `lwUnitA` | `parrotfish_core::prediction::predict_mod_thomp_bell` (`ThompBell::FmChange`) | Ported (#122): the totals per `FM_change` (or `E_change`), a single `FM` spread by `s_list` or `Lc`, `FM_relative`, the reference points `F01`, `Fmax`, `F05` and `F04` on `smooth.spline(spar = 0.4)` fits, the failed spline of the SPR, `curr.E`/`curr.Lc`, `LW_unit` (`boot` below; not the plot, the progress bar and the messages) | 71/71 reference cases (19460 values); the reference points identical, and every value bit-identical to R but one total value, one unit in the last place off (aarch64 macOS; see "Summation") |
| `predict_mod(boot = )`: `predict_mod_boot`, with `bootGrowthPar`, `bootSkipWarning`, `bootAddPars` and `bootUniSummary`; R's `approx()` (stats) | `parrotfish_core::prediction::predict_mod_boot`; `parrotfish_core::rstats::approx` | Ported (#124): `type = "ypr"` and `"ThompBell"` (`FM_change` only), `bootSel = "catchCurve"` and `"VPA"`, `stock_size_1`, `age_unit`, `plus_group`, `LW_unit`, `binSize`, `CI`; each resample's skip reason, `FMcurr`, `SPR`, `F01`, `Fmax`, `F05`, `F04`, `FF01`, `FFmax`, `FF05`, `FF04`, yield and biomass curves, and their `maxDen`, median and `CI` (#147: Python `predict_mod_boot`, JavaScript `predictModBoot`) | 27/27 reference cases (76154 values): every skip reason, column and warning identical; every value bit-identical to R but seven of `stock_sim`'s yield sums, one unit in the last place off (aarch64 macOS; see "Summation") |
| R's `median`, `quantile(type = 7)`; `%*%`, `var`, `chol`, `chol2inv`, `det`, `backsolve` | `parrotfish_core::rstats::quantile`, `parrotfish_core::rlinalg` (crate-private) | Ported; `eigen` and `svd` of symmetric matrices by Jacobi rotations, not LAPACK | Through `bootSummary`'s cases |

The Python package exposes `LfqData`, `lfqCreate` (`parrotfish.lfq_create`, with
`read_measurements_csv`), `lfqModify` (`lfq_modify`), `VBGF` (`parrotfish.growth.vbgf` and
`age_at_length`), `M_empirical` (`parrotfish.mortality.m_empirical`), `catchCurve`
(`catch_curve` for length data, `catch_curve_age` for age data), `lfqRestructure`
(`parrotfish.elefan.restructure`), `lfqFitCurves` (`fit_curves`), `ELEFAN` (`fit_rsa`),
`ELEFAN_GA` (`fit_ga`) and `ELEFAN_SA` (`fit_sa`), the bootstrap (#80, #101): `lfqResample`
(`parrotfish.lfq_resample`), `ELEFAN_GA_boot` (`parrotfish.elefan.fit_ga_boot`), `ELEFAN_SA_boot`
(`fit_sa_boot`), `bootSummary` (`boot_summary`), `bootUniSummary`
(`parrotfish.boot.boot_uni_summary`) and `catchCurve(boot = )`
(`parrotfish.mortality.catch_curve_boot`), and (#117) `Z_BevertonHolt`
(`parrotfish.mortality.z_beverton_holt`, `z_beverton_holt_age`), `powell_wetherall`
(`powell_wetherall`) and `select_ogive` (`parrotfish.selectivity.select_ogive`), and (#111)
`VPA` (`parrotfish.vpa.vpa_age`, `vpa_length`) and (#134) `lfqRaise` (`parrotfish.vpa.lfq_raise`),
and (#140) `VPA(boot = )` (`parrotfish.vpa.vpa_boot`),
and (#123) `predict_mod` (`parrotfish.prediction.predict_mod_ypr`, `predict_mod_thomp_bell`)
and (#147) `predict_mod(boot = )` (`parrotfish.prediction.predict_mod_boot`)
and (#155) `Z_CPUE` (`parrotfish.mortality.z_cpue`) and `MstochThen` (`m_stoch_then`),
and (#161) `prod_mod` (`parrotfish.production.prod_mod`) and `select`
(`parrotfish.selectivity.select`).
It runs their reference cases (37, 73, 26 and
27, 33, 85, 18, 38, 25, 21, 15, and 15, 10, 9, 13, 16 and 21, 39, 38 and 49, 114 and 38, 36,
and 49, 71 and 71, and 27, and 44 and 19 of `MstochThen`'s 20 (`mstochthen_then_boot`, the
embedded `thenBoot`, has no binding), and 18 and 32)
through Python (see "Python API"). The
WebAssembly package exposes the same in JavaScript (`LfqData`, `lfqCreate`,
`readMeasurementsCsv`, `lfqModify`, `vbgf`, `ageAtLength`, `mEmpirical`, `catchCurve`,
`catchCurveAge`, `lfqRestructure`, `lfqFitCurves`, `elefanRsa`, `elefanGa`, `elefanSa`,
`lfqResample`, `elefanGaBoot`, `elefanSaBoot`, `bootSummary`, `bootUniSummary`,
`catchCurveBoot`, `zBevertonHolt`, `zBevertonHoltAge`, `powellWetherall`, `selectOgive`,
`vpaAge`, `vpaLength`, `vpaBoot`, `lfqRaise`, `predictModYpr`, `predictModThompBell`, `predictModBoot`, `zCpue`, `mStochThen`, `prodMod`, `select`), with a Web Worker that runs any of the five fits (the three, `elefanGaBoot`
and `elefanSaBoot`) off the main thread, and runs the same reference cases through JavaScript
(see "WebAssembly API"); `ELEFAN_SA`'s and `ELEFAN_SA_boot`'s through JavaScript are compared at `EXACT` (#104).
Every value of these is bit-identical to R's on wasm32 but `bootSummary`'s kernel density
(`KDE`, as on every platform; see "Maths library").

## Repository layout

```
Cargo.toml                    workspace: parrotfish-core, parrotfish-py, parrotfish-wasm
rust-toolchain.toml           Rust 1.97.1 with rustfmt, clippy and the wasm32 target
crates/
  parrotfish-core/            pure Rust, compiles to wasm32; all the arithmetic lives here
    build.rs                  data/then_boot/ as a table of doubles, for stoch_then.rs (#166)
    clippy.toml               forbids f64's own exp, ln, sin, powf, ... (C's maths functions go through rnum's c_*)
    data/then_boot/           coef.csv and logres.csv: TropFishR's internal thenBoot as R writes it (reference/output/mstochthen/mstochthen_then_boot/), made a table by build.rs
    src/lfq.rs                LfqData (TropFishR's lfq object), date_to_year_decimal
    src/lfq/create.rs         lfq_create (lfqCreate.R), Measurements, CreateOptions
    src/lfq/modify.rs         lfq_modify (lfqModify.R), ModifyOptions, Aggregate
    src/lfq/resample.rs       lfq_resample, lfq_resample_seeds (lfqResample.R)
    src/wide.rs               the wide CSV layout (read_wide_csv)
    src/long.rs               the long CSV layout of measurements (read_long_csv)
    src/csvfile.rs            what the two CSV readers share: the csv reader's settings, an error's line
    src/rnum.rs               R's sum(), mean(), exp(), sin(), ^, round() and as.character() of a double; C's exp, log, log10, log2, log1p, expm1, sin, cos, tan, pow (c_exp, ..., and the CMath trait)
    src/glibc/                glibc 2.39's exp, log, log10, log2, log1p, expm1, sin, cos, tan and pow (FMA builds), ported: what rnum's c_* call off x86_64 Linux (LGPL-2.1-or-later)
      exp.rs, log.rs, pow.rs  e_exp.c, e_log.c, e_pow.c (Arm's optimized-routines code)
      log2.rs                 e_log2.c (Arm's optimized-routines code)
      sin.rs, branred.rs      s_sin.c with usncs.h (sin, cos), branred.c (IBM Accurate Mathematical Library)
      tan.rs                  s_tan.c with utan.h and dla.h (IBM Accurate Mathematical Library)
      log10.rs                e_log10.c (Sun)
      expm1.rs, log1p.rs      s_expm1.c, s_log1p.c (Sun's fdlibm)
      *_data.rs, sincostab.rs, utan_tbl.rs  their tables (e_exp_data.c, e_log_data.c, e_pow_log_data.c, e_log2_data.c, sincostab.c, utan.tbl)
      tests.rs                glibc's results: special values, a digest, the system glibc on x86_64 Linux
    src/par.rs                the parallel feature: rayon's map, or a sequential one (see "Performance")
    src/rrandom.rs            RRng: R's random number generator and sample(), and Rcpp's sample()
    src/ga.rs                 ga, GaRun: GA 3.2.5's genetic algorithm (ga.R and its C++ operators), whole or a generation at a time
    src/roptim.rs             optimize (Brent_fmin) and optim_bfgs (vmmin): R's optimisers
    src/rlinalg.rs            R's dense linear algebra on small matrices (%*%, var, chol, chol2inv, det, backsolve; eigen and svd by Jacobi)
    src/ks.rs                 ks 1.15.3's Hpi and kde (exact, and binned in 3 dimensions), and mvtnorm's dmvnorm, as bootSummary calls them; kde of a vector (binned), as bootUniSummary calls it
    src/kernsmooth.rs         KernSmooth 2.23-26's dpik, bkfe and linbin: the plug-in bandwidth of ks's univariate kde
    src/boot.rs               boot_uni_summary, BootUniSummary, BootResample, check_boot, kde_1d (lfqBoot_internal.R: bootLfq, bootGrowthPar, bootUniSummary, checkBoot)
    src/gensa.rs              gensa, GenSaRun: GenSA 1.1.15's simulated annealing (Engine.cpp), whole or a step at a time, and its ran2
    src/gensa/lbfgsb.rs       L-BFGS-B as GenSA runs it (Utils.cpp's setulb), with LINPACK's dpofa and dtrsl
    src/rformat.rs            as_character, as_numeric: R's as.character() and as.numeric() of doubles
    src/error.rs              Error, the crate's error type
    src/rstats/               R's statistics that ported methods call
      approx.rs               approx: approx(x, y, xout) with its defaults (approx.R, regularize.values, approx.c's approx1)
      lm.rs                   lm_line, LineFit: lm(y ~ x) and summary.lm (LINPACK dqrdc2, dqrsl)
      t_dist.rs               pt, qt: Student's t (pt.c, qt.c, dt.c)
      toms708.rs              pbeta: TOMS 708's bratio and its helpers (pbeta.c, toms708.c)
      gamma.rs                gammafn, lgammafn, lbeta, lgamma1p, stirlerr, bd0; glibc's lgamma
      normal.rs               pnorm, qnorm, dnorm (pnorm.c, qnorm.c, dnorm.c)
      fft.rs                  fft() of vectors and arrays with power-of-two dimensions (fourier.c, fft.c: Singleton's mixed-radix transform)
      blas.rs                 the reference BLAS routines lm() and smooth.spline() call (ddot, daxpy, dscal, dnrm2)
      quantile.rs             median, quantile(type = 7)
      smooth_spline.rs        smooth_spline, SmoothSpline, SmoothSplineFit, nknots_smspl: smooth.spline(x, y, spar = ) and predict() of it (smspline.R)
      sbart.rs                the C and Fortran under smooth.spline (sbart.c, sgram, stxwx, sslvrg, sinerp, bsplvd, bvalue, interv, LINPACK's dpbfa and dpbsl)
    src/growth/               growth functions that several families use
      vbgf.rs                 length_at_age (VBGF.R)
      age.rs                  age_at_length (VBGF.R, L = L)
      recruitment.rs          recruitment, RecruitmentParams, Recruitment (recruitment.R)
    src/elefan/               ELEFAN
      restructure.rs          lfq_restructure (lfqRestructure.R)
      fit_curves.rs           FitCurvesData, lfq_fit_curves: the score (lfqFitCurves.R); score, FitScore
      ga.rs                   elefan_ga, ElefanGaRun (ELEFAN_GA.R)
      rsa.rs                  elefan, ElefanRun: response surface analysis and K-scan (ELEFAN.R)
      sa.rs                   elefan_sa, ElefanSaRun (ELEFAN_SA.R)
      boot.rs                 elefan_ga_boot: bootstrapped ELEFAN_GA (ELEFAN_GA_boot.R, bootFits)
      sa_boot.rs              elefan_sa_boot: bootstrapped ELEFAN_SA (ELEFAN_SA_boot.R, bootFits)
      boot_summary.rs         boot_summary, unwrap_circular (lfqBoot_internal.R: bootSummary, bootKde)
    src/mortality/            natural and total mortality
      empirical.rs            m_empirical (M_empirical.R)
      beverton_holt.rs        z_beverton_holt, z_beverton_holt_age (Z_BevertonHolt.R)
      powell_wetherall.rs     powell_wetherall (powell_wetherall.R)
      z_cpue.rs               z_cpue, ZCpueMethod, ZMat (Z_CPUE.R)
      stoch_then.rs           m_stoch_then, MStochThenOptions, MStochThen, then_boot, ThenBoot (MstochThen.R; R/sysdata.rda's thenBoot, embedded from data/then_boot/ by build.rs)
      catch_curve.rs          catch_curve, catch_curve_age (catchCurve.R): Z, the selection ogive, binSize (rebinCatch)
      catch_curve_boot.rs     catch_curve_boot, cc_auto_reg_int (catchCurve_boot.R; uses bootLfq, BootResample and bootUniSummary from boot.rs)
    src/selectivity/          selection curves
      ogive.rs                select_ogive, SelectivityParams, SelectionCurve (select_ogive.R)
      select.rs               select, SelectParams, Select, GillnetSelect, TrawlSelect (select.R)
    src/production/           production models
      prod_mod.rs             prod_mod, ProdModData, ProdMod (prod_mod.R)
    src/vpa.rs                vpa_age, vpa_length, LwUnit, VpaLandings (VPA.R, with checkTerminal and lwUnitA): VPA and cohort analysis
    src/vpa/boot.rs           vpa_boot, VpaBoot, VpaBootOptions, VpaBootLandings, VpaBootResample, VpaFmVec, VpaSkipReason (VPA_boot.R)
    src/vpa/boot/tests.rs     VPA with boot's unit tests
    src/vpa/raise.rs          lfq_raise, RaiseOptions, Raising (lfqRaise.R), and VPA's sum per year; its unit tests
    src/vpa/tests.rs          VPA's unit tests
    src/prediction/           prediction models
      boot.rs                 predict_mod_boot, BootPredictOptions, BootPredictParams, BootSelection, BootPredict (predict_mod_boot.R); its unit tests
      predict_mod.rs          predict_mod_ypr, YprParams, YprOptions, Ypr (predict_mod.R, type = "ypr")
      stock_sim.rs            stock_sim, StockParams, StockPar, StockSimOptions, StockSim (stock_sim.R)
      thomp_bell.rs           predict_mod_thomp_bell, ThompBellOptions, ThompBellGrid, ThompBellFm, and the set-up of both branches (predict_mod.R, type = "ThompBell")
      ypr.rs                  ypr, ypr_sel (ypr.R, ypr_sel.R; crate-private)
    tests/parity.rs           R parity tests over reference/cases/
    tests/parity/rrandom.rs   the rrandom family's comparison
    tests/parity/elefan_ga.rs the elefan_ga family's comparison
    tests/parity/elefan.rs    the elefan, optimise and ascharacter families' comparisons
    tests/parity/gensa.rs     the gensa family's comparison, and PathCompare (the PATH tier)
    tests/parity/elefansa.rs  the elefansa family's comparison, and the #[ignore]d statistical test
    tests/parity/boot.rs      the lfqresample and elefan_ga_boot families' comparisons
    tests/parity/sa_boot.rs   the elefan_sa_boot family's comparison
    tests/parity/boot_summary.rs  the bootsummary family's comparison, and the summaries of elefan_ga_boot
    tests/parity/catchcurve_boot.rs  the catchcurve_boot family's comparison
    tests/parity/boot_uni_summary.rs  the bootunisummary family's comparison
    tests/parity/selectivity.rs  the selectogive family's comparison
    tests/parity/select.rs    the select family's comparison
    tests/parity/beverton_holt.rs  the zbevertonholt family's comparison
    tests/parity/z_cpue.rs    the zcpue family's comparison
    tests/parity/m_stoch_then.rs  the mstochthen family's comparison, and the embedded thenBoot against R's
    tests/parity/powell_wetherall.rs  the powellwetherall family's comparison
    tests/parity/vpa.rs       the vpa family's comparison
    tests/parity/lfqraise.rs  the lfqraise family's comparison, and the raising table of the vpa cases with landings
    tests/parity/prediction.rs  the predictmod_ypr family's comparison
    tests/parity/smoothspline.rs  the smoothspline family's comparison
    tests/parity/thomp_bell.rs  the stocksim, predictmod_tb_grid and predictmod_tb_fm families' comparisons
    tests/parity/vpa_boot.rs  the vpa_boot family's comparison
    tests/parity/predict_mod_boot.rs  the predictmod_boot family's comparison
    tests/parity/prod_mod.rs  the prodmod family's comparison
    tests/parity/recruitment.rs  the recruitment family's comparison
    examples/                 restructure_mock.rs: the README example
    benches/elefan.rs         divan benchmarks of the fit (see "Performance")
  parrotfish-py/              PyO3 bindings, built with maturin (package parrotfish, module parrotfish._core)
    src/lib.rs                the module _core and ParrotfishError
    src/convert.rs            numpy and Python objects to and from parrotfish-core's types
    src/lfq.rs                LfqData, lfq_create, lfq_modify, read_measurements_csv
    src/lfq/resample.rs       lfq_resample (lfqResample)
    src/growth.rs             vbgf, age_at_length
    src/mortality.rs          m_empirical, catch_curve, catch_curve_age
    src/mortality/boot.rs     catch_curve_boot (catchCurve(boot = ))
    src/mortality/beverton_holt.rs  z_beverton_holt, z_beverton_holt_age (Z_BevertonHolt)
    src/mortality/powell_wetherall.rs  powell_wetherall
    src/mortality/z_cpue.rs   z_cpue (Z_CPUE)
    src/mortality/stoch_then.rs  m_stoch_then (MstochThen)
    src/selectivity.rs        select_ogive, select
    src/production.rs         prod_mod
    src/vpa.rs                vpa_age, vpa_length (VPA)
    src/vpa/boot.rs           vpa_boot (VPA(boot = ))
    src/vpa/raise.rs          lfq_raise (lfqRaise); landings and sample weights by sample or year
    src/prediction.rs         predict_mod_ypr, predict_mod_thomp_bell (predict_mod)
    src/prediction/boot.rs    predict_mod_boot (predict_mod(boot = ))
    src/elefan.rs             restructure, fit_curves, fit_rsa, fit_ga, fit_sa
    src/elefan/boot.rs        fit_ga_boot (ELEFAN_GA_boot), boot_summary (bootSummary)
    src/elefan/sa_boot.rs     fit_sa_boot (ELEFAN_SA_boot)
    src/boot.rs               boot_uni_summary (bootUniSummary); reading a boot object (boot_raw, seed)
    src/progress.rs           progress callbacks, Ctrl-C and the GIL during a fit
    python/parrotfish/        the package: __init__.py, lfq.py, growth.py, mortality.py, selectivity.py, vpa.py, prediction.py, production.py, elefan.py, boot.py, _core.pyi (types), py.typed
    tests/                    pytest: conversions, errors, fits, and R parity of each function
    pyproject.toml, uv.lock   the package, and the dev tools uv installs (pytest, ruff, mypy, pandas)
  parrotfish-wasm/            wasm-bindgen bindings, built with wasm-pack (see "WebAssembly API")
    src/lib.rs                the TypeScript types of the API, version()
    src/lfq.rs                the LfqData class
    src/lfq/create.rs         lfqCreate, readMeasurementsCsv
    src/lfq/modify.rs         lfqModify
    src/lfq/resample.rs       lfqResample
    src/growth.rs             vbgf, ageAtLength (VBGF)
    src/mortality.rs          mEmpirical (M_empirical), catchCurve, catchCurveAge (catchCurve)
    src/mortality/boot.rs     catchCurveBoot (catchCurve(boot = ))
    src/mortality/beverton_holt.rs  zBevertonHolt, zBevertonHoltAge (Z_BevertonHolt)
    src/mortality/powell_wetherall.rs  powellWetherall
    src/mortality/z_cpue.rs   zCpue (Z_CPUE)
    src/mortality/stoch_then.rs  mStochThen (MstochThen)
    src/selectivity.rs        selectOgive (select_ogive), select
    src/production.rs         prodMod (prod_mod)
    src/vpa.rs                vpaAge, vpaLength (VPA)
    src/vpa/boot.rs           vpaBoot (VPA(boot = ))
    src/vpa/raise.rs          lfqRaise; landings and sample weights by sample or year
    src/prediction.rs         predictModYpr, predictModThompBell (predict_mod)
    src/prediction/boot.rs    predictModBoot (predict_mod(boot = ))
    src/boot.rs               bootUniSummary; reading a boot object (bootRaw, seed)
    src/elefan/               ELEFAN, a module per TropFishR function, as in parrotfish-core
      restructure.rs          lfqRestructure
      fit_curves.rs           lfqFitCurves
      rsa.rs                  elefanRsa (ELEFAN), its grid, method and progress callback; ElefanRsaRun
      ga.rs                   elefanGa (ELEFAN_GA), its progress callback and the seed; ElefanGaRun
      sa.rs                   elefanSa (ELEFAN_SA), its clock, progress callback and the seed; ElefanSaRun
      boot.rs                 elefanGaBoot (ELEFAN_GA_boot), its progress callback; ElefanGaBootRun; bootSummary
      sa_boot.rs              elefanSaBoot (ELEFAN_SA_boot), its clock and progress callback; ElefanSaBootRun
      params.rs               the growth parameters and their bounds as objects
      progress.rs             JsProgress: a progress callback that may stop a fit, or throw; Stepped
    src/error.rs              errors as ParrotfishError, with their kind
    src/convert.rs            JavaScript values to Rust and back
    js/                       the Web Worker, copied into pkg/ by `npm run build:web`
      elefan-worker.js        the worker's entry point (the web build)
      elefan-protocol.js      the worker side: runs a start message's fit step by step, posts progress, result, error; reads stop
      elefan-client.js        ElefanWorker and ElefanGaWorker, the main-thread side: fit (elefanRsa, elefanGa, elefanSa, elefanGaBoot, elefanSaBoot), cancel, stop early
      *.d.ts                  their TypeScript types, and the message protocol
    tests/node/               Node tests (node:test) and the type check (types.ts, tsc)
    package.json              npm scripts for the builds and tests, and TypeScript (dev only)
.github/workflows/ci.yml      CI: one Linux job (see "Continuous integration")
.github/workflows/release.yml the release, on version tags: the Python package to PyPI, the web app to Cloudflare Pages (see "Releases")
.github/deploy/               wrangler for the release's deploy job: package.json and its lock file
CHANGELOG.md                  what each version has; the release checks it names the version
SECURITY.md                   how to report a vulnerability (see "Repository security")
reference/                    R reference setup and committed outputs (reference/README.md)
  cases/                      the reference cases, a file per TropFishR function
  TROPFISHR_COMMIT            the pinned TropFishR commit
  TropFishR/                  the R source at that commit (git-ignored; fetch_tropfishr.sh)
  bench/bench.R, bench_r.sh   R's timings of the benchmarked calls, in the reference image
web/                          the web app (see "Web app"): Vite, React, TypeScript, Tailwind
  index.html                  the page; the build adds the Content-Security-Policy
  public/theme-init.js        applies the chosen theme before the first paint
  src/main.tsx, App.tsx       starts the app and the WebAssembly package; the page the hash names
  src/app/                    routes.ts (the hash routes), store.ts (zustand: the data in use),
                              workspace.ts (the workspace's settings), analysis.ts (the
                              workspace's numbers, from the package), format.ts (number formats),
                              fit.ts and fitRunner.ts (the fit), exports.ts and download.ts
  src/data/                   the load page's reading, checks, error help and example data
  src/wasm/                   parrotfish.ts (the package, loaded once), elefanWorker.ts (the worker)
  src/plot/                   plotly.ts (the partial bundle), plotTheme.ts (the theme), Plot.tsx,
                              lfqTraces.ts (plot.lfq as Plotly traces, for both pages),
                              surfaceFigure.ts (ELEFAN's score surface and K-scan)
  src/components/             the components of DESIGN.md (AppBar, DropZone, LfqPlot, ...)
  src/pages/                  LandingPage.tsx (Home) and landingShots.ts (its screenshots),
                              LoadPage.tsx, WorkspacePage.tsx, workspace/Rail.tsx and FitSection.tsx
  src/assets/landing/         Home's screenshots (WebP, light and dark) and shots.json, their sizes
  scripts/screenshots.mjs     makes them again from the running app (npm run screenshots)
  src/hooks/, src/dev/        useDebounced, useParrotfish, useYearDecimals; the dev server's example data
  src/theme/theme.ts          light and dark, the toggle, localStorage
  src/styles/tokens.css       DESIGN.md's colour tokens, light and dark
  src/index.css               Tailwind, its theme from the tokens, the type scale, base styles
  src/csp.ts                  the Content-Security-Policy
  tests/                      Vitest: unit tests (Node.js) and *.browser.test.tsx (Chrome)
  vite.config.ts              the build, the alias to the package, the tests' two projects
  biome.json                  Biome, the linter and formatter
  package.json, package-lock.json   scripts and exact versions
DESIGN.md                     the web app's design language (agreed in #20; built by #21-#24)
docs/design/                  the design boards: static HTML per screen, light and dark
  build_boards.py             generates them from DESIGN.md's tokens and reference/output/
.claude/skills/               port-from-r, update-technical-docs, ticket, build-to-design
```

Each family of TropFishR methods gets a module of `parrotfish-core` (`elefan`, `mortality`,
`selectivity`, `vpa` and `prediction` now; the rest later). What they share stays at the root: `LfqData`, the CSV layout,
`rnum`, `Error`, `growth` (the VBGF, which ELEFAN, the catch curve, VPA and yield per recruit
all use), `rrandom` (R's random numbers, which the GA, the bootstrap and any later
stochastic method draw), `ga` (the GA package's genetic algorithm, which `ELEFAN_GA` and
`ELEFAN_GA_boot` run), `gensa` (GenSA's simulated annealing, which `ELEFAN_SA`
and `ELEFAN_SA_boot` run), `roptim` (R's optimisers), `rformat` (R's conversions
between numbers and strings), `rstats` (R's `lm()`, `pt()`, `qt()` and `pbeta()`, for the catch curve and later
regressions, `median()` and `quantile()`, and `smooth.spline()`, for Thompson and Bell's
reference points), `rlinalg` (R's matrix arithmetic) and `ks` (the
kernel density of every bootstrap summary: `ELEFAN_SA_boot` and the catch curve's `boot` will
call it too). `ga` is a port of a package TropFishR imports, not of a
TropFishR method, and more than one method uses it, so it sits at the root, not in `elefan`.

## Data model

`LfqData` holds TropFishR's `lfq` list: `midLengths` (`mid_lengths()`), `dates` (`dates()`,
`chrono::NaiveDate`) and `catch` (`catch()`, an `ndarray` matrix with one row per length class
and one column per sample). Missing counts are NaN, R's `NA`. Indices are 0-based in Rust; error
messages count samples and length classes from 1, as R does.

Input is read from the wide CSV layout (`parrotfish_core::wide`):

```
length,2024-01-15,2024-02-15
10.5,0,3
11.5,2,NA
```

A header of a label (any text) and the sampling dates (`YYYY-MM-DD`), then one row per length
class: its mid-length and one count per date. Empty cells, `NA` and `NaN` are missing. A UTF-8
byte-order mark and CRLF line ends are accepted. The R reference outputs use the same layout.

`LfqData::new` checks the data (see "Input validation" for how this differs from R). The dates
need not be ordered or unique, as in R.

Individual measurements, the input of `lfq_create` (`Measurements`: one date, length and,
optionally, frequency per row), are read from the long CSV layout (`parrotfish_core::long`):

```
date,length,frequency
2024-01-15,10.5,2
2024-01-15,12,1
2024-02-15,NA,1
```

A header naming the columns `date` (`YYYY-MM-DD`), `length` and, optionally, `frequency`, in any
order (other columns are ignored), then one row per measurement. Empty cells, `NA` and `NaN` are
missing; `lfq_create` drops rows with a missing date or length, as R does. A missing date is
`None` in `Measurements::dates`, a missing length or frequency NaN.

A file that can't be read in either layout is an `Error::Csv` with the file's line (1-based; 0
when unknown, for an I/O error) and the message, `CSV line N: ...`. The line is counted by
`parrotfish_core::csvfile`, not taken from the csv crate's `Position::line`: a record's position
is where the reader stood before it skipped the blank lines ahead of the record and the `\n` of
the previous record's `\r\n`, so the crate's count is one line short with CRLF line ends and
after blank lines (#90). Each reader reads the whole file into memory, and the line of a record,
or of an error at it (the header's checks, a ragged row, a cell that does not parse, invalid
UTF-8), is one more than the line ends (`\r\n`, `\n` or a lone `\r`, as the csv crate takes
them) before the record's first byte: its first line when a quoted cell spans lines. The header
is on line 1 unless blank lines come before it.

## lfqRestructure

`lfq_restructure(lfq, RestructureOptions { ma, addl_sqrt })` ports `lfqRestructure(lfq, MA,
addl.sqrt)` (`R/lfqRestructure.R`, lines 102-227 at the pinned commit), which follows the steps of
Gayanilo (1997). Each sample is scored on its own, over the bins from its first to its last
non-zero count (`val_string`); the bins outside stay 0. The Rust keeps R's step letters and
variable names in comments.

| R | Rust | Meaning |
| --- | --- | --- |
| `MA` | `RestructureOptions::ma` | Bins the moving average spans; odd; default 5 |
| `addl.sqrt` | `RestructureOptions::addl_sqrt` | Divide positive scores by `sqrt(1 + 2/count)`; default `FALSE` |
| `rcounts` | `Restructured::rcounts` | Restructured scores |
| `peaks_mat` | `Restructured::peaks_mat` | Runs of positive scores, numbered `run + max_runs * column` (1-based column) |
| `ASP` | `Restructured::asp` | Sum over samples of the largest score of each positive run |
| `AF`, `nz`, `mprime`, `Fs`, `SPV`, `SNV` | `af`, `nz`, `mprime`, `fs`, `spv`, `snv` | Steps A to F, in `restructure_sample` |

### R behaviour reproduced on purpose

Some of these look like bugs, but they are what TropFishR computes, and ELEFAN's scores depend on
them. Don't change them without R reference cases that show R changed.

1. **The moving-average window is cut at the sample's ends, but still divided by `MA`** (lines
   137-141), so the cut-off bins count as zeros, and they add to `nz`, the zero-neighbour count.
2. **A zero count with only zero neighbours has `AF = 0/0`**, set to 0 with the other non-finite
   quotients (line 145).
3. **The last bin's negative score becomes 0, and then the penultimate bin's negative score is
   halved** (lines 157-160), both before step F. A zero count in the penultimate bin therefore has
   the score -0.5 instead of -1, is not cleared in step F, and keeps a negative score (`mock_ma3`,
   2024-01-15, 14.5).
4. **Step F's ratio `SPV / -SNV` is taken before the scores of zero counts (-1) are set to 0**
   (lines 163-170). The negative scores are scaled as if those -1s were still there, so after
   clearing them a sample's positive and negative scores no longer sum to 0 (`mock_ma3`,
   2024-03-15: +679/442 against -25123/162877).
5. **Scores are cleared where `1 + Fs < 1e-8`**, not where `Fs == -1` (line 166).
6. **A sample with a single non-zero count scores 0 everywhere** and has no peaks (its quotient
   equals the mean quotient).
7. **`addl.sqrt` divides by the counts of the bins it scores.** Before upstream commit `7ef59e4`
   (2026-11-15) it read the counts from the top of the column, which is wrong when the first
   non-zero count is not in the first row (`mock_ma3_sqrt`).
8. **R's `sign(-0)` is 0**, and R tests `sign(x) == -1`. Rust compares with `0.0` (`x < 0.0` is
   false for -0.0), which agrees; `f64::signum(-0.0)` is -1 and must not be used for this.

### The mock data, worked by hand

`reference/input/mock.csv` (case `mock_ma3`, and the unit tests in `elefan/restructure.rs`) is small
enough to work exactly. With `MA = 3`, the window sum of a bin is the counts of the bin and its
neighbours inside the sample, `AF = count / (window sum / 3)`, and `Fs = AF / mprime - 1`.

2024-01-15, counts 0, 2, 4, 2, 0, 1, 0, scored from 11.5 to 15.5; `mprime = 13/10`:

| Mid-length | Count | Window sum | `AF` | `nz` | Step C | Steps D, E | Final |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 11.5 | 2 | 6 | 1 | 1 | -3/13 | -3/13 | -3/26 |
| 12.5 | 4 | 8 | 3/2 | 0 | 2/13 | 2/13 | 2/13 |
| 13.5 | 2 | 6 | 1 | 1 | -3/13 | -3/13 | -3/26 |
| 14.5 | 0 | 3 | 0 | 0 | -1 | -1/2 (penultimate) | -1/4 |
| 15.5 | 1 | 1 | 3 | 2 | 17/13 | 17/52 | 17/52 |

`SPV = 25/52`, `SNV = -25/26`, ratio `1/2`; nothing is cleared.

2024-02-15 has one count (7): `AF = mprime = 3`, so every score is 0.

2024-03-15, counts 1, 0, 0, 0, 1, 4, 2, scored from 10.5 to 16.5; `mprime = 221/245`:

| Mid-length | Count | Window sum | `AF` | `nz` | Step C | Steps D, E | Final |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 10.5 | 1 | 1 | 3 | 2 | 514/221 | 257/442 | 257/442 |
| 11.5 | 0 | 1 | 0 | 1 | -1 | -1 | 0 |
| 12.5 | 0 | 0 | 0/0, so 0 | 2 | -1 | -1 | 0 |
| 13.5 | 0 | 1 | 0 | 1 | -1 | -1 | 0 |
| 14.5 | 1 | 5 | 3/5 | 1 | -74/221 | -74/221 | -25123/162877 |
| 15.5 | 4 | 7 | 12/7 | 0 | 199/221 | 199/221 | 199/221 |
| 16.5 | 2 | 6 | 1 | 1 | 24/221 | 12/221 | 12/221 |

`SPV = 679/442`, `SNV = -737/221` (with the three -1s), ratio `679/1474`.

`peaks_mat` has at most 2 runs per sample, so the runs are numbered 3, 4 (first sample) and 7, 8
(third); `ASP = 25/52 + 655/442 = 1735/884`. R's output agrees with these fractions to 2e-16.

## VBGF

`length_at_age(&VbgfParams, t)` ports `VBGF(param, t = t)` (`R/VBGF.R`, lines 68-99 at the
pinned commit): length at age for the generalised, seasonalised VBGF of Somers (1988), as
TropFishR computes it (lines 98-99):

```
L(t) = Linf * (1 - exp(-(K*D*(t - t0) + S(t) - S(t0)))) ^ (1/D)
S(x) = ((C*K*D)/(2*pi)) * sin(2*pi*(x - ts))
```

| R | Rust | Meaning |
| --- | --- | --- |
| `param$Linf` | `VbgfParams::linf` | Asymptotic length; required |
| `param$K` | `VbgfParams::k` | Growth coefficient, per year; required |
| `param$t0` | `VbgfParams::t0` | Age at length 0; default 0 |
| `param$t_anchor` | `VbgfParams::t_anchor` | ELEFAN's anchor (the time of year a cohort has length 0); replaces `t0`; default none |
| `param$C` | `VbgfParams::c` | Amplitude of the seasonal oscillation; default 0 |
| `param$ts` | `VbgfParams::ts` | Onset of the oscillation; default 0 |
| `param$D` | `VbgfParams::d` | Surface factor; default 1 |
| `t`, the result | `t`, `Vec<f64>` | Ages, and one length per age |

`VbgfParams::new(linf, k)` sets R's defaults (lines 82-88). The Rust keeps R's order of
operations: `(K*D)*(t - t0)`, `((C*K)*D)/(2*pi)`, `(2*pi)*(t - ts)`, and `(a + b) - c` for the
sum. Age at length is `age_at_length` (below). Not ported: the VBGF for weight (`Winf`, `b`),
the form with `L0`, and `na.rm`.

### R behaviour reproduced on purpose

1. **The `S(t0)` term** (line 99). The project brief's equation leaves it out; TropFishR's code
   is followed. Without it, 13 of the 26 reference cases fail.
2. **`t_anchor` replaces `t0`** whenever the list has it (line 88), even when `t0` is given too
   (`vbgf_t0_and_t_anchor`).
3. **Only the first age is checked** (line 76): R stops when `t` is empty or `t[1]` is NA
   (`vbgf_no_ages`, `vbgf_first_age_na`), but a missing age later gives a missing length
   (`vbgf_missing_and_infinite`).
4. **Infinite ages give NaN**, not `Linf`, even when `C = 0`: `sin(Inf)` is NaN, and so is
   `0 * NaN` (`vbgf_missing_and_infinite`). R also warns "NaNs produced" (see "Warnings").
5. **Ages before `t0`** make `1 - exp(...)` negative, and the power decides the sign: negative
   lengths for `D = 1`, positive for `D = 0.5` (`1/D = 2`), NaN for `D = 0.7` or `D = 2`
   (`vbgf_defaults`, `vbgf_d_half`, `vbgf_d07`, `vbgf_d2`).
6. **R's `exp()` and `sin()` of a vector special-case tiny arguments** (R 4.6.1,
   `src/main/arithmetic.c`: `math1_ari`, line 1211, with `Rexp`, line 1300, and `Rsin`, line
   1329). `exp(x)` is `1 + x` where `|x| <= 2^-26`, which is not always the double nearest
   `e^x`: `exp(-2^-26)` comes out one unit in the last place low. `sin(x)` is `x` where
   `|x| <= sqrt(3 DBL_EPSILON)`, and `sin(-0)` is +0. `rnum::exp` and `rnum::sin` reproduce
   them (`vbgf_near_t0`, `vbgf_near_ts`). They change lengths within about 1e-8 years of `t0`
   or `ts`, by about 1e-16.
7. **A single age takes the C library's `exp()` and `sin()`.** TropFishR is byte-compiled, and
   R's byte code calls C's `exp` and `sin` directly for an argument of length 1 (R 4.6.1,
   `src/main/eval.c`: `FastMath1`, line 5096, and `math1funs`, line 5256), without the
   shortcuts of 6. So `VBGF(list(Linf = 1, K = 1, t0 = 0), t = 2^-26)` is `2^-26 - 2^-53`, but
   the same age in a longer vector gives `2^-26` (`vbgf_near_t0_single`, `vbgf_near_t0`).
   `length_at_age` takes `f64::exp` and `f64::sin` when `t` has one element. `sin(2*pi*(t0-ts))`
   always has length 1.
8. **R's `^` multiplies out small integer powers** (R 4.6.1: `R_POW` in
   `src/main/arithmetic.h`, line 35, and `R_pow` in `arithmetic.c`, line 204): `x * x` for
   `1/D = 2`, and `x * x * x` for `1/D = 3` and `x * x * x * x` for `1/D = 4` where
   `|x| <= 11`; C's `pow` (not `powl`, which R uses only on 64-bit Windows) otherwise
   (`vbgf_d_half`, `vbgf_d_third`, `vbgf_d_quarter`). `rnum::pow` reproduces it, with R's rules
   for zero, NaN and infinite arguments. With `D = 1` the power is `pow(x, 1)`, which is `x`
   exactly in R and in Rust.

6 and 7 matter for `lfqFitCurves`, which calls `VBGF` once per cohort with the sampling times
in its range, sometimes a single one.

### Age at length

`age_at_length(&VbgfParams, l)` ports `VBGF(param, L = L)` (`R/VBGF.R`, lines 109-149 at the
pinned commit). For the special VBGF (`C = 0` and `D = 1`) it is the closed form (line 111):

```
t(L) = t0 - log(1 - L/Linf) / K
```

Otherwise (lines 113-148) R tabulates the VBGF and looks the lengths up:

1. `tmax`, the age of the largest finite length below `Linf`: `(t0*K*D - log(1 - exp(D *
   log(max(Lsub)/Linf)))) / (K*D)`, or 40 if that is not finite (no such length).
2. The ages `seq(t0 - 1, tmax + 10, 0.001)` (`seq.default` of R 4.6.1: `from + (0:n) * by`
   with `n = as.integer((to - from)/by + 1e-10)`, cut back to `to`), and their lengths by the
   VBGF of a vector (`length_at_age`, so R's `exp()` and `sin()` of a vector).
3. For `C <= 1` (length grows with age): `findInterval(L, lookup_length)`, the interval clamped
   to the table, and linear interpolation between its two ages, with the weight clamped to
   0 to 1. For `C > 1` (length can shrink in winter): the age of the first closest length,
   `which.min((lookup_length - x)^2)`.
4. `Inf` at `L == Linf`, NaN above.

`t_anchor` replaces `t0`, as for length at age. `catchCurve` passes `list(Linf, K, t0, C, ts)`,
so `D = 1` there.

#### R behaviour reproduced on purpose

1. **Only the first length is checked** (line 76): R stops for no lengths or a missing first
   one (`agel_no_lengths`, `agel_first_na`); later missing lengths give NaN ages (`agel_missing`,
   `agel_missing_closed`).
2. **The closed form returns what the logarithm gives**: `Inf` at `Linf`, NaN above it (R warns
   "NaNs produced"), negative ages for negative lengths (`agel_closed_form`,
   `agel_negative_lengths_closed`). Lengths below the lookup table's first length (about
   `-Linf * (e^(K D) - 1)` at `t0 - 1`, for `C = 0`) get its first age, `t0 - 1`
   (`agel_negative_lengths`).
3. **`D != 1` takes the lookup table**, and its ages before `t0` make it unsorted for `D = 0.5`
   (lengths squared) and NaN for `D = 0.7`: `findInterval` stops ("'vec' must be sorted
   non-decreasingly and not contain NAs"; `agel_d_half`, `agel_d07`). `D = 1/3` works
   (`agel_d_third`).
4. **The table runs from `t0 - 1` to `tmax + 10`**: with no length below `Linf`, `tmax` is 40
   (`agel_none_below_linf`), and a `t0` above 51 makes `seq()` stop ("wrong sign in 'by'
   argument"; `agel_seq_wrong_sign`). A length just below `Linf` makes a long table
   (`agel_near_linf`: `1 - 1e-12` of `Linf`, about 66000 ages).
5. **`C > 1` takes the first closest length** (`which.min`), so ties go to the youngest age
   (`agel_c_above_1`, `agel_c_above_1_ties`).
6. **`C` or `D` missing stops R** at `if(D == 1 & C == 0)` ("missing value where TRUE/FALSE
   needed"), except that `NA & FALSE` is `FALSE`: a missing `D` with `C` not 0 carries on to an
   all-NaN table, where `findInterval` stops for `C <= 1`. Rust returns
   `MissingVbgfParameter` in the first case and `LookupTableUnsorted` in the second; for `C > 1`
   see "Input validation". No reference case; unit tests.

Measured on the 27 cases (1270 ages), all within `CLOSE`: every age bit-identical on x86_64
Linux, aarch64 macOS and wasm32 (2026-12-15). Before #68, on aarch64 macOS, one closed-form age
was 8 ulp off (`log`, near `t0`) and one interpolated age 2 ulp off (the VBGF's `exp` and
`sin`; see "Maths library").

## M_empirical

`m_empirical(&EmpiricalInputs, &[EmpiricalMethod])` ports `M_empirical(Linf, Winf, K_l, K_w,
temp, tmax, tm50, GSI, Wdry, Wwet, Bl, schooling, method)` (`R/M_empirical.R`, lines 121-264 at
the pinned commit): natural mortality from empirical formulas. Not ported: `boot` (estimates
for each bootstrap resample, lines 127-142; #30). Its stochastic counterpart `MstochThen` is
ported (#153; see "MstochThen").

| R | Rust | Meaning |
| --- | --- | --- |
| `Linf`, `Winf`, `K_l`, `K_w`, `temp`, `tmax`, `tm50`, `GSI`, `Wdry`, `Wwet` | `EmpiricalInputs::linf`, ..., `wwet` (`Option<f64>`) | The life-history inputs; `None` is R's `NULL`, the default |
| `Bl` | `EmpiricalInputs::bl` (`Option<Vec<f64>>`) | Body lengths for Gislason's size dependent estimates |
| `schooling` | `EmpiricalInputs::schooling` | Multiply Pauly's estimates by 0.8; default `false` |
| `method` | `&[EmpiricalMethod]` | `EmpiricalMethod::from_r_name` and `r_name` convert R's names (`"Pauly_Linf"`) |
| The matrix `M` | `EmpiricalM::Estimates(Vec<MEstimate>)` | One row per estimate: its row name (`MEstimate::name`) and M (`MEstimate::m`); `None` where R has NA |
| Gislason's `data.frame(Bl, Ml)` | `EmpiricalM::SizeDependent { bl, ml }` | M at each body length |

| Method | Lines | R's formula (then `round(..., 3)`) |
| --- | --- | --- |
| `AlversonCarney` | 177-182 | `(3 * K_l)/(exp(K_l * (0.38 * tmax)) - 1)` |
| `GundersonDygert` | 189-194 | `0.03 + 1.68 * GSI`, never stored (below) |
| `Hoenig` | 195-205 | `4.22/(tmax^0.982)` (joint equation), then `exp(1.46 - 1.01 * log(tmax))` (fish equation) |
| `Lorenzen` | 206-211 | `3 * (Wwet^-0.288)` |
| `Pauly_Linf` | 212-219 | `10^(-0.0066 - 0.279 * log10(Linf) + 0.6543 * log10(K_l) + 0.4634 * log10(temp))` |
| `Pauly_Winf` | 220-227 | `10^(-0.2107 - 0.0824 * log10(Winf) + 0.6757 * log10(K_w) + 0.4627 * log10(temp))` |
| `PetersonWroblewski` | 228-233 | `1.92 * (Wdry^-0.25)` |
| `RikhterEfanov` | 234-238 | `1.521 / ( tm50 ^ 0.720) - 0.155` |
| `Roff` | 239-244 | `(3 * K_l)/(exp(K_l * tm50) - 1)` |
| `Then_tmax` | 245-249 | `4.899 * tmax^-0.916` |
| `Then_growth` | 250-254 | `4.118 * (K_l^0.73) * (Linf^-0.33)` |
| `Gislason` | 255-260 | `exp(0.55 - 1.61 * log(Bl) + 1.44 * log(Linf) + log(K_l))`, for each `Bl` |

The Rust keeps R's operand order. R's functions reach the C library as follows (R 4.6.1, with
TropFishR byte-compiled), and the Rust calls the same:

| R | Path in R | Rust |
| --- | --- | --- |
| `exp()` of one value | `EXP.OP`: C's `exp` (`FastMath1`, `eval.c`, line 5096) | `f64::exp` |
| `exp()` of a vector (Gislason, more than one `Bl`) | `math1_ari` with `Rexp` (`arithmetic.c`, line 1300): `1 + x` where `\|x\| <= 2^-26` | `rnum::exp` |
| `log()` | `LOG.OP` (one value) or `math1` (a vector): `R_log` (`arithmetic.h`, line 41), C's `log`, `-Inf` at 0, NaN below | `f64::ln` (the same at 0, -0 and below) |
| `log10()` | Not inlined by the compiler; `do_log1arg` calls `logbase` (`arithmetic.h`, line 50): C's `log10` | `f64::log10` |
| `^` | `R_POW` and `R_pow` (VBGF, reproduced behaviour 8) | `rnum::pow` |
| `round(x, 3)` | `do_Math2` calls `fround` (`src/nmath/fround.c`) | `rnum::round` |

`rnum::round` ports `fround`: it takes `x` rounded down and up to `digits` decimals (`floor(x *
10^d) / 10^d` and `ceil(x * 10^d) / 10^d`) and returns the nearer to `x`, the even one on a tie.
That is not `(x * 1000).round() / 1000`: `round(0.1235, 3)` is 0.124, because the double 0.1235
is above the half. It matched R bit for bit (sign of zero included) on 517209 values: 47019
values (20001 near-ties at the fourth decimal, others from 1e-13 to 1e13, subnormals,
negatives) at 11 values of `digits` from -2 to 320 (measured 2026-12-09).

### R behaviour reproduced on purpose

1. **The rows come in R's fixed order** (the order of the `if` blocks, lines 177-254), not the
   order of `method` (`mempirical_all_methods` names the methods in reverse).
2. **Gunderson and Dygert's estimate is never stored** (line 192 assigns it to `M`, not
   `M_mat`): its row has its name and an NA estimate, `MEstimate { m: None }`. Its `GSI` is
   still required (`mempirical_gunderson_dygert`).
3. **A duplicated method adds an NA row** (lines 170-174): the matrix has a row per element of
   `method` (plus one for Hoenig's second equation), but each method fills its rows once, so
   the rows left over stay NA, name included (`MEstimate { name: None, m: None }`;
   `mempirical_duplicates`).
4. **`schooling` multiplies Pauly's estimates by 0.8 after rounding** (lines 216-218 and
   224-226), so they are not rounded to 3 decimals (`mempirical_schooling`: 0.6552). The other
   methods ignore it.
5. **`Gislason` replaces the whole result** with its data frame of `Bl` and `Ml` (lines
   255-260), dropping the other methods' estimates; their inputs are still checked
   (`mempirical_gislason_with_others`).
6. **The inputs are checked in R's order** (lines 145-168, Gislason second), so with several
   methods lacking inputs Rust fails for the same one as R (`mempirical_stop_order`).
   RikhterEfanov needs only `tm50` (line 161; its message also names `K_l`;
   `mempirical_rikhter_efanov_old`).
7. **NA is not NULL**: an NA (NaN) input gives a NaN estimate, and zero inputs give infinite
   ones (R's `^` and `log`; `mempirical_na_inputs`, `mempirical_zero_inputs`).
8. **Rounding is R's** (`rnum::round`, above), and a negative estimate rounded to zero keeps
   R's sign (-0).
9. **Gislason's `exp()` depends on the number of body lengths**: R's own (`rnum::exp`) for
   several, C's for one (`mempirical_gislason`, `mempirical_gislason_one_length`), as in the
   VBGF (reproduced behaviours 6 and 7). The two differ only where the exponent is within
   2^-26 of 0, where M is 1 and rounds to 1.000 either way, so no case can tell them apart.

## R's random number generator (rrandom)

`ELEFAN_GA` is matched to R draw for draw (#10, option C; see "Notes for Phase 2"), so
`parrotfish_core::rrandom` ports R's generator and the `sample()`s that `GA::ga()` (GA 3.2.5) and
TropFishR's resampling (`lfqResample`) use. It ports R 4.6.1's C code and Rcpp 1.1.2's headers, as
installed in the R reference image, with R's default `RNGkind()`: `"Mersenne-Twister"`,
`"Inversion"`, `"Rejection"`. It is not TropFishR code, so the sources are R's, not the pinned
commit's.

| R (file in R 4.6.1, or Rcpp 1.1.2) | Rust | What it does |
| --- | --- | --- |
| `set.seed(seed)`: `do_setseed`, `RNG_Init`, `FixupSeeds` (`src/main/RNG.c`) | `RRng::set_seed` | 50 rounds of `69069 * seed + 1`, then 625 more fill the state; the position is set to 624 |
| `.Random.seed[-1]` | `RRng::state` | The position, then the 624 words, as R's signed integers |
| `unif_rand()`: `MT_genrand`, `fixup` (`RNG.c`) | `RRng::unif_rand` | Mersenne-Twister, tempered, times 2^-32; 0 becomes `0.5 * i2_32m1` |
| `runif(1, a, b)` (`src/nmath/runif.c`); Rcpp's `runif(n, a, b)` (`stats/random/runif.h`) | `RRng::runif` | `a + (b - a) * u`, redrawing `u` outside (0, 1) |
| `norm_rand()` with `"Inversion"` (`src/nmath/snorm.c`) | `RRng::skip_norm_rand` | Only the two draws of each value, not the value (`qnorm`) |
| `R_unif_index(dn)` with `"Rejection"`, `rbits` (`RNG.c`) | `RRng::unif_index` (crate-private) | Rejection sampling from the integers below 2^`ceil(log2(dn))`, built from 16-bit chunks |
| `sample.int(n, size, replace)`: `do_sample` (`src/main/random.c`); `do_sample2` (`src/main/unique.c`) | `RRng::sample_int` | 1-based; with replacement, or a partial shuffle, or the hash (`do_sample2`) when `sample.int`'s `useHash` is true |
| `sample.int(length(prob), size, TRUE, prob)`: `FixupProb`, `ProbSampleReplace`, `walker_ProbSampleReplace` (`random.c`) | `RRng::sample_int_prob` | 1-based; inversion over the probabilities sorted by `revsort`, or Walker's alias method when more than 200 values have `n * p > 0.1` |
| Rcpp's `sample(x, size, TRUE)`: `EmpiricalSample` (`sugar/functions/sample.h`) | `RRng::rcpp_sample_index` | 0-based; `(int)(n * unif_rand())` |
| Rcpp's `sample(x, size, TRUE, prob)`: `Normalize`, `SampleReplace`, `WalkerSample` | `RRng::rcpp_sample_prob` | 0-based; as R's, but Walker's alias method draws once per value |
| `revsort` (`src/main/sort.c`) | `revsort` (private) | Heapsort into descending order, with the identities alongside |
| `set.seed(NULL)` (none: R seeds from the clock) | `seed_from_random_bits` | A seed from 32 random bits the caller draws: the top 31 bits, 0 to 2^31 - 1 (see "ELEFAN_GA", "The seed") |

Not ported: the values of `rnorm` (R's `qnorm`; `ga()` needs only its draws), `sample()` with
`prob` and without replacement (`ProbSampleNoReplace`; nothing uses it yet), the other
`RNGkind`s and `sample.kind = "Rounding"`, a hand-set `.Random.seed`, and `set.seed(NULL)` (R
seeds from the clock; see "ELEFAN_GA", "The seed", for what the ported methods do instead).

The generator uses integer arithmetic, IEEE `+ - * /` and `floor` only, apart from
`R_unif_index`'s `log2` (reproduced behaviour 6), so it gives the same draws on every platform,
wasm32 included.

### R behaviour reproduced on purpose

1. **`ga()` draws 20 numbers before its first population.** `ga()` calls `rnorm(10)` after
   `set.seed(seed)`, only to name the columns of its summary (`GA/R/ga.R`, line 181), and each
   normal value takes two uniforms with `"Inversion"` (`snorm.c`, line 268). `ga::ga` calls
   `skip_norm_rand(10)` (`rrandom_rnorm_10`, and every `ga()` case).
2. **Rcpp's `sample()` is not R's.** It picks an index as `(int)(n * unif_rand())`, R's old
   `"Rounding"`, where R calls `R_unif_index` (at least one 16-bit chunk per draw, with
   rejection). Its Walker alias method draws `unif_rand() * n` once per value; R's draws an
   index and then a uniform. GA's selection and mutation run in C++ and draw through Rcpp
   (`rrandom_ga_mutation`, `rrandom_ga_selection_f250`).
3. **`revsort` is not stable.** Both `sample()`s sort the probabilities into descending order
   with R's heapsort and then pick by that order, so tied probabilities (tied fitness, which
   ELEFAN's score has often) come out in heapsort's order. `revsort` follows R's loop line for
   line (`rrandom_prob_p100`, `rrandom_ga_selection_f40`).
4. **`runif(n, a, a)` returns `a` and draws nothing**, in R and in Rcpp: a parameter fixed by
   `low_par == up_par` shifts every later draw (`rrandom_runif_equal`). A non-finite bound or
   `b < a` gives NaN, also without drawing (`rrandom_runif_reversed`; R warns "NAs produced").
5. **`R_unif_index(1)` still draws** (one 16-bit chunk, masked to 0), so `sample(1, k, TRUE)`
   advances the stream (`rrandom_sample_replace_1`).
6. **`R_unif_index` takes `bits = (int) ceil(log2(dn))`** (`RNG.c`, line 898). For `dn` just
   above a large power of two, `log2` rounds to the integer below: `log2(2^49 + 1)` is 49, so R
   draws 49-bit numbers and never returns `2^49`. `unif_index` calls `f64::log2` as R calls C's
   (`rrandom_sample_replace_2p49p1`; counting the bits of `dn - 1` instead fails it).
7. **`sample.int` hashes for large `n`.** Its default `useHash` (`n > 1e7`, without replacement,
   no `prob`, `size <= n/2`) calls `do_sample2`, which redraws a duplicate up to 100 times and
   keeps the 100th. `sample_int` does the same (`rrandom_sample_hash_2e7`,
   `rrandom_sample_hash_3e9`). The hash and the partial shuffle give the same values unless a
   draw repeats, which these cases don't reach, so the cases document R's path rather than test
   it.
8. **`FixupProb` sums the positive probabilities left to right in double**; Rcpp's `Normalize`
   sums all of them, zeros included, which gives the same double.

## GA::ga() (ga)

`parrotfish_core::ga` ports `ga(type = "real-valued")` of the R package GA 3.2.5 (the version
in the R reference image; `R/ga.R`, `R/miscfun.R`, `R/gaControl.R` and `src/genope.cpp` of the
CRAN tarball), with its default operators, which run in C++ (`gaControl("useRcpp")` is
`TRUE`). It is not TropFishR code, so the sources are GA's, not the pinned commit's. It started
as the test-only replay of #10's spike, and the `rrandom` family's four `ga()` runs now go
through it.

| GA 3.2.5 | Rust | What it does |
| --- | --- | --- |
| `ga(type = "real-valued", fitness, lower, upper, popSize, pcrossover, pmutation, elitism, maxiter, run, maxFitness, monitor, seed)` | `ga(fitness, lower, upper, &GaOptions, &mut RRng, &mut monitor)` | The loop below. `seed = s` is `RRng::set_seed(s)`; `seed = NULL` continues the generator passed |
| `elitism = base::max(1, round(popSize*0.05))` | `default_elitism`, `GaOptions::elitism` | R's `round()`, halves to even |
| `ga()`'s `stop()`s (lines 49-64, 97-98) | `GaOptions::check` | In R's order |
| `gareal_Population_Rcpp` | `population` | `Rcpp::runif(popSize, lower[j], upper[j])`, column by column |
| `gareal_lsSelection_Rcpp` | `ls_selection` | Linear scaling (factor 2), then Rcpp's `sample(prob)` with replacement. The mean is Rcpp's `mean()`, two passes in long double like R's (`rnum::mean`) |
| `gareal_laCrossover_Rcpp` | `la_crossover` | `a = Rcpp::runif(n)`; children `a*x + (1-a)*y` and `a*y + (1-a)*x` |
| `gareal_raMutation_Rcpp` | `ra_mutation` | One variable, picked by Rcpp's `sample()`, drawn anew between its bounds |
| `gaSummary` (`max`, `mean`) | `GaSummary` | Over the fitness values that are not missing; `mean` is R's (`rnum::mean`) |
| `garun` | `garun` (private) | Generations whose best fitness is within `gaControl("eps")` (2^-26) of the best so far |
| `monitor(object)` | `GaMonitor` (`NoMonitor`, or any `FnMut(&GaGeneration) -> ControlFlow<()>`) | Sees each generation; Rust's monitor can also stop the run (`GaStop::Cancelled`) |
| The `ga` object: `iter`, `fitnessValue`, `solution`, `population`, `fitness`, `summary` | `Ga` (and `stop`, why the run stopped) | |

The loop, with the lines of `R/ga.R`:

1. `set.seed(seed)` (177), then `rnorm(10)` (181), only to name the summary's columns: 20 draws.
2. The first population (217).
3. Each generation (221-373): evaluate the fitness where it is missing (228); the summary
   (300); the monitor (304); stop when `run` generations had the best fitness so far, the best
   fitness reaches `maxFitness`, or after `maxiter` generations (307-311); sort by fitness
   (313); selection (318-331); crossover (334-347); mutation (350-361); elitism (364-371).
4. The solution (415-422): the individuals with the best fitness; if more than one, rounded to
   multiples of 2^-26 and made unique.

Fitness evaluation is in one place (`evaluate`), between the draws: the fitness function draws
nothing, so `ga_parallel` (#14) evaluates a generation's missing fitness values in parallel and
gives the same run as `ga` (see "Performance"). The fitness function is `Fn(&[f64]) ->
Result<f64>`; its first error stops the run, as R stops at the first individual whose fitness
function stops (with `ga_parallel`, the first in the population's order). A missing fitness
(R's `NA`) is NaN.

Not ported: the binary and permutation types, the other operators, `suggestions`, `optim`
(local search), `keepBest`, `updatePop`, `postFitness`, a `pmutation` function
(`GA::ga_pmutation`, used in one of the ELEFAN vignette's examples), `names`, and `parallel`
(R's runs differ with it; `ga_parallel` is not R's `parallel`).

### R behaviour reproduced on purpose

1. **The hidden `rnorm(10)`** (rrandom, reproduced behaviour 1): every case of `elefan_ga` and
   every `ga` case of `rrandom`.
2. **Only individuals whose fitness is missing are evaluated** (line 228). Selection copies the
   fitness of the individuals it picks (`gareal_lsSelection_Rcpp` returns `fitness[sel]`),
   crossover and mutation set their children's to NA, and elitism copies the elites'. An
   individual whose fitness function returns NA is evaluated again at every generation.
3. **Crossover reads the population as selection left it** (`object@population`, updated only
   after the loop, line 345), and mutation as crossover left it.
4. **`pcrossover = 0` skips the mating draws, and `pmutation = 0` the mutation draws**
   (`is.function(crossover) & pcrossover > 0`, line 334; `pm > 0`, line 351); `elitism = 0`
   skips elitism (`elefan_ga_no_crossover`, `elefan_ga_no_elitism_no_mutation`). With an odd
   `popSize`, the last individual of `sample(1:(2*floor(popSize/2)))` never mates
   (`elefan_ga_odd_popsize`).
5. **`order()` is stable, with missing values last** (R's radix sort), in both sorts: the
   population by decreasing fitness before selection, and by increasing fitness for elitism.
   Ties are common, since ELEFAN's score has plateaus.
6. **Elitism takes the best *distinct* individuals of the sorted population**
   (`which(!duplicated(PopSorted, margin = 1))`, rows compared exactly), with their fitness,
   and puts them where the worst fitness is, missing fitness last. With fewer distinct
   individuals than `elitism`, R's `PopSorted[NA,]` puts rows of NA in, and so does Rust.
7. **`garun` counts every generation within 2^-26 of the best so far, not the last ones in a
   row**, and the count starts at 1 (`object@run`), so `run = 1` stops after the first
   generation. With elitism the best fitness never falls, so in practice the two agree.
8. **The stopping rules run after the summary and the monitor** (lines 300-311), in the order
   `run`, `maxFitness`, `maxiter`.
9. **The default elitism rounds halves to even**: `round(2.5)` is 2 for `popSize = 50`
   (`elefan_ga_options`; `f64::round` gives 3 and fails it).
10. **Several best individuals are rounded to multiples of 2^-26 and made unique** (lines
    418-422): `round(solution/eps)*eps` with R's halves-to-even `round()`. A single best
    individual is not rounded. Elitism usually leaves copies of the best individual, so most
    runs reach this rounding even when one solution comes out (10 of the 21 `elefan_ga` cases
    and three `rrandom` runs fail without it).
11. **`max()` and `min()` keep the first of equal values** (`rmax`, Rcpp's `min()`): this
    only shows for -0 and 0.

## lfqFitCurves

`FitCurvesData::new(lfq, restructured)` then `.fit(&GrowthParams, FitCurvesOptions { agemax,
flagging_out })` port `lfqFitCurves(lfq, par, agemax, flagging.out)` (`R/lfqFitCurves.R`, lines
115-219 at the pinned commit), without plotting (`draw`, `lty`, `lwd`, `col`, `tincr`; the web
app draws the curves from `lt` and `anchors`). `lfq_fit_curves` does both in one call.
`FitCurvesData` holds what depends on the data alone (sampling times, bin limits, scores,
peaks), so a fit builds it once and scores each parameter set with `fit`. The optimisers call
`FitCurvesData::score` instead, which gives `fit`'s `ESP`, `fASP`, `fESP`, `agemax` and
`ncohort` bit for bit without building the curve points (see "Performance").

| R | Rust | Meaning |
| --- | --- | --- |
| `par$Linf`, `K`, `t_anchor`, `C`, `ts` | `GrowthParams::linf`, `k`, `t_anchor`, `c`, `ts` | The growth parameters scored. `GrowthParams::new` leaves out `C` and `ts` (0, `VBGF`'s defaults); `Default` is R's default `par` |
| `agemax` | `FitCurvesOptions::agemax` | Oldest relative age drawn; `None` for R's default |
| `flagging.out` | `FitCurvesOptions::flagging_out` | Count each positive peak at most once; default `TRUE` |
| `lfq$Lt` | `FitCurves::lt` (`CurvePoint`: `t`, `lt`, `cohort`, `rel_age`) | Curve points; `cohort` is 0-based, R's `ct` 1-based |
| `tAs` | `FitCurves::anchors` | Anchor times of the cohorts (not returned by R) |
| `hit` | `FitCurves::hit` | Cells scored and how often (internal in R) |
| `agemax`, `ncohort` | `FitCurves::agemax`, `ncohort()` | |
| `ESP`, `fASP`, `fESP` (`Rn_max`) | `FitCurves::esp`, `fasp`, `fesp` (`rn_max()`) | `ESP = sum(rcounts * hit)`, `fASP = ESP/ASP`, `fESP = 10^(ESP/ASP)/10` |

The steps, with R's line numbers:

1. **agemax** (123): `ceiling((1/-K) * log(1 - (Linf*0.95)/Linf))` unless given.
2. **Anchors** (130-134): `ncohort <- agemax + ceiling(diff(range(yeardec)))`; anchors at
   `seq(floor(tmax - ncohort), floor(tmax), by = 1) + (t_anchor + 1e6) %% 1`, kept where
   below the last sampling time `tmax`; `ncohort` becomes the number kept.
3. **Curves** (138-157): for each anchor, the times `t = c(yeardec, tmax + 0.2)` whose relative
   age is in `(0, agemax]`, passed to `VBGF` with `t_anchor` set to the anchor.
4. **Trim** (164): points with a negative (or NaN) length are dropped.
5. **Bins** (171-174): limits halfway between neighbouring mid-lengths; the first and last bins
   reach as far out as their inner neighbour's half-width.
6. **Hits** (180-187): per sample, the points at its time are binned with `findInterval` and
   counted with `tabulate`; without `flagging.out`, every count above 0 becomes 1.
7. **Flagging out** (192-203): a positive peak hit more than once counts once, at its highest
   score.
8. **Score** (206-208): `ESP <- sum(Fs * hit, na.rm = TRUE)` (`rnum::sum`), `fASP`, `fESP`
   (`rnum::pow` for R's `^`).

### R behaviour reproduced on purpose

1. **The score is `fESP = 10^(ESP/ASP) / 10`** (line 208), what ELEFAN maximises, not `ESP/ASP`
   as in the project brief; that is `fASP`.
2. **`t_anchor` keeps only its fraction, less about 20 bits** (line 132): `(t_anchor + 1e6) %% 1`
   rounds `t_anchor` to a multiple of 2^-33 (about 1.2e-10 years), so `t_anchor = 0.1` anchors
   at 0.09999999997671694, and -0.3 and 1.7 anchor where 0.7 does (`fitcurves_anchor_negative`,
   `fitcurves_anchor_above_1`). R's `%%` for doubles (R 4.6.1, `arithmetic.c`, `myfmod`)
   computes `x - floor(x)` in long double and rounds it once; `x - x.floor()` in double rounds
   once to the same value for every `x = t_anchor + 1e6`. Anchoring at `t_anchor` itself fails 3
   of the reference cases.
3. **The default `agemax` divides `Linf * 0.95` by `Linf`** (line 123), which is not always 0.95
   in floating point; it can only matter where `ceiling` is at a whole number. A given `agemax` is
   used as it is, fractions too (`fitcurves_agemax_fraction`).
4. **The anchors come from R's `seq()`** (`seq.default`): it stops when the number of cohorts is
   infinite or NaN (`K = 0` gives `agemax = Inf`), negative enough to reverse the sequence (a
   negative `agemax`), or above 2^31 - 1 (`K = 1e-12`). `seq_by_one` in `fit_curves.rs` follows
   `seq.default`'s checks in its order.
5. **With no anchor before the last sample, `seq(ncohort)` is `c(1, 0)`** (line 140), but
   neither iteration selects a time (`tAs[1]` is NA, `tAs[0]` empty), so there are no curves and
   `ESP = 0`, `fESP = 0.1` (`fitcurves_anchor_na`, with `t_anchor = NA`; `fitcurves_no_cohort`).
6. **A relative age of 0 is not a curve point** (line 143, `rel.age > 0`): with `t_anchor = 0`,
   synLFQ5's samples on 1 January are not on the curve anchored there
   (`fitcurves_anchor_on_sample`).
7. **The extra time `tmax + 0.2`** (line 138) gives curve points (in `lt`, for plotting) that no
   sample can hit.
8. **`VBGF` is called once per cohort, with exactly the times selected** (line 147): a cohort
   with one time takes C's `exp` and `sin` (VBGF, reproduced behaviour 7). `length_at_age` gets
   the same vector.
9. **Negative lengths are dropped, and so are NaN ones** (line 164, `which(Lt$Lt >= 0)`): with
   `C > 1` the curve shrinks at times and goes below 0 (`fitcurves_negative_lengths`).
10. **Bins are closed on the left, and points outside the limits are dropped** (lines 182-183):
    `findInterval` puts a length on a limit in the upper bin, so a length of exactly 0 (a curve
    3e-12 years after its anchor) is in a first bin that starts at 0 (`fitcurves_length_zero`).
    Uneven bins follow `diff(midLengths)` (`fitcurves_uneven_bins`).
11. **Points are matched to samples by exact equality of times** (line 182, `Lt$t ==
    yeardec[j]`): the curve times are copies of the sampling times, never recomputed, so a
    repeated date gets the same points as its twin (`fitcurves_unordered_dates`).
12. **`hit` counts curves, and flagging out only touches positive peaks** (lines 192-203): a
    cell outside the peaks (a trough, or a zero score) crossed by two curves counts twice even
    with `flagging.out`. A positive peak hit more than once is reset to a single 1 at its
    highest score (`which.max`: the first maximum), which need not be a cell any curve hit; a
    peak hit exactly once counts the cell hit, which need not be its highest. Without
    `flagging.out` every cell hit counts once, so a peak crossed in two cells counts twice.
13. **`ASP = 0` gives `fASP = fESP = NaN`** (0/0, `fitcurves_no_peaks`).
14. **One length class stops R** (line 182): `bin.width` is empty, the limits are NA, and
    `findInterval` refuses them (`fitcurves_one_length_class`). The check runs after the curves
    are drawn, as in R, so a NaN `Linf` stops in `VBGF` first.

### The mock data, scored by hand

`fitcurves_mock` scores the mock data of "lfqRestructure" (`MA = 3`) with `Linf = 20`, `K = 1`,
`t_anchor = 0.5`. The bins run from 10 to 17; the samples are at 2024 + 14/366, 45/366 and
74/366. `agemax = ceiling(-log(0.05)) = 3`, and the samples span 0.16 years, so `ncohort = 3 +
1 = 4`: anchors 2020.5 to 2023.5 (2024.5 is after the last sample).

| Cohort | Lengths at the three samples | Cells hit |
| --- | --- | --- |
| 2020.5 | none: every relative age is above 3 | |
| 2021.5 | 18.42, 18.55, 18.66 | none: above 17 |
| 2022.5 | 15.70, 16.05, 16.35 | 15.5 on 15 January, 16.5 on 15 February and 15 March |
| 2023.5 | 8.32, 9.27, 10.09 | 10.5 on 15 March |

`ESP = 17/52 + 0 + 12/221 + 257/442 = 851/884` (the second sample scores 0 everywhere), and
`fASP = 851/1735` (`ASP = 1735/884`). No peak is hit twice, so `flagging.out` changes nothing
(`fitcurves_mock_noflag`). R's output and the unit test agree.

## ELEFAN_GA

`elefan_ga(lfq, &ElefanGaOptions, seed, &mut monitor)` ports `ELEFAN_GA(lfq, ..., seed)`
(`R/ELEFAN_GA.R`, lines 165-319 at the pinned commit) with `parallel = FALSE`, without plots
(`plot`, `plot.score`) or the console message. It runs `ga()` (see "GA::ga() (ga)") on
`lfqFitCurves`'s score, so with the same data, settings and seed it gives TropFishR's estimates
bit for bit (#10, option C). `elefan_ga_with_rng` is `ELEFAN_GA(seed = NULL)` after the generator
has been set: it continues an `RRng`, as `elefan_ga_boot` does after `lfqResample` (see
"ELEFAN_GA_boot").

| R | Rust | Meaning |
| --- | --- | --- |
| `seasonalised` | `ElefanGaOptions::seasonalised` | Fit `C` and `ts` too; default `FALSE` |
| `low_par`, `up_par` | `low_par`, `up_par` (`PartialGrowthParams`: an `Option` per parameter) | The bounds; a parameter left out takes its default |
| `popSize`, `maxiter`, `run`, `pmutation`, `pcrossover`, `elitism` | `pop_size`, `maxiter`, `run`, `pmutation`, `pcrossover`, `elitism` | 100, 200, 50, 0.1, 0.8, `None` (`max(1, round(popSize*0.05))`) |
| `MA`, `addl.sqrt`, `agemax`, `flagging.out` | `ma`, `addl_sqrt`, `agemax`, `flagging_out` | As `lfqRestructure` and `lfqFitCurves`: 5, `FALSE`, `NULL`, `TRUE` |
| `seed` | `seed` (`i32`, required) | See "The seed" |
| `monitor` | `monitor` (`GaMonitor`) | Progress and cancellation |
| `min`, `max` (internal) | `ElefanGaOptions::bounds`; `ElefanGa::lower`, `upper` | The bounds searched |
| `par` (`Linf`, `K`, `t_anchor`, `C`, `ts`, `phiL`) | `ElefanGa::par` (`GrowthParams`; `C = ts = 0` when not seasonalised), `phi_l` | |
| `Rn_max`, `fESP` | `rn_max` | `fit@fitnessValue` |
| `ncohort`, `agemax` | `ncohort`, `agemax` | From `lfqFitCurves` at `par` |
| `rcounts`, `peaks_mat`, `ASP` | `restructured` | |
| `fit@summary` (plotted by `plot.score`) and the rest of `fit` | `ga` (`Ga`): `summary` (best and mean per generation), `solution`, `population`, `iter`, `stop` | R does not return `fit` |
| (none) | `seed` (`Option<i32>`) | The seed the run started from; `None` from `elefan_ga_with_rng` |

The steps, with R's line numbers:

1. **Bounds** (185-231): each bound given, or its default: `Linf` 0.5 and 1.5 times the last
   mid-length, `K` 0.01 and 1, `t_anchor`, `C` and `ts` 0 and 1. `ga()` searches `Linf`, `K`,
   `t_anchor`, then `C` and `ts` when seasonalised (254-255, 271-272).
2. **Restructure** (234): `lfqRestructure(lfq, MA, addl.sqrt)`.
3. **Fit** (253-291): `ga()` maximising `lfqFitCurves(lfq, par = list(Linf = par[1], K = par[2],
   t_anchor = par[3], C = par[4], ts = par[5]), agemax, flagging.out)$fESP` (`sofun`), or the
   same with `C = 0, ts = 0` (`fun`). `FitCurvesData` is built once; the fitness is
   `FitCurvesData::score(..).fesp`, evaluated in parallel with the `parallel` feature (see
   "Performance").
4. **Result** (268-312): `par` is the first solution, `fit@solution[1,]`; `lfqFitCurves` at
   `par` gives `ncohort` and `agemax`; `phiL = log10(K) + 2 * log10(Linf)`; `Rn_max` is `ga()`'s
   best fitness.

### R behaviour reproduced on purpose

1. **The default `Linf` bounds come from the last mid-length** (`classes[n_classes]`, line
   187), not the largest count's (`elefan_ga_defaults_alba`, `elefan_ga_defaults_synLFQ5`).
2. **`low_par == up_par` fixes a parameter and draws nothing for it** (`runif(a, a)`; rrandom,
   reproduced behaviour 4), so every later draw shifts (`elefan_ga_fixed_ts`).
3. **`Rn_max` is the fitness of the unrounded solutions, while `ncohort` and `agemax` come from
   `lfqFitCurves` at the rounded `par`** (lines 298-312). Rounding to 2^-26 could in principle
   move a curve across a bin limit, so `Rn_max` need not be the score of `par`; in the 17
   cases that run, it is (checked by hand, 2026-12-09).
4. **Without `seasonalised`, the fitness passes `C = 0, ts = 0` and `par` has no `C` or `ts`**
   (lines 244-249, 290): `lfqFitCurves` then uses `VBGF`'s defaults, 0, the same. Rust's `par`
   has `c = ts = 0`.
5. **`ga()`'s checks run after `lfqRestructure`**: an even `MA` stops before a bad `maxiter`,
   and `ga()` checks its settings before `set.seed()`.

### The seed

R's `seed = NULL` seeds from the clock, so its run cannot be reproduced. #10 decided that the
ported APIs take an optional seed and, without one, draw a seed and report it. `parrotfish-core`
cannot draw entropy on `wasm32-unknown-unknown` without a wasm-specific dependency (`getrandom`
with its JavaScript backend), so the core **requires** the seed (`elefan_ga`'s `seed: i32`)
and reports it (`ElefanGa::seed`), and the bindings draw one when their caller gives none:
32 random bits from the operating system in Python (`secrets.randbits`; #17, see "Python
API"), from `crypto.getRandomValues` in the browser (#16, #18), turned into a seed by `rrandom::seed_from_random_bits` (0 to 2^31 -
1, never R's NA), so both bindings make the same seed from the same bits.

### Progress and cancellation

`ga()` calls its monitor once per generation, after the fitness is evaluated and summarised
and before the stopping rules, where R calls `monitor(object)`. The monitor gets a
`GaGeneration`: the generation and `maxiter`, its best and mean fitness, the `run` count, the
population and its fitness. Returning `ControlFlow::Break(())` stops the run there, with
`GaStop::Cancelled`; the result is exactly that of a run with `maxiter` set to that generation
(a unit test checks). Python's `fit_ga` calls a `progress` callback and checks for Ctrl-C (see
"Python API", "The seed, progress and Ctrl-C"). JavaScript's `elefanGa` takes the same
`progress` (returning `false` stops); its Web Worker posts the progress, and stops early on a
`stop` message (see "Fitting in a Web Worker"). A generation of `ELEFAN_GA` with
`popSize = 100` takes milliseconds, so cancelling between generations is prompt.

`ga::GaRun` is the same loop a generation at a time (#59), for a caller that stops between
generations without a monitor (the Web Worker, which returns to its event loop between them).
It carries the population, its fitness, the summary, `best`, the `run` count and the stop
between calls; the generator is the caller's, passed to each step. `ga()` is a `GaRun` stepped
to its end, so the two are the same code. Each step breeds the generation from the last one
(selection, crossover, mutation, elitism) at its start, then evaluates and summarises it, calls
the monitor and checks the stopping rules: so a run stopped between steps has made exactly the
draws of a run with `maxiter` set to its last generation, and `GaRun::result` gives that run's
result with `GaStop::Cancelled`. `elefan::ElefanGaRun` wraps it with what `ELEFAN_GA` sets up
(the bounds, the restructured data, the generator seeded with `seed`) and owns them, so the
WebAssembly binding can keep it between calls; `finish()` before any step runs the first
generation. Unit tests check that a stepped run equals `ga()` and `elefan_ga` bit for bit
(result, every generation the monitor sees, the generator's state), and that one stopped
between steps equals a run stopped by the monitor at the same generation.

## lfqCreate

`lfq_create(&Measurements, &CreateOptions)` ports `lfqCreate(data, Lname, Dname, Fname,
bin_size, Lmin = Lmin, length_unit, plus_group, aggregate_dates)` (`R/lfqCreate.R`, lines 53-173
at the pinned commit): it bins individual length measurements into length-frequency data, an
`LfqData`. `species`, `stock`, `comment`, `plot` and the interactive plus group (`plus_group =
TRUE`, which asks on the console) are not ported.

| R | Rust | Meaning |
| --- | --- | --- |
| `data[[Dname]]`, `data[[Lname]]`, `data[[Fname]]` | `Measurements::dates`, `lengths`, `frequencies` | One row per measurement; without frequencies each counts once |
| `bin_size` | `CreateOptions::bin_size` | Width of the length classes, in cm; default 1 (the R documentation says 2, the code 1) |
| `Lmin` | `CreateOptions::lmin` | Lower end of the first class; default 0 |
| `length_unit` | `CreateOptions::length_unit` (`LengthUnit::Cm`, `Mm`, `M`) | Unit of the lengths; default `"cm"` |
| `aggregate_dates` | `CreateOptions::aggregate_dates` | One sample per month, dated the 15th; default `FALSE` |
| `plus_group = c(TRUE, pg)` | `CreateOptions::plus_group: Some(pg)` | The class with mid-length `pg` collects its own and every larger class; default none |
| `midLengths`, `dates`, `catch` | `LfqData::mid_lengths()`, `dates()`, `catch()` | The result |

The steps, with their lines in `lfqCreate.R`:

1. Lines 70-71: convert the lengths to cm (`* 100` for m, `/ 10` for mm).
2. Lines 74-84: drop lengths of 0 (after the conversion), missing lengths and missing dates;
   order the measurements by date (stably, so a date's measurements keep their order).
3. Lines 87-89: the sample of a measurement is its date, or the 15th of its month.
4. Lines 92-93: the breaks `seq(Lmin, max(length) + bin_size, by = bin_size)`, and the
   mid-lengths `breaks + bin_size/2` (`seq_by` follows `seq.default` of R 4.6.1).
5. Lines 95-99: `aggregate()` sums the frequencies per sample and length.
6. Lines 102-125: per sample, count the lengths of each class (from its break up to the next,
   and for the last from its break up), sum their frequencies per class with `aggregate()`, and
   `merge()` the sums onto the breaks; classes without lengths, and missing sums, are 0.
7. Lines 128-160: the plus group sums its own and every larger class (`colSums`) and drops the
   larger ones.

The sums are R's `sum()` and `colSums()` (`rnum::sum`). Frequencies are usually whole numbers, so
any order of summation gives the same counts; `rnum::sum` keeps them identical for fractional
ones too.

### R behaviour reproduced on purpose

1. **The breaks are `Lmin + i * bin_size`**, not a running sum, with `seq()`'s fuzz: `n =
   as.integer((to - from)/by + 1e-10)`, and the last break cut back to `to` by `pmin()`. Where
   `bin_size` is not exact in binary, a length on a nominal break falls on the side the
   multiplication decides: with `bin_size = 0.1`, `6 * 0.1` is 0.6000000000000001, so a length
   of 0.6 is in the class from 0.5 (`lfqcreate_seq_fuzz`, `lfqcreate_example_bin01`,
   `lfqcreate_cohorts_bin03`, `lfqcreate_cohorts_m_bin01`). The classes run to the largest
   length plus `bin_size`, so the last one is usually empty.
2. **Lengths are converted before anything else** (lines 70-71), so the conversion decides
   which side of a break a length is on: 0.2 m is 20.000000000000004 cm, above the break 20,
   and 0.29 m is 28.999999999999996 cm, below 29 (`lfqcreate_cohorts_m_bin01`).
3. **Lengths of 0 are dropped, but not negative lengths, nor lengths below `Lmin`.** Those are
   in no class, so `aggregate()` gets fewer class labels than lengths, and R stops with
   "arguments must have same length" (`lfqcreate_negative_length`,
   `lfqcreate_lmin_above_length`).
4. **Lengths are grouped by `as.character()`** (`aggregate()` groups with `factor()`): lengths
   equal to 15 significant digits are one length, the length of the group's first measurement in
   the order of the data, and are binned by it. 9.999999999999998 and 10 go to the class below
   10 in a sample where 9.999999999999998 comes first, to the class from 10 otherwise
   (`lfqcreate_digits`). The text is R's, long-double rounding included
   (`rnum::as_character_key`, on `rformat::as_character`): 7.395866935114495, just below the
   15-digit tie, is `"7.3958669351145"` and groups with the length 7.3958669351145
   (`lfqcreate_long_double_join`), and 6.909040758077305, just above one, is
   `"6.9090407580773"` and does not group with 6.90904075807731 (`lfqcreate_long_double_split`),
   where correctly rounded 15 digits would do the opposite. See "R's as.character and as.numeric
   of doubles (rformat)".
5. **A missing frequency makes its whole class 0 in that sample**, not just its measurement:
   `sum()` gives NA, and line 125 sets NA counts to 0 (`lfqcreate_boundaries`).
6. **Class labels are grouped by `as.character()` too**, and `merge()` matches them exactly:
   breaks equal to 15 significant digits (classes narrower than that) give all their fish to the
   first of them that has fish. No reference case reaches this; a unit test does.
7. **The plus group is rounded to 15 significant digits** (`as.numeric(as.character(...))`,
   line 147) before it is compared exactly with the mid-lengths: 15.750000000000002 selects the
   class 15.75 (`lfqcreate_plus_group_digits`), and with `bin_size = 0.1` the mid-length
   15.750000000000002 can be selected by no plus group, so R stops with "argument of length 0"
   (`lfqcreate_example_bin01_plus`). `as.numeric()` reads the text back in long double
   (`rnum::as_numeric_as_character`, on `rformat::as_numeric`): `"2.05766728597088"` is
   2.0576672859708802, one ulp above the nearest double, and selects the mid-length R reads from
   the same text (`lfqcreate_long_double_plus`).

### The boundary data, worked by hand

`reference/input/lfqcreate_boundaries.csv` (case `lfqcreate_boundaries`, and the unit tests in
`lfq/create.rs`), with `Lmin = 10` and `bin_size = 1`: the largest length is 14.999, so the
breaks are `seq(10, 15.999, 1)`, 10 to 15, and the mid-lengths 10.5 to 15.5. The zero length,
the missing length and the missing date are dropped.

| Sample | Lengths (frequency) | Counts, 10.5 to 15.5 |
| --- | --- | --- |
| 2024-01-10 | 10 (2), 10.5 (3), 11 (1), 12.25 (1 + 2), 14.999 (1) | 5, 1, 3, 0, 1, 0 |
| 2024-02-05 | 11 (1), 13 (2), 13.5 (NA), 14 (1) | 0, 1, 0, 0, 1, 0 |
| 2024-03-01 | 12.5 (NA) | 0, 0, 0, 0, 0, 0 |

Lengths on a break (10, 11, 13, 14) are in the class above it. The class 13.5 of 2024-02-05 is
0, although 13 has 2 fish, because 13.5 has a missing frequency. With the plus group 13.5, the
class 13.5 has 1 and 1 (`lfqcreate_boundaries_plus`).

## lfqModify

`lfq_modify(&LfqData, &ModifyOptions)` ports `lfqModify(lfq, bin_size, aggregate, plus_group,
minDate, maxDate, years, Lmin, Lmax)` (`R/lfqModify.R`, lines 48-485 at the pinned commit): it
subsets length-frequency data by date and length, re-bins it into wider length classes, sums its
samples per year, quarter or month, and adds a plus group. Not ported: `par` (growth parameters
carried along, and the `"Linf"` plus group they allow), `vectorise_catch` (the aggregation by
year, with a check that the catch is a matrix), `lfq2` (combining two data sets) and the
interactive plus group (`plus_group = TRUE`).

| R | Rust | Meaning |
| --- | --- | --- |
| `lfq` | `&LfqData` | The data |
| `bin_size` | `ModifyOptions::bin_size` | Width of the new length classes, which start at 0; default `NA`, none |
| `aggregate` | `ModifyOptions::aggregate` (`Aggregate::Year`, `Quarter`, `Month`) | Sum the samples per year (dated 1 January), quarter (the 15th of February, May, August, November) or month (the 15th); default `NA` |
| `plus_group = pg` | `ModifyOptions::plus_group: Some(pg)` | The class with mid-length `pg` collects its own and every larger class; default `FALSE`, none |
| `minDate`, `maxDate` | `ModifyOptions::min_date`, `max_date` | Keep the samples from, and up to, these dates; default `NA` |
| `years` | `ModifyOptions::years` | Keep the samples of these years; default `NA`; empty keeps them all, as R does for `NA` and `numeric(0)` |
| `Lmin`, `Lmax` | `ModifyOptions::lmin`, `lmax` | Keep the classes with mid-lengths from, and up to, these; default `NA` |
| `res$midLengths`, `res$dates`, `res$catch` | `LfqData` | The result |

`None` is R's `NA`; NaN in `bin_size`, `lmin` and `lmax` is too (R's `is.na(NaN)` is `TRUE`).
The steps, with their lines in `lfqModify.R`, in R's order whatever the order of the options:

1. Line 79: missing counts become 0.
2. Lines 82-98: keep the samples from `minDate`, up to `maxDate`, and of `years` (`format(dates,
   "%Y") %in% years`).
3. Lines 100-110: keep the classes from `Lmin` and up to `Lmax`.
4. Lines 180-247: re-bin. The breaks are `seq(0, max(midLengths) + bin_size, by = bin_size)` and
   the new mid-lengths `breaks + bin_size/2` (`modify::rebin_breaks`, with the width check of
   line 183; shared with `catchCurve`'s `binSize`, whose `rebinCatch` runs the same two lines);
   each sample's mid-lengths are binned as `lfqCreate` bins lengths (`create::bin_sample` and
   `create::seq_by`, shared: the same R code, with its quirks, `lfqCreate`'s reproduced
   behaviours 1, 4 and 6); then the empty classes at both ends are dropped.
5. Lines 253-368: aggregate. `by(t(catch), <key>, FUN = colSums)` sums the samples of each year,
   quarter or month, in their order (`rnum::sum`, as `colSums()` sums in long double); then the
   empty classes at both ends are dropped.
6. Lines 370-442: the plus group, rounded to 15 significant digits and read back as in
   `lfqCreate` (`rnum::as_numeric_as_character`, `lfqmodify_long_double_plus`), must be a
   mid-length; its class gets the counts of every
   larger class, which are dropped.

### R behaviour reproduced on purpose

1. **`minDate` takes the missing counts back.** Line 83 subsets `lfq$catch`, not the `catch`
   whose NAs line 79 set to 0, so with `minDate` the missing counts stay missing (the other
   subsets keep line 79's zeros). Re-binning then counts a class with a missing count as 0
   (`catch_mat[is.na(catch_mat)] <- 0`, as in `lfqCreate`); the aggregation and the plus group
   give NA (`lfqmodify_fractions_mindate`, `_mindate_year`, `_mindate_bin2`, `_mindate_plus`;
   `lfqmodify_fractions_maxdate` without `minDate`).
2. **R drops the catch to a vector, and what it does next depends on it.** Subsetting a matrix to
   one sample or one length class (`catch[, i]`, `catch[i, ]`, `catch[lowRow:upRow, ]`) drops it
   to a vector, and the aggregation's data frame drops when it has one column. The Rust keeps
   R's three shapes (`Catch::Matrix`, `Frame`, `Vector`) and takes R's path for each:
   - a vector cannot be subset again: R stops with "incorrect number of dimensions"
     (`lfqmodify_alba_one_sample_lmin`; `Error::CatchIsVector`);
   - a vector is not aggregated (`is.matrix(catch)` is `FALSE`), so its date stays
     (`lfqmodify_alba_one_sample_month`, `lfqmodify_one_sample_bin2_month`,
     `lfqmodify_alba_one_class_year`), while a matrix of one sample is aggregated, and dropped to
     a vector once its empty classes go (`lfqmodify_one_sample_year`);
   - the plus group of a vector works (`lfqmodify_alba_one_sample_plus`,
     `lfqmodify_one_sample_bin2_plus`), but that of a matrix fails where `catch[1:pg, ]` drops it
     (one column, or the first class as the plus group) and `catch[pg, ]` then stops
     (`lfqmodify_alba_plus_first`, `lfqmodify_one_sample_plus`, `lfqmodify_zero_year_plus`,
     `lfqmodify_zero_year_plus_last`); a data frame of several columns does not drop, so its
     first class can be the plus group (`lfqmodify_alba_month_plus_first`).
3. **The aggregated dates are in the order of the samples, the columns in the order of the
   groups.** `by()` sorts the groups (`as.factor()`), but the dates are `unique()` of the
   samples' years, quarters or months. When the samples are out of order, the columns and the
   dates disagree (`lfqmodify_fractions_year`, `_quarter`, `_month`).
4. **Empty classes are dropped at both ends after re-binning and after aggregating** (lines
   219-238 and their copies), but only when some count is not 0: data of zeros keeps every class
   (`lfqmodify_zero_bin`, `lfqmodify_zero_year`). After `minDate`, a row whose only counts that
   are not 0 are missing counts as empty (`rowSums(c_dat, na.rm = TRUE)`); counts that are all
   0 or missing make `if(any(c_dat != 0))` an `if(NA)`, and R stops
   (`lfqmodify_missing_year`; `Error::AggregatedCountsMissing`).
5. **The plus group adds the sum of the larger classes to its own count**: `catch[pg] +
   sum(catch[(pg+1):n])`, or `catch[pg] + catch[pg+1]` when one class is larger (lines
   420-440). `lfqCreate` sums the plus group with its larger classes in one `colSums()`. With
   fractions the two differ: `0.1 + (0.1 + 0.4)` is 0.6, `sum(0.1, 0.1, 0.4)`
   0.6000000000000001 (`lfqmodify_fractions_plus`).
6. **Re-binning starts the classes at 0**, so even a `bin_size` equal to the width of the classes
   moves them when the mid-lengths are not on odd multiples of half the width: synLFQ7's
   classes 8, 10, ... become 9, 11, ... (`lfqmodify_synlfq7_bin2`). Only the first two
   mid-lengths give the width (line 183), and `bin_size` is compared with it exactly: 0.1 is
   below `0.4 - 0.3 = 0.10000000000000003`, so R stops (`lfqmodify_inexact_bin_width`).
7. **The re-binned mid-lengths are rounded to 15 significant digits only in the plus group's
   value**: with `bin_size = 0.3` the mid-length near 0.45 is 0.44999999999999996, which no plus
   group can select (`lfqmodify_inexact_bin03_plus045`), as in `lfqCreate`'s reproduced
   behaviour 7.
8. **Two samples of one date** are aggregated, or given a plus group, like any others
   (`lfqmodify_duplicate_month`, `lfqmodify_duplicate_plus`), but cannot be re-binned:
   `catch[, dates == sampli]` takes both columns, and `aggregate()` stops with "arguments must have
   same length" (`lfqmodify_duplicate_bin`; `Error::DuplicateSampleDate`).

## ELEFAN

`elefan(lfq, &ElefanOptions)` ports `ELEFAN(lfq, Linf_fix, Linf_range, K_range, C, ts, MA,
addl.sqrt, agemax, flagging.out, method, cross.date, cross.midLength, cross.max)` (`R/ELEFAN.R`,
lines 201-423 at the pinned commit): the response surface analysis over a grid of `Linf` and `K`,
or the K-scan with `Linf_fix`. Not ported: the plots (`plot`, `contour`, `add.values`,
`rsa.colors`, `plot_title`, `plot.score`) and the text progress bar (`hide.progressbar`):
`elefan_with_progress` calls a hook after every cell instead (see "Progress and cancellation"
below), and `elefan_with` an observer after every fit, for the parity tests. It draws no random
numbers, and matches R exactly.

| R | Rust | Meaning |
| --- | --- | --- |
| `Linf_fix` | `ElefanOptions::linf_fix` | K-scan at this `Linf`; `None` is R's `NA` (so is a NaN) |
| `Linf_range` | `ElefanOptions::linf_range` | `None`: `seq(max(midLengths) - 5, max(midLengths) + 5, 1)` |
| `K_range` | `ElefanOptions::k_range` | `None`: `default_k_range()`, `exp(seq(log(0.1), log(10), length.out = 100))` |
| `seq(from, to, length.out = n)`, `exp(seq(log(from), log(to), length.out = n))` | `elefan::grid(from, to, n, log)` | A `Linf_range` or `K_range` as the default, the examples and the vignette write them (#128) |
| `C`, `ts` | `ElefanOptions::c`, `ts` | Seasonality, fixed; default 0 |
| `MA`, `addl.sqrt` | `ElefanOptions::restructure` | Passed to `lfq_restructure` |
| `agemax`, `flagging.out` | `ElefanOptions::agemax`, `flagging_out` | Passed to `lfqFitCurves` |
| `method = "optimise"` | `TAnchorMethod::Optimise` | `t_anchor` by `optimise` in each cell (default) |
| `method = "cross"`, `cross.date`, `cross.midLength` | `TAnchorMethod::Cross(CrossBin::At { date, mid_length })` | `t_anchor` of the curve through the bin |
| `cross.max = TRUE` | `TAnchorMethod::Cross(CrossBin::Max)` | Through the bin with the highest score |
| `Linfs`, `Ks` | `ElefanFit::linfs`, `ks` | The grid |
| `ESP_list_L`, `ESP_tanch_L` | `ElefanFit::esp`, `t_anchor` | Each cell's `ESP` and `t_anchor` (internal in R), a row per `K` |
| `score_mat` and its dimnames | `ElefanFit::score_mat`, `k_names`, `linf_names` | `round(10^(ESP/ASP)/10, 3)`; R's row and column names |
| `idxs` | `ElefanFit::best` | The best cell, `(row, column)`, 0-based |
| `par` (`Linf`, `K`, `t_anchor`, `C`, `ts`, `phiL`) | `ElefanFit::par` (`ElefanPar`) | The estimates |
| `Rn_max` (and `fESP`) | `ElefanFit::rn_max` | The best score |
| `ncohort`, `agemax` | `ElefanFit::ncohort`, `agemax` | Of the estimates' curves |
| `rcounts`, `peaks_mat`, `ASP` | `ElefanFit::restructured` | `lfqRestructure`'s result |

The steps, with R's line numbers:

1. **Grid** (223, 231-234): the default `Linf_range` when both `Linf_fix` and `Linf_range[1]`
   are NA; `Linfs` is `Linf_fix` if given.
2. **Restructure** (226): `lfqRestructure(lfq, MA, addl.sqrt)`.
3. **Cross bin** (255-266): with `cross.max`, `which.max(rcounts)` through `expand.grid(midLengths,
   dates)`.
4. **Cells** (274-331), `Linf` in the outer loop and `K` in the inner. `agemax.i` (281-285) is
   `agemax`, or `ceiling((1/-K) * log(1 - (Linf*0.95)/Linf))`.
   - **cross** (288-304): anchors `t0s <- seq(floor(min(yeardec) - agemax.i),
     ceiling(max(yeardec)), by = 0.01)`, the lengths at `cross.date` of the curves anchored there
     (the seasonal VBGF written out, lines 292-296), the first anchor whose squared distance to
     `cross.midLength` is least (`which.min`), `%% 1`, and its `ESP` (`sofun`, which calls
     `lfqFitCurves`).
   - **optimise** (307-321): `optimise(sofun, lower = 0, upper = 1, tol = 0.001, maximum =
     TRUE)`: R's Brent search (below), then one more `sofun` at the point found for
     `objective`.
   - `sofun` is `FitCurvesData::score(..).esp`. With the `parallel` feature, the cells run in
     parallel in batches, and the observer sees them in R's order (see "Performance").
5. **Scores** (333-336): `score_mat <- round((10^(ESP_list_L/ASP)) /10, digits = 3)` (`rnum::pow`,
   `rnum::round`), named by `as.character(Ks)` and `as.character(Linfs)`; the row names are then
   rounded to 2 decimals and named again.
6. **Best cell** (388-392): `Rn_max <- max(score_mat, na.rm = TRUE)`, the first cell equal to it
   in column-major order, and `Linf`, `K` and `t_anchor` read back from the names and from
   `as.character(ESP_tanch_L[...])`.
7. **Estimates** (395-414): `phiL <- log10(K) + 2 * log10(Linf)`, and `lfqFitCurves` with them
   and the given `agemax`, for `ncohort` and `agemax`.

### R behaviour reproduced on purpose

1. **The estimates are read back from the score matrix's names** (lines 333-335, 390-392), so
   they are not the grid values. `Linf` keeps 15 significant digits (`11.1111111111111` for
   `seq(10, 20, length.out = 10)[2]`, `elefan_example_optimise`), `K` is rounded to 2 decimals
   (1.06, not 1.0569...), and `t_anchor` keeps 15 significant digits. `agemax`, `ncohort` and
   `phiL` come from these values. Rust goes through R's `as.character` and `as.numeric`
   (`rformat`, below).
2. **Ties go to the first cell in column-major order** (line 389): the first `Linf`, then the
   first `K`. The scores are rounded to 3 decimals first, so cells tie often (`elefan_mock_ties`,
   `elefan_flat`), and a repeated `K` value ties with itself (`elefan_example_kscan`, whose
   `K_range` is rounded to 2 decimals).
3. **`optimise` evaluates the score once more** at the point found (R's `optimize`, `objective =
   f(val)`), and maximises by minimising `-ESP`.
4. **A flat score walks to the upper end.** Where no curve hits a peak for any `t_anchor`, every
   comparison `fu <= fx` in Brent's method holds and the search moves up by golden-section steps:
   `t_anchor` is 0.9996, not the middle (`elefan_flat`).
5. **The cross method's anchors start `agemax` whole years before the first sample**, on a grid
   of 0.01 years from `seq(by = 0.01)` (`from + i * by`, capped at `to`), so the anchor found is
   one of these, `%% 1`, and `t_anchor` values such as `0.269999999999982` come from the grid's
   rounding (`elefan_example_cross`).
6. **The lookup's `exp()` and `sin()` are R's vector versions** (`rnum::exp`, `rnum::sin`; C's for a
   single anchor), and the `cross.date` term takes C's `sin` (a scalar in byte code), as in the
   VBGF (reproduced behaviours 6 and 7 there).
7. **`(Ltlut - cross.midLength)^2` is `x * x`** (R's `^2`, `rnum::pow`), and `which.min` takes the
   first minimum.
8. **`cross.date` and `cross.midLength` need not be a sampling date or a mid-length**
   (`elefan_seasonal_cross`).
9. **`Linf_fix = NA` is no `Linf_fix`, and a `Linf_range` starting with NA takes the default**
   (line 223); `Linf_fix` overrides `Linf_range` (`elefan_linf_fix_and_range`).
10. **The default `K_range` uses R's vector `exp()`** on `seq(log(0.1), log(10), length.out =
    100)`, R's `seq` with `length.out` (`from + (1:98) * ((to - from)/99)`, with `to` itself at
    the end).
    `elefan::grid` (#128) is the same arithmetic for any grid typed as "from, to, steps", with
    R 4.6.1's `seq.default` for doubles in full. One or two steps give `c(from, to)[seq_len(n)]`,
    `from == to` gives `rep.int(from, n)`, and a `to - from` that overflows is worked on `from/4`
    and `to/4`, then times 4. On a log scale the ends' `log()` is C's (a scalar) and the `exp()`
    is R's vector one. The parity test compares it with the `Linf_range` and `K_range` of every
    `elefan` case written that way (`elefan_example_cross`, `elefan_example_cross_max`,
    `elefan_example_optimise`, `elefan_vignette_cross`): 160 values, bit for bit.
11. **With no positive peak (`ASP = 0`) every score is NaN**, `max()` of none is -Inf (R warns)
    and R stops on `[1, ]` (`elefan_no_peaks`).

### Progress and cancellation

R advances its progress bar after each cell of the grid (`setTxtProgressBar(pb, counter)`, line
325). `elefan_with_progress` calls its hook at the same point, with an `ElefanProgress`: the
cells done and their number, the cell (row of `K`, column of `Linf`, 0-based), its `Linf`, `K`,
`t_anchor`, `ESP` and score (`round(10^(ESP/ASP)/10, 3)`, as in `score_mat`). The cells come in
R's order: `Linf` in the outer loop, so column by column. Returning `ControlFlow::Break(())`
stops the fit, which R cannot do: the cells not reached are NaN in `esp`, `t_anchor` and
`score_mat`, the estimates are those of the best cell scored (steps 6 and 7 as in R, over the
cells reached), and `ElefanFit::cancelled` is true. A break after the last cell changes nothing.
A unit test checks that the hook sees every cell with the values of the whole fit, and that a
stopped fit keeps the cells reached. A cell takes one `optimise` (about 15 scores) or one lookup
of the cross method, well under a millisecond on the reference data, so cancelling between
cells is prompt. With the `parallel` feature (as in Python), the hook sees a batch's cells
together once the batch is scored (see "Performance"), still within milliseconds.

`elefan::ElefanRun` is the fit a cell at a time (#59), for a caller that stops between cells
without a hook (the Web Worker). It owns the grid, the restructured data, the cross method's
bin and the `ESP` and `t_anchor` matrices; `step()` scores the next cell in R's order and returns
the `ElefanProgress` the hook would get, and `finish()` gives steps 6 to 8 over the cells
scored, `cancelled` when some are not (with none scored, it scores the first). `elefan` and
`elefan_with_progress` run an `ElefanRun` through its cells (in parallel batches with the
`parallel` feature), so the code is shared; a unit test checks that a stepped fit equals the
whole fit and a hook-stopped one bit for bit. Python's `fit_rsa` and JavaScript's `elefanRsa` call a `progress` callback here
(see "Python API" and "WebAssembly API").

### R's optimize (roptim)

`parrotfish_core::roptim::optimize(f, lower, upper, maximum, tol)` ports R 4.6.1's `optimize`
(`src/library/stats/R/nlm.R`, lines 35-46) and its C, `do_fmin`, `fcn1` and `Brent_fmin`
(`src/library/stats/src/optimize.c`, lines 86-284), line for line: Brent's golden-section search
with parabolic interpolation, R's stopping rule (`tol1 = sqrt(DBL_EPSILON) * |x| + tol/3`), and its
order of operations. It is not TropFishR code, so the source is R's. It lives at the crate root,
like `rnum` and `rrandom`, because other TropFishR functions call the same optimiser
(`optimise` in `VPA`, lines 442 and 665, and `growth_tagging`, line 137) and `optim`
(`select_Millar`), which would join it (decided for #12, 2026-12-09).

| R | Rust |
| --- | --- |
| `optimize(f, lower = , upper = , maximum = , tol = )` | `roptim::optimize`, returning `Optimum { x, objective }` |
| `tol = .Machine$double.eps^0.25` | `roptim::DEFAULT_TOL` (2^-13) |
| `maximum = TRUE`: minimise `function(arg) -f(arg)` | The same |
| `fcn1`: NaN and Inf become `DBL_MAX`, -Inf `-DBL_MAX`, with a warning | `fcn1`, without the warning |
| `do_fmin`'s checks | `Error::InvalidOptimizeInterval` with R's message |
| An error in `f` | Returned from `optimize`, the search stopped |

`f` is called at the same points as in R and the result is the same double: Brent's method uses
`+ - * /`, `fabs` and one `sqrt(5)`, all exact or correctly rounded. `optimise_*` cases (22) cover
smooth, kinked, stepped, flat and non-finite functions, both directions, three tolerances and the
five cases where `do_fmin` stops.

`parrotfish_core::roptim::optim_bfgs(par, f, &BfgsControl)` ports `optim(par, fn, method =
"BFGS")` (R 4.6.1, `src/library/stats/R/optim.R` and `src/library/stats/src/optim.c`) without a
gradient function: `vmmin` (`src/appl/optim.c`, Nash's variable-metric method, its constants
`stepredn = 0.2`, `acctol = 1e-4`, `reltest = 10`) with `fmingr`'s central differences (`(f(p +
e) - f(p - e)) / (2e)`, one parameter at a time), `fnscale` and `parscale` 1. `BfgsControl`
holds `maxit` (100), `reltol` (2^-26), `abstol` (`-Inf`) and `ndeps` (1e-3 each); `BfgsResult`
the `par`, `value`, the counts and `convergence`. Its stops are `Error::OptimStopped` with R's
messages ("initial value in 'vmmin' is not finite", "non-finite finite-difference value [i]",
"non-finite value supplied by optim", "'ndeps' is of the wrong length"). Unit tests run
`optim`'s Rosenbrock example (with `maxit = 100` and 10) and a quadratic: every `par`, value,
count and `convergence` is bit-identical to R's. `ks::Hpi` calls it (see "Kernel density
(ks)").

### R's as.character and as.numeric of doubles (rformat)

`ELEFAN` goes through R's conversions of numbers to strings and back (reproduced behaviour 1).
`parrotfish_core::rformat` ports them from R 4.6.1:

| R | Rust | What it does |
| --- | --- | --- |
| `as.character(x)`: `coerceToString`, `StringFromReal`, `EncodeRealDrop0` (`printutils.c`), `formatReal`, `scientific` (`format.c`) at 15 digits | `rformat::as_character` | Up to 15 significant digits, trailing zeros dropped; fixed notation unless scientific is narrower (`1e+05`) |
| `as.numeric(s)`: `String2Real`, `R_strtod5` (`util.c`) | `rformat::as_numeric` | Digits accumulated, then scaled by a power of ten |

Both scale by powers of ten in `long double`, which on x86_64 is the x87 80-bit format, then round
again to double. That double rounding is sometimes not the correctly rounded result:

- `scientific` scales `|x|` by `10^(14 - floor(log10|x|))`, rounds that to an integer with
  `nearbyintl`, and counts its trailing zeros as unneeded digits. When the scaled value rounds to
  64 bits onto a half, the 15th digit is rounded the other way and can come out a 0, and R prints
  14 digits: `as.character(0.7511218236759305)` is `"0.75112182367593"`, where the correctly
  rounded 15 digits are `0.751121823675931`. R's table of powers, `tbl` (`format.c`, line 294), is written in double
  literals, so `10^23` to `10^27` are the doubles nearest them, not exact.
- `R_strtod` divides the digits by `10^k` in `long double`, then rounds to double:
  `as.numeric("0.11044779419899")` is `0.11044779419899001`, one unit in the last place above the
  nearest double.

In 400000 numbers (uniform on 0 to 1 and 0 to 100, and log-uniform from `e^-30` to `e^30`), R
printed 39 differently from the correctly rounded 15 digits and read 77 back differently from the
correctly rounded double (measured 2026-12-09, R in the reference image). `rformat` emulates the
x87 arithmetic with integers (`Ld`: a 64-bit mantissa, each operation rounded once, to nearest
even), so it gives R's x86_64 results on every platform, wasm32 included; the
`ascharacter_format_quirks` and `ascharacter_strtod_quirks` cases hold the 116 numbers found.
Reading back with a correctly rounding parser instead fails 2 of the 6 `ascharacter` cases.
`powl(10, k)`, which `scientific` calls beyond `|k| > 27`, is taken as correctly rounded, and
computed exactly up to `|k| = 50` (magnitudes from about 1e-36 to 1e70); further out, and for
strings with more than 19 digits or an exponent beyond 300 (which `as.character` never writes),
`rformat` rounds correctly instead.

Where R goes through this text: `ELEFAN`'s names and estimates (above); `lfqCreate`, whose
`aggregate()` groups lengths and class labels with `factor()`, which matches `as.character(x)`,
and whose plus group goes through `as.numeric(as.character(pg))` (`lfqCreate`, reproduced
behaviours 4, 6 and 7); and `lfqModify`, which re-bins with the same `aggregate()` and rounds its
plus group the same way. These use `rformat` through `rnum::as_character_key` and
`rnum::as_numeric_as_character`. Their reference cases `lfqcreate_long_double_join`,
`lfqcreate_long_double_split`, `lfqcreate_long_double_plus` and `lfqmodify_long_double_plus` hold
lengths and plus groups found where R's long-double results differ from correct rounding (searched
with `rformat`, then run in R): each fails with Rust's correctly rounded formatting and parsing.

`catchCurve` rounds its mid-lengths through text (`as.numeric(as.character(midLengths))`,
after `strsplit(.., "\\+")` to drop a plus-group sign; lines 272-275), and `catch_curve` does it
with `rformat`, so it gives R's classes: mid-lengths that differ from their 15-digit decimal
take the decimal (`catchcurve_rounded_midlengths`, `cumsum(rep(0.7, 25))`), and a mid-length R
writes with a positive exponent (`1e+05`) splits at the `+` into `1e`, which is NA
(`catchcurve_scientific_midlengths`). `catch_curve_age` reads numeric ages the same way, and age
labels with `rformat::as_numeric` (`catchcurve_age_labels`).

## ELEFAN_SA

`elefan_sa(lfq, &ElefanSaOptions)` ports `ELEFAN_SA(lfq, ...)` (`R/ELEFAN_SA.R`, lines 150-361
at the pinned commit) without plots (`plot`, `plot.score`) or messages (`verbose`).
`elefan_sa_with(lfq, &options, SaHooks)` adds a clock and a progress hook. The search is
GenSA 1.1.15's `GenSA()`, ported in `parrotfish_core::gensa` (see "GenSA::GenSA() (gensa)"
below). #10 (option C) asked only for `ELEFAN_SA` to be accepted by its outcome. The port goes
further: it keeps GenSA's own generator, so a run with GenSA's seed **replays R's run**, and on
x86_64 Linux every score evaluated and every estimate is bit-identical to R's.

| R | Rust | Meaning |
| --- | --- | --- |
| `seasonalised` | `ElefanSaOptions::seasonalised` | Fit `C` and `ts` too; default `FALSE` |
| `init_par` | `init_par` (`SaParams`: an `Option` per parameter) | Default `list(Linf = 50, K = 0.5, t_anchor = 0.5, C = 0, ts = 0)` (`SaParams::all(50.0, ...)`); `NULL` is `SaParams::none()` |
| `low_par`, `up_par` | `low_par`, `up_par` (`SaParams`) | Default `NULL` (`SaParams::none()`) |
| `SA_time` | `sa_time` (`Option<f64>`, seconds) | Default 60; `None` is R's `NULL` (no time limit) |
| `maxit`, `nb.stop.improvement`, `SA_temp` | `maxit`, `nb_stop_improvement` (`Option`), `sa_temp` | `NULL` leaves GenSA's default (5000 steps; never stop); 1e5 |
| `MA`, `addl.sqrt`, `agemax`, `flagging.out` | `ma`, `addl_sqrt`, `agemax`, `flagging_out` | As `lfqRestructure` and `lfqFitCurves`: 5, `FALSE`, `NULL`, `TRUE` |
| (GenSA's `idum_ = -100377`) | `seed` (`u32`) | Default `GENSA_SEED` (100377), R's; see "The seed" |
| `verbose` | `SaHooks::on_iteration` | Progress and cancellation |
| `par` (`Linf`, `K`, `t_anchor`, `C`, `ts`, `phiL`) | `ElefanSa::par` (`GrowthParams`; `C = ts = 0` when not seasonalised), `phi_l` | |
| `Rn_max` | `rn_max` | `abs(SAfit$value)` |
| `ncohort`, `agemax` | `ncohort`, `agemax` | From `lfqFitCurves` at `par` |
| `rcounts`, `peaks_mat`, `ASP` | `restructured` | |
| `scoreTrace$score` (plotted by `plot.score`) | `score_trace` | `fESP` of every evaluation, in order |
| (none) | `seed`, `iterations`, `stop` (`SaStop`) | The seed used, GenSA's step count, and why it stopped |

The steps, with R's line numbers:

1. **Starting values and bounds** (166-233): each entry of `init_par`, `low_par` and
   `up_par` that the list has, or the default. The defaults are `Linf` = the last mid-length
   (`Linf_est`), 0.5 and 1.5 times it; `K` 0.5, 0.01 and 1; `t_anchor` 0.5, 0 and 1; `C` and
   `ts` 0, 0 and 1.
2. **Restructure** (236): `lfqRestructure(lfq, MA, addl.sqrt)`. `FitCurvesData` is built once.
3. **Fit** (243-320): `GenSA(par, fn, lower, upper, control = list(temperature = SA_temp,
   max.time = SA_time, maxit, nb.stop.improvement))`. It minimises `-fESP` of
   `lfqFitCurves(par = list(Linf, K, t_anchor, C, ts))` (`soSAfun`), or `C = 0, ts = 0`
   (`SAfun`), recording each `fESP` in `scoreTrace`. The cost is
   `-FitCurvesData::score(..).fesp` (see "Performance").
4. **Result** (342-361): `lfqFitCurves` at `par` gives `ncohort` and `agemax`;
   `phiL = log10(K) + 2 * log10(Linf)`; `Rn_max = abs(SAfit$value)`.

### R behaviour reproduced on purpose

1. **The default `init_par` has `Linf = 50`, whatever the data** (line 152). Only a list
   without `Linf` (or `init_par = NULL`) starts at the last mid-length, as the documentation
   says the default does. With alba's bounds (`Linf` 7.25 to 21.75) the default starts outside
   them, and GenSA's penalty of 1e8 per unit outside applies to that first evaluation
   (`sa_alba_defaults`, `sa_alba_null_init`).
2. **The default `Linf` bounds come from the last mid-length**, as in `ELEFAN_GA`.
3. **Without `seasonalised`, the score passes `C = 0, ts = 0`, and `par` has no `C` or `ts`**
   (lines 258-264, 319). Rust's `par` has `c = ts = 0`, which `lfqFitCurves` treats the same.
   An `init_par` with `C` and `ts` is ignored then (a unit test checks).
4. **`Rn_max` is GenSA's best value, not the score of `par` re-evaluated**; they are the same
   number, since `par` is where that value was found.
5. **R's errors come in R's order**: `lfqRestructure`'s (an even `MA`), then GenSA's checks of
   the bounds and the start, then any error of the score.

### The seed

GenSA 1.1.15 reads `control$seed` but ignores it: `Engine::initialize` sets `idum_ = -100377`
before every run (checked in R: two seeds, one result). So every R run of `ELEFAN_SA` with
`maxit` is deterministic, and with the default `SA_time` it is not reproducible only because
the time limit cuts it at a different step. The port keeps GenSA's generator (`ran2` from
Numerical Recipes with Marsaglia's polar method, `yyGas`), not R's `RRng`, because nothing else
can replay R's draws. `ElefanSaOptions::seed` defaults to `GENSA_SEED`, so the default run is
R's. Another seed gives another stream of the same algorithm, as GenSA's own `seed` control was
meant to (seeds 0 and 1 give the same stream, as in `ran2`). Nothing is drawn in the core.
This follows `ELEFAN_GA`'s rule (#10, answer 5: the core takes a seed, and a binding that wants
a random run draws one with `rrandom::seed_from_random_bits` and reports it). R's `ELEFAN_SA`
has no `seed = NULL` to mirror, so the default seed is R's own, not a required argument.

### Time limit, progress and cancellation

GenSA checks `max.time` in `checkStoping`, after each evaluation of the Markov chain, and not
inside a local search (L-BFGS-B), which can run over. Rust checks at the same points. R
measures CPU time (`clock()`). Rust measures the clock passed in `SaHooks::clock`, or the
system's monotonic clock (`std::time::Instant`) when none is passed. A time limit without a
clock fails on `wasm32-unknown-unknown`, which has none (`Error::ClockRequired`), so
JavaScript's `elefanSa` passes `performance.now()` (`Date.now()` where there is no
`performance`). GenSA's `max.call` is likewise checked only there, so a local
search runs over it (R: 309 evaluations with `max.call = 150`, `gensa_maxcall`).

`SaHooks::on_iteration` is called after each temperature step (each `stepRecord`), with the
step, the temperature, the evaluations so far and the best fit so far. Returning
`ControlFlow::Break(())` stops the run with `SaStop::Cancelled`, and the result is the best fit
so far. A step of `ELEFAN_SA` is one Markov chain of 2n evaluations plus a local search of up
to about 100 to 600 (milliseconds), so cancelling between steps is prompt.

`gensa::GenSaRun` and `elefan::ElefanSaRun` are the run a temperature step at a time (#59), for
a caller that stops between steps without a hook (the Web Worker). `Engine::startSearch`'s
main loop becomes `Engine::step`: its locals (`eMiniMarkov`, `indexNoEminiUpdate`,
`indexTolEminiUpdate`, `xMiniMarkov` and the counter `i`) are fields of the engine, and a
re-annealing (`goto L2435` with `i = 0`) goes on within the step. The engine owns the function,
as an `Objective` (any closure, or `ElefanSaRun`'s cost, which keeps the score trace), and its
clock (a `BoxedClock`). `gensa` and `elefan_sa_with` step a run to its end, calling their hook
between steps where `startSearch` called it, so the code is shared. Stopped between steps, a run
gives the best fit so far with `SaStop::Cancelled`, the result of a hook stopping it at the
same step; with no step run, the starting point's. Unit tests check both bit for bit, with
re-annealing in the run (`a_stepped_run_is_gensa_bit_for_bit`).

### Acceptance (#10, option C)

The `elefansa` cases are of two kinds:

- **Single runs** (12 cases: the defaults on synLFQ5 and alba, `init_par = NULL`, the
  documented example on synLFQ4, the test's bounds, `nb.stop.improvement`, the restructuring
  and scoring options, a low `SA_temp` that re-anneals, `maxit = 1`, and three errors). These
  are compared with GenSA's seed: every score evaluated, the start, the estimates, `phiL`,
  `Rn_max`, `ncohort`, `agemax` and the number of evaluations, at `EXACT` (`PATH` on
  a platform not measured; see "Tolerance tiers").
- **20 runs from random starting values** on synLFQ5 (defaults, `MA = 5`), alba (alba's
  bootstrap test bounds, `MA = 7`) and synLFQ4 (the example's bounds, seasonalised, `MA = 11`),
  each with `maxit = 1000` and `SA_time = NULL`. R's runner draws start `s` with `set.seed(s)`
  and `runif(1, low, up)` per parameter, `s` from 1 to 20. Since GenSA ignores the seed, the
  start is what varies between R's runs. The parity test replays the first start of each.

The statistical test, `elefansa::elefan_sa_matches_r_statistically`, is `#[ignore]`d. It makes
220 runs per data set and takes 15 s in a release build on an M-series Mac
(`cargo test --release -p parrotfish-core --test parity -- --ignored --nocapture`). It checks,
per data set:

1. **Replay:** Rust with GenSA's seed reproduces each of R's 20 runs (`EXACT`, or `PATH` on a
   platform not measured).
2. **Median:** from R's starts with other seeds (1 to 100, five per start), Rust's median
   `Rn_max` is at least R's median less 0.01 (#10's rule).
3. **Range:** those runs' `Linf` and `K` lie within R's range, widened by 10% of its width on
   each side, at least as often as R's own algorithm does from 100 other starts (GenSA's seed,
   starts drawn with `set.seed(1001)` to `set.seed(1100)`), less 10 points.

#10's rule asked that *each* Rust run lie within R's widened range. #13 measured that this
rule fails for R itself. R's 20 runs share one stream of draws, so their range understates
the spread of the method. Of 100 runs of R's own algorithm from other starts, 22 to 23 land
outside the widened range on synLFQ4 (2 to 4 on the others). The rule was therefore made
relative to that control, and the median rule was kept. Measured 2026-12-09 on x86_64 Linux;
on aarch64 macOS the same (2026-12-15, since #68; before it, 13, 15 and 9 of the 20 runs
replayed bit for bit, the rest within `PATH`, and R's algorithm from other starts put 78/100
within synLFQ4's range):

| Data | Replays bit for bit | Median `Rn_max`: Rust (100 runs), R (20), R's algorithm from other starts (100) | Within the widened range: Rust, R's algorithm from other starts |
| --- | --- | --- | --- |
| synLFQ5 | 20/20 | 0.2782, 0.2755, 0.2751 | 99/100, 98/100 |
| alba | 20/20 | 0.6937, 0.6937, 0.6937 | 100/100, 96/100 |
| synLFQ4 | 20/20 | 0.5007, 0.5072, 0.5056 | 87/100, 77/100 |

On #10's rule as first written (one Rust seed per start, 20 runs), synLFQ5 and alba pass and
synLFQ4 fails. With seeds 1 to 20, its median was 0.4950 against the rule's 0.4972 (R's median
less 0.01), and 18 of 20 runs were within the range: two `K` values of 0.5733 and 0.5743
against a widened maximum of 0.5663. With seeds 1, 6, ..., 96 (the first seed of each start in
the test), the median is 0.4980 and 18 of 20 are within the range. Twenty runs on each side
leave the median too noisy for a margin of 0.01 on synLFQ4: R's own algorithm gives 0.5072
from R's 20 starts and 0.5056 from 100 others. That is why the test runs five seeds per start. A first refinement,
"90% within the range", also fails on synLFQ4 (87/100). It was written before the control run
and replaced once the control showed that R's own algorithm scores 77/100. Both results are
reported in #13's pull request.

Through JavaScript (wasm32), rules 2 and 3 are checked by `elefan_sa_statistics.test.mjs`
(opt-in), with the control share measured above. Measured 2026-12-15 (Node.js 24, a debug
build), it gives what native Rust does: every replay of R's 20 runs within `PATH`, the medians
0.2782, 0.6937 and 0.5007, and 99, 100 and 87 of 100 runs within the widened range. Before #68,
when wasm32's maths library was musl's, it replayed 0, 10 and 0 of the 20 runs, with medians
0.2778, 0.6937 and 0.5020 and the same shares within the range.

## GenSA::GenSA() (gensa)

`gensa(par, lower, upper, f, &GenSaControl, GenSaHooks)` ports GenSA 1.1.15's `GenSA()`
(`R/GenSA.R`, and `src/Engine.cpp`, `Caller.cpp`, `Utils.cpp`) with the settings `ELEFAN_SA`
reaches. These are the visiting parameter `qv = 2.62`, the acceptance parameter `qa = -5`, a
Markov chain of `2n`, re-annealing below `tem.restart = 0.1`, `smooth = TRUE`,
`high.dim = TRUE` and `trace.mat = TRUE`; `maxit`, `temperature`, `nb.stop.improvement`,
`max.call` and `max.time` can be set. Not ported: `threshold.stop`, a constraint function
(`jc`), `simple.function`, `smooth = FALSE` (R's `constrOptim`), `high.dim = FALSE` and the
trace matrix itself, none of which `ELEFAN_SA` uses. The local search is L-BFGS-B
(`gensa/lbfgsb.rs`): `Utils::setulb` and the routines it calls, a C translation of L-BFGS-B 2.1
like R's `src/appl/lbfgsb.c`, with R's LINPACK `dpofa` and `dtrsl`. It is ported line for line
with its 1-based arrays and its reverse-communication loop, keeping only the both-sides-bounded
case (`nbd = 2`) GenSA uses, with no printing.

The `gensa` reference cases run GenSA on five test functions written with `+ - * /` and
`floor` only (`GENSA_FN` in `reference/r/run_reference.R`, operation for operation in
`tests/parity/gensa.rs`), so that both sides compute the same values. They record every point
evaluated: smooth quadratics in 2 and 5 dimensions, Rosenbrock in 3 (longer L-BFGS-B runs than
its memory of 5), a minimum outside the box (L-BFGS-B's Cauchy point on the bounds), a
piecewise-constant function like ELEFAN's score, re-annealing, `nb.stop.improvement`,
`max.call`, a start outside the bounds and `maxit = 1`.

### R behaviour reproduced on purpose

1. **The seed is fixed** (see "ELEFAN_SA", "The seed").
2. **`maxit` steps run `maxit - 1` Markov chains**: `stepRecord == maxStep_` stops the loop
   before the chain, so `maxit = 1` evaluates only the start (`gensa_maxit1`,
   `sa_synlfq5_maxit1`).
3. **The local search leaves the annealing at its last probe point**: `fObjective` copies each
   point it evaluates into `x_`. So the next Markov chain starts from the last point of the
   finite-difference gradient, not from the point the search found.
4. **The gradient**: central differences with steps of 1e-6, `f(x + e)` before `f(x - e)`,
   shortened at the bounds; a result that is not finite becomes 101.
5. **The penalty outside the bounds** is 1e8 per unit, and `deltaEnergy` is not reset for a
   parameter that is NaN, which adds the previous parameter's penalty again. Parameters that
   are not finite are passed to `fn` as 0. An energy that is NaN or infinite becomes 1e13, and
   a start with such an energy is redrawn uniformly within the bounds.
6. **A visit is clamped** at 1e8 times a uniform draw, wrapped into the box with GenSA's
   `dMod`, and moved up by 1e-10 when it lands within 1e-10 of the lower bound.
7. **`nb.stop.improvement`, `max.time` and `max.call` are checked only after each evaluation
   of a Markov chain** (`checkStoping`), not inside a local search.
8. **`visita` calls R's `lgammafn`**, at `2.5 - 1/(qv - 1)` = 1.88...: `rstats::gamma::lgammafn`,
   R 4.6.1's `lgamma.c`, `gamma.c` and `chebyshev.c` (#64). L-BFGS-B's settings are GenSA's: 5
   corrections, `factr = 1000`, `pgtol = 1e-6`, at most `6n` calls of `setulb` (within 100 and
   1000).

## lfqResample

`lfq_resample(lfq, samp_size, &mut rng)` ports `lfqResample(lfq, sampSize)`
(`R/lfqResample.R`, lines 48-85 at the pinned commit) after `set.seed`: it draws from an `RRng`
and leaves it where R's generator is after the call. `lfq_resample_seeds(lfq, samp_size,
seeds)` is its `boot` argument: one data set per seed, each after `set.seed(seed)`.

| R | Rust | Meaning |
| --- | --- | --- |
| `lfq` | `lfq` (`LfqData`) | |
| `sampSize` | `samp_size` (`Option<f64>`; `None` or NaN is `NA`) | Fish drawn per sample; default each sample's own number |
| `boot` (`boot$seed`) | `lfq_resample_seeds`'s `seeds` | Re-create the data sets of a bootstrap run (`ElefanGaBoot::seeds`) |
| R's generator | `rng` (`RRng`) | |
| the result | `LfqData`, the same mid-lengths and dates | `Vec<LfqData>` for `boot` |

For each sample `i`, with R's line numbers:

1. **Size** (64-68): `sum(lfq$catch[,i])` (R's `sum()`, `rnum::sum`) or `sampSize`, rounded by
   `round()` (halves to even) and taken as an integer by `sample()`.
2. **Draws** (69-70): `sample(x = lfq$midLengths, size, prob = lfq$catch[,i], replace = TRUE)`,
   which is `midLengths[sample.int(n, size, TRUE, prob)]`: `RRng::sample_int_prob` (`FixupProb`,
   then Walker's alias method for more than 200 large probabilities, otherwise inversion over the
   probabilities sorted by `revsort`).
3. **Counts** (72-77): `hist(inds, breaks)$counts`. The breaks are `unique(c(bin.lower,
   bin.upper))`, halfway between the mid-lengths (the first and last half a width outside),
   sorted. `hist.default` (R 4.6.1) moves them by its fuzz, 1e-7 times the median width (more
   than 5 breaks), the range of the draws (3 breaks) or the smallest width (4 or 5), and
   `C_BinCount` bisects, right-closed with the lowest break included. Rust counts the draws per
   class and bins each class's mid-length once.

### R behaviour reproduced on purpose

1. **The sample size rounds halves to even**: counts summing to 2.5 draw 2 fish, 3.5 draw 4
   (`resample_fractional`; `sampSize = 2.5`, `resample_sampsize_half`).
2. **A sample of zeros stops `sample()`** ("too few positive probabilities"), though it would
   draw nothing (`resample_zero_sample`). `lfqRestructure` stops on such a sample anyway.
3. **A missing count** makes the sample size NA ("invalid 'size' argument", `resample_na`);
   with `sampSize`, `sample()` stops on the NA probability, after the earlier samples' draws
   (`resample_na_sampsize`).
4. **Bin limits that differ in the last bit**: the upper limit of a class and the lower limit of
   the next are equal in exact arithmetic, but computed from different mid-lengths they can
   differ by an ulp. `unique()` then keeps both, `hist()` counts in one bin too many, and R stops
   assigning the counts ("number of items to replace is not a multiple of replacement length";
   `resample_breaks_mismatch`, mid-lengths 0.55, 2.98, 4.16 and 5.18). Rust computes the breaks
   as R does and returns `ResampleBins`. Evenly spaced classes such as `seq(0.1, 1.2, 0.1)` do
   not hit it.
5. **`hist()`'s fuzz for two length classes comes from the range of the draws**, which is 0 when
   one class is drawn (`resample_two_classes`).
6. **Walker's alias method** for a sample with more than 200 large probabilities
   (`resample_walker`, 300 classes), inversion for the other.
7. **`boot` with no seeds** runs `for (I in 1:0)`, and `set.seed(boot$seed[1])` stops on NA:
   `lfq_resample_seeds` returns `InvalidSeed` (unit test).

One length class has no class width: R stops in `hist()` ("invalid number of 'breaks'") after
drawing the first sample, or, for a mid-length of 2 or more, in `sample()`, which samples
`1:midLength` ("incorrect number of probabilities"). Rust checks it first
(`ResampleSingleLengthClass`, `resample_one_class`). `lfqResample`'s check of `lfq$raising` has
no counterpart: `LfqData` holds no raising (`lfq_raise` returns the raised catch apart, as
`Raised`; see "Input validation").

## ELEFAN_GA_boot

`elefan_ga_boot(lfq, &ElefanGaBootOptions, seed, &mut monitor)` ports `ELEFAN_GA_boot(lfq, ...,
seed)` (`R/ELEFAN_GA_boot.R`, lines 155-204 at the pinned commit) and `bootFits`
(`R/lfqBoot_internal.R`, lines 9-32): the fits of the resamples, matched to R resample by
resample and draw for draw (#10, option C). The summary it returns besides them is
`ElefanGaBoot::summary(&BootSummaryOptions)`, `bootSummary` on the fits (see "bootSummary"):
it is computed separately, so a caller that fits the resamples itself (in parallel) can
summarise them.

| R | Rust | Meaning |
| --- | --- | --- |
| `seasonalised`, `low_par`, `up_par`, `popSize`, `maxiter`, `run`, `pmutation`, `pcrossover`, `elitism`, `MA`, `addl.sqrt`, `agemax`, `flagging.out` | `ElefanGaBootOptions::ga` (`ElefanGaOptions`) | Passed to `ELEFAN_GA`. `ELEFAN_GA_boot`'s defaults: `popSize = 60`, `maxiter = 50`, `run = 10`, `pmutation = 0.2`; the rest as `ELEFAN_GA` |
| `nresamp` | `nresamp` | 200 |
| `bin_size` | `bin_size` (`Option<f64>`; NaN is `NA`) | Re-bin each resample with `lfqModify` before the fit |
| `seed` | `seed` (`i32`, required) | Resample `x` uses `seed + x`; see "The seed" of "ELEFAN_GA" |
| `parallel`, `no_cores`, `clusterType` | none; `elefan_ga_boot_resample` | See "Parallel runs" |
| `outfile` | the monitor (`BootProgress::Resample`) | See "Progress and cancellation" |
| `CI` | `BootSummaryOptions::ci` | 95; passed to `bootSummary`, with `agemax` (`BootSummaryOptions::agemax`, set it to `ga.agemax`) |
| `bootRaw` (`Linf`, `K`, `t_anchor`, `C`, `ts`, `phiL`, `agemax`) | `ElefanGaBoot::fits` (`BootFit`: `par`, `phi_l`, `agemax`) | A row per resample; `par` has `C = ts = 0` when not seasonalised |
| `seed` | `BootFit::seed`; `ElefanGaBoot::seeds()` | `seed + x` |
| `Rn_max` | `BootFit::rn_max`; `BootSummary::rn_max` | Unrounded; rounded to 3 decimals by `bootSummary`, as R returns it |
| `maxDen`, `median`, `CI`, `multiCI` | `ElefanGaBoot::summary` (`BootSummary`) | See "bootSummary" |
| `misc` | none | An empty list |
| (none) | `BootFit::ncohort`, `iter`, `stop`, `x`; `ElefanGaBoot::cancelled` | |

For `x` in `1:nresamp` (`lapply(seq_len(nresamp), run)`), `fitOne(x)` (lines 176-197):

1. `set.seed(seed + x)`.
2. `lfqb <- lfqResample(lfq)` (`lfq_resample`); with `bin_size`, `lfqb <- lfqModify(lfqb,
   bin_size = bin_size)` (`lfq_modify`).
3. `ELEFAN_GA(lfqb, ..., seed = NULL)`: `ga()` sets no seed and continues the generator, its
   hidden `rnorm(10)` included (`elefan_ga_with_rng`).
4. `c(unlist(fitboot$par), agemax = fitboot$agemax, seed + x, fitboot$Rn_max)`: a `BootFit`.

### R behaviour reproduced on purpose

1. **Resample `x` uses `seed + x`, from 1**: the first resample's seed is `seed + 1`, not
   `seed` (`boot_example`: seeds 2 to 21); a negative seed gives negative and zero seeds
   (`boot_options`: -1, 0 and 1).
2. **`ELEFAN_GA` continues the stream `lfqResample` leaves**, so a resample's fit depends on
   the size of the data (every draw of the resampling comes first). The parity test compares
   the generator's state after each resample's `ELEFAN_GA`.
3. **The default `Linf` bounds come from the resample's last mid-length**: the data's, unless
   `bin_size` re-bins it (`ELEFAN_GA`, reproduced behaviour 1; `boot_defaults`).
4. **`bin_size` re-bins after resampling** (`boot_bin_size`), so the draws are the same as
   without it.
5. **A seed above 2^31 - 1 stops at its resample**, after the earlier ones were fitted
   (`boot_seed_overflow`: `seed = 2147483646`, the second resample's `set.seed()` stops). Rust
   returns `SeedOutOfRange` and no fits.

### Parallel runs

R's `parallel = TRUE` runs `fitOne` on a PSOCK cluster with `parLapply`. Each resample sets its
own seed, and the workers use R's default generator, so the fits are the serial ones:
`boot_example_parallel` (4 resamples on 2 workers) gives `boot_example`'s first four resamples
bit for bit, and so does Rust. (`ELEFAN_GA`'s own `parallel = TRUE` is different: it draws
through doRNG.) `parrotfish-core` starts no threads (it compiles to wasm32);
`elefan_ga_boot_resample(lfq, options, seed, x, monitor)` fits one resample, so threads or Web
Workers can each fit some and get `elefan_ga_boot`'s fits (a unit test checks).

### Progress and cancellation

The monitor (`BootMonitor`, or any `FnMut(&BootProgress) -> ControlFlow<()>`) sees each
generation of each resample's genetic algorithm (`BootProgress::Generation`, with `x` and
`nresamp`) and each finished resample (`BootProgress::Resample`, with its fit; R writes
"resamp x completed" to `outfile` there). `ControlFlow::Break(())` stops the run: during a
generation, that resample's fit is dropped, as it is not R's; after a resample, the fits so far
are returned. `ElefanGaBoot::cancelled` says the run stopped before the last resample.
`GaRun`'s stopping rules come before the monitor's: a `Break` at the generation that ends a
resample's genetic algorithm (by `run`, `maxFitness` or `maxiter`) keeps that fit, which is R's,
and the run then shows the monitor the `Resample` event before it stops. The bindings make a
stop sticky (once their callback stops the run, every later call stops it too), so the run ends
there.

`ElefanGaBootRun` (#80) runs the same a step at a time, for a caller that returns to its event
loop between steps (the Web Worker): `new` sets the run up, `step()` returns what the monitor
would see after the step (the next generation of the resample being fitted, setting that
resample up first as `elefan_ga_boot_resample` does; or, once its genetic algorithm has stopped,
its fit), `None` once every resample is fitted, and `finish()` the result. Finished after `k`
steps, it gives `elefan_ga_boot` with a monitor that breaks from step `k` on, bit for bit: the
fit of the resample being fitted is kept if its genetic algorithm stopped by its own rules, and
dropped otherwise (unit tests for every `k` of a small run; the parity test steps every case to
its end).

`checkSampledLfq` warns when the counts are not whole numbers (raised catches); Rust resamples
them as R does, without a warning (see "Warnings").

## ELEFAN_SA_boot

`elefan_sa_boot(lfq, &ElefanSaBootOptions, seed, &mut monitor)` ports `ELEFAN_SA_boot(lfq, ...,
seed)` (`R/ELEFAN_SA_boot.R`, lines 113-158 at the pinned commit) and `bootFits`
(`R/lfqBoot_internal.R`, lines 9-32), as `ELEFAN_GA_boot` is ported: the fits of the resamples,
and the summary `ElefanSaBoot::summary(&BootSummaryOptions)` (`bootSummary`, see "bootSummary").
`elefan_sa_boot_with(lfq, options, seed, clock, monitor)` takes the clock `SA_time` is measured
with (required on wasm32 for a time limit, as for `elefan_sa_with`).

| R | Rust | Meaning |
| --- | --- | --- |
| `seasonalised`, `init_par`, `low_par`, `up_par`, `SA_time`, `SA_temp`, `maxit`, `MA`, `addl.sqrt`, `agemax`, `flagging.out` | `ElefanSaBootOptions::sa` (`ElefanSaOptions`) | Passed to `ELEFAN_SA`, with `ELEFAN_SA`'s defaults (`init_par = list(Linf = 50, ...)`, `SA_time = 60` seconds per resample); `ELEFAN_SA_boot` has no `nb.stop.improvement` (leave `nb_stop_improvement` at `None`), and `sa.seed` is GenSA's (`GENSA_SEED`, R's) |
| `nresamp` | `nresamp` | 200 |
| `seed` | `seed` (`i32`, required) | Resample `x` uses `seed + x` for the resampling only; see "R behaviour reproduced on purpose" |
| `parallel`, `no_cores`, `clusterType` | none; `elefan_sa_boot_resample` | One resample on its own, as for `ELEFAN_GA_boot` |
| `outfile` | the monitor (`SaBootProgress::Resample`) | See below |
| `CI` | `BootSummaryOptions::ci` | 95; passed to `bootSummary` with `agemax` (set `BootSummaryOptions::agemax` to `sa.agemax`) |
| `bootRaw`, `seed`, `Rn_max` | `ElefanSaBoot::fits` (`SaBootFit`: `par`, `phi_l`, `agemax`, `seed`, `rn_max`); `ElefanSaBoot::seeds()` | `par` has `C = ts = 0` when not seasonalised; `Rn_max` unrounded, rounded by `bootSummary` |
| `maxDen`, `median`, `CI`, `multiCI` | `ElefanSaBoot::summary` (`BootSummary`) | See "bootSummary" |
| (none) | `SaBootFit::ncohort`, `evaluations`, `iterations`, `stop`, `x`; `ElefanSaBoot::cancelled` | |

For `x` in `1:nresamp`, `fitOne(x)` (lines 133-151):

1. `set.seed(seed + x)`.
2. `lfqb <- lfqResample(lfq)` (`lfq_resample`).
3. `ELEFAN_SA(lfqb, ...)` (`elefan_sa_with`): a GenSA run of its own, with its own time limit.
4. `c(unlist(fitboot$par), agemax = fitboot$agemax, seed + x, fitboot$Rn_max)`: a `SaBootFit`.

### R behaviour reproduced on purpose

1. **`seed` does not reach the annealing.** GenSA draws from its own generator, which GenSA
   1.1.15 seeds with `idum_ = -100377` in every run (see "ELEFAN_SA", "The seed"). So every
   resample anneals from the same stream, on its own data, and R's generator is where
   `lfqResample` left it after `ELEFAN_SA` (the parity test compares the state). #10 (option C)
   expected `ELEFAN_SA_boot` to be accepted statistically; since each resample is
   deterministic given `maxit` and no time limit, it is compared resample by resample instead,
   at `elefansa`'s tiers.
2. **Resample `x` uses `seed + x`, from 1**, and a seed above 2^31 - 1 stops at its resample
   (`sa_boot_seed_overflow`), as in `ELEFAN_GA_boot`.
3. **The default `init_par` has `Linf = 50`**, and the default bounds come from each
   resample's last mid-length (the data's), as in `ELEFAN_SA` (`sa_boot_defaults`).
4. **`SA_time` is per resample**: each `ELEFAN_SA` starts its own `GenSA`, whose clock starts
   then. R measures CPU time, so R's default run (60 s per resample) is not reproducible; the
   reference cases use `maxit` and `SA_time = NULL`.

### Progress and cancellation

The monitor (`SaBootMonitor`, or any `FnMut(&SaBootProgress) -> ControlFlow<()>`) sees each
temperature step of each resample (`SaBootProgress::Iteration`, with `x`, `nresamp` and
`ELEFAN_SA`'s `SaProgress`) and each finished resample (`SaBootProgress::Resample`).
`ControlFlow::Break(())` during a resample's annealing drops that fit, which is not R's; after a
resample, the fits so far are returned. `ElefanSaBoot::cancelled` says the run stopped early. A
resample stopped by `SA_time` (`SaStop::MaxTime`) is kept, as in R. As in `ELEFAN_SA`, the
monitor does not see the temperature step that ends a resample's annealing (GenSA calls its hook
only after a step that goes on): the `Resample` event follows it. After a `Break` the run calls
the monitor no more, so the bindings need no sticky stop (unlike `ELEFAN_GA_boot`'s, see there).

`ElefanSaBootRun` (#101) runs the same a step at a time, for a caller that returns to its event
loop between steps (the Web Worker), as `ElefanGaBootRun` does for `ELEFAN_GA_boot`: `new(lfq,
options, seed, clock)` sets the run up, `step()` returns what the monitor would see after the
step (the next temperature step of the resample being fitted, setting that resample up first as
`elefan_sa_boot_resample` does, through `ElefanSaRun`; or, from the step that ends its
annealing, its fit), `None` once every resample is fitted, and `finish()` the result. The clock
is shared by the resamples (an `Rc<RefCell<_>>` each resample's `ElefanSaRun` reads through its
own handle), as `elefan_sa_boot_with` lends its clock to each. Finished after `k` steps, it gives
`elefan_sa_boot` with a monitor that breaks at step `k`, bit for bit; the resample being fitted is
always dropped, as a step that stops its annealing by its own rules ends it (unit tests for every
`k` of a small run, and with a clock and a time limit; the parity test steps every case to its
end).

### Parity

The `elefan_sa_boot` family (9 cases, `SA_time = NULL`, `maxit` from 5 to 50): the documented
example (`maxit = 50` instead of `SA_time = 1`) and its `parallel = TRUE` version, the call of
`test-bootstrap.R`, the defaults, seasonalised on synLFQ4, the options (`init_par = NULL`,
partial bounds, `SA_temp = 1`, `addl.sqrt`, `agemax`, `flagging.out = FALSE`, a negative
seed), and R's three stops. Each resample's seed, data, `agemax`, `ncohort`, number of
evaluations and generator state are `EXACT`; its estimates, `phiL`, `Rn_max` and every score of
the first resample's search are `EXACT` (`PATH` on a platform not measured); the summary is at
`bootSummary`'s tiers, of R's fits where Rust's are not R's to the bit (`PATH`). Measured
2026-12-15: on x86_64 Linux (`rust:1.97.1-bookworm` in Docker, as CI) every one of the 33363
values is bit-identical, and on aarch64 macOS too since #68 (before it 33359: resample 4 of
`sa_boot_example`, and of its parallel version, parted from R's path, its `Linf` within 2.9e-9
and `phiL` within 1.1e-9, relative; see "Maths library"). Breaking the port on purpose (fitting
the data instead of the resample) fails all six cases that fit. The step-wise `ElefanSaBootRun`
gives `elefan_sa_boot`'s result in every case. R takes about 10 s for the nine cases (in Docker on Apple silicon); the
parity run takes 18 to 19 s in a debug build on an M-series Mac with or without the family,
within its noise.

## bootSummary

`boot_summary(pars, rn_max, seasonalised, &BootSummaryOptions)` ports TropFishR's internal
`bootSummary(res, CI, agemax)` (`R/lfqBoot_internal.R`, lines 95-177 at the pinned commit) with
its helpers `bootKde` (lines 37-63), `unwrapCircular` (lines 73-87) and `unwrapTimes` (lines
88-91). `ELEFAN_GA_boot` and `ELEFAN_SA_boot` call it on their fits (`ElefanGaBoot::summary`,
`ElefanSaBoot::summary`). It draws no random numbers.

| R | Rust | Meaning |
| --- | --- | --- |
| `res` (a row per resample) | `pars` (`GrowthParams`), `rn_max`, `seasonalised` | The estimates and scores; `C` and `ts` are parameters only when seasonalised |
| `CI` | `BootSummaryOptions::ci` | 95 |
| `agemax` | `BootSummaryOptions::agemax` | `None` (R's `NULL`) derives it from `K` |
| `Rn_max` | `BootSummary::rn_max` | `round(scores, 3)` |
| `maxDen`, `median` | `max_den`, `median` | A value per name in `BootSummary::names` (the parameters, `phiL`, `agemax`) |
| `CI["lo", ]`, `CI["up", ]` | `ci_lo`, `ci_up` | |
| `multiCI["lo", ]`, `multiCI["up", ]` | `multi_ci_lo`, `multi_ci_up` | |
| `bootKde`'s `fhat$H`, `fhat$estimate` | `BootSummary::density` (`BootDensity`: `h`, `estimate`, `max_index`, `in_ci`) | R does not return them |
| `warning()` when `bootKde` stops | `BootSummary::warning` | R's text, word for word |
| `bootRaw`, `seed` | none | The caller has them (`ElefanGaBoot::fits`) |

1. `x`: the parameters (`bootRaw` without `phiL` and `agemax`), `t_anchor` and `ts` unwrapped
   (`unwrapTimes`, `unwrap_circular`).
2. `fhat <- bootKde(x)`, through `tryCatch`: a stop becomes a warning, and `maxDen` and
   `multiCI` are NA. `bootKde` stops for no more resamples than parameters, for a parameter with
   one value, and when `ks` stops (its message passed on); otherwise `H <- ks::Hpi(x, nstage =
   1)` and `ks::kde(x, H, eval.points = x)` (see "Kernel density (ks)").
3. `median()` and `quantile()` (type 7) of each parameter, at `(100 - CI)/2/100` and `1 - (100
   - CI)/2/100` (`rstats::quantile`).
4. `maxDen`: the resample at `which.max(fhat$estimate)`. `inCI <- fhat$estimate >
   quantile(fhat$estimate, (100 - CI)/100)`; `multiCI`: the `range()` of each parameter over
   the resamples in `inCI`.
5. `t_anchor` and `ts` of `maxDen` and `median` taken `%% 1`; `phiL` and `agemax` of `maxDen`
   from its `Linf` and `K`, and their medians, quantiles and ranges over the resamples
   (`log10(K) + 2 * log10(Linf)`, `ceiling(-log(0.05) / K)` or the given `agemax`).
6. `Rn_max` rounded to 3 decimals (`rnum::round`).

### R behaviour reproduced on purpose

1. **Times of the year are unwrapped before the density** (`unwrapCircular`): the sorted values
   `%% 1`, the gaps between them and across the turn of the year; when the largest gap is not
   the one across the turn of the year, and that one is less than half of it, the circle is cut
   in the middle of the largest gap, values below the cut get 1 added, and 1 is taken off all of
   them if their mean is at least 1. Only `maxDen` and `median` go back to `[0, 1)`: `CI` and
   `multiCI` stay on the unwrapped range, so that `lo <= up`, and can be below 0 or above 1
   (`bootsummary_turn_of_year`, `bootsummary_seasonalised`; `bootsummary_spread` is not cut).
2. **`inCI` is strictly above the quantile**: the resample at the quantile is out, and with
   `CI = 100` so is the one of lowest density.
3. **`which.max` takes the first highest density** (`bootsummary_ties`: repeated resamples have
   equal densities).
4. **`agemax` of `maxDen` and of the resamples are computed differently**: `ceiling((1/-K) *
   log(1 - ((Linf * 0.95)/Linf)))` for `maxDen` (`(Linf * 0.95)/Linf` can be 0.95 plus or
   minus an ulp), `ceiling(-log(0.05) / K)` for the resamples. They can differ where the
   quotient is within rounding of a whole number. A given `agemax` is `maxDen`'s even when the
   density fails, while the other values of `maxDen` are NA.
5. **`phiL`'s limits come from the resamples' `phiL`**, not from the limits of `Linf` and `K`.
6. **The fallback keeps the fits**: the warning ends "The fits of the resamples are returned
   (bootRaw, seed, Rn_max) with the medians and univariate confidence intervals (median, CI);
   maxDen and multiCI are NA.", with `bootKde`'s reason before it, which for a stop in `ks`
   includes ks's own message (`bootsummary_binned5`). `BootSummary::warning` is that text.
7. **A missing or infinite estimate** (NaN) makes `var(x)` NA for its parameter, so `chol()`
   stops at that column ("the leading minor of order k is not positive") and the summary falls
   back; `median()` and `quantile()` drop NA and NaN (`na.rm = TRUE`) but keep infinities, and a
   missing time of the year is left out of `unwrapCircular`'s gaps (`bootsummary_na`,
   `bootsummary_inf`). The fits `ELEFAN_GA_boot` and `ELEFAN_SA_boot` return are always finite.

The `bootsummary` family calls `bootSummary` on given estimates (`alba_boot`, and simulated
ones), so the density is tested on more resamples than `ELEFAN_GA_boot`'s cases can afford to
fit; the `elefan_ga_boot` and `elefan_sa_boot` cases check `ElefanGaBoot::summary` and
`ElefanSaBoot::summary` too (all but `boot_example`, `sa_boot_example`, `sa_boot_test` and
`sa_boot_defaults` have too few resamples for a density: the fallback).

### Kernel density (ks)

`parrotfish_core::ks` (crate-private) ports ks 1.15.3 (the version in the R reference image,
`reference/output/r-package-versions.csv`) on the path `bootKde` takes, from its R and C code
(`R/selector.R`, `R/kfe.R`, `R/normal.R`, `R/prelim.R`, `R/mise.R`, `R/kde.R`, `R/kdde.R`,
`R/binning.R`, `src/ks.c`), line by line: 3 or 5 columns (`bootSummary` has no other), no
derivatives (`deriv.order = 0`), the default pilot and pre-transformation. ks bins by default
(`default.bflag`) above 1000 rows for more than 2 columns: for 3 columns both `Hpi` and `kde`
bin (below); `Hpi` never bins above 4 columns, and `kde` then stops. 4 columns are not ported
(`hpi` and `kde_at_data` assert it).

`ks::Hpi(x, nstage = 1)` (`ks::hpi`):

1. `pre.sphere(x)`: `x %*% matrix.sqrt(chol2inv(chol(var(x))))`; `S12 <- matrix.sqrt(var(x))`
   and `chol2inv(chol(S12))`, which can stop.
2. The pilot `gdscalar` (`pilot = "dscalar"`, as for every `d > 2`): the normal-scale sixth-order
   functional `psins(6, var(x.star))`, then `B1`, `B2` (with `nu(2, Sinv)`, Kan's recursion
   on the eigenvalues), `B3` (a product through the Matrix package's sparse Kronecker product,
   in its order) and `g = (2 B1 / (-B2 + sqrt(B2^2 + 4 B1 B3)))^(1/(d+8)) n^(-1/(d+8))`.
3. The fourth-order functional `kfe(x.star, g^2 I, deriv.order = 4)`: the exact branch of
   `dmvnorm.deriv.sum` (Chacon and Duong's Hermite recursion over the unique derivatives), over
   the pairs of rows in R's blocks of `ceiling(1e6 / nudind)` pairs, the column sums in long
   double, `(2 * result + n * hm0) / n^2`.
4. `optim(vech(matrix.sqrt(Hns(x.star))), pi.temp, method = "BFGS")`, where `pi.temp` is the
   plug-in AMISE, `1/(det(H)^(1/2) n) 2^-d pi^(-d/2) + 1/4 vecPsi4 . (vec H %x% vec H)` of `H
   = invvech(par)^2`; then `H <- invvech(par)^2`, back-transformed `S12 %*% H %*% S12`.

For more than 1000 rows of 3 columns (`binned = TRUE`), step 3 is the binned branch of
`dmvnorm.deriv.sum` (`ks::kfe4_binned`), on a grid `Hpi` builds before the pilot:

- `H.max.star <- (((d+8)^((d+6)/2)*pi^(d/2)*RKr)/(16*(d+2)*n*gamma(d/2+4)))^(2/(d+4))*
  var(x.star)` (`RKr <- nu(0, diag(d))*2^(-d)*pi^(-d/2)`, `nu(0, .)` being 1;
  `ks::h_max_factor`), and `binning(x.star, H = H.max.star, bgridsize = rep(31, 3))`
  (`ks::binning`): 31 points a dimension (`default.bgridsize(3)`) from `min - 3.7 h` to `max +
  3.7 h`, `h = sqrt(diag(H))`, and ks's linear binning `massdist3d` (`src/ks.c`). `Hpi`'s
  binning of the unsphered data, `bin.par`, is used only by other pilots and is skipped (it
  could only stop on bounds that are not finite, where `pre.sphere` has stopped already).
- `kdde.binned.nd(G, deriv.order = 4)` (`ks::kdde_binned_nd`): `L <-
  pmin(ceiling(8*lambda/delta), M-1)` grid offsets a dimension (`lambda` the square root of
  the largest singular value of `G`), the fourth derivatives of the normal density on
  `expand.grid` of `delta*(-(L-1):(L-1))` (`dmvnorm.deriv(deriv.vec = FALSE)`: Chacon and
  Duong's recursion, the 15 unique derivatives in `Ksum`'s order), divided by `n =
  sum(counts)`, each convolved with the counts by `symconv.nd` (`ks::symconv_nd`: R's `fft()`
  of the arrays zero-padded to `2^ceiling(log2(M + N))` in each dimension, the counts placed
  from `round(N/2) + 1`, `Re(fft(K*C, inverse = TRUE)/prod(P))`).
- `sumval[j] <- sum(bin.par$counts * n * est[[j]])` for each of the 81 derivatives (`n` the
  rows), `/n^2`.

`ks::kde(x, H, eval.points = x)` (`ks::kde_at_data`) is `kde.points`: `dmvnorm.mixt`, the
components `1/n * mvtnorm::dmvnorm(x, mean = x[i, ], sigma = H)` added in order. mvtnorm 1.4-2's
`dmvnorm` is `chol()`, `backsolve(transpose = TRUE)`, `colSums()` of the squares and `exp()`;
for a single row R's byte code calls C's `exp`, for a vector R's vectorised `exp` (`rnum::exp`).

For more than 1000 rows of 3 columns `kde` bins (`ks::kde_binned_at_data`): `kdde.binned(x,
H, bgridsize = rep(31, 3))` (31, not `default.gridsize(3)`'s 51: `ks.defaults` gives
`bgridsize <- default.bgridsize(d)` when neither grid size is given) bins the data with `h =
sqrt(diag(H))`, takes `kdde.binned.nd(H, deriv.order = 0)` (`L <- pmin(ceiling(4*lambda/delta),
M-1)`, the normal density on the grid offsets, one `symconv.nd`), and `predict(fhat, x =
eval.points)` interpolates the grid estimate at the data: `grid.interp` finds the grid uniform
(`all.equal` of its differences) and calls ks's `interp3d` (`src/ks.c`, `ks::interp3d`), the
trilinear interpolation, its 8 terms added in C's order.

R behaviour reproduced on purpose in the binned path:

1. **The estimate is shifted one grid point up in each dimension with an even `L`**:
   `symconv.nd` places the counts from `round(N/2) + 1` with `N = 2L - 1`, which R's `round()`
   takes half to even, as `symconv.1d` does (see "bootUniSummary"). In `bootsummary_binned3`
   every `L` is even (16 for `Hpi`; 6, 30 and 30 for `kde`), so both are shifted; computing the
   placement as `L` moves `maxDen` to another resample.
2. **`massdist3d` and `interp3d` have no case for a point one bin below the grid** (`ix ==
   -1`, which `massdist1d` has): such a point is dropped, and its density is 0. Points on the
   grid's last point in a dimension go to the corners that exist (`ix == ixmax + 1`).
3. **`kdde.binned.nd` evaluates the kernel in blocks**: `block.indices(1, prod(N), block.limit
   = 1e5)` for the fourth derivatives (`1e6` for the density), and `array(keval[,s], dim = N)`
   of a block of fewer than `prod(N)` rows recycles its values; the blocks' convolutions are
   added. This happens when every `L` reaches 24 (`prod(N) = 47^3 > 1e5`), for example for
   1100 estimates spread uniformly. `bootsummary_binned3_blocks` (#95) is such a case: every
   `L` of `Hpi`'s functional is at least 24, so its 15 fourth derivatives are evaluated in two
   blocks (100000 and 3823 rows of the `47^3` grid), the second recycled. Rust matches R
   (`maxDen` and `multiCI` identical, `median` and `CI` bit-identical, `H` and the density
   within 2.1e-13, measured 2026-12-18 on aarch64 macOS). Its 90 `fft()`s of `128^3` points
   (`P = 2^ceiling(log2(31 + 47))`) take about 70 s of a debug build, against 21 s for every
   other parity case together (64 s on wasm32 in Node.js, also at its tiers), so it runs only
   with `PARROTFISH_FULL_PARITY=1` (Rust and Node.js) and `pytest -m slow` (Python), not in CI
   but in every release (#145; see "Parity testing").
4. **`Binning grid may be too coarse ...`**, the warning `kdde.binned.nd` gives for `min(L) <=
   1`, is not reproduced (the estimate is): it needs a bandwidth below a sixteenth of a grid
   step (`kde`) or an eighth (`Hpi`), and would reach the user only through R's warnings, not
   `bootSummary`'s result.

The matrix arithmetic is R's (`rlinalg`): `%*%` (the reference BLAS's `dgemm`, a sum in
order), `var()` (`cov.c`'s two-pass means and long double sums), `chol()` (LAPACK's `dpotrf2`),
`chol2inv()` (`dpotri`), `det()` (`dgetrf2`, the sum of the logs of the diagonal, `exp`) and
`backsolve()` (`dtrsm`). `eigen()` and `svd()` (for `matrix.sqrt` and `nu`) are not LAPACK's:
see "Differences", "Kernel density".

## Python API

`crates/parrotfish-py` builds the `parrotfish` package: a native module, `parrotfish._core`
(PyO3, abi3 for Python 3.10 and later), and pure-Python modules that re-export its names by
family. The binding converts and does no arithmetic: every number comes from `parrotfish-core`.
It builds `parrotfish-core` with the `parallel` feature, so `fit_ga` evaluates each generation
on all cores, with the same results (see "Performance").

| TropFishR | Python | Rust |
| --- | --- | --- |
| `lfq` object | `parrotfish.LfqData(mid_lengths, dates, catch)` | `LfqData::new` |
| the wide CSV (no R counterpart) | `LfqData.from_csv(path or file)`, `LfqData.from_csv_text(text)` | `LfqData::from_csv_reader` |
| a wide `data.frame` (no R counterpart) | `LfqData.from_pandas(frame)`: mid-lengths as the index, dates as the columns | `LfqData::new` |
| `lfq$midLengths`, `lfq$dates`, `lfq$catch` | `.mid_lengths`, `.dates`, `.catch` (new numpy arrays) | `mid_lengths()`, `dates()`, `catch()` |
| `lfqCreate(data, Lname, Dname, Fname = NA, bin_size = 1, Lmin = 0, length_unit = "cm", plus_group = FALSE, aggregate_dates = FALSE)` | `parrotfish.lfq_create(lengths, dates, frequencies=None, *, bin_size=1.0, lmin=0.0, length_unit="cm", plus_group=None, aggregate_dates=False)`, the columns `data[Lname]`, `data[Dname]`, `data[Fname]` | `lfq::lfq_create` |
| the long CSV of measurements (no R counterpart) | `parrotfish.read_measurements_csv(path or file)`, `read_measurements_csv_text(text)`: a dict of `lengths`, `dates`, `frequencies`, so `lfq_create(**read_measurements_csv(path))` | `Measurements::from_csv_reader` |
| `lfqModify(lfq, bin_size = NA, aggregate = NA, plus_group = FALSE, minDate = NA, maxDate = NA, years = NA, Lmin = NA, Lmax = NA)` | `parrotfish.lfq_modify(lfq, *, bin_size=None, aggregate=None, plus_group=None, min_date=None, max_date=None, years=None, lmin=None, lmax=None)` | `lfq::lfq_modify` |
| `VBGF(param, t = t)` | `parrotfish.growth.vbgf(param, t)` | `growth::length_at_age` |
| `VBGF(param, L = L)` | `parrotfish.growth.age_at_length(param, L)` | `growth::age_at_length` |
| `M_empirical(Linf, Winf, K_l, K_w, temp, tmax, tm50, GSI, Wdry, Wwet, Bl, schooling = FALSE, method)` | `parrotfish.mortality.m_empirical(method, *, Linf=None, Winf=None, K_l=None, K_w=None, temp=None, tmax=None, tm50=None, GSI=None, Wdry=None, Wwet=None, Bl=None, schooling=False)` | `mortality::m_empirical` |
| `catchCurve(param, catch_columns = NA, cumulative = FALSE, calc_ogive = FALSE, reg_int = NULL, reg_num = 1, auto = FALSE, binSize = NA)`, `param` with `midLengths` | `parrotfish.mortality.catch_curve(data, par, *, M=None, catch_columns=None, cumulative=False, calc_ogive=False, reg_int=None, auto=False, bin_size=None)` | `mortality::catch_curve` |
| the same, `param` with `age` | `parrotfish.mortality.catch_curve_age(data, *, M=None, catch_columns=None, cumulative=False, calc_ogive=False, reg_int=None, auto=False, bin_size=None)` | `mortality::catch_curve_age` |
| `lfqRestructure(lfq, MA = 5, addl.sqrt = FALSE)` | `parrotfish.elefan.restructure(lfq, ma=5, addl_sqrt=False)` | `elefan::lfq_restructure` |
| `lfqFitCurves(lfqRestructure(lfq, MA, addl.sqrt), par, agemax = NULL, flagging.out = TRUE)` | `parrotfish.elefan.fit_curves(lfq, par=None, *, agemax=None, flagging_out=True, ma=5, addl_sqrt=False)` | `lfq_restructure`, then `FitCurvesData::new(..).fit(..)` |
| `ELEFAN(lfq, Linf_fix, Linf_range, K_range, C, ts, MA, addl.sqrt, agemax, flagging.out, method, cross.date, cross.midLength, cross.max)` | `parrotfish.elefan.fit_rsa(lfq, *, linf_fix=None, linf_range=None, k_range=None, C=0.0, ts=0.0, ma=5, addl_sqrt=False, agemax=None, flagging_out=True, method="optimise", cross_date=None, cross_mid_length=None, cross_max=False, progress=None)` | `elefan::elefan_with_progress` |
| `seq(from, to, length.out = n)`, `exp(seq(log(from), log(to), length.out = n))` | `parrotfish.elefan.grid(from_, to, length_out, *, log=False)` | `elefan::grid` (#128: R's values bit for bit, which numpy's `linspace` and `geomspace` are not) |
| `ELEFAN_GA(lfq, seasonalised, low_par, up_par, popSize, maxiter, run, pmutation, pcrossover, elitism, MA, addl.sqrt, agemax, flagging.out, seed)` | `parrotfish.elefan.fit_ga(lfq, *, seasonalised=False, low_par=None, up_par=None, pop_size=100, maxiter=200, run=50, pmutation=0.1, pcrossover=0.8, elitism=None, ma=5, addl_sqrt=False, agemax=None, flagging_out=True, seed=None, progress=None)` | `elefan::elefan_ga` |
| `ELEFAN_SA(lfq, seasonalised, init_par, low_par, up_par, SA_time, maxit, nb.stop.improvement, SA_temp, MA, addl.sqrt, agemax, flagging.out)` | `parrotfish.elefan.fit_sa(lfq, *, seasonalised=False, init_par={"Linf": 50, "K": 0.5, "t_anchor": 0.5, "C": 0, "ts": 0}, low_par=None, up_par=None, sa_time=60.0, maxit=None, nb_stop_improvement=None, sa_temp=1e5, ma=5, addl_sqrt=False, agemax=None, flagging_out=True, seed=100377, progress=None)` | `elefan::elefan_sa_with` |
| `lfqResample(lfq, sampSize = NA)` after `set.seed(seed)`, or for each of `boot$seed` | `parrotfish.lfq_resample(lfq, *, samp_size=None, seed=None, boot=None)` | `lfq::lfq_resample`, `lfq_resample_seeds` |
| `ELEFAN_GA_boot(lfq, seasonalised, low_par, up_par, popSize, maxiter, run, pmutation, pcrossover, elitism, MA, addl.sqrt, agemax, flagging.out, nresamp, seed, bin_size)`: its `bootRaw` and `seed` | `parrotfish.elefan.fit_ga_boot(lfq, *, seasonalised=False, low_par=None, up_par=None, pop_size=60, maxiter=50, run=10, pmutation=0.2, pcrossover=0.8, elitism=None, ma=5, addl_sqrt=False, agemax=None, flagging_out=True, nresamp=200, bin_size=None, seed=None, progress=None)` | `elefan::elefan_ga_boot` |
| `ELEFAN_SA_boot(lfq, seasonalised, init_par, low_par, up_par, nresamp, SA_time, SA_temp, maxit, MA, addl.sqrt, agemax, flagging.out, seed)`: its `bootRaw` and `seed` | `parrotfish.elefan.fit_sa_boot(lfq, *, seasonalised=False, init_par={'Linf': 50, 'K': 0.5, 't_anchor': 0.5, 'C': 0, 'ts': 0}, low_par=None, up_par=None, nresamp=200, sa_time=60.0, sa_temp=1e5, maxit=None, ma=5, addl_sqrt=False, agemax=None, flagging_out=True, seed=None, progress=None)` | `elefan::elefan_sa_boot` |
| `bootSummary(res, CI, agemax)` (internal; `ELEFAN_GA_boot`'s `maxDen`, `median`, `CI`, `multiCI`) | `parrotfish.elefan.boot_summary(boot, *, ci=95.0, agemax=None)` | `elefan::boot_summary` |
| `bootUniSummary(x, CI)` (internal) | `parrotfish.boot.boot_uni_summary(x, ci=95.0)` | `boot::boot_uni_summary` |
| `catchCurve(param, boot = boot, cumulative, calc_ogive, reg_int, agerange, natMort, robustReg, yearSel, yearCombine, binSize, CI)` | `parrotfish.mortality.catch_curve_boot(lfq, boot, *, cumulative=False, calc_ogive=False, reg_int=None, agerange=None, nat_mort=None, robust_reg=False, year_sel=None, year_combine=False, bin_size=None, ci=95.0)` | `mortality::catch_curve_boot` |
| `Z_BevertonHolt(param, catch_columns = NA, Lprime_tprime)`, `param` with `midLengths` | `parrotfish.mortality.z_beverton_holt(data, par, *, Lprime_tprime, catch_columns=None)` | `mortality::z_beverton_holt` |
| the same, `param` with `age` (or `midAge`) | `parrotfish.mortality.z_beverton_holt_age(data, *, Lprime_tprime, catch_columns=None)` | `mortality::z_beverton_holt_age` |
| `powell_wetherall(param, catch_columns = NA, reg_int = NULL)` | `parrotfish.mortality.powell_wetherall(data, *, reg_int, catch_columns=None)` | `mortality::powell_wetherall` |
| `Z_CPUE(param, method = "standard", omit_age1 = FALSE)` | `parrotfish.mortality.z_cpue(cohort, age, cpue, *, method="standard", omit_age1=False)` | `mortality::z_cpue` |
| `MstochThen(boot, resid = FALSE, seed = NULL, CI = 95)`: what it adds to `boot` | `parrotfish.mortality.m_stoch_then(boot, *, resid=False, seed=None, ci=95.0)` | `mortality::m_stoch_then` |
| `select_ogive(s_list, Lt, Lc = NA)` | `parrotfish.selectivity.select_ogive(s_list, Lt, Lc=None)` | `selectivity::select_ogive` |
| `select(param, plot = FALSE)`: what it adds to `param` | `parrotfish.selectivity.select(mid_lengths, type, catch_per_net, mesh_sizes)` | `selectivity::select` |
| `prod_mod(data, plot = FALSE)` | `parrotfish.production.prod_mod(year, Y, f=None, CPUE=None)` | `production::prod_mod` |
| `VPA(param, catch_columns = NA, catch_unit = NA, catch_corFac = NA, terminalF = NA, terminalE = NA, analysis_type = "VPA", algorithm = "new", plus_group = TRUE, LW_unit = "kg", landings = NULL, sampleWeight = NULL, raiseBy = "sample")`, `param` with `age` | `parrotfish.vpa.vpa_age(data, par, *, catch_columns=None, catch_unit=None, catch_cor_fac=None, terminal_F=None, terminal_E=None, analysis_type="VPA", algorithm="new", plus_group=True, LW_unit="kg", landings=None, sample_weight=None, raise_by="sample")` | `vpa::vpa_age` |
| the same, `param` with `midLengths` | `parrotfish.vpa.vpa_length(data, par, *, ...)`, the same arguments | `vpa::vpa_length` |
| `VPA(param, boot = boot, catch_unit = NA, catch_corFac = NA, LW_unit = "kg", landings = NULL, sampleWeight = NULL, raiseBy = "sample", analysis_type = "VPA", algorithm = "new", natMort = NULL, yearSel = NA, yearCombine = FALSE, binSize = NA, CI = 95)`: what it adds to `boot` | `parrotfish.vpa.vpa_boot(lfq, boot, *, nat_mort=None, fm=None, a=None, b=None, catch_unit=None, catch_cor_fac=None, LW_unit="kg", landings=None, sample_weight=None, raise_by="sample", analysis_type="VPA", algorithm="new", year_sel=None, year_combine=False, bin_size=None, ci=95.0)` | `vpa::vpa_boot` |
| `lfqRaise(lfq, landings, sampleWeight = NULL, by = "sample", a = NULL, b = NULL, LW_unit = "kg")` | `parrotfish.vpa.lfq_raise(data, landings, *, sample_weight=None, by="sample", a=None, b=None, LW_unit="kg")` | `vpa::lfq_raise` |
| `predict_mod(param, type = "ypr", FM_change = NA, E_change = NA, FM_relative = FALSE, Lc_change = NULL, tc_change = NULL, s_list = NA, curr.E = NA, curr.Lc = NA, Lmin = NA, Lincr = NA, LW_unit = "kg")` | `parrotfish.prediction.predict_mod_ypr(param, *, FM_change=None, E_change=None, FM_relative=False, Lc_change=None, tc_change=None, s_list=None, curr_E=None, curr_Lc=None, Lmin=None, Lincr=None, LW_unit="kg")` | `prediction::predict_mod_ypr` |
| `predict_mod(param, type = "ThompBell", ..., stock_size_1 = NA, age_unit = "year", plus_group = NA)` | `parrotfish.prediction.predict_mod_thomp_bell(param, *, FM_change=None, E_change=None, FM_relative=False, Lc_change=None, tc_change=None, s_list=None, stock_size_1=None, age_unit="year", curr_E=None, curr_Lc=None, plus_group=None, LW_unit="kg")` | `prediction::predict_mod_thomp_bell` |
| `predict_mod(param, boot = boot, type, FM_change = NA, stock_size_1 = NA, age_unit = "year", plus_group = NA, natMort = NULL, bootSel = "catchCurve", LW_unit = "kg", binSize = NA, CI = 95)`: what it adds to `boot` | `parrotfish.prediction.predict_mod_boot(lfq, boot, *, type, FM_change=None, nat_mort=None, boot_sel="catchCurve", a=None, b=None, Lmat=None, wmat=None, Lr=None, tr=None, stock_size_1=None, age_unit="year", plus_group=None, LW_unit="kg", bin_size=None, ci=95.0)` | `prediction::predict_mod_boot` |
| `stop()` | `parrotfish.ParrotfishError`, a `ValueError`, with the Rust message | `parrotfish_core::Error` |

Names are Python's (`snake_case`); docstrings give TropFishR's. Each function returns a
dictionary, as the project brief asks, typed for type checkers by a `TypedDict` in
`parrotfish.elefan`: `restructure` returns `Restructured` (`rcounts` (float64), `peaks_mat`
(int64), `asp`, `ma` and `addl_sqrt`). The growth parameters and the scores keep TropFishR's
names, as in R's `par` lists and the literature: `Linf`, `K`, `t_anchor`, `C`, `ts`, `phiL`,
`ESP`, `fASP`, `fESP`, `Rn_max`; everything else is `snake_case`.

`lfq_create` and `lfq_modify` (#78) return an `LfqData`; they live in `parrotfish.lfq`, with
the `Measurements` dict `read_measurements_csv` returns, and are re-exported at the top level,
next to `LfqData`. `lfq_create` takes R's columns themselves rather than a data frame and
their names: `lengths`, `dates` (`NaT` or `None` where missing) and optionally `frequencies`,
each anything numpy reads, so a pandas DataFrame's columns as they are. `plus_group` is the
mid-length of R's `plus_group = c(TRUE, pg)`; `None` and `False` are R's `FALSE`, and `True`
(R's interactive plus group) raises. `lfq_modify`'s options are keyword-only and default to
R's `NA` (`None`, and NaN for the numbers): no change. `aggregate` is `"year"`, `"quarter"` or
`"month"`; `min_date` and `max_date` dates as `LfqData` reads them; `years` an integer or a
sequence of integers. Neither changes its input.

`parrotfish.growth.vbgf(param, t)` and `age_at_length(param, L)` take R's `param` as a dict by
TropFishR's names (`Linf`, `K`, `t0`, `t_anchor`, `C`, `ts`, `D`; `None` leaves one out) and the
ages or lengths as anything numpy reads (a number is one value; NaN is missing), and return a
float64 array. `L` keeps R's capital, as `fit_rsa`'s `C`. `phiL` is ignored, so an ELEFAN fit's
`par` can be passed as it is; `Winf`, `b` and `L0`, the VBGF for weight and the form with `L0`,
are not ported and raise, as any other key does. Without `K` they raise R's message ("Please
provide a K parameter in 'param'.") after the check of the first value, as R's order is (lines
76 and 81 of `VBGF.R`); without `Linf`, the core's `MissingLinf`, as for R's `Linf = NA`.

`parrotfish.mortality` (#79) binds `M_empirical` and `catchCurve`. `m_empirical(method, ...)`
takes `method` first (R's only required argument), one of R's names (`"Pauly_Linf"`) or a
sequence of them; an unknown name raises (R adds an NA row for it). The inputs are keyword-only
and keep R's names (`Linf`, `K_l`, `GSI`, `Wdry`, `Bl`, ...), as symbols of the literature;
`None` is R's `NULL` (not given) and NaN R's `NA`; `Bl` is anything numpy reads, a number one
length. It returns R's matrix as `MEstimates`, `{"names", "M"}` (the row names, `None` for the
rows of duplicated methods, and a float64 array with NaN for R's `NA`), or with `"Gislason"`
R's data frame as `SizeDependentM`, `{"Bl", "Ml"}`.

`catch_curve(data, par, ...)` takes R's `param` in two parts. `data` is an `LfqData` (its
mid-lengths and catch matrix) or a dict of `mid_lengths` and `catch`, which reaches every
reference case (unsorted or negative mid-lengths among them, which `LfqData` rejects); the catch
is R's vector (a 1-dimensional array), matrix (2-dimensional) or data frame (a pandas
DataFrame, which R treats otherwise in one place: see "catchCurve", "Age composition data",
reproduced behaviour 3). `par` holds R's growth parameters by TropFishR's names (`Linf`, `K`,
`t0`, `C`, `ts`; `None` leaves one out, so `Linf` and `K` NaN, which the core rejects as R);
`t_anchor` and `phiL`, which `catchCurve` does not use, are ignored, so an ELEFAN fit's `par` can
be passed as it is, and any other key raises (`D` too, which R would ignore). `M` is R's
`param$M`. `catch_curve_age(data, ...)` takes a dict of `age` (numbers, or strings such as
`"7+"`) and `catch`. The options are R's in snake_case (`binSize` is `bin_size`); `M` keeps R's
capital. `reg_int` is a pair or a sequence of pairs, a line each (R's `reg_num` is their
number), and one of `reg_int` and `auto=True` is needed: R's default asks for the points on a
plot. Point and column numbers (`reg_int`, `catch_columns`, and each line's `reg_int` in the
result) **count from 1, as in R**: they are the numbers R's plot shows and TropFishR's examples
use, and R's and the core's messages count from 1, so an R script carries over without a silent
shift of the regression by one point. (The indices of other results, such as `fit_rsa`'s `best`
and `fit_curves`' `cohort`, count from 0; they index the result's own arrays.)

Both return a `CatchCurve` dict: `x` and `y`, the points (R's `t_midL` and `lnC_dt`, or
`ln_Linf_L` and `lnC`; for ages `tplusdt_2` or `classes.num`); `lines`, a `RegressionLine` dict
per line (`reg_int`, `intercept`, `slope`, `se_slope`, `r_squared`, `df_residual`, `Z`, `se`,
`confidence_int` and `FM`, `None` without `M`), where R gives `Z`, `se` and `confidenceInt` as
vectors for one line and lists for several; `ogive`, the `SelectionOgive` (`intercept`, `T1`,
`T2`, `Sobs`, `ln_1_S_1`, `Sest`, `t50`, `t75`, `t95`, `L50`, `L75`, `L95`, `warning`), or
`None`; and `rebinned` (`mid_lengths` and `catch`, a vector if the catch was one), or `None`. For
age data `L50`, `L75` and `L95` are `None`: R's result has no such elements (no growth
parameters), which differs from an NA one. `warning` is R's warning, word for word
(`SelectionOgive::warning`), when the ogive could not be estimated (its selection parameters are
then NaN), and `None` otherwise: a field rather than a Python warning, as R's other warnings are
not raised either (see "Warnings"), and so a caller that runs many fits can collect it. The
mortality and selection symbols keep R's names. Each result type is converted in one function of
`src/mortality.rs` (`line_dict`, `ogive_dict`, `rebinned_dict`, `catch_curve_dict`), so a
change of the core's types changes one place.

`fit_curves` (`CurveFit`) restructures the data with `ma` and `addl_sqrt` (R's `lfqFitCurves`
takes an `lfq` already restructured), then scores `par`, a dict by TropFishR's names; `par`
defaults to R's default, `Linf = 100, K = 0.1, t_anchor = 0.25`. It returns `ESP`, `fASP`,
`fESP`, `Rn_max`, `agemax`, `ncohort`, the curve points (`curves`: arrays `t`, `Lt`, `cohort`
and `rel_age`, R's `Lt` data frame, with `cohort` counted from 0, R's `ct` minus 1), and what R
keeps internal but a plot needs: `anchors` (`tAs`) and `hit` (int64, shaped like the catch).

`fit_ga` (`GaFit`) returns the estimates `Linf`, `K`, `t_anchor`, `C` and `ts` (0 when not
seasonalised), `phiL` and `Rn_max`, flat; `par`, R's `par` list (`C` and `ts` only when
seasonalised, then `phiL`), which `fit_curves` takes as it is (it ignores `phiL`); `ncohort`
and `agemax`; `seasonalised`; `seed`; the bounds searched as `low_par` and `up_par`; and the
genetic algorithm's run, which R does not return: `iter`, `stop` (`"run"`, `"max_fitness"`,
`"maxiter"` or `"cancelled"`), `best_fitness` and `mean_fitness` per generation (R's
`fit@summary`, which `plot.score` draws), `solution`, `population` and `fitness`. It leaves
out `rcounts`, `peaks_mat` and `ASP`, which R's result carries: `restructure` gives them.
`parallel`, `monitor`, `plot` and `plot.score` are not taken. The arguments after `lfq` are
keyword-only (R's are positional too), so that a long list of numbers cannot be passed in the
wrong order; `fit_curves` takes `par` by position, as R's second argument.

`fit_rsa` (`RsaFit`, #61) returns the estimates flat and as `par` (all six: R's `par` always
has `C` and `ts`), `Rn_max`, `ncohort` and `agemax`, and the grid: `score_mat` (a row per `K`,
a column per `Linf`, as R's), `linfs` and `ks`, R's dimnames (`linf_names`, `k_names`), `best`
(the best cell, `(row, column)`, 0-based) and what R keeps internal but a plot of the surface
needs: each cell's `ESP` and `t_anchor` (`esp_mat`, `t_anchor_mat`). `cancelled` says the
progress callback stopped the fit (below). `method` is `"optimise"` or `"cross"`; `"cross"`
takes `cross_date` (a date, as `LfqData` reads one) and `cross_mid_length`, or `cross_max=True`,
and raises R's message without them. `C` keeps TropFishR's capital, as in `par`.

`fit_sa` (`SaFit`, #61) returns what `fit_ga` returns of the estimates (`par` as R's: `C` and
`ts` only when seasonalised, then `phiL`), with `seed`, `iter` (temperature steps), `stop`
(`"maxit"`, `"sa_time"`, `"nb_stop_improvement"`, `"max_call"` or `"cancelled"`) and
`score_trace`, the score (`fESP`) of every evaluation in order, the data of R's score graph
(`plot.score`). `init_par`'s default is R's, and `init_par=None` is R's
`NULL` (each start then from `init_par_ALL`, `Linf` the largest mid-length); a parameter left
out of a dict takes R's default likewise. `sa_time=None` sets no time limit; with both
`sa_time=None` and `maxit=None` the run ends at GenSA's own limits. `seed` is GenSA's
(`GenSA`'s `seed`, default 100377 as R's, which `ELEFAN_SA` cannot change), a whole number from
0 to 2^32 - 1. `sa_time` runs on the system's monotonic clock (`std::time::Instant`); R
measures CPU time (see "ELEFAN_SA", "Time limit, progress and cancellation"). `verbose`,
`plot` and `plot.score` are not taken.

**The bootstrap** (#80). `fit_ga_boot` (`GaBoot`) returns what `ELEFAN_GA_boot` returns but
its summary, keyed by R's names (an `lfqBoot` object): `boot_raw` (R's `bootRaw`: a dict of
float64 arrays, a value per resample, `Linf`, `K`, `t_anchor`, `C` and `ts` when seasonalised,
`phiL` and `agemax`), `seed` (int64, R's `seed`: `seed + x` for each resample) and `Rn_max` (each
fit's score, unrounded); and what R does not return: `seasonalised`, `base_seed` (the seed given
or drawn), `cancelled` (stopped before the last resample), and per resample `ncohort`, `iter`
and `stop`. The summary is `boot_summary(boot, ci=, agemax=)` (`BootSummary`), as the core keeps
it apart (`ElefanGaBoot::summary`), so that a run stopped early keeps its fits; `agemax` must be
passed again (R passes `ELEFAN_GA_boot`'s on). It returns `names` (the parameters, `phiL` and
`agemax`), `Rn_max` rounded to 3 decimals (R's), `max_den` and `median` (a float per name), `ci`
and `multi_ci` (`(lo, up)` per name), `density` (`H`, the bandwidth matrix, `estimate`,
`max_index` from 0, and `in_ci`, or `None` when the density could not be estimated) and
`warning` (R's, word for word, else `None`). It reads `boot["boot_raw"]` (`Linf`, `K`,
`t_anchor`, and both `C` and `ts` or neither; `phiL` and `agemax` ignored, any other key raises)
and `boot["Rn_max"]`, so it summarises a dict built by hand too. `ci` is R's `CI` in snake_case.

`fit_sa_boot` (`SaBoot`, #101) returns the same for `ELEFAN_SA_boot`, with `evaluations` (of the
score in each resample's annealing) besides `ncohort`, `iter` (GenSA's step when it stopped) and
`stop` (`"maxit"`, `"sa_time"` or `"max_call"`, as `fit_sa`'s), and `boot_summary` summarises it
the same way. It takes `ELEFAN_SA_boot`'s arguments: `fit_sa`'s (`init_par`'s default and
`None` as `fit_sa`'s; `sa_time` per resample, on the monotonic clock) but `nb_stop_improvement`
and GenSA's `seed`, which `ELEFAN_SA_boot` does not have (it runs GenSA with R's seed,
`GENSA_SEED`); its `seed` is the bootstrap's, drawn and returned as `base_seed` when `None`, as
`fit_ga_boot`'s.

`lfq_resample(lfq, seed=s)` returns `lfqResample` after `set.seed(s)`, an `LfqData`;
`lfq_resample(lfq, boot=b)` a list, one per `b["seed"]` (the data sets the bootstrap fitted,
`lfq_resample_seeds`). Exactly one of the two is needed: R's `lfqResample` without them draws from
the session's generator, which Python has no counterpart of. `catch_curve_boot(lfq, boot, ...)`
(`CatchCurveBoot`) takes a boot object's `seed` and `boot_raw` (`Linf`, `K`, and `C` and `ts`
when both are there), R's `checkBoot` message when a column is missing; `nat_mort` is the name of
a `boot_raw` column (R's `natMort`) or a value per resample; `reg_int` a pair counted from 1. It
returns the columns R adds to `bootRaw` (`Z`, and `FM`, `L50`, `L75` or `None`), their summaries
(`max_den`, `median`, `ci`, dicts by name, as R's `maxDen`, `median` and `CI`), R's `misc`
(`intercept`, `points`, `knife_edge`, `None` without `calc_ogive`, `regint`), and what R warns
about as fields: `reg_int` (each resample's points, from 1, or `None`), `skip` (R's reason, or
`None`), `no_ogive` and `non_integer_catch` (see "Warnings"). `boot_uni_summary(x, ci)`
(`parrotfish.boot`, `BootUniSummary`) gives `max_den`, `median` and `ci`, `bootUniSummary`'s
summary of one estimate.

**Mean length and selectivity** (#117). `z_beverton_holt(data, par, *, Lprime_tprime,
catch_columns=None)` takes `data` as `catch_curve` does (an `LfqData` or a dict of
`mid_lengths` and `catch`), and `par` with R's `param$Linf` and `param$K`, both required (NaN is
R's `NA`; `t0`, `C`, `ts`, `t_anchor` and `phiL` are ignored, so an ELEFAN fit's `par` can be
passed as it is, and any other key raises). `z_beverton_holt_age(data, *, Lprime_tprime,
catch_columns=None)` takes `catch_curve_age`'s dict of `age` and `catch` (R's `midAge` is `age`
here). `Lprime_tprime` keeps R's name, as a symbol, and has no default, as in R. They return
`ZBevertonHolt`, `{"Lmean", "Lprime", "Z"}`, and `ZBevertonHoltAge`, `{"tmean", "tprime",
"Z"}`: R's names of the values it adds to `param`. `powell_wetherall(data, *, reg_int,
catch_columns=None)` takes `data` likewise and `reg_int`, the first and last class of the
regression counted from 1, required (R's default asks on a plot). It returns `PowellWetherall`:
R's `Lmean_Lprime` and `Lprime` (float64 arrays), `Linf_est`, `se_Linf`, `confidenceInt_Linf`,
`ZK`, `se_ZK` and `confidenceInt_ZK` (pairs), and the line R's plot draws, which a plot needs
and R does not return: `intercept` and `slope` (`summary(lm)$coefficients[1]` and `[2]`, read
by position as R reads them), `r_squared` and `df_residual`. `catch_columns` counts from 1 and
is required for a catch matrix, as in `catch_curve`. `parrotfish.selectivity.select_ogive(s_list,
Lt, Lc=None)` takes R's `s_list` as a dict: `selec_type` and `mesh_sizes` (R's `selecType` and
`meshSizes`, in snake case), `Lc`, `L50`, `L75`, `select_p1` and `select_p2` (R's names, as
symbols); `None` or a key left out is missing from R's list, NaN R's `NA`; `tc`, which no curve
reads, is ignored, any other key raises. `Lt` is anything numpy reads (a number is one length),
`Lc` a float or `None` (R's `NA`); it returns a float64 array. `Lt` and `Lc` keep R's capitals,
as `age_at_length`'s `L`. The results are converted in one function each
(`src/mortality/beverton_holt.rs`, `powell_wetherall.rs`, `src/selectivity.rs`).

**VPA** (#111). `parrotfish.vpa.vpa_age(data, par, *, ...)` takes `catch_curve_age`'s dict of
`age` and `catch`, and `vpa_length(data, par, *, ...)` `catch_curve`'s data (an `LfqData` or a
dict of `mid_lengths` and `catch`); a 1-dimensional catch is R's vector, a 2-dimensional one
R's matrix, a pandas DataFrame R's data frame (the helpers of `src/mortality.rs`). `par` holds
what R reads from `param$par` or `param`: `M` (a number, or a sequence, one per class), `a`,
`b`, `Linf` and `K`. A key left out or `None` is R's `NULL`, which the core stops on where R
does (no `M`, `a` or `b`, for age data too; no `Linf` or `K` for length data); NaN is R's `NA`.
`t0`, `C` and `ts` (read and dropped by R), `t_anchor` and `phiL` are ignored, so an ELEFAN
fit's `par` with `M`, `a` and `b` added can be passed as it is; any other key raises. The
options are R's arguments with R's defaults: words in camelCase go to snake case, symbols keep
their case, as `K_l` and `Lprime_tprime` do (`catch_cor_fac` for `catch_corFac`, `terminal_F`
and `terminal_E` for `terminalF` and `terminalE`, `LW_unit` as R's); `catch_columns` counts from
1; `catch_unit` takes R's spellings, `None` for `NA`; `analysis_type` and `algorithm` take
R's values only, `LW_unit` R's values and `"k"`, the prefix `match.arg()` takes for `"kg"`
(anything else raises before the core runs: see "Input validation"). Both
return `Vpa`: R's names, `classes.num` and `catch.cohort` with `_` for `.` (`classes_num`,
`catch_cohort`, `catch_numbers`, `FM_calc`, `Z`, `survivors_L1`, `survivors_L2`,
`annualMeanNr`, `natLoss`, `meanBodyWeight`, `meanBiomassTon`, `yieldTon`, float64 arrays),
`None` for what R's result does not have (`catch_cohort` for length data, the weights for age
data), and R's warnings and printed messages as `warnings` and `messages`, lists of R's texts in
R's order (a message of two lines is one string with its `\n`). They are fields, not
`warnings.warn`, as `catch_curve`'s ogive `warning` is (#79): R's are part of the result (a
failed `optimise()` warns once per evaluation, 390 times in `vpa_hake_above_linf`), a caller can
show them beside it, and they compare word for word. `plot_mat` is not returned (its rows are
the outputs). The result is converted in one function (`src/vpa.rs`, `vpa_dict`).

**lfqRaise and VPA's landings** (#134). `parrotfish.vpa.lfq_raise(data, landings, *, ...)`
takes `vpa_length`'s data, and both take one more key in the dict, `dates` (as `LfqData` reads
them; `None` or left out is R's `NULL`, and they need not be one per sample: R uses them only
when they are). An `LfqData` gives its own. `landings` and `sample_weight` (R's `sampleWeight`)
are a number or anything numpy reads as numbers, one per sample or year; a dict or a pandas
Series is R's named vector, its keys or index the names (`src/vpa/raise.rs`, `per_group_arg`).
The names are `str()` of the keys, so `{2016: 240000.0}` names the year 2016 as R's
`c("2016" = 240000)` does; a Series is always named, by a default index too (`"0"`, `"1"`),
which by year is not a year (`RaiseNamesNotYears`): pass its `.to_numpy()` for an unnamed
vector. `by` (`raise_by` in the VPA functions, R's `raiseBy`) takes R's two values in full
(`UnknownRaiseBy` otherwise; see "Input validation"). `a` and `b` are arguments: R's defaults,
`lfq$par$a` and `lfq$a`, are parameters the data does not carry. The binding reads what R
reads: `vpa_age` and `vpa_length` read `sample_weight` and `raise_by` only with `landings`
(R passes them to `lfqRaise` inside `if (!is.null(landings))`), and `lfq_raise` reads `LW_unit`
only without `sample_weight` (R's `lwUnitA()` runs when the weights are estimated), so a wrong
value R never looks at raises nothing. `lfq_raise` returns `Raised`: `catch`, the raised catch
(1-dimensional for a catch vector, else a row per length class and a column per sample), and
`raising`, R's `lfq$raising` data frame as its columns: `by`, the name of R's first column
(`"sample"` or `"year"`), `group`, that column as R writes it (the samples' dates, their
numbers without a date each, or the years; a list of `str`), `landings`, `sampleWeight` and
`factor` (float64 arrays, R's names) and `estimated`, one `bool` where R's column repeats it.
It does not return an `LfqData`: the raised catch is not whole counts, and the methods that
take an `LfqData` (ELEFAN, the catch curve, the bootstrap) take the sampled numbers (see
"lfqRaise"). `vpa_length` with `landings` raises the catch itself and returns the same table as
`Vpa`'s `raising`, `None` without `landings`. `vpa_age` takes the three arguments too, to stop
as R does for age data with `landings` (`VpaLandingsForAges`, after `checkTerminal`'s stops).

**VPA with boot** (#140). `parrotfish.vpa.vpa_boot(lfq, boot, *, ...)` (`src/vpa/boot.rs`) takes
the `LfqData` the bootstrap resampled and a boot object as `catch_curve_boot` does: `seed`, and
`boot_raw`'s `Linf` and `K`. `nat_mort` is the name of a `boot_raw` column (R's `natMort`) or a
value per resample; `None`, R's default `NULL`, raises R's message. The fishing mortality is
`boot_raw["FM"]`, the column R reads (which `catchCurve(boot = , natMort = )` adds: put
`catch_curve_boot`'s `FM` there), or `fm`, a value per resample; R's `checkBoot` message names
the columns missing, in R's order (`Linf`, `K`, the `nat_mort` column, `FM`). Values of another
length than `seed` are the core's `NatMortLength` and `BootFmLength`. `a` and `b` are arguments,
as `lfq_raise`'s (R's `param$par$a` and `param$a`); `None` stops as R does
(`VpaMissingLengthWeight`). `catch_cor_fac` is a number or one per sample, `year_sel` a year or a
sequence; `landings`, `sample_weight` and `raise_by` are `vpa_length`'s, read only with
`landings`. It returns `VpaBoot`: `N` and `B` (the columns R adds to `bootRaw`), their
`max_den`, `median` and `ci` (dicts keyed by `N` and `B`), `FMvecVPA` (R's `misc$FMvecVPA`: a
dict of `midLengths` and `FM` per resample, `None` where skipped), and as fields what R warns
about: `plus_group`, `skip` (R's reason, or `None`), `non_integer_catch`, and `warnings`, R's
warnings in R's order (`VpaBoot::r_warnings`).

**predict_mod** (#123). `parrotfish.prediction.predict_mod_ypr(param, *, ...)` and
`predict_mod_thomp_bell(param, *, ...)` are R's two `type`s, as the core has them
(`src/prediction.rs`). `param` is R's list as a dict by TropFishR's names, in snake case where
R's are in camel case (`mid_lengths`, `mean_weight`, `mean_value`): for `ypr`, `K` and `M`
(required) and `Linf`, `Winf`, `t0`, `a`, `b`, `tr`, `Lr`, `tc`, `Lc`, `mid_lengths`; for
Thompson and Bell the stock, `age` (numbers or strings such as `"7+"`, as `vpa_age` takes them)
or `mid_lengths`, `mean_weight`, `mean_value`, `FM`, `Z`, `M` (a number or one per class),
`Linf`, `K`, `t0`, `tc`, `Lc`, `Lmat`, `wmat`, `a`, `b`, and `par` (R's `param$par`, a dict of
`FM`, `Z`, `M`, `Linf`, `K`, `t0`, `tc`, `Lc`, `Lmat`, `wmat`, `a`, `b`). A key left out or
`None` is R's `NULL`, NaN R's `NA`; `C`, `ts`, `t_anchor` and `phiL` are ignored (an ELEFAN
fit's `par`), any other key raises. The other arguments are keyword-only, R's names with `_`
for R's `.` (`curr_E`, `curr_Lc`); `FM_change`, `E_change`, `Lc_change` and `tc_change` take a
number or anything numpy reads. `s_list` is `select_ogive`'s (`selectivity.rs`, `s_list_arg`),
but a dict of one entry that is not `None` is R's list of length 1, which R takes for the knife
edge (`length(s_list) == 1`), as `None` is: the binding passes `None` to the core without
reading it, as R never reads it. `plus_group` counts from 1, as R's row index (NaN is R's
`NA`); `age_unit` goes through `AgeUnit`'s `FromStr` (`UnknownAgeUnit`); `LW_unit` is `VPA`'s
(`"kg"`, `"g"` and R's prefix `"k"`). `predict_mod_ypr` returns `PredictModYpr`: `FM_change`,
`Lc`, `tc`, `list_Lc_runs` (a list of dicts of columns, `FM`, `E`, `Ty`, `Ly`, `Wy`, `Y_R_rel`,
`B_R_rel`, `Y_R`, `B_R`, `B_R_percent`, `None` for a column R's data frame lacks), `df_Es` (a
dict of columns, `F05` and `E05` `None` without them) and `currents` (a dict of numbers,
`curr_Lc` to `curr_BPR_rel`, or `None`). `predict_mod_thomp_bell` returns one of R's two lists,
told apart by `branch`, a key R's lists do not have: `"grid"` (`PredictModThompBellGrid`:
`FM_change`, `E_change`, `Lc_change`, `tc_change`, `Lc`, `Lt`, `sel`, the six matrices as
`mat_FM_Lc_com_C` to `mat_FM_Lc_com_SPR`, 2-dimensional float64 arrays, `df_Es` and `currents`)
or `"FM_change"` (`PredictModThompBellFm`: `FM_change`, `E_change`, `totC`, `totY`, `totV`,
`meanB`, `meanSSB` and `SPR` (`None` for age data), `df_Es` (one number per name, `Lc` and `tc`
`None` where R's data frame lacks them), `spr_spline_error` (the message of the error R's
`try()` keeps, where R's `SPR_F*` hold it and the core NaN) and `currents`). The Thompson and
Bell `currents` have `curr_F` as an array, one per value of `M`, R's rows; their other columns
are numbers. R's input list is not returned, nor are the plot, the progress bar or the printed
messages (the core keeps none). `stock_sim` has no binding: `predict_mod` does not need one
(the core's `StockParams` is the same `param`), and no ticket asks for it yet.

**predict_mod with boot** (#147). `parrotfish.prediction.predict_mod_boot(lfq, boot, *, ...)`
(`src/prediction/boot.rs`) takes the `LfqData` (R's `param`, only its mid-lengths read) and a
boot object as `vpa_boot` does: `seed`, and `boot_raw`'s `Linf`, `K` and the column `nat_mort`
names (or `nat_mort` as a value per resample; `None` raises R's message). With
`boot_sel="catchCurve"` (R's default; R's prefixes too) the selection is `boot_raw`'s `FM`, `L50`
and `L75`, R's message if one is missing; with `"VPA"` it is `boot["FMvecVPA"]`, a list of
`vpa_boot`'s `FMvecVPA` (dicts of `midLengths` and `FM`, `None` for R's `NULL`), R's message
without it. `boot["FMvecVPA"]` is at the top of the dict, as `vpa_boot` returns it, not under
R's `misc`. `type` is required (R's message for any other value). The elements of `param` that
R reads with `getPar` (`a`, `b`, `Lmat`, `wmat`, `Lr`, `tr`) are keyword arguments, `None` for
R's `NULL`; `FM_change=None` is R's default `NA`, which stops (`PredictModBootNoFmChange`).
`plus_group` counts from 1, `age_unit` and `LW_unit` are `predict_mod_thomp_bell`'s. It returns
`PredictModBoot`: each added column (`SPR`, `F01`, ..., `FF04`) as a float64 array at the top,
`columns` (their names in R's order; `SPR`, `F04` and `FF04` are absent where R drops them),
their `max_den`, `median` and `ci` (dicts keyed by the names), `FMcurr`, `skip` (R's reason, or
`None`), R's `misc` as `FM_change` (`None` for R's `NULL`), `totY` and `meanB` (an array per
resample, `None` where skipped) and `predType`, and `warnings` (`BootPredict::r_warnings`).
The binding reads the boot object (`nat_mort`, `type`, the selection's columns or `FMvecVPA`)
before the core makes R's checks of `FM_change`, `a` and `b`, `Lr` and `tr`, and `"VPA"` with
ypr. R checks the selection's columns after those, so where R would stop for both, the binding
raises the column's message and R the other; each message is R's.

**Z_CPUE** (#155). `parrotfish.mortality.z_cpue(cohort, age, cpue, *, method="standard",
omit_age1=False)` (`src/mortality/z_cpue.rs`) takes R's `param$cohort`, `param$age` and
`param$CPUE` as three arguments: `cohort` a sequence of strings (the labels as R's `paste()`
writes them; numbers raise, as the binding does not format them), `age` numbers or strings as
`catch_curve_age` reads them (`"7+"`), `cpue` numbers (NaN is R's `NA`). `method` is R's name,
case-sensitive; any other is the core's `UnknownZCpueMethod` (R returns `NULL`). Heincke's and
Robson and Chapman's methods use only `cpue`, so `cohort` and `age` may be empty. It returns
`ZCpueMatrix`, `{"Z_mat": {...}}`, with the standard method: R's data frame as a dict of its
columns in R's order, `"cohort"` a list of the row labels and each other column a float64
array named by its cohort label (the core has applied R's overwrite of a label met twice, and
of a label `"cohort"`, which then holds Z); or `ZCpueZ`, `{"Z": float}`. The stub overloads
`z_cpue` on `method`: `"standard"` (the default) gives `ZCpueMatrix`, the two others `ZCpueZ`.

**MstochThen** (#155). `parrotfish.mortality.m_stoch_then(boot, *, resid=False, seed=None,
ci=95.0)` (`src/mortality/stoch_then.rs`) takes a boot object as the other `_boot` functions
do, the dict `fit_ga_boot` and `fit_sa_boot` return or one of just its `boot_raw` columns and
`seed`; other keys are ignored. Unlike them, it passes every `boot_raw` column (by name, in
order) and `seed` to the core, which makes R's checks: `checkBoot`'s for `Linf` and `K`
(`BootMissingColumns`, R's message), one seed per resample without `seed` (`BootSeedCount`,
R's message) and columns of one length (`BootRawColumnLength`). So `boot["seed"]` may be left
out or `None` (R's `NULL`), which only `seed` makes valid. `seed` is an integer in R's range.
It returns `MStochThen`, as `catch_curve_boot` returns its columns: `M_Then`, a float64 array
(the column R adds to `bootRaw`), and its `max_den`, `median` and `ci`, dicts keyed by
`"M_Then"`. The boot object is not returned with the column added: no `_boot` binding returns
the boot object.

**prod_mod** (#161). `parrotfish.production.prod_mod(year, Y, f=None, CPUE=None)`
(`src/production.rs`, the module `parrotfish.production`) takes R's `data` columns as
arguments, each anything numpy reads (NaN is R's `NA`); `f` and `CPUE` left out (or `None`) are
missing from R's `data`, so R's `Y/CPUE` or `Y/f` replaces the one left out. It returns
`ProdMod`, R's list in R's order by R's names: `year`, `Y`, `f`, `CPUE` and `ln_CPUE` as
float64 arrays, `Schaefer_lm` and `Fox_lm` as `(a, b)` tuples, and the six scalars
(`Schaefer_MSY`, `Schaefer_fMSY`, `Schaefer_Bv`, `Fox_MSY`, `Fox_fMSY`, `Fox_Bv`). Vectors of
different lengths raise the core's `ProdModLengthsDiffer` (R stops or recycles `Y`).

**select** (#161). `parrotfish.selectivity.select(mid_lengths, type, catch_per_net,
mesh_sizes)` (`src/selectivity.rs`) takes R's `param` as four arguments: `mid_lengths` numbers
or strings as `catch_curve_age` reads ages (`"25.5+"` is 25.5), `type` R's name
(case-sensitive), `catch_per_net` (R's `CatchPerNet_mat`) a 2-dimensional array of a row per
length class and a column per net, and `mesh_sizes`. `None` for `mid_lengths` or `type` is R's
`NULL`, which raises R's message; `None` or an empty `mesh_sizes` raises the core's
`SelectNoMeshSizes` (R returns results of length 0). It returns `type`, then what R adds to
`param`, R's `.` as `_`: `SelectGillnet` (`classes_num`, `SNet1`, `SNet2`, `lnNet2_Net1`,
`linear_mod`, `LmNet1`, `LmNet2`, `SF`, `stand_dev`) or `SelectTrawlNet` (`classes_num`,
`SLobs`, `SLest`, `lnSL`, `linear_mod`, `S1`, `S2`, `L25`, `L50`, `L75`, `SF`), the vectors
float64 arrays and `linear_mod` the regression's `(intercept, slope)` rather than R's `lm`
object. `param` itself is not returned. The stub overloads `select` on `type`.

### Conversions

- **Arrays** go through `numpy.asarray(x, dtype="float64")`, so lists, any numeric dtype, any
  memory order or strides (Fortran order, slices, negative strides, big-endian) are accepted and
  copied into the row-major `ndarray` `LfqData` holds. NaN, `None` and the masked values of a
  masked array are missing counts (R's `NA`); `from_pandas` reads `pandas.NA` as missing too.
- **Dates** go through `numpy.asarray(x, dtype="datetime64")`: `datetime.date`,
  `datetime.datetime`, `numpy.datetime64` of any unit, ISO 8601 strings and pandas timestamps.
  Each must be a whole day, as R's `Date`: a time of day other than midnight, `NaT`, and a month
  or year without its day raise `ParrotfishError` rather than being cut to the day. `.dates`
  returns `datetime64[D]`.
- **Outputs** are new arrays the caller owns, so changing one changes nothing in `LfqData`, which
  is immutable. `LfqData` pickles (as its constructor's arguments).
- **Errors:** `ParrotfishError` for invalid data, a CSV not in the wide layout, and every
  `parrotfish_core::Error`; `TypeError` for an argument of the wrong type (`ma=3.0`,
  `from_pandas` of a list); `OSError` (such as `FileNotFoundError`) when a file cannot be read.
  A negative `ma`, which Rust cannot represent (`usize`), raises `ParrotfishError` with the
  message of an even one.
- **Growth parameters** (`par`, `low_par`, `up_par`) are any mapping (a `dict`) keyed by
  TropFishR's names, `Linf`, `K`, `t_anchor`, `C` and `ts`, with numbers (anything `float()`
  takes, numpy scalars too) or `None`, which leaves the parameter out as an absent element of
  R's list does. Any other key raises `ParrotfishError`, so a misspelt parameter (`linf`)
  cannot silently take its default, where R ignores it; `par` also takes `phiL`, and ignores
  it. `fit_curves` raises `ParrotfishError` without `Linf`, `K` or `t_anchor`, as R stops.
- **Counts** (`pop_size`, `maxiter`, `run`, `elitism`, `maxit`, `nb_stop_improvement`) are
  Python integers; one out of the core's range (a negative `usize`, a `seed` above 2^32 - 1)
  raises `ParrotfishError`, naming the argument and its range.
- **Grids** (`linf_range`, `k_range`) are any sequence of numbers, read as `numpy.asarray(x,
  dtype="float64")`.
- **Missing dates** (`lfq_create`'s `dates`) go through the same `numpy.asarray`, where `NaT`
  and `None` are missing (R's `NA`); `read_measurements_csv` returns them as `NaT`. numpy reads a
  list of only `None` with the deprecated generic unit and warns; the binding silences that one
  warning, and every date is then missing.
- **Options given as strings** (`length_unit`, `aggregate`) must be one of R's values;
  `ParrotfishError` otherwise, with R's message for `aggregate`. A `length_unit` R does not
  know, which R takes as cm, raises (see "Input validation").
- **Point and column numbers** (`reg_int`, `catch_columns`) are whole numbers of at least 1,
  counted as in R; 0, a fraction or NaN raises `ParrotfishError`. `catch_columns` is a number or
  a sequence; `reg_int` a pair (anything numpy reads as two numbers) or a sequence of pairs.
- **Ages** (`catch_curve_age`'s `age`): numbers, as numpy reads them, or strings (a list of
  `str`, or a numpy array of strings), which the core reads as R's text ages.
- **Boot objects** (`boot`) are any mapping with R's keys: `boot_raw`, a mapping of columns
  (anything numpy reads as numbers, NaN for R's `NA`), `seed` (whole numbers in R's integer
  range) and `Rn_max`; columns of different lengths raise `ParrotfishError`, naming the first.
  `fit_ga_boot`'s and `fit_sa_boot`'s results are one.
- **Named vectors** (`landings`, `sample_weight`): a dict or a pandas Series, the names `str()`
  of its keys or index; anything else numpy reads as numbers is unnamed, a number one value.
  `None` and `pandas.NA` are missing values, which R's `lfqRaise` stops on.
- `lfq_create`, `lfq_modify`, `vbgf`, `age_at_length`, `m_empirical`, `catch_curve`,
  `catch_curve_age`, `restructure`, `fit_curves`, `fit_rsa`, `fit_ga`, `fit_sa`, `lfq_resample`,
  `fit_ga_boot`, `fit_sa_boot`, `boot_summary`, `boot_uni_summary`, `catch_curve_boot`,
  `vpa_age`, `vpa_length`, `vpa_boot` and `lfq_raise` release the GIL while they compute.

### The seed, progress and Ctrl-C

**The seed.** `fit_ga(seed=s)` runs `ELEFAN_GA(seed = s)`; `s` must fit R's integer
(`ParrotfishError` otherwise), and -2^31, R's `NA`, raises the core's `InvalidSeed`. With
`seed=None` (the default, as R's), the binding draws 32 bits with Python's
`secrets.randbits(32)` (the operating system's generator), turns them into a seed with
`rrandom::seed_from_random_bits`, and returns it as `seed`, so any run can be repeated (see
"ELEFAN_GA", "The seed"). Drawing in Python needs no new Rust dependency.

**Progress.** `fit_ga` runs `elefan_ga` without the GIL (`Python::detach`). Its monitor
(`progress::Progress::report`) takes the GIL back once per generation (`Python::attach`), runs
Python's signal handlers (`check_signals`), and calls `progress`, if given, with a dict
(`GaProgress`): `iter`, `maxiter`, `best_fitness`, `mean_fitness` and `run` (`object@run`).
What the callback returns decides:

| `progress` | The fit |
| --- | --- |
| returns `False` (exactly; `is False`) | Stops after this generation and returns its result, with `stop = "cancelled"`: the result of `maxiter` set to this generation (a test checks) |
| returns anything else (`None`, `True`, ...) | Goes on |
| raises | Stops; the exception propagates from `fit_ga`, and the result is dropped |

**Ctrl-C** (`SIGINT`) during a fit makes the next `check_signals` raise `KeyboardInterrupt`,
which stops the fit and propagates like an exception from the callback; generations take
milliseconds, so the stop is prompt. The fit raises rather than returning what it has: a
script interrupted mid-fit should not go on with an estimate that did not converge, as it
would if Ctrl-C returned a result. A caller that wants a partial result stops the fit itself
with a callback that returns `False` (on a time budget, say). Signal handlers run only on the
main thread, so in a fit on another thread Ctrl-C is not seen until the fit returns; a callback
can stop it.

`fit_rsa` and `fit_sa` do the same at each step of theirs: `fit_rsa` after each cell of the
grid (`ElefanProgress`, where R advances its progress bar; see "ELEFAN", "Progress and
cancellation"), with a dict (`RsaProgress`) of `cell` (from 1), `n_cells`, `row`, `column`,
`Linf`, `K`, `t_anchor`, `ESP` and `score`; `fit_sa` after each temperature step
(`SaHooks::on_iteration`), with `iter`, `maxit`, `temperature`, `evaluations`, `Rn_max` and
`par` (the best so far, the parameters fitted only). Returning `False` stops `fit_rsa` with the
cells reached (`cancelled` is `True`; the others are NaN) and `fit_sa` with the best fit so far
(`stop = "cancelled"`; its evaluations are the first of a longer run's, a test checks). An
exception, and Ctrl-C, stop both and propagate. A cell takes well under a millisecond, and a
temperature step up to tens of milliseconds, so both stop promptly.

`fit_ga_boot` calls `progress` at each step of `elefan_ga_boot`'s monitor (see "ELEFAN_GA_boot",
"Progress and cancellation"): each generation of each resample's genetic algorithm, with
`kind` `"generation"`, `resample` (R's `x`, from 1), `nresamp` and `fit_ga`'s keys; and each
resample when it is done (where R writes "resamp x completed" to `outfile`), with `kind`
`"resample"`, `resample`, `nresamp` and `fit` (its row of the result). Returning `False` stops
the run with the fits so far (`cancelled` is `True`; a resample whose genetic algorithm had not
stopped by its own rules is dropped, as it is not R's); the stop is sticky, so a `False` at the
generation that ends a resample keeps that fit and stops there. An exception, and Ctrl-C,
propagate. Each generation is evaluated on all cores (`parallel`); the resamples run one after
the other.

`fit_sa_boot` likewise at each step of `elefan_sa_boot`'s monitor (see "ELEFAN_SA_boot",
"Progress and cancellation"): each temperature step of each resample's annealing but the one that
ends it, with `kind` `"iteration"`, `resample`, `nresamp` and `fit_sa`'s keys; and each resample
when it is done, with `kind` `"resample"`, `resample`, `nresamp` and `fit`. Returning `False`
stops the run with the fits so far (`cancelled` is `True`; the resample whose annealing it
stopped is dropped). The core calls the monitor no more after a stop, so the binding needs no
sticky stop. An exception, and Ctrl-C, propagate. The resamples and their annealing run on one
core.

While a fit runs, other Python threads run (a test counts a thread's loop during a fit).

### Layout for later slices

`_core` is flat (`LfqData`, `ParrotfishError`, `lfq_create`, `lfq_modify`,
`read_measurements_csv`, `read_measurements_csv_text`, `vbgf`, `age_at_length`, `m_empirical`,
`catch_curve`, `catch_curve_age`, `restructure`, `fit_curves`, `fit_rsa`, `fit_ga`, `fit_sa`,
`lfq_resample`, `fit_ga_boot`, `fit_sa_boot`, `boot_summary`, `boot_uni_summary`,
`catch_curve_boot`, `z_beverton_holt`, `z_beverton_holt_age`, `powell_wetherall`,
`select_ogive`, `vpa_age`, `vpa_length`, `vpa_boot`, `lfq_raise`, `predict_mod_ypr`, `predict_mod_thomp_bell`, `predict_mod_boot`, `z_cpue`, `m_stoch_then`, `select`, `prod_mod`); each
family of methods is a Python module that re-exports its functions and defines the `TypedDict`s
of their results, as `parrotfish-core` has a module per family: `parrotfish.lfq` (also
re-exported at the top level, as the data the families share), `parrotfish.growth`,
`parrotfish.mortality`, `parrotfish.selectivity`, `parrotfish.vpa`, `parrotfish.prediction`, `parrotfish.production`, `parrotfish.elefan` and `parrotfish.boot` (what the bootstrap functions
share, as the core's `boot`). A new binding follows the same pattern: the
functions in a Rust module of `parrotfish-py/src/` named after the core's, R's arguments in
`snake_case` with R's defaults (the first, the data, positional; the rest keyword-only),
`None` for R's `NULL` and `NA`, dicts keyed by TropFishR's names, unknown keys rejected, and an R
parity test per family (`tests/test_parity_<family>.py`) at the Rust test's tiers. `_core.pyi`
types `_core` and must change with it; CI checks it against the built module (mypy's
`stubtest`).

### Tests

`crates/parrotfish-py/tests` (pytest) tests the conversions and errors, and runs the 18
`lfqRestructure` cases through Python at the tiers of "Tolerance tiers"
(`test_parity_restructure.py`, reading `reference/cases/restructure.csv` and
`reference/output/restructure/`): `peaks_mat` and the scores' signs `EXACT`, `rcounts` and `ASP`
`CLOSE`, and R's stops as `ParrotfishError` with the matching message. The same 18 inputs read
through numpy arrays and `from_pandas` give the data `from_csv` reads.

`test_parity_lfq.py` (#78) runs all 37 `lfqCreate` cases, reading each case's measurements with
`read_measurements_csv` and again as Python lists, and all 73 `lfqModify` cases, at the tiers of
the Rust comparison: the mid-lengths, dates and catch `EXACT`; R's stops as `ParrotfishError`
with the message the core gives for them (as `same_error` in `tests/parity.rs` pairs them); the
four cases where R returns data without samples or length classes, or a catch that fits
neither, as `EmptySelection` or `PlusGroupAcrossSamples`. `test_parity_vbgf.py` runs all 26
`VBGF` and 27 `VBGF(L = )` cases, the lengths and ages `CLOSE` (bit-identical on x86_64 Linux,
as in Rust), and R's stops. Together 0.7 s (measured 2026-12-15, aarch64 macOS, debug build).
`test_lfq_create_modify.py` and `test_growth.py` test their arguments, defaults and errors.

`test_parity_mortality.py` (#79) runs all 33 `M_empirical` cases and all 85 `catchCurve` cases
(length and age data) at the tiers of the Rust comparison: M_empirical's row names and body
lengths, each regression line's first and last point and residual degrees of freedom, whether
there is a selection ogive, whether it has `L50` to `L95`, R's names of its values, and its
`warning` (R's text where R warns that the ogive could not be estimated, else `None`),
`EXACT`; the estimates, the re-binned classes and catch, the points, the lines' coefficients,
`r.squared`, Z, `se`, the confidence interval, `FM` and the selection ogive `CLOSE`; R's stops as
`ParrotfishError` with the core's message for them. A data frame catch (`whiting`'s) goes in as a
pandas DataFrame. It also runs all 39 `Z_BevertonHolt` and 38 `powell_wetherall` cases (#117) at
the tiers of `tests/parity/beverton_holt.rs` and `powell_wetherall.rs`: the values `CLOSE`, R's
stops as `ParrotfishError` with the core's message for them. 0.5 s (measured 2026-12-15, aarch64
macOS, debug build). `test_mortality.py` tests the arguments, defaults, result keys and errors of
the six functions. `test_parity_selectivity.py` (#117) runs all 49 `select_ogive` cases at the
tiers of `tests/parity/selectivity.rs` (the selection `CLOSE`, the knife edge's 0 and 1
identical; R's stop for an unknown curve; the cases where R returns an empty selection, or the
knife edge's zeros, for a parameter missing from `s_list` as `MissingSelectivityParameter`), and
`test_selectivity.py` the arguments and errors of `select_ogive`.

`test_parity_vpa.py` (#111, #134) runs all 114 `VPA` cases (age and length data, the 25 with
`landings` among them) at the tiers of
`tests/parity/vpa.rs`: which outputs R's result has, R's warnings and printed messages (word for
word and in order) `EXACT`; every output `CLOSE`; the raising table's header, groups and
`estimated` `EXACT` and its numbers `CLOSE`; R's stops as `ParrotfishError` with the core's
message for them. A data frame catch
goes in as a pandas DataFrame, text ages as strings, named landings and sample weights as a
dict, the dates in the dict of the data. `test_parity_lfqraise.py` (#134) runs all 38
`lfqRaise` cases at the tiers of `tests/parity/lfqraise.rs`: whether the raised catch is a
vector or a matrix and the raising table's groups `EXACT`, every number `CLOSE`, R's stops as
`ParrotfishError` with the core's message; the 30 cases whose data an `LfqData` can hold run
through one too (the others have a catch vector or data frame, no dates, or data an `LfqData`
does not hold, such as fewer dates than samples). Every value of both is bit-identical on aarch64 macOS (the
comparisons run with a tolerance of 0). 0.4 s with `test_vpa.py` (measured
2026-12-17, aarch64 macOS, debug build). `test_vpa.py` tests the arguments, defaults, `par`, result keys, warnings,
messages and errors of `vpa_age`, `vpa_length` and `lfq_raise`: the data as an `LfqData` and as
a dict, named landings as a dict and a pandas Series, the raising table, R's stops, and what R
does not read (`sample_weight` and `raise_by` without `landings`, `LW_unit` with
`sample_weight`).

`test_parity_vpa_boot.py` (#140) runs all 36 `VPA(boot = )` cases at the tiers of
`tests/parity/vpa_boot.rs`: each resample's skip reason, plus group and number of length
classes, R's warnings (word for word, in order) and `maxDen` of N and B `EXACT`, bit for bit;
each resample's N and B, its mid-lengths and F at length, the medians and `CI` `CLOSE`; R's stops
as `ParrotfishError` with the core's message for each. As in Rust, `maxDen` is compared through
`boot_uni_summary` of R's column where this platform's resamples are not R's to the bit. It
also passes `nat_mort` and `fm` as values, and checks R's stops without them. 1.6 s, every case
in CI (measured 2026-12-18, aarch64 macOS, debug build).

`test_parity_prediction.py` (#123) runs all 49 `predictmod_ypr`, 71 `predictmod_tb_grid` and 71
`predictmod_tb_fm` cases at the tiers of `tests/parity/prediction.rs` and `thomp_bell.rs`: every
value `CLOSE`; the Thompson and Bell reference points `F01`, `Fmax`, `F05` and `F04`, which
columns R has, the shapes and R's `try-error` `EXACT`; R's stops as `ParrotfishError` with the
core's message for each (the three unknown `LW_unit`s with the binding's). R's lists go in as
dicts, `s_list` of one element as a dict of one entry. Every value is bit-identical on aarch64
macOS but the two of "Summation" (the comparisons run with a tolerance of -1 fail those two
cases only). 3.4 s (measured 2026-12-18, aarch64 macOS, debug build). `test_prediction.py` tests
the arguments, defaults, result keys and errors of both functions: `K` and `M` required, unknown
keys, an ELEFAN fit's `par`, `s_list` of one entry, `LW_unit="k"`, both branches, age data,
`plus_group` counted from 1 and `age_unit`.

`test_parity_predict_mod_boot.py` (#147) runs all 27 `predict_mod(boot = )` cases at the tiers
of `tests/parity/predict_mod_boot.rs`: each resample's skip reason, the added columns' names,
R's warnings (word for word, in order), which resamples have a curve and `maxDen` of each column
`EXACT`, bit for bit; each resample's `FMcurr` and added columns, the medians and `CI`,
`misc$FM_change` and the curves `CLOSE`; R's stops as `ParrotfishError` with the core's message
(R's own, but for the missing `Linf`, R's `if (NA)`). As in Rust, `maxDen` is compared through
`boot_uni_summary` of R's column where this platform's resamples are not R's to the bit. It also
passes `nat_mort` as values, and checks R's stops without `nat_mort`, `type`, `L50` or
`FMvecVPA`, and `PredictModBootColumnLength`. 4.1 s, every case in CI (measured 2026-12-18,
aarch64 macOS, debug build).

`test_parity_z_cpue_stoch_then.py` (#155) runs all 44 `Z_CPUE` and 19 of the 20 `MstochThen`
cases (`mstochthen_then_boot`, the embedded `thenBoot`, has no binding; the core's test checks
it) at the tiers of `tests/parity/z_cpue.rs` and `m_stoch_then.rs`: `Z_mat`'s column names,
kinds and cohort labels `EXACT`, every Z `CLOSE`; each resample's `M_Then`, the median and `CI`
`CLOSE`, `maxDen` `EXACT`, bit for bit (of R's values where this platform's differ in the last
bits); R's stops as `ParrotfishError`, `checkBoot`'s and the seed count's with R's message. The
inputs the core rejects are checked against what R does with them, as in Rust (`NULL`, NA or a
stop, a stop or a result). It also checks ages as numbers, labels and arrays, the errors of
both functions, and a boot object without `seed`. `test_boot.py` runs `m_stoch_then` on a
`fit_ga_boot` result. 0.2 s (measured 2026-12-21, aarch64 macOS, debug build).

`test_parity_prod_mod_select.py` (#161) runs all 18 `prod_mod` and 32 `select` cases at the
tiers of `tests/parity/prod_mod.rs` and `select.rs`: every vector, coefficient and scalar
`CLOSE` (bit-identical on aarch64 macOS), the keys in R's order, and R's stops as
`ParrotfishError` with the core's message for each of R's. The inputs the core rejects are
checked against what R does with them, as in Rust: "variable lengths differ" for vectors of
different lengths and an empty label, results of length 0 without mesh sizes. It also checks
`f`, `CPUE` or both, mid-lengths as numbers, labels and Fortran-ordered arrays, and the errors
of both functions. 0.2 s (measured 2026-12-21, aarch64 macOS, debug build).

`test_parity_boot.py` (#80) runs all 15 `lfqResample`, 10 `ELEFAN_GA_boot`, 14 `bootSummary` (`bootsummary_binned3_blocks` marked `slow`: 71 s), 16
`bootUniSummary` and 21 `catchCurve(boot = )` cases at the tiers of the Rust comparisons
(`tests/parity/boot.rs`, `boot_summary.rs`, `boot_uni_summary.rs`, `catchcurve_boot.rs`): the
resampled counts, each resample's seed, estimates, `agemax`, generations, `ncohort` and data
(`lfq_resample(boot=)` of the result), the rounded `Rn_max`, `maxDen` and `multiCI` (not their
`phiL`), R's summary warning, the regression points, skip reasons, knife-edge flags and failed
ogives, and `bootUniSummary`'s `maxDen`, `EXACT`; `phiL`, `Rn_max`, the medians and `CI`, and the
catch curve's Z, FM, `L50`, `L75`, intercepts, points and `regint`, `CLOSE`; the bandwidth matrix
and densities `KDE`; R's stops as `ParrotfishError`. As in Rust, `catch_curve_boot`'s `maxDen`
is compared through `boot_uni_summary` of R's column where this platform's resamples are not
R's to the bit. Each `fit_ga_boot` case also checks that `progress` saw every generation and
resample. It also runs the 9 `ELEFAN_SA_boot` cases (#101) at the tiers of
`tests/parity/sa_boot.rs`: each resample's seed, `agemax`, evaluations, `ncohort` and data
`EXACT`; its estimates, `phiL` and `Rn_max` `EXACT` on x86_64 Linux with glibc and on aarch64
macOS, `PATH` elsewhere, as `test_parity_fit_sa.py`; the first resample's search replayed with `fit_sa` on its
data (the same fit, and the scores at the same tier); the order of `progress`'s
reports; and the summary at `bootSummary`'s tiers, of R's fits where Python's are not R's to the
bit. 5.8 s, 3 of them `bootsummary_binned3`, 0.7 s the `ELEFAN_SA_boot` cases (measured
2026-12-15, aarch64 macOS, debug build). `test_boot.py` tests the arguments, defaults, results
and errors of the five functions of #80, the seed, progress (stops after, during and at the end
of a resample; exceptions), Ctrl-C and the GIL; `test_sa_boot.py` the same of `fit_sa_boot`, with
its time limit per resample and each resample as `fit_sa` on `lfq_resample`'s data.

`test_parity_fit_curves.py` runs the 38 `lfqFitCurves` cases (659 parameter sets, each a call
of `fit_curves`) and `test_parity_fit_ga.py` the 21 `ELEFAN_GA` cases, at the tiers of the Rust
comparisons (`tests/parity.rs`, `tests/parity/elefan_ga.rs`): in `fit_curves`, `agemax`,
`ncohort`, the number of curve points, their times and cohorts and the cells hit `EXACT`, the
scores, lengths and relative ages `CLOSE`; in `fit_ga`, the bounds, estimates, `ncohort`,
`agemax`, generations, solutions and last population `EXACT` (bit for bit), `phiL`, `Rn_max`
and the fitness `CLOSE`; and R's stops as `ParrotfishError`. The generator's state after the
run, which the Rust test compares too, is not in the Python API. Each `fit_ga` case also
checks that the progress callback saw every generation with the result's best and mean fitness.
`test_fit.py` tests the arguments, results and errors of both, the seed, progress, cancelling,
Ctrl-C (`_thread.interrupt_main` from a timer thread) and the GIL.

`test_parity_fit_rsa.py` runs the 25 `ELEFAN` cases, and `grid` against their `Linf_range` and
`K_range` written as "from, to, steps" (160 values, `EXACT`), at the tiers of the Rust comparison
(`tests/parity/elefan.rs`): `score_mat`'s names and the estimates' `Linf`, `K`, `C`, `ts`,
`ncohort` and `agemax` `EXACT`; `score_mat`, `t_anchor`, `phiL` and `Rn_max` `CLOSE`, and each
cell's `ESP` and `t_anchor` `CLOSE` to R's last evaluation of that cell (R's evaluations of the
score, which the Rust test compares one by one, are not in the Python API); R's stops as
`ParrotfishError`; and that `progress` sees every cell in R's order with the result's values.
`test_parity_fit_sa.py` runs the 15 `ELEFAN_SA` cases at the tiers of `tests/parity/elefansa.rs`:
`EXACT` on x86_64 Linux with glibc (as CI) and on aarch64 macOS, `PATH` elsewhere (`score_trace` identical up to the
first evaluation that differs, the estimates within `PATH`, the counts identical); the cases
with 20 starts replay the first. `test_fit_rsa_sa.py` tests the arguments, defaults (R's
`init_par` and `None`), results, errors, the seed, the stops, progress, cancelling, Ctrl-C and
the GIL of `fit_rsa` and `fit_sa`.

The fits run in a debug build in CI. `elefan_ga_defaults_synLFQ5` (TropFishR's defaults: 90
generations of 100 individuals on 1750 cells) took 4 of the 7.5 seconds of every parity case
before #14, and 0.45 of 2.2 seconds after (measured 2026-12-09, aarch64 macOS, debug build). It
is still marked `slow` and left out by
default (`addopts` in `pyproject.toml`); `uv run pytest -m slow` runs it, `uv run pytest -m ""`
everything. So are `sa_synlfq5_starts` and `sa_synlfq4_starts` (2.3 and 2.2 s; the other 13
`ELEFAN_SA` cases take 1.6 s together), and `bootsummary_binned3_blocks` (71 s; see
"Kernel density (ks)"). The `ELEFAN` and `ELEFAN_SA` tests (#61) add 3 seconds
to the default run: 85 tests, 4.0 s of 8.4 s (measured 2026-12-09, aarch64 macOS, debug
build). `elefan_ga_defaults_alba` covers TropFishR's defaults in the default run. The wheel was also tested
on its floor: Python 3.10, numpy 1.24 and pandas 2.0 (measured 2026-12-09, aarch64 macOS).

## WebAssembly API

`parrotfish-wasm` makes the JavaScript API with wasm-bindgen; `wasm-pack` builds it into a
package (`pkg/`) of the `.wasm` file, its JavaScript glue and the TypeScript types
(`parrotfish_wasm.d.ts`), and `npm run build:web` adds the Web Worker of `js/` (see "Fitting
in a Web Worker"). The crate converts between JavaScript values and Rust, and calls
`parrotfish-core` for everything else. Names are TropFishR's, in camelCase.

| JavaScript | Rust | R |
| --- | --- | --- |
| `LfqData.fromCsv(text)` | `LfqData::from_csv_str` | `lfq` from the wide CSV layout |
| `LfqData.fromArrays({ midLengths, dates, catch })` | `LfqData::new` | `lfq` list |
| `lfq.midLengths`, `lfq.dates`, `lfq.catch`, `lfq.nLengths`, `lfq.nSamples` | `LfqData`'s accessors | `lfq$midLengths`, `lfq$dates`, `lfq$catch` |
| `lfq.yearDecimals()` | `LfqData::year_decimals` | `date2yeardec(lfq$dates)` |
| `lfq.toArrays()` | | |
| `lfqCreate({ lengths, dates, frequencies }, { binSize, lmin, lengthUnit, plusGroup, aggregateDates })` | `lfq::lfq_create` | `lfqCreate(data, Lname, Dname, Fname, bin_size, Lmin = Lmin, length_unit, plus_group, aggregate_dates)` |
| `readMeasurementsCsv(text)`, giving `{ lengths, dates, frequencies }` | `Measurements::from_csv_str` | the measurements from the long CSV layout |
| `lfqModify(lfq, { binSize, aggregate, plusGroup, minDate, maxDate, years, lmin, lmax })` | `lfq::lfq_modify` | `lfqModify(lfq, bin_size, aggregate, plus_group, minDate, maxDate, years, Lmin, Lmax)` |
| `vbgf({ Linf, K, t0, tAnchor, C, ts, D }, t)`, `ageAtLength(param, L)` | `growth::length_at_age`, `growth::age_at_length` | `VBGF(param, t = t)`, `VBGF(param, L = L)` |
| `mEmpirical(method, { Linf, Winf, K_l, K_w, temp, tmax, tm50, GSI, Wdry, Wwet, Bl, schooling })`, giving `{ names, M }` or `{ Bl, Ml }` | `mortality::m_empirical` | `M_empirical(Linf, ..., schooling, method)`: the matrix `M`, or Gislason's data frame |
| `catchCurve(lfq \| { midLengths, catch }, { Linf, K, t0, C, ts }, { M, catchColumns, cumulative, calcOgive, regInt, auto, binSize })` | `mortality::catch_curve` | `catchCurve(param, catch_columns, cumulative, calc_ogive, reg_int, reg_num, auto, binSize)` |
| `catchCurveAge({ age, catch }, options)` | `mortality::catch_curve_age` | `catchCurve` with `param$age` |
| `{ x, y, lines: [{ regInt, intercept, slope, seSlope, rSquared, dfResidual, Z, se, confidenceInt, FM }], ogive, rebinned }` | `CatchCurve` | the points (`t_midL`, `lnC_dt`, ...), `reg_int`, `linear_mod`, `Z`, `se`, `confidenceInt`, `FM`; the ogive (`intercept`, `Sobs`, `ln_1_S_1`, `Sest`, `t50`, ..., `L95`); the re-binned `midLengths` and `catch` |
| `lfqRestructure(lfq, { ma, addlSqrt })` | `elefan::lfq_restructure` | `lfqRestructure(lfq, MA, addl.sqrt)` |
| `{ rcounts, peaksMat, asp, ma, addlSqrt }` | `Restructured` | `rcounts`, `peaks_mat`, `ASP`, `MA`, `addl.sqrt` |
| `lfqFitCurves(lfq, par, { ma, addlSqrt, agemax, flaggingOut })` | `elefan::lfq_restructure`, then `elefan::lfq_fit_curves` | `lfqFitCurves(lfqRestructure(lfq, MA, addl.sqrt), par, agemax, flagging.out)` |
| `{ Linf, K, tAnchor, C, ts }` | `GrowthParams`, `PartialGrowthParams` | `par = list(Linf, K, t_anchor, C, ts)`, `low_par`, `up_par` |
| `{ ESP, fASP, fESP, RnMax, agemax, ncohort, curves: { t, Lt, cohort, relAge }, anchors, hit }` | `FitCurves` | `ESP`, `fASP`, `fESP`, `Rn_max`, `agemax`, `ncohort`, `Lt` (`anchors`, `hit`: R's `tAs`, `hit`, internal) |
| `elefanRsa(lfq, { linfFix, linfRange, kRange, C, ts, ma, addlSqrt, agemax, flaggingOut, method, crossDate, crossMidLength, crossMax, progress })` | `elefan::elefan_with_progress` | `ELEFAN(lfq, Linf_fix, Linf_range, K_range, C, ts, MA, addl.sqrt, agemax, flagging.out, method, cross.date, cross.midLength, cross.max)` |
| `{ Linf, K, tAnchor, C, ts, phiL, RnMax, par, ncohort, agemax, scoreMat, linfs, ks, linfNames, kNames, best, espMat, tAnchorMat, cancelled }` | `ElefanFit` | `par` (flat, and as R's list), `Rn_max`, `score_mat` and its dimnames; the grid, the best cell and each cell's `ESP` and `t_anchor` (internal in R) |
| `elefanGrid(from, to, lengthOut, log)`, a `Float64Array` | `elefan::grid` | `seq(from, to, length.out = lengthOut)`, or `exp(seq(log(from), log(to), length.out = lengthOut))`: a `Linf_range` or `K_range` typed as "from, to, steps", bit for bit R's (#128: for the web app, whose `Math.exp` and `Math.log` are not R's) |
| `elefanGa(lfq, { seasonalised, lowPar, upPar, popSize, maxiter, run, pmutation, pcrossover, elitism, ma, addlSqrt, agemax, flaggingOut, seed, progress })` | `elefan::elefan_ga` | `ELEFAN_GA(lfq, seasonalised, low_par, up_par, popSize, maxiter, run, pmutation, pcrossover, elitism, MA, addl.sqrt, agemax, flagging.out, seed)`; `progress` for `monitor` |
| `{ Linf, K, tAnchor, C, ts, phiL, RnMax, par, ncohort, agemax, seasonalised, seed, lowPar, upPar }` | `ElefanGa` | `par` (flat, and as R's list), `Rn_max`, `ncohort`, `agemax`; the bounds searched (R's internal `min`, `max`) |
| `{ iter, stop, bestFitness, meanFitness, solution, population, fitness }` (in the same object) | `Ga` | `fit` (not returned by R): `iter`, `summary[, c("max", "mean")]`, `solution`, `population`, `fitness` |
| `drawSeed()` | `rrandom::seed_from_random_bits` of 32 bits from `crypto.getRandomValues` | the seed `elefanGa` draws without one (#24: the app shows it while the fit runs) |
| `elefanSa(lfq, { seasonalised, initPar, lowPar, upPar, saTime, maxit, nbStopImprovement, saTemp, ma, addlSqrt, agemax, flaggingOut, seed, progress })` | `elefan::elefan_sa_with` | `ELEFAN_SA(lfq, seasonalised, init_par, low_par, up_par, SA_time, maxit, nb.stop.improvement, SA_temp, MA, addl.sqrt, agemax, flagging.out)`; `seed` is GenSA's |
| `{ Linf, K, tAnchor, C, ts, phiL, RnMax, par, ncohort, agemax, seasonalised, seed, iter, stop, scoreTrace }` | `ElefanSa` | `par` (flat, and as R's list), `Rn_max`, `ncohort`, `agemax`; the score of each evaluation (`plot.score`'s data) |
| `new ElefanRsaRun(lfq, options)`, `new ElefanGaRun(lfq, options)`, `new ElefanSaRun(lfq, options)`; `run.step()`, `run.done`, `run.finish()` (`ElefanGaRun`: `run.seed`) | `elefan::ElefanRun`, `elefan::ElefanGaRun`, `elefan::ElefanSaRun` | the same fits a step at a time (#59; see "Fitting in a Web Worker") |
| `lfqResample(lfq, { sampSize, seed })`, or `{ sampSize, boot }` for an `LfqData` per resample | `lfq::lfq_resample`, `lfq_resample_seeds` | `set.seed(seed); lfqResample(lfq, sampSize)` |
| `elefanGaBoot(lfq, { ...elefanGa's options, nresamp, binSize, progress })` | `elefan::elefan_ga_boot` | `ELEFAN_GA_boot(lfq, seasonalised, low_par, up_par, popSize, maxiter, run, pmutation, pcrossover, elitism, MA, addl.sqrt, agemax, flagging.out, nresamp, seed, bin_size)`: the fits |
| `{ bootRaw: { Linf, K, tAnchor, C, ts, phiL, agemax }, seed, RnMax, seasonalised, baseSeed, cancelled, ncohort, iter, stop }` | `ElefanGaBoot` | `bootRaw`, `seed`, `Rn_max` (unrounded); the run (not returned by R) |
| `new ElefanGaBootRun(lfq, options)`; `run.step()`, `run.done`, `run.fitted`, `run.seed`, `run.finish()` | `elefan::ElefanGaBootRun` | `ELEFAN_GA_boot` a step at a time (#80) |
| `elefanSaBoot(lfq, { ...elefanSa's options but nbStopImprovement, nresamp, seed, progress })` | `elefan::elefan_sa_boot_with` | `ELEFAN_SA_boot(lfq, seasonalised, init_par, low_par, up_par, nresamp, SA_time, SA_temp, maxit, MA, addl.sqrt, agemax, flagging.out, seed)`: the fits (#101) |
| `{ bootRaw: { Linf, K, tAnchor, C, ts, phiL, agemax }, seed, RnMax, seasonalised, baseSeed, cancelled, ncohort, evaluations, iter, stop }` | `ElefanSaBoot` | `bootRaw`, `seed`, `Rn_max` (unrounded); the run (not returned by R) |
| `new ElefanSaBootRun(lfq, options)`; `run.step()`, `run.done`, `run.fitted`, `run.seed`, `run.finish()` | `elefan::ElefanSaBootRun` | `ELEFAN_SA_boot` a step at a time (#101) |
| `bootSummary(boot, { CI, agemax })`, giving `{ names, RnMax, maxDen, median, CI, multiCI, density, warning }` | `elefan::boot_summary` | `bootSummary(res, CI, agemax)` (internal): `ELEFAN_GA_boot`'s `maxDen`, `median`, `CI`, `multiCI`, `Rn_max` |
| `bootUniSummary(x, { CI })`, giving `{ maxDen, median, CI }` | `boot::boot_uni_summary` | `bootUniSummary(x, CI)` (internal) |
| `catchCurveBoot(lfq, boot, { cumulative, calcOgive, regInt, agerange, natMort, robustReg, yearSel, yearCombine, binSize, CI })` | `mortality::catch_curve_boot` | `catchCurve(param, boot = boot, ...)`: the columns it adds to `bootRaw`, their `maxDen`, `median` and `CI`, and its `misc` |
| `zBevertonHolt(lfq \| { midLengths, catch }, { Linf, K }, { LprimeTprime, catchColumns })`, giving `{ Lmean, Lprime, Z }` | `mortality::z_beverton_holt` | `Z_BevertonHolt(param, catch_columns, Lprime_tprime)` |
| `zBevertonHoltAge({ age, catch }, { LprimeTprime, catchColumns })`, giving `{ tmean, tprime, Z }` | `mortality::z_beverton_holt_age` | the same, `param` with `age` |
| `powellWetherall(lfq \| { midLengths, catch }, { regInt, catchColumns })`, giving `{ Lmean_Lprime, Lprime, Linf_est, se_Linf, confidenceInt_Linf, ZK, se_ZK, confidenceInt_ZK, intercept, slope, rSquared, dfResidual }` | `mortality::powell_wetherall` | `powell_wetherall(param, catch_columns, reg_int)`: the values it adds to `param`, and the line its plot draws |
| `selectOgive({ selecType, Lc, L50, L75, meshSizes, select_p1, select_p2 }, Lt, Lc)`, giving a `Float64Array` | `selectivity::select_ogive` | `select_ogive(s_list, Lt, Lc)` |
| `vpaAge({ age, catch }, { M, a, b }, { catchColumns, catchUnit, catchCorFac, terminalF, terminalE, analysisType, algorithm, plusGroup, LWUnit, landings, sampleWeight, raiseBy })`, giving `{ classesNum, catchCohort, catch_numbers, FM_calc, Z, survivors_L1, survivors_L2, annualMeanNr, natLoss, meanBodyWeight, meanBiomassTon, yieldTon, raising, warnings, messages }` (the weights and `raising` `null`) | `vpa::vpa_age` | `VPA(param, catch_columns, catch_unit, catch_corFac, terminalF, terminalE, analysis_type, algorithm, plus_group, LW_unit, landings, sampleWeight, raiseBy)`, `param` with `age`: the outputs it adds to `param`, its warnings and what it prints |
| `vpaLength(lfq \| { midLengths, catch, dates }, { M, a, b, Linf, K }, options)`, giving the same (`catchCohort` `null`; `raising` the raising table with `landings`) | `vpa::vpa_length` | the same, `param` with `midLengths` |
| `vpaBoot(lfq, boot, { natMort, FM, a, b, catchUnit, catchCorFac, LWUnit, landings, sampleWeight, raiseBy, analysisType, algorithm, yearSel, yearCombine, binSize, CI })`, giving `{ N, B, maxDen, median, CI, FMvecVPA, plusGroup, skip, nonIntegerCatch, warnings }` | `vpa::vpa_boot` | `VPA(param, boot = boot, ...)`: the columns it adds to `bootRaw`, their `maxDen`, `median` and `CI`, `misc$FMvecVPA`, and R's warnings |
| `lfqRaise(lfq \| { midLengths, catch, dates }, landings, { sampleWeight, by, a, b, LWUnit })`, giving `{ catch, raising: { by, group, landings, sampleWeight, estimated, factor } }` | `vpa::lfq_raise` | `lfqRaise(lfq, landings, sampleWeight, by, a, b, LW_unit)`: the raised `catch` and the `raising` table it adds to `lfq` |
| `predictModYpr({ K, M, Linf, Winf, t0, a, b, tr, Lr, tc, Lc, midLengths }, { FMChange, EChange, FMRelative, LcChange, tcChange, sList, currE, currLc, lmin, lincr, LWUnit })`, giving `{ FM_change, Lc, tc, list_Lc_runs, df_Es, currents }` | `prediction::predict_mod_ypr` | `predict_mod(param, type = "ypr", ...)`: what it adds to `param` |
| `predictModThompBell({ age \| midLengths, meanWeight, meanValue, FM, Z, M, Linf, K, t0, tc, Lc, Lmat, wmat, a, b, par }, { FMChange, EChange, FMRelative, LcChange, tcChange, sList, stockSize1, ageUnit, currE, currLc, plusGroup, LWUnit })`, giving `{ branch: "grid", ... }` or `{ branch: "FM_change", ... }` | `prediction::predict_mod_thomp_bell` | `predict_mod(param, type = "ThompBell", ...)`: either of its two lists |
| `predictModBoot(lfq, boot, { type, FMChange, natMort, bootSel, a, b, Lmat, wmat, Lr, tr, stockSize1, ageUnit, plusGroup, LWUnit, binSize, CI })`, giving `{ SPR, F01, Fmax, F05, F04, FF01, FFmax, FF05, FF04, columns, maxDen, median, CI, FMcurr, skip, FM_change, totY, meanB, predType, warnings }` | `prediction::predict_mod_boot` | `predict_mod(param, boot = boot, ...)`: the columns it adds to `bootRaw`, their `maxDen`, `median` and `CI`, `misc` and R's warnings |
| `zCpue(cohort, age, CPUE, { method, omitAge1 })`, giving `{ Z_mat: [{ name, values }] }` or `{ Z }` | `mortality::z_cpue` | `Z_CPUE(param, method, omit_age1)`: the `Z_mat` or `Z` it adds to `param` |
| `mStochThen(boot, { resid, seed, CI })`, giving `{ M_Then, maxDen, median, CI }` | `mortality::m_stoch_then` | `MstochThen(boot, resid, seed, CI)`: the column it adds to `bootRaw`, and its `maxDen`, `median` and `CI` |
| `prodMod({ year, Y, f, CPUE })`, giving `{ year, Y, f, CPUE, Schaefer_lm, Fox_lm, Schaefer_MSY, Schaefer_fMSY, Schaefer_Bv, ln_CPUE, Fox_MSY, Fox_fMSY, Fox_Bv }` | `production::prod_mod` | `prod_mod(data, plot = FALSE)` |
| `select({ midLengths, type, catchPerNet, meshSizes })`, giving `{ type, classesNum, SNet1, SNet2, lnNet2_Net1, linearMod, LmNet1, LmNet2, SF, standDev }` or `{ type, classesNum, SLobs, SLest, lnSL, linearMod, S1, S2, L25, L50, L75, SF }` | `selectivity::select` | `select(param, plot = FALSE)`: what it adds to `param` |
| `version()` | | |

Conventions, which later functions keep:

- **Arrays** are `Float64Array`s. A matrix is `{ data, shape }`: its values in row-major order
  and `[rows, columns]` (`data[i * shape[1] + j]`), as `Matrix` in the types. `peaksMat` is a
  matrix of doubles too, exact for its whole numbers. Inputs take a `Float64Array` or a plain
  array of numbers; in counts, `NaN`, `null` and `undefined` are missing. Other typed arrays
  are rejected. A table of R's (`Lt`) is an object of columns, ready for plotting.
- **Dates** are strings `YYYY-MM-DD`, as in the CSV layout. JavaScript `Date`s are instants, and
  which day one falls on depends on the time zone, so they are not taken.
- **Options** are an object, with TropFishR's defaults for those left out. An unknown key (`MA`,
  `addl_sqrt`, `popsize`) is an error rather than ignored, so a misspelt option cannot silently
  fall back to its default. `null` is R's `NULL` or `NA` where R takes one (`lfqModify`'s every
  option; `agemax`, `elitism`,
  `lowPar`, `upPar`, `seed`, `linfFix`, `linfRange`, `kRange`, `crossDate`,
  `crossMidLength`, `maxit`, `nbStopImprovement`), and means the default. Where R's default is
  not `NULL`, a left-out option (`undefined`) takes R's default, and `null` is R's `NULL`:
  `elefanSa`'s `initPar` (R's list when left out; with `null` each parameter starts at
  `init_par_ALL`'s value, `Linf` the largest mid-length) and `saTime` (60 seconds when left out,
  no limit with `null`). An option that cannot be `NULL` in R (`pmutation`, `C`, `ts`,
  `method`, `crossMax`, `seasonalised`, `saTemp`; `lfqCreate`'s `binSize`, `lmin`,
  `lengthUnit` and `aggregateDates`) throws on `null`. A plus group (`plusGroup`) is a
  mid-length, or `false`, `null` or left out for none (R's `FALSE`); `true`, R's interactive
  plus group, throws.
- **Names and shapes are the Python API's** (`fit_curves`, `fit_ga`; see "Python API"), with
  JavaScript's camelCase for its `snake_case`: the growth parameters and the scores keep
  TropFishR's names, as in R's `par` lists and the literature (`Linf`, `K`, `tAnchor`, `C`,
  `ts`, `phiL`, `ESP`, `fASP`, `fESP`, `RnMax`: `t_anchor` and `Rn_max` in camelCase), and
  everything else is camelCase (`bestFitness`, `lowPar`, `relAge`). `mEmpirical`'s inputs and
  the selection ogive's symbols keep R's names exactly, underscores included (`K_l`, `K_w`,
  `GSI`, `ln_1_S_1`), as in Python: their camelCase (`KL`, `ln1S1`) would lose the subscripts
  the literature writes; so do `powellWetherall`'s results (`Lmean_Lprime`, `Linf_est`,
  `se_ZK`, `confidenceInt_Linf`) and `selectOgive`'s `select_p1`, `select_p2` and `Lt`, while
  R's camelCase names stay as they are (`selecType`, `meshSizes`) and `Z_BevertonHolt`'s
  `Lprime_tprime` becomes `LprimeTprime`, an option (#117). `VPA`'s options (#111) are R's
  arguments in camelCase, symbols keeping their case as `LprimeTprime` does (`catchCorFac`,
  `terminalF`, `terminalE`, `analysisType`, `plusGroup`, `LWUnit` for `LW_unit`); its results
  keep R's names (`FM_calc`, `survivors_L1`, `annualMeanNr`), R's `classes.num` and
  `catch.cohort` in camelCase (`classesNum`, `catchCohort`); its `par` is Python's (`M`, `a`, `b`,
  `Linf`, `K`; `tAnchor` for `t_anchor`). R's warnings and printed messages are `warnings` and
  `messages`, arrays of R's texts, as in Python. `lfqRaise` and `VPA`'s landings (#134) follow
  Python's (see "Python API"): `landings`, `sampleWeight` and `raiseBy` (`by` in `lfqRaise`)
  keep R's names, the data object takes `dates` (`YYYY-MM-DD` strings; left out or `null` is
  R's `NULL`), and the raising table is an object of its columns (`by`, `group`, `landings`,
  `sampleWeight`, `estimated`, `factor`), `null` in `vpaAge`'s and `vpaLength`'s result
  without `landings`. `landings` and `sampleWeight` (`PerGroup`) are a number, a `Float64Array`
  or an array of numbers (R's unnamed vector), or any other object of numbers by name (R's
  named vector, `{ "2016": 240000 }`; `src/vpa/raise.rs`, `per_group_arg`); `null` and
  `undefined` values are R's `NA`, which `lfqRaise` stops on. JavaScript lists an object's
  whole-number keys first, ascending, whatever order they were written in: by year that changes
  nothing (named values are matched by name), and by sample, where R ignores the names and
  takes the values in order, the values belong in an array. A `Map` has no keys of its own, so
  it is no value at all (`RaiseWrongLength`). As in Python,
  `sampleWeight` and `raiseBy` are read only with `landings`, and `lfqRaise`'s `LWUnit` only
  without `sampleWeight`. `predictModYpr` and `predictModThompBell` (#123) follow Python's
  (see "Python API"): `param` by R's names (`midLengths`, `meanWeight`, `meanValue` as R spells
  them; `tAnchor` ignored), the options R's arguments in camelCase (`FMChange`, `EChange`,
  `FMRelative`, `LcChange`, `tcChange`, `sList`, `currE`, `currLc`, `stockSize1`, `ageUnit`,
  `plusGroup` counted from 1, `LWUnit`; `lmin` and `lincr` as `lfqCreate`'s `lmin`), an
  `sList` of one entry the knife edge; the results keep R's names, camelCase at R's `.`
  (`Y_RRel`, `B_RPercent`, `mat_FM_Lc_comY`, `currYPRRel`, `currSSB`), `branch` telling R's
  two Thompson and Bell lists apart, and `sprSplineError` for Python's `spr_spline_error`.
  Point and column numbers (`regInt`,
  `catchColumns`) count from 1, as in R and in Python (see "Python API"). `lfqRestructure`'s `asp`
  (#16) stays as it is, as Python's `asp` does. Parameter objects (`par`, `lowPar`, `upPar`)
  are keyed by those names; any other key is an error, so a misspelt parameter (`linf`) cannot
  silently take its default, where R ignores it; `par` may carry `phiL`, which `lfqFitCurves`
  ignores, so `elefanGa`'s `par` can be scored and drawn as it is. `elefanGa` returns the
  estimates flat (`C` and `ts` 0 when not seasonalised) and as R's `par` (`C` and `ts` only
  when seasonalised, then `phiL`), the bounds searched as `lowPar` and `upPar`, and the run;
  not `rcounts`, `peaks_mat` and `ASP`, which `lfqRestructure` gives. `stop` is `"run"`,
  `"maxFitness"`, `"maxiter"` or `"cancelled"`; `elefanSa`'s is `"maxit"`, `"saTime"`,
  `"nbStopImprovement"`, `"maxCall"` or `"cancelled"`. `elefanRsa` returns the estimates flat
  and as R's `par` (all six), `scoreMat` with a row per `K` and a column per `Linf` (as R's),
  and `best` as `[row, column]`, 0-based. `cohort` counts from 0 (an index into
  `anchors`), as in the core and Python; R's `ct` counts from 1.
- **The seed** (see "ELEFAN_GA", "The seed"): `seed` is a whole number from -2^31 to 2^31 - 1,
  as R's `set.seed` takes; -2^31, R's `NA`, throws `InvalidSeed`. Without one, `elefanGa` draws
  32 bits with `crypto.getRandomValues` (through `js_sys`, from `globalThis.crypto`, which
  browsers, workers and Node.js 20 have) and turns them into a seed with
  `rrandom::seed_from_random_bits`; the result's `seed` reports it, so the run can be repeated.
  `drawSeed()` draws one the same way and returns it, for a caller that wants the seed before
  the fit starts (the web app writes it into the seed field and passes it to `elefanGa`).
  `elefanSa`'s `seed` is GenSA's, a whole number from 0 to 2^32 - 1, 100377 (R's, which
  `ELEFAN_SA` cannot change) when left out or `null`: GenSA's runs are repeatable from its
  default, so nothing is drawn.
- **Progress** is a function (`progress`, as in Python; R's `monitor` can only watch) called
  once per generation with `{ iter, maxiter, bestFitness, meanFitness, run }` (`GaProgress`,
  Python's dict), where R calls `monitor(object)`. Returning `false` (exactly, as Python's `is
  False`) stops the run there (`stop` is `"cancelled"`), with the result `maxiter` set to that
  generation would give; anything else (`undefined`, `true`, `0`) goes on. An exception it
  throws stops the run and is rethrown as it is. `elefanRsa` calls it after each cell of the
  grid with `{ cell, nCells, row, column, Linf, K, tAnchor, ESP, score }` (`RsaProgress`;
  `cell` from 1), and `false` stops the fit with the cells reached (`cancelled` is `true`, the
  others NaN; see "ELEFAN", "Progress and cancellation"); `elefanSa` after each temperature step
  with `{ iter, maxit, temperature, evaluations, RnMax, par }` (`SaProgress`), and `false`
  stops it with the best fit so far (`stop` is `"cancelled"`). `elefanSa`'s `saTime` runs on
  `performance.now()`, or `Date.now()` where there is no `performance`.
- **Results** are plain objects of numbers, strings, booleans, `Float64Array`s and objects of them: they can be
  posted to and from a Web Worker (structured clone, and the arrays' buffers can be
  transferred). `LfqData` is a class whose data lives in WebAssembly memory; `toArrays()` gives
  plain arrays to post, and `fromArrays` takes them back. Call `free()` (or `using`,
  `Symbol.dispose`) when done with an `LfqData`; otherwise the garbage collector's finaliser
  frees it.
- **Errors** are `Error`s with `name` `"ParrotfishError"`, the Rust message, and `kind`:
  the name of the `parrotfish_core::Error` variant (`"EmptySample"`), or `"InvalidArgument"` for
  a JavaScript argument of the wrong type or out of range (a string for `ma`, `ma: 2.5`, a
  matrix whose `data` and `shape` disagree, a date that does not parse, a `par` without
  `tAnchor`, no seed and no `crypto.getRandomValues`). The kind is taken
  from the variant's name (its derived `Debug`), so a variant added to the core has a kind
  without a change to the binding; `ParrotfishErrorKind` in the types lists the kinds the API
  can throw, and grows with it: the fitting functions add `MissingLinf`, `InvalidCohortCount`,
  `LengthBinsUnsorted`, `InvalidSeed`, `InvalidGaSetting`, `NoFitness`,
  `TooFewPositiveProbabilities`, `InvalidCrossGrid`, `EmptyElefanGrid`, `NoElefanScore`,
  `SeqNotFinite` (`elefanGrid`, #128),
  `InconsistentBounds`, `InfiniteBound` and `NonFiniteStart`; `lfqCreate`, `lfqModify`, `vbgf`
  and `ageAtLength` (#78) add the kinds of `parrotfish_core::lfq` and `growth`
  (`MeasurementsMismatch` to `PlusGroupAcrossSamples`, `MissingFirstAge` to
  `MissingLengthNonMonotonic`); `mEmpirical`, `catchCurve` and `catchCurveAge` (#79) those of
  `mortality` (`MissingMortalityInput`, and `RegressionNoCases` to `OgiveLengthsDiffer`); the
  bootstrap (#80) `NonFiniteProbability`, `ResampleSingleLengthClass`, `ResampleSize`,
  `ResampleBins`, `SeedOutOfRange`, `NoResamples`, `InvalidCi`, `YearsNotInData`,
  `SeveralYears`, `VectoriseCatchNotMatrix`, `NatMortLength` and `RobustRegressionNoPoints`. An
  error of kind `"Csv"` also has `line`, the file's line it is on (1-based; 0 when unknown),
  which is otherwise only in the message's `CSV line N:` (#22: the web app shows the file's lines
  around it). An object that is not an `LfqData` where one is expected fails
  in wasm-bindgen's glue, with a plain `Error`. A structured clone of an `Error` keeps `name`
  and `message` but not `kind`, so the worker posts `{ name, kind, message }` instead.

`lfqCreate` (#78) takes R's columns, `{ lengths, dates, frequencies }` (`frequencies` left out
or `null` for none; `NaN`, `null` or `undefined` for a missing length or frequency, `null` or
`undefined` for a missing date), and `readMeasurementsCsv(text)` reads them from the long CSV
layout into the same shape, `NaN` and `null` where missing, so its result can be posted to a
worker and passed to `lfqCreate` as it is. `lfqCreate` and `lfqModify` return a new `LfqData`
(free it as any other); `lfqModify` leaves its input alone. `lfqModify`'s `aggregate` is
`"year"`, `"quarter"` or `"month"`, its dates `YYYY-MM-DD`, and `years` a year or an array of
years. `vbgf(param, t)` and `ageAtLength(param, L)` take `param` keyed by TropFishR's names,
`{ Linf, K, t0, tAnchor, C, ts, D }` (`VbgfPar`; `null` leaves one out), and the values as a
`Float64Array` or an array of numbers (`NaN`, `null` or `undefined` where missing), and return a
`Float64Array`. As in Python: `phiL` is ignored, so an ELEFAN fit's `par` can be passed as it
is; `Winf`, `b` and `L0` are not ported and throw, as any other key does; without `K` they throw
R's message (`InvalidArgument`) after the check of the first value, R's order; without `Linf`,
`MissingLinf`.

`mEmpirical(method, inputs)`, `catchCurve(data, par, options)` and `catchCurveAge(data,
options)` (#79) take what Python's `m_empirical`, `catch_curve` and `catch_curve_age` take, and
return the same shapes in camelCase (`MEstimates` or `SizeDependentM`, `CatchCurve`). `method`
is a name or an array of names (`EmpiricalMethod`); each input left out or `null` is R's
`NULL`, `NaN` R's `NA`. `catchCurve`'s `data` is an `LfqData`, read through its `toArrays()` so
that it stays the caller's (wasm-bindgen's conversion of a `JsValue` to an `LfqData` would take
it over and leave the caller's object freed), or `{ midLengths, catch }`; `catchCurveAge`'s is
`{ age, catch }`, the ages numbers or strings (`"7+"`). The catch is a `Float64Array` or an array
of numbers (R's vector), a `Matrix` (R's matrix) or `{ columns }`, an array of columns (R's data
frame). `par` is `CatchCurvePar` (`tAnchor` and `phiL` ignored, any other key an error).
`options` is `CatchCurveOptions`: `regInt` is `[first, last]` or an array of them, and one of
`regInt` and `auto: true` is needed; `catchColumns` a number or an array; `M`, `binSize`
`null` or left out for none; the flags `false` when left out. Each line's `confidenceInt` is
`[low, high]`, `FM` a number or `null`; `ogive` and `rebinned` are `null` when not computed; the
ogive's `L50`, `L75` and `L95` are `null` for age data and its `warning` is R's text or `null`,
as in Python; and the re-binned catch is a `Float64Array` for a vector and a `Matrix` otherwise. As in Python, each
result type is converted in one function (`src/mortality.rs`).

The bootstrap (#80) takes and returns what Python's `lfq_resample`, `fit_ga_boot`,
`boot_summary`, `boot_uni_summary` and `catch_curve_boot` do, in camelCase, with R's names where
R has them: a boot object's `bootRaw` (its columns `Linf`, `K`, `tAnchor`, ...: `t_anchor` in
camelCase, as everywhere in this API), `seed` and `RnMax`; the summaries' `maxDen`, `median`,
`CI` and `multiCI` (objects keyed by the estimates' names, an interval `[lo, up]`), as R's; and
`bootSummary`'s and `bootUniSummary`'s option `CI`. `elefanGaBoot` takes `elefanGa`'s options with
`ELEFAN_GA_boot`'s defaults (`popSize` 60, `maxiter` 50, `run` 10, `pmutation` 0.2), `nresamp`
(200) and `binSize` (`null` or `NaN`, R's `NA`, for none); its seed is drawn as `elefanGa`'s and
reported as `baseSeed`. `progress` gets `{ kind: "generation", resample, nresamp, iter, maxiter,
bestFitness, meanFitness, run }` for each generation of each resample and `{ kind: "resample",
resample, nresamp, fit }` (`GaBootProgress`) when a resample is done; `false` stops the run with
the fits so far (`cancelled`), sticky as in Python (see "ELEFAN_GA_boot", "Progress and
cancellation"). `elefanSaBoot` (#101) takes `elefanSa`'s options but `nbStopImprovement` (which
`ELEFAN_SA_boot` does not have) with `ELEFAN_SA_boot`'s defaults (`saTime` 60 seconds per
resample, `saTemp` 1e5, `maxit` `null`), and `nresamp` (200); `seed` is the bootstrap's (each
resample's GenSA has its own fixed seed, as in R), drawn as `elefanGaBoot`'s and reported as
`baseSeed`. `progress` gets `{ kind: "iteration", resample, nresamp, ...elefanSa's progress }`
(`SaBootIterationProgress`) for each temperature step of each resample (but the one that ends
its annealing, as `elefanSa`'s) and `{ kind: "resample", resample, nresamp, fit }` when a
resample is done; `false` stops the run with the fits so far. The result adds each fit's
`evaluations`, and its `stop` is `elefanSa`'s (`"maxit"`, `"saTime"`, ...). `bootSummary` is
separate, as in Python, so a run stopped early keeps its fits.
`lfqResample` needs one of `seed` and `boot` and returns an `LfqData` or an array of them, each
the caller's to free. `catchCurveBoot`'s `natMort` is the name of a `bootRaw` column (R's) or a
value per resample, `regInt` a pair counted from 1, `yearSel` a year or an array; it returns
`Z`, `FM`, `L50` and `L75` (`null` when not computed), their `maxDen`, `median` and `CI`, R's
`misc` (`intercept`, `points`, `knifeEdge`, `regint`) and R's warnings as fields (`regInt`,
`skip`, `noOgive`, `nonIntegerCatch`). The boot object's columns are `Float64Array`s or arrays
of numbers (`NaN`, `null`, `undefined` for R's `NA`); columns of different lengths throw,
naming the first. `bootUniSummary`'s `x` is a number or an array.
`vpaBoot` (#140, `src/vpa/boot.rs`) takes what Python's `vpa_boot` does: `natMort` a `bootRaw`
column's name or a value per resample (required, R's message without it), `FM` a value per
resample or, left out, `bootRaw.FM`; `a` and `b` in the options; `catchCorFac` a number or an
array; `landings`, `sampleWeight` and `raiseBy` as `vpaLength`'s. It returns `VpaBoot`: `N`,
`B`, their `maxDen`, `median` and `CI`, `FMvecVPA` (`{ midLengths, FM }` or `null` per
resample), `plusGroup`, `skip` (`VpaSkip`, or `null`), `nonIntegerCatch` and `warnings`. Its
own error kinds are `NatMortLength`, `BootFmLength`, `VpaBootPlusGroup` and `CatchCorFacLength`.
`predictModBoot` (#147, `src/prediction/boot.rs`) takes what Python's `predict_mod_boot` does,
the arguments in its options: `type` (required), `FMChange` (left out, R's `NA`: R's stop),
`natMort` a `bootRaw` column's name or a value per resample, `bootSel`, `param`'s `a`, `b`,
`Lmat`, `wmat`, `Lr` and `tr`, and `stockSize1`, `ageUnit`, `plusGroup` (from 1), `LWUnit`,
`binSize` and `CI`. With `"VPA"` it reads `boot.FMvecVPA`, `vpaBoot`'s `FMvecVPA` (the
TypeScript `BootObject` has it). It returns `PredictModBoot`: the added columns (`SPR`, `F04`
and `FF04` optional), `columns`, their `maxDen`, `median` and `CI`, `FMcurr`, `skip`
(`PredictModBootSkip`, or `null`), `FM_change` (`null` for R's `NULL`), `totY`, `meanB`,
`predType` and `warnings`. Its own error kinds are `PredictModBootNoFmChange`,
`PredictModBootMissingLengthWeight`, `PredictModBootMissingRecruitment`,
`PredictModBootVpaWithYpr`, `PredictModBootColumnLength`, `PredictModBootMissingLinf` and
`ApproxTooFewValues`.
`zCpue` (#155, `src/mortality/z_cpue.rs`) takes what Python's `z_cpue` does, the three vectors
as arguments (`cohort` an array of strings, `age` numbers or strings, `CPUE` numbers, `null` and
`undefined` R's `NA`) and `{ method, omitAge1 }`. It returns `ZCpue`: `{ Z_mat }` with the
standard method, R's data frame as an array of `ZMatColumn`s `{ name, values }` in R's order
(`values` an array of strings for the cohort column, else a `Float64Array`), not an object keyed
by label, as Python's dict is: a JavaScript object lists integer keys (a cohort `"2002"`) before
the others, which would lose R's order; else `{ Z }`. `mStochThen` (#155,
`src/mortality/stoch_then.rs`) takes a `BootObject` as `catchCurveBoot` does, and passes every
`bootRaw` column and `seed` (left out or `null`: empty, R's `NULL`) to the core, as Python's
`m_stoch_then`, so `checkBoot`'s error is the core's `BootMissingColumns`, not `InvalidArgument`
as for the other boot functions, whose bindings check the columns. `{ resid, seed, CI }`, `seed`
a whole number or `null`. It returns `MStochThen`: `M_Then`, a `Float64Array`, and its `maxDen`,
`median` and `CI` keyed by `"M_Then"`. Their error kinds are `UnknownZCpueMethod`,
`TooFewCpueAgeGroups`, `CpueLengthMismatch` and `EmptyAgeLabel` (`zCpue`), and
`BootMissingColumns`, `BootSeedCount`, `BootRawColumnLength`, `SeedOutOfRange` and
`InvalidSeed` (`mStochThen`).

`prodMod` (#161, `src/production.rs`) takes R's `data` as an object, `{ year, Y, f, CPUE }`
(`ProdModData`): `year` and `Y` required, `f` and `CPUE` left out or `null` missing from R's
`data`, each a `Float64Array` or an array of numbers (`null` and `undefined` elements R's `NA`).
It returns `ProdMod`, R's list by R's names in R's order, the vectors `Float64Array`s and
`Schaefer_lm` and `Fox_lm` `[a, b]`. `select` (#161, `src/selectivity.rs`) takes R's `param`,
`{ midLengths, type, catchPerNet, meshSizes }` (`SelectParam`; `catchPerNet` is R's
`CatchPerNet_mat`, a `MatrixInput`), `midLengths` numbers or strings (`"25.5+"`), `midLengths`,
`type` and `meshSizes` left out or `null` R's `NULL`. It returns `Select`, `SelectGillnet` or
`SelectTrawlNet` by `type`, R's names with `classes.num`, `linear_mod` and `stand.dev` in
camelCase (`linearMod` the regression's `[intercept, slope]`), as Python's `select`. Their error
kinds are `ProdModLengthsDiffer`, `RegressionNoCases` and `RegressionNotFinite` (`prodMod`), and
`SelectMissingMidLengths`, `SelectMissingType`, `UnknownSelectType`, `SelectTooFewNets`,
`SelectLengthsDiffer`, `SelectNoMeshSizes`, `EmptyAgeLabel`, `RegressionNoCases` and
`RegressionNotFinite` (`select`).

The binding is laid out as the core: `src/lfq.rs` and `src/lfq/` (`create.rs`, `modify.rs`) for
the data (`resample.rs`, `lfqResample`), `src/growth.rs` for the VBGF, `src/mortality.rs` for
`M_empirical` and `catchCurve` (`src/mortality/boot.rs`, `catchCurveBoot`), `src/boot.rs` for
what the bootstrap functions share (reading a boot object, `bootUniSummary`), and a module per
TropFishR function under `src/elefan/` (`boot.rs`: `elefanGaBoot`, `ElefanGaBootRun`,
`bootSummary`; `sa_boot.rs`: `elefanSaBoot`, `ElefanSaBootRun`),
`params.rs` for the growth parameters and their bounds, and `progress.rs` for the progress
callback the three fits share (`JsProgress`: calls the function, keeps what it throws, and
stops on `false`). `elefanRsa` and `elefanSa` (#61) reuse `params.rs` and the restructuring
and scoring options of `elefanGa`, and return their estimates flat and as `par` in the same
shape.

Each fit also has a class that runs it a step at a time (#59): `ElefanRsaRun` (a cell),
`ElefanGaRun` (a generation) and `ElefanSaRun` (a temperature step), wrapping the core's
`ElefanRun`, `ElefanGaRun` and `ElefanSaRun`. The constructor takes the function's options
(`progress` is rejected: `step()` returns it instead) and sets the fit up, failing where the
function fails before its first step; `ElefanGaRun` draws a seed when none is given and
reports it as `seed`, and `ElefanSaRun` measures `saTime` with `performance.now()`. `step()`
runs the next step and returns the object `progress` would get after it, or `undefined` where
`progress` would not be called (once the fit has stopped, and after an `ElefanSaRun` step that
stopped it, as GenSA calls no hook then). `done` says whether the fit has stopped by its own
rules. `finish()` returns the result: the function's, bit for bit, once `done` (for
`ElefanSaRun` with the same time limit, which counts the time between steps too); before that,
the result `progress` returning `false` after the last step gives (`stop` `"cancelled"`, or
`cancelled` `true`). `ElefanRsaRun` and `ElefanGaRun` run their first step if none has run, so
the result has one. After `finish()`, or an error in a step, the run takes no more steps (it
throws an `InvalidArgument` `ParrotfishError`); `free()` releases it. The Node tests run every
reference case of `elefan_ga`, `elefan` and `elefansa` step-wise too, but for the three or so
slowest of each family, and check that the result and the steps' progress equal the
function's (which is checked against R).

`ElefanGaBootRun` (#80) wraps the core's `ElefanGaBootRun`: a step is a generation of the
resample being fitted, or, once its genetic algorithm has stopped, that resample's fit, and
`step()` returns `elefanGaBoot`'s progress object for it (`undefined` once every resample is
fitted, when `done` is `true`); `fitted` counts the fits so far and `seed` is the seed given or
drawn. `finish()` before `done` returns the fits so far, as `progress` returning `false` after
the last step: the resample being fitted is kept if its genetic algorithm had stopped by its
own rules (it is then R's), else dropped. The Node tests run every `elefan_ga_boot` case
step-wise too, with the same result and steps, and stop a small run after every step.

`ElefanSaBootRun` (#101) wraps the core's `ElefanSaBootRun` the same way: a step is a
temperature step of the resample being annealed, or, once its annealing has stopped, that
resample's fit, and `step()` returns `elefanSaBoot`'s progress object for it. `finish()` before
`done` returns the fits so far and drops the resample being annealed (as `progress` returning
`false` during it). `saTime` is measured with `performance.now()`, so in the step-wise run it
counts the time between steps too, as `ElefanSaRun`'s. The Node tests run every
`elefan_sa_boot` case step-wise too, with the same result and steps, and stop a small run after
every step.

### Fitting in a Web Worker

A fit is one synchronous WebAssembly call: `ELEFAN_GA` with TropFishR's defaults takes a third
of a second to several seconds (below), during which the thread runs nothing else. On the
page's main thread that freezes the page, so the web app fits in a Web Worker. The package
ships one in `js/` (copied into `pkg/` by `npm run build:web`, next to the glue it imports),
so it is tested with the bindings:

- `elefan-worker.js`, the worker's entry point: loads the module (`init()`) and serves fits. A
  page starts it with `new Worker(new URL("parrotfish-wasm/elefan-worker.js",
  import.meta.url), { type: "module" })`, which bundlers such as Vite follow.
- `elefan-protocol.js`, the worker side (`serveElefan(api, scope, ready)`; `serveElefanGa` is
  the same function, under its name from before #61): for each `start` message it runs the
  message's `method`, `"rsa"`, `"ga"` (the default), `"sa"`, `"gaBoot"` (#80) or `"saBoot"`
  (#101), as `new ElefanRsaRun`, `ElefanGaRun`, `ElefanSaRun`, `ElefanGaBootRun` or
  `ElefanSaBootRun(LfqData.fromArrays(lfq), options)`, a step at a time, posting a `progress`
  message per step (a cell, a generation, a temperature step; for `gaBoot`, a generation of a
  resample or a resample's fit; for `saBoot`, a temperature step of a resample or a resample's
  fit)
  with what `step()` returned, then `result` (`finish()`) or `error`; an unknown method is an
  `error`. Between steps it returns to its event loop (below), so it reads a `stop` message
  during the fit. It takes the module
  as an argument, so the Node.js tests run it on the `--target nodejs` build in a
  `worker_threads` worker.
- `elefan-client.js`, the main-thread side: `new ElefanWorker(() => new Worker(...))`, then
  `elefanRsa`, `elefanGa`, `elefanSa`, `elefanGaBoot` or `elefanSaBoot(lfq, options, {
  onProgress, signal, stopSignal })`, a promise of the result. `ElefanGaWorker`, the client before #61, extends `ElefanWorker` and
  keeps its `fit`, which is `elefanGa`. One fit runs at a time per worker; a second while one
  runs rejects (make another `ElefanWorker` to fit in parallel). Errors come back as `Error`s
  with their `name` and `kind`. It takes a Web Worker or a Node.js `Worker`.

The messages (`elefan-protocol.d.ts`) are `start` (`id`, `method`, `lfq` as arrays, and
`options` without `progress`, a function, which a structured clone cannot copy) and `stop`
(`id`) to the worker, and `progress` (with the fit's progress object as `progress`), `result`
and `error` (each with the fit's `id`) back; the client's `onProgress` takes the place of
`progress`. Before #61 a `progress` message carried `generation`; only the client read it, and
`ElefanGaWorker`'s API is unchanged. `"gaBoot"` (#80) added a method and changed no message:
`ElefanFits` gained `gaBoot`, so the default type parameter of `ProgressMessage` and
`ResultMessage` (every method) now includes `GaBootProgress` and `GaBoot`, and code that narrows
a `FromWorkerMessage` without its method tells them apart by `kind` and `bootRaw` (`types.ts`).
`"saBoot"` (#101) did the same: `ElefanFits` gained `saBoot` (`SaBootProgress`, `SaBoot`).

Before #59 a fit was one synchronous call (`elefanGa` with a `progress` function), so the
worker read no message until it ended, and stopping early needed a flag it could read during
the call: a `SharedArrayBuffer`, which browsers give only to cross-origin isolated pages, whose
`Cross-Origin-Opener-Policy` and `Cross-Origin-Embedder-Policy` headers static hosts such as
GitHub Pages cannot set (#25). Now the worker runs the fit a step at a time (the run classes
above) and returns to its event loop between steps, at least every 10 milliseconds
(`SLICE_MS`) and once before the first step, so it reads a `stop` message (setting a flag the
loop checks) whatever the host: no `SharedArrayBuffer`, no special headers. It returns to the
event loop with `setImmediate` where there is one (Node.js, where a `MessagePort` can run
hundreds of its own messages before another port's, so a loop of MessageChannel messages
starved `parentPort` for seconds in the tests), else a `MessageChannel` (browsers, which do not
throttle it as they do nested `setTimeout`s), else `setTimeout`: the order React's scheduler
uses. The steps a slice runs and the yields draw nothing and change no state of the fit, so the
result is the one-call function's bit for bit (the Node tests check it). So the client does two
things:

| | Cancel (`signal`) | Stop early (`stopSignal`) |
| --- | --- | --- |
| How | Terminates the worker; the next fit makes a new one | Posts a `stop` message, which the worker reads between two steps; it then posts `finish()` |
| Result | The promise rejects with the signal's reason (an `AbortError`) | The promise resolves with the result so far, that of the fit's `progress` returning `false` after the last step run: `elefanGa`'s `stop` is `"cancelled"` (that of `maxiter` set to that generation), `elefanSa`'s too (the best fit so far), `elefanRsa`'s `cancelled` is `true` (the cells reached), and `elefanGaBoot`'s and `elefanSaBoot`'s `cancelled` is `true` (the resamples fitted) |
| When | At once, even within a step (0.3 ms in Chrome, below) | After the step the worker is in, within a slice (milliseconds); a signal stopped before the fit starts stops it after its first step or so |
| Needs | Nothing: works on any host and in Node.js | Nothing: works on any host and in Node.js. `ElefanWorker.canStopEarly`, which said whether `SharedArrayBuffer` was there, is now always `true` |
| Costs | A new worker, which loads and compiles the module again (tens of milliseconds) | |

The Node tests stop a fit of each method in a worker (`elefanGa` with `SharedArrayBuffer`
removed from the main thread), and check that the result equals the in-thread function
stopped by `progress` at the same step, bit for bit. The browser path (`MessageChannel`) runs
in Chrome in the web app's tests (#21; see "Web app", "Tests"): a fit stopped at its third
generation resolves with `stop` `"cancelled"` and the generations run.

Times of `ELEFAN_GA` with TropFishR's defaults (`popSize = 100`, `maxiter = 200`, `run = 50`,
`MA = 5`), measured 2026-12-09 on an Apple M2 Max (`wasm-pack build --release --target web`;
the median of five runs; in the worker, after a first run that also starts it, and including
posting the data and the result):

| Run | Native (Rust, `--release`) | Chrome 158, main thread | Chrome 158, worker | Firefox 140, main thread | Firefox 140, worker |
| --- | --- | --- | --- | --- | --- |
| synLFQ5, seed 2024 (`elefan_ga_defaults_synLFQ5`, 88 generations) | 230 ms | 355 ms | 355 ms | 420 ms | 542 ms |
| alba, seed 1 (`elefan_ga_defaults_alba`, 57 generations) | 12.9 ms | 18.4 ms | 18.9 ms | 25.2 ms | 28.6 ms |

WebAssembly runs these 1.4 to 1.8 times slower than native code. These times are from before
#14, which made the native runs 2.4 to 2.8 times faster single-threaded (see "Performance");
the browsers were not measured again. In both browsers the
estimates were identical to R's, and to the main thread's in the worker; cancelling rejected
at once, with no progress after it, and stopping early gave the result of `maxiter` set to the
generation it stopped at; on a page that was not cross-origin isolated (Chrome), fits and
cancelling worked and `canStopEarly` was `false`. The browsers ran headless, from a page served
locally with and without the isolation headers (not part of the repository or CI).

### Tests

The tests (`crates/parrotfish-wasm/tests/node/`, run with `node --test`) load a Node.js build
(`wasm-pack build --dev --target nodejs --out-dir pkg-node`), and compare with R at the tiers
of the Rust tests, reading the inputs and R's outputs from `reference/output/`
(`reference.mjs` reads them):

| File | Tests |
| --- | --- |
| `restructure.test.mjs` | All 18 `lfqRestructure` cases, `mock_ma3`, `alba_ma7` and `synLFQ5_ma11` among them; each also through `toArrays` and `fromArrays` |
| `fitcurves.test.mjs` | All 38 `lfqFitCurves` cases (659 parameter sets, and the curve points of the one-set cases), R's stops as their kinds |
| `elefan_ga.test.mjs` | The `ELEFAN_GA` cases: everything the Rust test compares but the generator's state; `progress` sees each generation. `elefan_ga_defaults_synLFQ5` (3 s of a debug build) runs only with `PARROTFISH_FULL_PARITY=1` (`npm run test:full`); the other 20 run in about 2 s |
| `elefan_rsa.test.mjs` | All 25 `ELEFAN` cases at the tiers of `tests/parity/elefan.rs`: `scoreMat`'s names and the estimates' `Linf`, `K`, `C`, `ts`, `ncohort` and `agemax` `EXACT`; `scoreMat`, `tAnchor`, `phiL`, `RnMax`, and each cell's `ESP` and `tAnchor` (against R's last evaluation of the cell) `CLOSE`; R's stops as their kinds; `progress` sees every cell with the result's values. `elefanGrid` against the `Linf_range` and `K_range` of every case written as "from, to, steps" (160 values, `EXACT`), and its stops. 0.9 s |
| `elefan_sa.test.mjs` | The 15 `ELEFAN_SA` cases, each at `EXACT` (#104; see "Tolerance tiers"), and R's stops as their kinds. `sa_synlfq5_starts` and `sa_synlfq4_starts` run only with `PARROTFISH_FULL_PARITY=1`; the other 13 run in 1.8 s |
| `elefan_sa_statistics.test.mjs` | Opt-in (`PARROTFISH_SA_STATISTICS=1`, on a release build in `pkg-node`; 62 s): #10's rules 2 and 3 for `elefanSa` on wasm32 (see "ELEFAN_SA", "Acceptance") |
| `lfq.test.mjs` | All 37 `lfqCreate` cases (each also from plain arrays) and all 73 `lfqModify` cases at the tiers of `tests/parity.rs`: the mid-lengths, dates and catch `EXACT`, bit for bit; R's stops as their kinds; the four cases where R returns no samples or length classes as `EmptySelection` or `PlusGroupAcrossSamples` |
| `vbgf.test.mjs` | All 26 `VBGF` and 27 `VBGF(L = )` cases, the lengths and ages `CLOSE`, R's stops as their kinds; each also from a plain array with `null` for `NaN` |
| `lfq-growth-api.test.mjs` | The conversions, defaults (`undefined` and `null`), options and error kinds of `lfqCreate`, `readMeasurementsCsv`, `lfqModify`, `vbgf` and `ageAtLength`; the `line` of a CSV error with CRLF line ends and after blank lines |
| `mortality.test.mjs` | All 33 `M_empirical` and 85 `catchCurve` cases at the tiers of `tests/parity.rs`: the row names, body lengths, each line's first and last point and degrees of freedom, whether there is an ogive, whether it has `L50` to `L95`, R's names of its values and its `warning` `EXACT`; the estimates, re-binned classes and catch, points, lines and ogive `CLOSE`; R's stops as their kinds; `whiting`'s data frame as `{ columns }`. Also all 39 `Z_BevertonHolt` and 38 `powell_wetherall` cases (#117), the values `CLOSE` and R's stops as their kinds. 0.15 s |
| `mortality-api.test.mjs` | The conversions, defaults, options, result keys and error kinds of `mEmpirical`, `catchCurve` (an `LfqData` stays the caller's) and `catchCurveAge` (its ogive without lengths), and the ogive's `warning`; of `zBevertonHolt`, `zBevertonHoltAge` and `powellWetherall` (#117) |
| `selectivity.test.mjs` | All 49 `select_ogive` cases (#117) at the tiers of `tests/parity/selectivity.rs`: the selection `CLOSE` (the knife edge's 0 and 1 identical), R's stop as `UnknownSelectionCurve`, a parameter missing from `s_list` as `MissingSelectivityParameter` where R returns an empty selection or the knife edge's zeros |
| `selectivity-api.test.mjs` | The conversions, defaults (`undefined`, `null` and `NaN` for `Lc`), results and error kinds of `selectOgive` |
| `vpa.test.mjs` | All 114 `VPA` cases (#111; the 25 with `landings`, #134) at the tiers of `tests/parity/vpa.rs`: which outputs R's result has and R's warnings and printed messages (word for word, in order) `EXACT`, every output `CLOSE`, the raising table's header, groups and `estimated` `EXACT` and its numbers `CLOSE`, R's stops as their kinds; `whiting`'s data frame as `{ columns }`, text ages as strings, named landings and sample weights as objects. 0.1 s |
| `vpa-boot.test.mjs` | All 36 `VPA(boot = )` cases (#140) at the tiers of `tests/parity/vpa_boot.rs`, as `test_parity_vpa_boot.py`: skip reasons, plus groups, length-class counts, warnings and `maxDen` `EXACT`; N, B, F at length, medians and `CI` `CLOSE`; R's stops as their kinds. `natMort` and `FM` as values, and the kinds `NatMortLength` and `BootFmLength`. 0.7 s, every case in CI |
| `lfqraise.test.mjs` | All 38 `lfqRaise` cases (#134) at the tiers of `tests/parity/lfqraise.rs`: whether the raised catch is a vector or a matrix and the raising table's groups `EXACT`, every number `CLOSE`, R's stops as their kinds; the 30 cases whose data an `LfqData` holds through one too. 0.05 s |
| `vpa-api.test.mjs` | The conversions, defaults (`undefined` and `null`), `par`, options, result keys, warnings, messages and error kinds of `vpaAge` and `vpaLength` (an `LfqData` stays the caller's); of `lfqRaise` (#134): its data, named landings, `sampleWeight` and `LWUnit`, the raising table, R's stops as their kinds, and what R does not read (`sampleWeight` and `raiseBy` without `landings`) |
| `predictmod.test.mjs` | All 49 `predictmod_ypr`, 71 `predictmod_tb_grid` and 71 `predictmod_tb_fm` cases (#123) at the tiers of `tests/parity/prediction.rs` and `thomp_bell.rs`, as `test_parity_prediction.py`: every value `CLOSE`, the Thompson and Bell reference points, columns, shapes and R's `try-error` `EXACT`, R's stops as their kinds (`sameError` pairs the predict_mod kinds with R's messages as `same_error` does; an unknown `LWUnit` is `InvalidArgument`). 4.6 s, every case in CI; `types.ts` checks the two functions' types |
| `zcpue-mstochthen.test.mjs` | All 44 `Z_CPUE` and 19 of the 20 `MstochThen` cases (#155; `mstochthen_then_boot` has no binding) at the tiers of `tests/parity/z_cpue.rs` and `m_stoch_then.rs`, as `test_parity_z_cpue_stoch_then.py`: `Z_mat`'s column names, kinds and labels and `maxDen` `EXACT`; every Z, `M_Then`, median and `CI` `CLOSE`; R's stops and the inputs the core rejects by their kinds. Ages as numbers and labels, integer labels in R's order, the options, and every error kind of both. 0.1 s, every case in CI; `types.ts` checks their types |
| `prodmod-select.test.mjs` | All 18 `prod_mod` and 32 `select` cases (#161) at the tiers of `tests/parity/prod_mod.rs` and `select.rs`, as `test_parity_prod_mod_select.py`: every vector, coefficient and scalar `CLOSE` (bit-identical on wasm32: 490 and 850 values), the keys in R's order, R's stops by their kinds (`sameError`) and the inputs the core rejects against what R does with them. `f`, `CPUE` or both, mid-lengths as numbers and labels, and every error kind of both. 0.1 s, every case in CI; `types.ts` checks their types |
| `predictmod-boot.test.mjs` | All 27 `predict_mod(boot = )` cases (#147) at the tiers of `tests/parity/predict_mod_boot.rs`, as `test_parity_predict_mod_boot.py`: skip reasons, column names, warnings, which curves exist and `maxDen` `EXACT`; `FMcurr`, the added columns, medians, `CI`, `misc$FM_change` and the curves `CLOSE`; R's stops (the core's message, R's own but for the missing `Linf`). `natMort` as values, R's stops without its inputs, and the kind `PredictModBootColumnLength`. 3.7 s, every case in CI |
| `api.test.mjs`, `elefan-api.test.mjs`, `elefan-rsa-sa-api.test.mjs` | The conversions, the defaults (`undefined` and `null`), the parameter objects, the result's keys (Python's), the seed (drawn, reported, repeated; `drawSeed`; no `crypto`), `progress` (stopping, exceptions), the clock (no `performance`), every error kind and the `line` of a CSV error (LF, CRLF, blank lines) |
| `boot.test.mjs` | All 15 `lfqResample`, 10 `ELEFAN_GA_boot` (each also step-wise, `ElefanGaBootRun`: the same result and steps), 9 `ELEFAN_SA_boot` (at `EXACT`, `elefansa`'s tier; each also step-wise, `ElefanSaBootRun`; resample 1 replayed with `elefanSa`, its score trace against R's), 14 `bootSummary`, 16 `bootUniSummary` and 21 `catchCurve(boot = )` cases at the tiers of the Rust comparisons (as `test_parity_boot.py`, see "Python API"); `progress` sees every generation (temperature step) and resample. `bootsummary_binned3` (3 s of a debug build) and `bootsummary_binned3_blocks` (64 s, at its tiers; 2026-12-18) run only with `PARROTFISH_FULL_PARITY=1`; the others run in 2 s |
| `boot-api.test.mjs` | The options, defaults, result keys and error kinds of `elefanGaBoot`, `ElefanGaBootRun` (stopped after every step of a small run: `elefanGaBoot` stopped by `progress` there), `bootSummary`, `bootUniSummary`, `lfqResample` and `catchCurveBoot`; the seed; `progress` (stops after, during and at the end of a resample; exceptions) |
| `sa-boot-api.test.mjs` | The same for `elefanSaBoot` and `ElefanSaBootRun` (#101), and `saTime` per resample, one-shot and step-wise |
| `worker.test.mjs` | `ElefanGaWorker` and `ElefanWorker` with `elefan-protocol.js` in a `worker_threads` worker: progress, the same result as on the main thread for the five fits, a drawn seed, errors, one fit at a time, cancelling, stopping early (`elefanGaBoot` and `elefanSaBoot` too: the in-thread run stopped by `progress` at the same step), an unknown method, a worker that fails to load |

`types.ts` is a compile-time test of the types, the worker's included: `tsc` checks that each
use of the API type-checks, and that each misuse marked `@ts-expect-error` does not. The types
use `Symbol.dispose`, so a TypeScript project needs TypeScript 5.2 or later with
`esnext.disposable` (or `esnext`) in `lib`; the worker's types need `dom` (`AbortSignal`).

Effect on results: on wasm32, all 18 `lfqRestructure` cases match R, and every `rcounts` value
(12444) and `ASP` is bit-identical to R (measured 2026-12-09, Node.js 24): `lfqRestructure`
calls no maths library function but `sqrt`, which IEEE 754 rounds exactly everywhere. All 38
`lfqFitCurves` cases and all 21 `ELEFAN_GA` cases match R at their tiers, with the estimates,
solutions and populations bit-identical; scores and lengths differ in the last bits where the
maths library did before #68 (see "Maths library"); since #68 every value is bit-identical
(5324 and 6008). All 25 `ELEFAN` cases match R at their tiers, with all 6447 values compared
bit-identical (6445 before #68). All 37
`lfqCreate` and 73 `lfqModify` cases match R, every value bit-identical (47914 and 13200): they
call no maths library function. All 26 `VBGF` and 27 `VBGF(L = )` cases match R at `CLOSE`, with
all 21221 lengths and 1270 ages bit-identical (before #68, 20178 and 1175, the rest within
2.3e-14 of R's, relatively, where musl's `exp`, `sin` and `pow` rounded otherwise than
glibc's). All 12 `ELEFAN_SA` runs that do not stop follow R's path to the end, every one of
their 7464 values bit-identical (before #68, 11 parted from it and 5 were accepted by outcome).
All 33 `M_empirical` cases match R, every estimate bit-identical (464); all 85 `catchCurve`
cases match R, every value bit-identical (4977; 4485 before #68 and 4893 before #103, when
`catch_curve`'s own `log` and `exp` were musl's). The bootstrap (#80): all 15 `lfqResample` cases match R, every count bit-identical
(4590); all 10 `ELEFAN_GA_boot` cases match R, every value bit-identical (19424: each resample's
data, estimates, generations, `ncohort`, `phiL` and `Rn_max`); all 13 `bootSummary` cases match
R, 3229 of 5034 values bit-identical (`maxDen`, `multiCI` and the warnings all;
the densities and bandwidth matrices within `KDE`, as on every platform; 3231 before #103, see
"Maths library"); all 16
`bootUniSummary` cases match R, every value bit-identical (64), and all 21 `catchCurve(boot = )`
cases, every value bit-identical (6291; 6040 before #103, when `catch_curve`'s own `log` and
`exp` were musl's).
All 9 `ELEFAN_SA_boot` cases (#101) match R, every value bit-identical (14581: each resample's
data, estimates, `ncohort`, evaluations, `phiL` and `Rn_max`, resample 1's score trace, the
summaries). All 39 `Z_BevertonHolt` and 49 `select_ogive` cases (#117) match R, every value
bit-identical (87 and 18657); all 38 `powell_wetherall` cases match R, every value
bit-identical (1038; before #103, 1032, the other 6 bounds of `confidenceInt_Linf` and
`confidenceInt_ZK` of `pw_column_na`, `pw_vector_na` and `pw_frame_no_columns` within 7.1e-15
absolutely, from `qt`'s maths library calls, musl's). All 89 `VPA` cases without `landings`
(#111) match R, every value bit-identical (5602). Measured 2026-12-15, Node.js 24, with
`PARROTFISH_FULL_PARITY=1`. All 114 `VPA` cases, the 25 with `landings` among them, and all 38
`lfqRaise` cases (#134) match R, every value bit-identical (13984 and 2297; measured
2026-12-17, Node.js 26). All 191 `predict_mod` cases (#123) match R, every value bit-identical
on aarch64 macOS but the two of "Summation" (measured 2026-12-18, Node.js 26).

Size, measured 2026-12-09 (`wasm-pack build --release --target web`, wasm-pack 0.15.1,
wasm-bindgen 0.2.130, wasm-opt version 130, Rust 1.97.1, the workspace's release profile: `lto`,
one codegen unit): `parrotfish_wasm_bg.wasm` is 266,731 bytes, 118,777 gzipped (`gzip -9`),
up from 181,013 and 82,833 on `main` before the fitting functions were bound (measured the
same way): `lfqFitCurves`, the VBGF, `ga()` and R's generator add 86 KB (36 KB gzipped).
`elefanRsa` and `elefanSa` (#61) add 96 KB (40 KB gzipped), mostly GenSA with its L-BFGS-B,
`optimize` and R's `as.character`: 367,645 bytes, 159,482 gzipped, up from 271,279 and 119,688
on `main` (measured 2026-12-09 with wasm-pack 0.12.1 on both, so not comparable byte for byte
with the figures above). `lfqCreate`, `readMeasurementsCsv`, `lfqModify`, `vbgf` and
`ageAtLength` (#78) add 82 KB (33 KB gzipped), among them the long CSV reader and the
`as.character` of `lfqCreate`'s and `lfqModify`'s grouping: 499,396 bytes, 213,060 gzipped, up
from 417,862 and 180,049 on `main` (measured 2026-12-15 with wasm-pack 0.12.1 on both).
`mEmpirical`, `catchCurve` and `catchCurveAge` (#79) add 107 KB (44 KB gzipped), among them
R's `lm`, `qt` and `pbeta` and `catchCurve`'s re-binning: 607,007 bytes, 256,774 gzipped, up from
499,249 and 213,029 on `main` (measured 2026-12-15 with wasm-pack 0.12.1 on both). The bootstrap
(#80: `lfqResample`, `elefanGaBoot`, `bootSummary`, `bootUniSummary`, `catchCurveBoot`) adds
181 KB (72 KB gzipped), among them ks's estimators (exact and binned), KernSmooth's `dpik`, R's
`fft()`, the linear algebra of `Hpi` and `optim`'s BFGS: 808,324 bytes, 342,131 gzipped, up from
626,682 and 270,500 on `main` after #68 (measured 2026-12-15 with wasm-pack 0.12.1 on both).
`elefanSaBoot` and `ElefanSaBootRun` (#101) add 20 KB (6 KB gzipped): 830,386 bytes, 348,982
gzipped, up from 810,636 and 343,118 on `main` after #112 (measured 2026-12-15 with wasm-pack
0.12.1 on both).
`zBevertonHolt`, `zBevertonHoltAge`, `powellWetherall` and `selectOgive` (#117) add 17 KB (7 KB
gzipped): 847,166 bytes, 355,909 gzipped, up from #101's 830,386 and 348,982 (`main` has bound
nothing since; measured 2026-12-15 with wasm-pack 0.12.1).
`vpaAge` and `vpaLength` (#111) add 35 KB (14 KB gzipped), the whole of `parrotfish_core::vpa`
(no binding linked it before): 890,543 bytes, 376,690 gzipped, up from 855,389 and 363,048 on
`main` after #128 and #126 (measured 2026-12-15 with wasm-pack 0.12.1 on both).
`lfqRaise` and `VPA`'s landings (#134) add 11 KB (4 KB gzipped), the conversions and the stops'
messages: 933,121 bytes, 393,204 gzipped, up from 922,503 and 389,384 on `main` after #109,
whose `lfq_raise` `vpaLength` already linked (measured 2026-12-17 with wasm-pack 0.12.1 on
both).
`predictModYpr` and `predictModThompBell` (#123) add 137 KB (52 KB gzipped), the whole of
`parrotfish_core::prediction` and `smooth.spline` (no binding linked them before): 1,079,464
bytes, 448,108 gzipped, up from 942,570 and 396,219 on `main` after #143 (measured 2026-12-18
with wasm-pack 0.12.1 on both).
`vpaBoot` (#140) adds 25 KB (10 KB gzipped), `vpa_boot` and the parts of the bootstrap
`catchCurveBoot` did not link: 1,106,015 bytes, 458,792 gzipped (`gzip -9`), up from 1,080,657
and 448,540 on `main` after #124 (measured 2026-12-18 with wasm-pack 0.12.1 on both).
`predictModBoot` (#147) adds 35 KB (12 KB gzipped), `predict_mod_boot` and `approx()`:
1,141,482 bytes, 470,568 gzipped (`gzip -9`), up from the 1,106,015 and 458,792 of #140, the
last change to the package on `main` (measured 2026-12-18 with wasm-pack 0.12.1).
`zCpue` and `mStochThen` (#155) add 142 KB (68 KB gzipped), most of it `MstochThen`'s
embedded `thenBoot` (`coef.csv` and `logres.csv`, 124 KB of text, parsed on first use):
1,285,132 bytes, 538,604 gzipped (`gzip -9`), up from 1,142,957 and 470,466 on `main` after
#154 (measured 2026-12-21 with wasm-pack 0.12.1 on both).
`prodMod` and `select` (#161) add 16 KB (6 KB gzipped), `prod_mod`, `select` and the parts of
`lm()` they link: 1,302,084 bytes, 544,805 gzipped (`gzip -9`), up from 1,286,460 and 538,997
on `main` after #160 (measured 2026-12-21 with wasm-pack 0.12.1 on both).
`thenBoot` as a table of doubles instead of text (#166) takes 78 KB off (14 KB gzipped):
1,224,637 bytes, 531,348 gzipped (`gzip -9`), down from 1,302,947 and 545,171 on `main` after
#173 (measured 2026-12-22 on both).

## Web app

`web/` is the web app (#21; its design is `DESIGN.md`'s): Vite 8, React 19, TypeScript 7 and
Tailwind 4, on the WebAssembly package of `crates/parrotfish-wasm`. It runs in the browser
only: no server, and no request to another site. Every assessment number comes from the
package; TypeScript formats it and does display arithmetic only (the app bar's counts, a
sample's total, axis ranges and ticks, bar lengths on screen). #21 built the frame the screens
of #22 (Load), #23 (the plot) and #24 (the fit) fill in; #22 built the load page; #23 built the
workspace's rail sections 1 to 3, the plot and the estimates' empty state; #24 built section 4
Fit, `ELEFAN_GA` in the worker with its progress and Stop, the estimates with their exports and
the R and Python calls, and this session's runs; #107 added `ELEFAN_SA` to the same section, and
#108 `ELEFAN` with its score surface and K-scan (see "The fit in the app"); #180 added Home,
the page the app opens on (see "Home"); #182 added the static documentation site at `/docs/`
(see "Documentation").

| Part | Where | What |
| --- | --- | --- |
| The package | `src/wasm/parrotfish.ts` | `loadParrotfish()`: `init()` once, then the module; `main.tsx` starts it at load, so the first file reads at once |
| The worker | `src/wasm/elefanWorker.ts` | `elefanWorker()`: one `ElefanWorker` per page, made at the first fit, on the package's `elefan-worker.js` (see "Fitting in a Web Worker") |
| Pages | `src/app/routes.ts`, `App.tsx` | Home (`#/`, #180), Load (`#/load`) and the workspace (`#/analysis`), in the URL's hash, so Back and Forward work on any static host (#25) without a server rewriting paths; anything else is Home. The workspace without data (a bookmark, a reload) shows Load, and `history.replaceState` makes the URL `#/load`. The logo leads Home on every page |
| State | `src/app/store.ts`, `src/app/workspace.ts`, `src/app/fit.ts` | Zustand stores, in memory only. `fit.ts`: section 4's settings as typed, the fit's phase and this session's runs (see "The fit in the app"). `store.ts`: the data in use (see "The data in the store"), which the load page fills and the workspace reads through `useLoadedData()`. `workspace.ts`: the workspace's settings as typed (`MA`, `addl.sqrt`, the curves' source and the entered parameters, Show, Style, Shading, Table), TropFishR's defaults first (`MA = 5`, `addl.sqrt = FALSE`) |
| Data | `src/data/` | The load page's reading (`read.ts`: the package's `LfqData.fromCsv`, and the SHA-256 of the bytes with Web Crypto), its checks (`check.ts`), the help and excerpt of an error (`fileError.ts`) and the example data sets (`examples.ts`) |
| The workspace's numbers | `src/app/analysis.ts` | `analyse()`: from the package, on the main thread, `LfqData.fromArrays` (once per data), `yearDecimals()`, `lfqRestructure` and, with curves entered, `lfqFitCurves` (its `fESP` is the `Rn` shown) and the curves as R draws them (below). An error of the core is shown verbatim: at the `MA` field for `InvalidMovingAverage` and `InvalidArgument`, under the plot otherwise (an empty sample). Restructuring and scoring synLFQ4 take about 1 ms, so they do not go through the worker. The page recomputes 150 ms after the last change (`useDebounced`) |
| The fit | `src/app/fit.ts`, `src/app/fitRunner.ts` | `readSettings()`: section 4's settings as the options of the method chosen (`readFit()` for `elefanGa`, `readSa()` for `elefanSa`, `readRsa()` for `elefanRsa`), or what is wrong with them. `startFit()`, `stopFit()`, `cancelFit()`: the fit in the worker (see "The fit in the app") |
| Exports | `src/app/exports.ts`, `src/app/download.ts` | A run's CSV, settings JSON (and `readSettingsJson`, which loads it back), `ELEFAN`'s `score_mat` as CSV (`surfaceCsv`), the TropFishR and Python calls; `saveText` (a download through a `blob:` URL) and `copyText` (the Clipboard API, a hidden text area where it is missing) |
| Theme | `src/theme/theme.ts`, `public/theme-init.js` | The system's theme until the toggle picks one, which sets `data-theme` on `<html>` and is kept in `localStorage` (`parrotfish-theme`), the only thing the app stores; `theme-init.js` applies it before the first paint |
| Tokens | `src/styles/tokens.css`, `src/index.css` | `DESIGN.md`'s colour tokens as custom properties: light under `:root` and `[data-theme="light"]`, dark under `[data-theme="dark"]` and, unless light is chosen, `prefers-color-scheme: dark`. Tailwind's theme names the same variables (`--color-page: var(--color-page)`, in its `theme` layer, which the unlayered tokens override), so its colour utilities (`bg-surface`, `text-text-muted`, `border-border-strong`) are the tokens and nothing else: its default palette is removed. The type scale (`--text-2xl` to `--text-xs`, with line height and weight), the system font stacks, the radii and the overlay shadow are Tailwind theme values; numbers use tabular figures everywhere |
| Plots | `src/plot/` | `plotly.ts`: `plotly.js/lib/core` with `bar`, `heatmap` and `scatter` registered, the only import of Plotly. `plotTheme.ts`: `DESIGN.md`'s layout and config from the tokens (`getComputedStyle`), and `themedLayout` to merge a plot's own layout over it. `Plot.tsx`: a plot with an `aria-label`, redrawn with `Plotly.react` when the theme changes, with hover and click events and its element for the exports; it loads the bundle on first use. `lfqTraces.ts`: `plot.lfq` as traces (below), drawn by `LfqPlot` on both pages. `surfaceFigure.ts`: `ELEFAN`'s score surface and K-scan as traces (see "The fit in the app"), drawn by `SurfacePlot` |
| Components | `src/components/` | `AppBar`, `Button`, `Badge`, `DropZone`, `DataCheck`, `DataTable`, `FileError` (and `FileWarning`), `Segmented`, `Checkbox`, `RField`, `OddStepper`, `RailSection`, `Readout`, `LfqPlot`, `BoundsTable`, `GridTable`, `SurfacePlot`, `FitProgress`, `Estimates`, `ExportPanel`, `RunList`, `HelpPanel`, `FormatNotes.tsx`'s `FormatExample` and `FormatRules` (the CSV layout in words, on the load page and in Help), `Footer.tsx`'s `Footer` and `PrivacyNote` (on Home and the load page's start) and the icons (`DESIGN.md`, Components) |
| Policy | `src/csp.ts`, `vite.config.ts` | The Content-Security-Policy the build puts first in `index.html`'s `<head>`: `default-src`, `connect-src`, `worker-src`, `font-src` `'self'`; `script-src 'self' 'wasm-unsafe-eval'` (the module is compiled from this origin); `style-src 'self' 'unsafe-inline'` (Plotly's styles); `img-src 'self' data: blob:` (the exports); `object-src`, `base-uri` and `form-action` `'none'`. Not in the dev server, whose React refresh is an inline script |
| Host headers | `src/csp.ts` (`HOST_HEADERS`, `hostHeadersFile`), `vite.config.ts` | The build writes `dist/_headers`, Cloudflare Pages' response headers (#25): on every path the same Content-Security-Policy plus `frame-ancestors 'none'` (which only a header can set: no other site can frame the app), `X-Content-Type-Options: nosniff`, `Referrer-Policy: no-referrer` and a `Permissions-Policy` turning off the camera, microphone and location; on `/assets/*`, whose file names carry a hash of their content (the scripts, styles and the `.wasm`), `Cache-Control: public, max-age=31536000, immutable`. Pages serves `.wasm` as `application/wasm` itself. `tests/csp.test.ts` checks the header's policy is the page's |

How it is put together:

- **The package** is `crates/parrotfish-wasm/pkg` (`npm run build:web` there, or `npm run wasm`
  in `web/`; git-ignored), aliased as `parrotfish-wasm` in `vite.config.ts` and in the
  TypeScript `paths`, rather than an npm dependency: `pkg/` is built, not installed, and a
  `file:` dependency would make `npm ci` depend on it being there. `typecheck`, the tests and
  the build need it built.
- **The worker** is started with `new Worker(new URL("parrotfish-wasm/elefan-worker.js",
  import.meta.url), { type: "module" })`, which Vite follows: it bundles the worker with the
  package's glue, and both find the same `.wasm` file. `worker.format` is `"es"`, since the glue
  finds the `.wasm` file with `import.meta.url`.
- **Plotly.js** 4 is CommonJS; Vite bundles it. Its `has-hover` reads Node's `global`, which
  `define` maps to `globalThis`.
- **`base: "./"`**: the build uses relative URLs, so it runs from any path of a static host.
- **Versions** are exact in `package.json`, and `package-lock.json` pins the rest; `npm ci`
  installs them into `web/node_modules`, never globally. Node.js 22.12 or later (Vitest 5,
  Plotly.js 4); CI uses 24. TypeScript is the 7 of `crates/parrotfish-wasm`'s type check;
  `npm run typecheck` is `tsc -b` over three projects (the app, the Vite config, the tests).
  **Biome** lints and formats (`npm run lint`, `npm
  run format`): one tool, as ruff is for the Python package.

The workspace is `docs/design/restructure.html`: the app bar (48px), then the settings rail
(304px), the plot (the rest, at least 640px) and the estimates (320px); below 1024px they stack
in that order and the app bar wraps onto more lines, with the same content. The rail has 1 Data
(folded to `synLFQ4 · 72 × 25 · cm`; open, the file, classes, samples and "Change data"), 2
Restructure (`MA` as an odd stepper, `addl.sqrt`, the `ASP` readout), 3 Growth curves (None,
Entered, and Fitted, disabled until a fit has run; `Linf`, `K`, `t_anchor` with the day it
falls on, seasonal `C` and `ts`, the `Rn` readout) and 4 Fit (`fit.html`; see "The fit in the
app"). After an `ELEFAN` run the middle column shows its score surface or K-scan
(`surface.html`), and the toolbar's "Surface | Data and curves" switches to the plot of the data
and back, per run (`WorkspacePage`'s view state; a new run shows its surface); a cell chosen on the surface draws its curves there (#129, "The fit in the app"). Before a fit the estimates column says no fit has run, and the entered curves' `Rn`. Without data, `App.tsx` shows Load instead (above);
`WorkspacePage` keeps its own "No data loaded" line, with a link to Load, for a render without
data. On the dev server only, `/?example=synLFQ4#/analysis` (or `alba`, `synLFQ7`) reads the
load page's example as its button does (`readExample`) and opens the workspace, and
`window.parrotfishDev` holds the stores (the fit's too) and the theme, for scripted screenshots
(`src/dev/devData.ts`; `import.meta.env.DEV`, so none of it is in the build). `main.tsx` reads
the URL's hash before the first render and passes it on: `App` sends a workspace without data
to `#/load` at once, before the example has been read.

### Help

`src/components/HelpPanel.tsx` (#85) is a modal `<dialog>` which `AppBar` renders while it is
open, so it is on every screen and the page behind keeps its state. The browser keeps the focus
inside, closes it on Escape and gives the focus back. The workspace's Escape (Stop) does nothing
while a dialog is open. The text is in the component: no request, no link. What it says about
each setting is TropFishR's documentation (`R/lfqRestructure.R`, `R/lfqFitCurves.R`,
`R/ELEFAN*.R` and the vignettes `Using_TropFishR_ELEFAN_functions.Rmd` and
`bootstrap_ELEFAN.Rmd`: the rule of thumb for `MA`, other seeds, the bounds of `K`, the
limitations), and what it says about R is this file's: **a change of a default, of a method's
seed or of what is bit-identical on wasm32 changes Help too.**

### Home

`src/pages/LandingPage.tsx` (#180) is the page at `#/`: what the app does, with pictures of it,
and the example data sets as demos. It has no board; `DESIGN.md` describes it ("The flow and the
screens", Layout).

- **The demos.** "Open the synLFQ4 demo" (the page's primary button) and "Open <name>" on each
  of the three cards read the example as the load page does (`readExample`, so the store holds
  the package's `LfqData.fromCsv(text).toArrays()` and the SHA-256 of the CSV text), then open
  `#/analysis`. The settings are not changed: a demo opens with what the fields hold, TropFishR's
  defaults on a first visit. Each card's three things to try are written in the page (`DEMOS`);
  what they say of the data is the pinned TropFishR's (`R/synLFQ4.R`: `Linf` 80, `K` 0.5;
  `R/synLFQ7.R`: `Linf` 123, `K` 0.2; `R/alba.R`) and of the settings `R/ELEFAN_GA.R`'s example
  (`MA = 11`, `seasonalised`). The cards list `examples.ts`'s `EXAMPLES`, synLFQ4 first.
- **"Load your own data"** is a link to `#/load`. `App` remembers that it was followed
  (`loadStart`) and gives `LoadPage` `start`, so the load page opens on its drop zone even while
  data is in use; reached any other way (the workspace's "Change data", Back) it opens on the
  check of that data, as before.
- **The screenshots** are files in `src/assets/landing/` (WebP, twice their size in CSS pixels,
  from 26 to 237 kB), six pictures in light and dark, imported by `src/pages/landingShots.ts`,
  so the build gives them hashed names under `assets/` (cached for a year, `_headers`) and the
  Content-Security-Policy's `img-src 'self'` covers them. `Screenshot` draws the one of the theme
  in use (`useTheme`), so the other theme's file is not requested; each has `alt` text, and the
  `width` and `height` of `shots.json`, so the page does not move as they load; all but the first
  are `loading="lazy"`.
- **`npm run screenshots`** (`scripts/screenshots.mjs`) makes them again: it starts the dev
  server, drives the Chrome installed on the machine through Playwright (the browser tests'
  browser) at 1280 x 800 and 2x, and writes the WebP files (encoded by Chrome, on a canvas) and
  `shots.json`. It works the app as a user would, with R's own settings: the load page's check
  of synLFQ4 (in a 900px window, where the table is under the counts); synLFQ4 restructured with
  `MA = 11` and the curves the data were made with entered; `?ELEFAN_GA`'s example run
  (`elefan_ga/elefan_ga_example`: the whole workspace, the progress panel, the exports with "Run
  it in R"); and the ELEFAN vignette's surface on alba (`elefan/elefan_vignette_cross`). Each
  crop is cut on whole CSS pixels. **Run it again when a screen it shows changes**; the numbers
  in the pictures are the package's, and the `alt` texts in `LandingPage.tsx` quote some of them
  (`Linf` 75.54, `K` 0.589, `Rn` 0.417 and 0.453).
- What the page says about R ("The same results as R") is Help's "How the results match R", and
  changes with it. Before "Try it now", Home lists links to the main documentation guides
  (`./docs/...`, #182). The privacy note and the footer are the load page's (`Footer.tsx`).

### Documentation

`web/src/docs/` (#182) builds eleven static HTML pages into `dist/docs/` (`docs/index.html` and
ten `docs/<slug>/index.html` guides), plus `dist/sitemap.xml` and `dist/robots.txt`, so search
engines can index every page without relying on the SPA's hash routes. Because `web/src/main.tsx`
never imports `src/docs/`, the SPA JavaScript bundle does not grow.

- **Build plugin:** `web/scripts/docsPlugin.ts` (`docsPages()`, registered in `vite.config.ts`)
  reads `reference/TROPFISHR_COMMIT`, `Cargo.toml` (`version`), and `src/assets/landing/shots.json`.
  During `vite dev`, `configureServer` serves `/docs/`, `/docs/<slug>/`, `/sitemap.xml`, and
  `/robots.txt` via `server.ssrLoadModule`, redirecting missing trailing slashes. During
  `vite build`, `generateBundle` renders each page with `react-dom/server` (`renderToStaticMarkup`),
  points at the hashed stylesheet (`assets/index-*.css`) and the twelve emitted light/dark WebP
  screenshots, and emits the HTML files, `sitemap.xml`, and `robots.txt`.
- **Pages and content:** `src/docs/registry.ts` defines the reading order and canonical URLs
  under `https://parrotfish.app/docs/`: Documentation home, Getting started, Data format & CSV
  prep, Data restructuring, Growth curves & scoring, Fitting methods, Interpreting results,
  Reproducibility & exports, Python, WASM & Rust APIs, Glossary, and FAQ. Pages use pure relative
  internal links, token-only components (`src/docs/components.tsx`), and four theme-aware inline
  SVG diagrams (`src/docs/diagrams.tsx`: `RestructureDiagram`, `VbgfDiagram`,
  `SeasonalVbgfDiagram`, `RidgeDiagram`).
- **Styling and CSP:** `src/index.css` includes `@source "./docs";` (after its `@import` rules)
  so Tailwind compiles utilities used by the docs, plus CSS rules hiding/showing the sun and moon
  icons on `[data-theme-toggle]` before JS runs. Every built docs HTML page includes the same
  `Content-Security-Policy` meta tag from `src/csp.ts`, loads `theme-init.js` and
  `public/docs-ui.js` (defer) for the theme toggle (synced with `localStorage`'s
  `parrotfish-theme` and `<picture data-doc-shot>` light/dark sources), mobile sidebar toggle
  (Escape closes and restores focus), and code copy buttons. Structured data uses non-executable
  `<script type="application/ld+json">` (`BreadcrumbList` and `TechArticle`, plus `FAQPage` on
  `/docs/faq/`).
- **App links and metadata:** `AppBar` links to `./docs/` right before `Help` (opening in a new
  tab when workspace data is in memory, keeping the logo as the first link in `<header>`);
  `Footer` and `LandingPage` also link to `./docs/`. `web/index.html` sets the full `<title>`
  and `<meta name="description">` with no external URLs.
- **Type checking:** `src/docs/` stays pure React/TypeScript without Node or Vite imports;
  `tsconfig.node.json` includes `scripts/docsPlugin.ts` and `src/docs`.

### The load page

`src/pages/LoadPage.tsx` (#22) is `docs/design/load.html`, at `#/load`, in three states:

- **Nothing loaded:** the drop zone with "Choose a file" (a hidden `<input type="file">`), the
  format and "More about the format", the three examples, the privacy note and the footer
  (parrotfish's version from the package, the TropFishR commit from
  `reference/TROPFISHR_COMMIT`, links to the repository and this file).
- **A file read, to check:** the summary line and the checks (`DataCheck`), the counts plot and
  the file as a table (`DataTable`), "Lengths in", "Choose another file" and "Continue to
  analysis", which opens `#/analysis`.
- **A file that can't be read:** `FileError`, with "Choose another file" and "Show the format".

A file dropped anywhere on the page, or chosen, is read as bytes: their SHA-256
(`crypto.subtle.digest`; `null` where Web Crypto is missing, on a page not served over HTTPS
or from `localhost`), then UTF-8 text (`TextDecoder`: a byte order mark is dropped, bytes that
are not UTF-8 become U+FFFD), then `LfqData.fromCsv`, whose `toArrays()` goes into the store.
What the package rejects is the error state, with its message verbatim. The examples go the
same way from their CSV text.

**The checks** (`checkData`) are display arithmetic on the arrays: each sample's total with
missing counts left out (R's `colSums(na.rm = TRUE)`), the total, the steps between
mid-lengths (compared as printed, to 12 significant digits, so 0.1 steps are even), whether
each date is later than the one before and which repeat, the number of missing counts, the
samples with only zero or missing counts (which stop `lfqRestructure`, as `restructure.rs`
tests them), and the smallest sample that is not empty. Uneven steps, dates out of order or
repeated, and missing counts are marked as worth a look; none stops the analysis. An empty
sample is a warning with "Leave out <date>" (`DESIGN.md`, decision 6), and "Continue to
analysis" is disabled while one is in use.

**The error's help and excerpt** (`fileError.ts`): `helpFor` matches the common messages (a
date not `YYYY-MM-DD`, a cell that is not a number, with a shorter text for `n/a` and the like,
a mid-length that is not a number, a ragged row, a header without dates, `EmptyData`,
`InvalidMidLength`, `InvalidCount`) and has nothing to add to the rest. `excerpt` takes the
error's `line` (the binding's property, not parsed from the message) and shows the line before
and after it, or lines 1 to 4 near the top; the cell marked is the first on that line, after
the mid-length (or the mid-length itself), whose text is the value the message quotes. Errors
without a line (`InvalidMidLength`, `InvalidCount`, `EmptyData`) have no excerpt. The line is
the core's, the file's line with LF or CRLF line ends and after blank lines (#90); `excerpt`
splits the text at the same line ends (`\r\n`, `\n`, `\r`).

**The counts plot** is `LfqPlot` with `variant="check"` (#91): `plot.lfq.R`'s bars for
`Fname = "catch"`, without the `image()` shading, drawn by `lfqTraces.ts` like the workspace's
Show: Counts (see "plot.lfq in the app"). The check has no toolbar, a one-line legend ("Count,
by length class, to the left of each sample's date") and no caption, as `load.html` shows it;
the counts' table is `DataTable` beside it. The dates' positions are the package's
`yearDecimals()` (R's `date2yeardec`), read by `useYearDecimals` (`src/hooks/`); until the
package has them the plot's place is an empty panel with the plot's `aria-label`. The summary,
the checks, the table and the tooltips print numbers with `format.ts`'s `grouped` (counts) and
`plain` (mid-lengths), as the workspace does.

### The data in the store

`useAppStore`'s `data` (`LoadedData`, `src/app/store.ts`) is what the load page leaves for the
workspace (#23, #24) and the exports:

| Field | What |
| --- | --- |
| `fileName` | The file's name as chosen, or the example's (`"alba"`) |
| `example` | Whether it is one of TropFishR's example data sets |
| `sha256` | The SHA-256 of the file's bytes, 64 lowercase hex digits; `null` without Web Crypto. Examples: of their CSV text, UTF-8 |
| `unit` | The length unit, a label never used in arithmetic: `"cm"` (the default), `"mm"` or what the user typed |
| `file` | The file as read: `LfqData.fromCsv(text).toArrays()` (`LfqArrays`) |
| `leftOut` | The samples left out with "Leave out <date>", as 0-based columns of `file`, increasing; by column, since dates may repeat |
| `lfq` | The data in use: `file` without the columns in `leftOut` (`withoutSamples`, a selection with no arithmetic). What the analysis reads and posts to the worker; `file` itself while nothing is left out |

`loadedData({ fileName, file, ... })` makes one with nothing left out; `setLeftOut(sample,
out)` and `setUnit(unit)` change it; `summarise` gives the app bar's line from `lfq`.

### plot.lfq in the app

`lfqTraces.ts` draws `plot.lfq` (`R/plot.lfq.R` at the pinned commit) with Plotly on a time
axis of the package's decimal years (`date2yeardec`), for the workspace's `LfqPlot` and the load
page's check (`LfqPlot` with `variant="check"`: counts only, no toolbar, no caption; #91):

- **Bars:** one horizontal `bar` trace. Each non-zero value of sample `i` and class `j` is a bar
  from the sample's date to `date - value * sc` (R's `polygon(x = c(dates[i], dates[i],
  dates[i] - score.sc[j], ...))`), so positive values go to the left; `sc = min(diff(dates)) *
  hist.sc / max(abs(catch))` with `hist.sc = 0.5`. The class's edges are R's `bin.lower` and
  `bin.upper` (half the gaps to its neighbours), through the bars' `offset` and `width`.
  Positive scores are filled with `--plot-positive`, negative ones `--color-surface` with a
  `--plot-negative-edge` edge; counts are `--plot-count`. A thin line marks each date.
- **Shading:** R's `image()` of the scores under the bars, with `zlim = c(-1, 1) *
  max(abs(catch))` (`zlimtype = "balanced"`): a `heatmap` trace from `--plot-shade-negative`
  through `--color-surface` to `--plot-shade-positive`, cells halfway between samples as
  `image()` draws them. Scores only (`DESIGN.md`: the counts are drawn without shading).
- **Heatmap** (Style): a cell per sample and class in `DESIGN.md`'s seven `--plot-div-*` steps,
  a third of the largest absolute value each, symmetric about zero for the scores; from zero up
  for the counts.
- **Curves:** as `lfqFitCurves(..., draw = TRUE)` draws them (`R/lfqFitCurves.R`, lines
  149-155): for each cohort with points, the VBGF with `t_anchor` at the cohort's anchor
  (`CurveFit.anchors`), at `seq(tAs[ct], max(t.ct) + tincr, by = tincr)` with `tincr = 0.05`.
  The lengths come from the package's `vbgf`; TypeScript only lays out the times. A surface halo
  of 5px, then the curve, 2.2px, in `--plot-curve` (`--color-text` on the heatmap).
- **Axis:** a tick at the first of each month, labelled with its month (every third when the
  months are narrower than 34px), the year under January and under the first tick
  (`date.axis = "traditional"`); the range is `image()`'s, half a gap beyond the first and last
  samples, and the classes' edges.
- **Hover:** the bar or cell under the pointer is outlined in `--color-focus`; the tooltip has
  the date, length, count and score. **PNG** (2×) and **SVG** by `Plotly.downloadImage`, named
  `parrotfish-<data>-<show>-<style>`; **Table** shows the plotted matrix and its CSV, every digit.

What it draws differently from R, all display only (no number differs):

| R (`plot.lfq`) | The app | Why |
| --- | --- | --- |
| A zero-width polygon, with its border, for every value of 0 | Nothing for 0 (or a missing value) | The border is a line on the date, which the app draws anyway |
| `max(abs(catch))` without `na.rm`: with a missing count, `sc` is `NA` and no bar is drawn | Missing values left out of the maximum | So data with gaps can be seen |
| Bar lengths in days (`diff(dates)`) | In decimal years | The axis is the package's decimal years; the two differ by under 0.3% (a leap year) |
| Curves dashed, black (`lty = 2`, `col = 1`) | Solid, orange over a halo | `DESIGN.md`, Plots |
| The shading in 21 steps from `rgb(1, 0.8, 0.8)` through white to `rgb(0.8, 0.8, 1)` | A continuous scale between the tokens | `DESIGN.md`, Colour (both themes) |
| Curves drawn from each anchor | From just before the plot's left edge | R's are clipped there by the plot region; with small `K` the cohorts are many |

Curves are not drawn for `K` below 0.001 (the field says so): `agemax` is about 3 / `K` years,
so the cohorts number in the thousands (`lfqFitCurves` gives 29,960 at `K = 1e-4`, and a
`K` of `1e-6` would take millions of curve points). TropFishR's `ELEFAN_GA` searches `K` from
0.01.

Size of the build (`npm run build`, measured 2026-12-15 on #24's branch, with the package from
the local wasm-pack, without `wasm-opt`): the page's script 352 KB (111 KB gzipped: React, the
app, the package's glue, the three example files), its CSS 29 KB (7 KB), the `.wasm` file
499 KB (217 KB) (607 KB, 261 KB, with the mortality bindings of #79), the worker 14 KB (it loads the same `.wasm` file). Plotly's partial bundle is a
chunk of its own, 1,142 KB (395 KB gzipped) and 71 KB of CSS, loaded with the first plot (the
load page's check, or the workspace's plot). #21 ran it once by hand under the
policy (a page that ran `elefan_ga_defaults_alba` in the worker, served by `vite preview`, in
Chrome): the estimates were R's, with no console errors, policy violations or requests to
another origin. The built load page was screenshotted the same way for #22, in each state and
theme, and for #23 synLFQ4 was opened from the load page's examples and the workspace's plot
drawn with curves, in Scores, Counts and Heatmap: no console error, policy violation or request
to another origin. For #24 the built app (`vite preview`, in Chrome through Playwright) opened
synLFQ4 from the load page, ran the `ELEFAN_GA` example from section 4 (the CSV's estimates
were R's), downloaded the CSV, the settings JSON and the SVG, copied the R call, loaded the
JSON back, and stopped a fit of 600 generations: no console error, policy violation or request
to another origin. For #91 the built load page opened synLFQ4 from its examples in light and dark at
1440, 1280 and 400px (`vite preview`, Chrome through Playwright): 1,378 bars, one per non-zero
count, the tooltip on hover, and no console error, policy violation or request to another
origin. For #107 the built app ran `ELEFAN_SA` from section 4 on synLFQ4 (`maxit = 200`, no
`SA_time`), downloaded the CSV, the settings JSON and the SVG, and stopped a run with
TropFishR's `SA_time` of 60 s after half a second: no console error, policy violation or
request to another origin. For #108 (measured 2026-12-17: the page's script 397 KB, 123 KB
gzipped; the `.wasm` file 935 KB, 400 KB, with the bindings of #134 and `smooth.spline`, #121; the worker 18 KB) the built app opened alba from the
load page, ran `ELEFAN` from section 4 on R's example grid through a bin (the CSV's estimates
were R's, `elefan/elefan_example_cross`), downloaded the CSV, `score_mat`'s CSV (R's names in its
header), the settings JSON, the plot as SVG and PNG and the table's CSV, copied the R call,
loaded the JSON back, and stopped a run of 80,000 cells: no console error, policy violation or
request to another origin.

### The fit in the app

Section 4 Fit (`src/pages/workspace/FitSection.tsx`; `DESIGN.md`, Behaviour) runs `ELEFAN_GA`
(#24), `ELEFAN_SA` (#107) and `ELEFAN` (#108).
Its settings are kept as typed (`FitSettings`, `method` among them) and read by
`readSettings()` before each render: `readFit()` for `ELEFAN_GA`, `readSa()` for `ELEFAN_SA`,
`readRsa()` for `ELEFAN` (below). `ELEFAN_GA`'s:

- **The bounds** show TropFishR's defaults (`R/ELEFAN_GA.R`, lines 185-231: `Linf` 0.5 and 1.5
  times the last mid-length, `K` 0.01 to 1, the rest 0 to 1), computed for display with the
  same multiplication. A bound left at its default is not sent: `lowPar` and `upPar` hold only
  the bounds typed, and the package fills in the rest. `C` and `ts` are searched, and checked,
  only when `seasonalised`.
- **The checks** are those `ga()` makes (the core's `GaOptions::check`: `maxiter` at least 1,
  `elitism` at most `popSize`, the probabilities from 0 to 1), the types the package takes
  (whole numbers; the seed from -2^31 + 1 to 2^31 - 1), `run` of 0 or more (R takes 0), and one
  of the app's own: a lower bound above the upper, which R would pass to `runif()`. An invalid
  `MA` counts as one setting to fix. The Run button is disabled and says how many.
- **`elitism`** left empty is TropFishR's default, shown as a placeholder: `max(1,
  round(popSize * 0.05))`, with R's rounding of halves to even.

`ELEFAN_SA`'s settings (`readSa()`, `R/ELEFAN_SA.R` at the pinned commit):

- **`init_par`** is a column of the bounds table, with R's default `list(Linf = 50, K = 0.5,
  t_anchor = 0.5, C = 0, ts = 0)`: `Linf` 50 whatever the data (line 152; "ELEFAN_SA", R
  behaviour reproduced on purpose, 1). A start outside its bounds is allowed, as in R, and noted
  under the table ("GenSA scores the start with a penalty"); alba's defaults start there.
- **The bounds** have the same defaults as `ELEFAN_GA`'s (lines 186-233). `SaFit` does not report
  them, so every bound and start shown is sent (`initPar`, `lowPar`, `upPar` of each parameter
  searched; a default is the same multiplication as R's), and the exports write what was sent.
- **The checks** are GenSA's (`R/GenSA.R`, lines 301-320; the core's `check_inputs`): a lower
  bound below its upper (equal fails, unlike the GA's check) and a start that is a number; the
  types the package takes (`maxit` and `nb.stop.improvement` whole numbers of 1 or more, GenSA's
  seed from 0 to 2^32 - 1); and two of the app's own, `SA_time` and `SA_temp` above 0.
- **`SA_time`** shows TropFishR's 60 s, `SA_temp` its `1e5`. An empty `SA_time`, `maxit` or
  `nb.stop.improvement` is R's `NULL`: no time limit, GenSA's 5000 steps, never stop early.
- **The seed** is GenSA's, 100377 by default, the seed R's GenSA always uses ("ELEFAN_SA", "The
  seed"); nothing is drawn. Another seed runs in the app and in Python, not in R, and the field's
  hint says so.

`startFit()` runs `elefanSa` in the worker with the same `{ onProgress, signal, stopSignal }`.
Each temperature step's `SaProgress` (step, `maxit`, temperature, evaluations, best `Rn`) drives
the progress panel: step *k* of `maxit`, a bar that is the further of the steps against `maxit`
and the time against `SA_time`, the clock against `SA_time`, and the best `Rn` after each step.
Stop ends the run after the step it is in with the best fit so far (`stop` `"cancelled"`,
`iter` = *k*). That result is the run with `maxit = k + 1` and no time limit, since GenSA's last
step runs no Markov chain (`stepRecord == maxStep_` ends the run first): `fitSa.browser.test.tsx`
checks it against `elefanSa` on the main thread, every score evaluated bit for bit, and the
stopped run's calls and JSON say `maxit = k + 1`, `SA_time = NULL`.

`ELEFAN`'s settings (`readRsa()`, `R/ELEFAN.R` at the pinned commit, lines 201-206):

- **The grid** is typed as from, to and steps (`GridTable`), since TropFishR's default, its
  examples and its vignette all write `ELEFAN`'s ranges as sequences: `Linf_range` is
  `seq(from, to, length.out = steps)` and `K_range` `exp(seq(log(from), log(to), length.out =
  steps))`, always on a log scale. The values are the package's (`elefanGrid`, R's `seq()` bit
  for bit; "ELEFAN", "R behaviour reproduced on purpose", 10; #128), computed when the run
  starts (`rsaWorkerOptions`);
  TypeScript multiplies the two step counts for the line under the button and nothing else.
  `K_range` shows TropFishR's default, 0.1 to 10 in 100 steps (line 203). An empty `Linf_range`
  is R's default (line 223: the last mid-length −5 to +5 by 1, shown as placeholders) and is not
  sent, so the package computes it; a field of it left empty keeps the default's value. A range
  that is not such a sequence (`elefan_example_kscan`'s `K_range`, rounded to 2 decimals) cannot
  be typed. "K-scan" takes `Linf_fix` in place of `Linf_range`.
- **`method`** is `optimise` (R's default) or `cross`; with `cross`, `cross.date` and
  `cross.midLength` are chosen from the data's samples and length classes, or `cross.max` is
  ticked. R takes any date and length, not only a sample's and a mid-length's ("ELEFAN", "R
  behaviour reproduced on purpose", 8); the app offers the data's, and a value loaded from a
  settings file that is not among them is kept as an option and sent as it is.
- **`C` and `ts`** are fixed for every cell (R's `C = 0`, `ts = 0`); `ELEFAN` has no
  `seasonalised`, bounds or seed, and section 4 hides them.
- **The checks**: each number is one; steps are whole numbers of 1 or more; `K_range`'s ends are
  above 0 (R's `seq()` stops on `log()`'s NaN); `Linf_fix` for a K-scan; with `cross`, the bin or
  `cross.max` (R stops without: "Must define both 'cross.date' and 'cross.midLength' when
  'cross.max' equals FALSE"). One is the app's own: at most 1,000,000 cells (`MAX_CELLS`), since
  every cell's score, `ESP` and `t_anchor` are kept and drawn. The core's other errors (a grid
  value `lfqFitCurves` cannot take) are shown verbatim when the run fails.

`startFit()` runs `elefanRsa` in the worker (`ElefanRsaRun`, a cell at a time; "Fitting in a Web
Worker") with the same `{ onProgress, signal, stopSignal }`. Each cell's `RsaProgress` drives
the progress panel: cell *k* of *n*, a bar, the best `Rn` so far (the largest `score` seen, for
display; the estimate is the fit's `RnMax`) and the cell just scored. Stop ends the run after
the cell it is in: the fit holds the cells scored and the best of them, `cancelled` is `true`,
and the rest of `score_mat` is NaN, as when `elefanRsa`'s `progress` returns `false` at that
cell (`fitRsa.browser.test.tsx` checks this against the main thread, bit for bit). R has no way
to stop `ELEFAN`, so nothing in R equals a stopped run (below).

The fit's `scoreMat` is drawn by `surfaceFigure()` (`src/plot/surfaceFigure.ts`; `DESIGN.md`,
Plots): a Plotly `heatmap` over `linfs` and `ks`, a row per `K` (`Matrix` is row-major), viridis
in nine steps from 0 to `RnMax`, `K` on a log axis, the best cell (`best`) marked, NaN cells
blank; with `Linf_fix`, a line of `Rn` over `K`. R's `plot.score = TRUE` draws the same matrix
with `image()` and `terrain.colors` (lines 340-347), and its K-scan on a log axis only for the
default `K_range` (lines 362-384); the app's `K_range` is always on a log scale, so its axis is
too. TypeScript computes only where things go: the cells' edges (half-way to the
neighbour, in log10 for `K`; Plotly would otherwise widen an axis for the best cell's mark and
could not draw a single row on a log axis), the ticks and the hover text. The table
(`SurfacePlot`) lists every score with R's `score_mat` layout, up to 20,000 cells
(`TABLE_CELLS`); above that it points to the CSV. Section 3's "Fitted" draws the best cell's
curves on the data with `lfqFitCurves` at the fit's `par`, as for the other methods.

A cell chosen on the surface (#129: a click, `plotly_click` on the cells' trace, or its score in
the table, by keyboard) draws that cell's curves in place of the best cell's. The store
(`useFitStore`'s `cell`) holds the run and the cell's `[row, column]`; `chosenCellOf()` gives the
shown run's choice, or null for its best cell (nothing chosen, another run's cell, or one that
cannot be drawn: not scored, or a `K` below `MIN_DRAWN_K`, `cellDrawable()`). `cellPar()` gives
the parameters `ELEFAN` scored the cell with (`R/ELEFAN.R`, `sofun`, lines 240-246, called for
each cell in lines 274-330): the grid's `Linf` and `K` (`linfs[j]`, `ks[i]`, not the fit's `K`,
which is the best row's name rounded to 2 decimals), the cell's `t_anchor` (`tAnchorMat`,
R's `ESP_tanch_L`) and the run's `C` and `ts`. `lfqFitCurves` at them, with the run's `MA` and
`addl.sqrt`, is the analysis the workspace draws, and its `fESP` is the `Rn` the legend and
section 3 show: TypeScript only formats it. `surfaceCell.browser.test.tsx` checks, for all 900
cells of `elefan/elefan_vignette_cross`, that this `ESP` is the run's `espMat`, bit for bit, and
that `fESP` is within R's rounding (`round(..., digits = 3)`, line 334) of R's `score_mat`. A
chosen cell is a view: the estimates, the exports, the calls and the run list stay the fit's. The surface's
and K-scan's axes are fixed (`fixedrange`), as the data's plot's: a drag does not zoom, and two
quick clicks (Plotly's double click) do not relayout the surface to its autorange under the
second click. The browser tests click as a user does: they move the pointer to the cell and click
once Plotly's hover is on it, because Plotly's click reports its last hover, which it updates at
most every 50 ms.
`startFit()` (`src/app/fitRunner.ts`) takes the seed typed, or draws one with the package's
`drawSeed()` and writes it into the field, then runs `elefanGa` in the page's `ElefanWorker`
with `{ onProgress, signal, stopSignal }`. Each generation's `GaProgress` is collected, and the
store updated at most once per animation frame. Stop and Escape abort `stopSignal`: the worker
finishes the generation it is in and resolves with the run so far, `stop` `"cancelled"`, which
is the run with `maxiter` set to that generation (`fit.browser.test.tsx` checks this against
the main thread); the app records it as stopped at `iter`. A new run, other data, or leaving
the workspace aborts `signal` instead, which ends the worker and keeps nothing. While a fit
runs, sections 2, 3 and 4 are read-only and the plot draws no curves. When it ends, the run is
added to the session's list (in memory only, cleared when other data is loaded) and section 3
switches to Fitted: `analyse()` calls `lfqFitCurves` with the run's `par` and the `MA` and
`addl.sqrt` it ran with, which `ELEFAN_GA`'s last `lfqFitCurves` used (line 298). The `Rn`
shown is the fit's `RnMax`.

A run's exports (`src/app/exports.ts`) write numbers with every digit (`String(x)`, the shortest
text that reads back as the same double) and an ASCII minus:

| Export | File | Content |
| --- | --- | --- |
| Estimates and settings (CSV) | `parrotfish-<data>-<method>-seed<seed>[-stopped<g>].csv` (`ELEFAN`: no seed, `parrotfish-<data>-ELEFAN[-stopped<k>].csv`) | `name,value` rows: how the fit ended, the estimates, `phiL`, `Rn`, `ncohort`, `agemax`, the generations (`ELEFAN_SA`: the steps and evaluations), the seed, the data file's name and SHA-256, the samples left out, the unit, `MA`, `addl.sqrt`, `seasonalised`, the bounds searched (as the package reports them; `ELEFAN_SA`: `init_par` and the bounds as sent), the GA settings (`ELEFAN_SA`: `SA_time`, `maxit`, `nb.stop.improvement`, `NULL` where not set, and `SA_temp`), the parrotfish version, the TropFishR commit (`reference/TROPFISHR_COMMIT`), GA's version (3.2.5; `ELEFAN_SA`: GenSA's, 1.1.15) and the time of export |
| Settings (JSON) | `...-settings.json` | `format` `"parrotfish settings"`, `version` 1, the method, the data's name and SHA-256, the settings by R's names; "Load settings (JSON)" reads it back into sections 2 and 4 (`readSettingsJson`) |
| Plot (SVG) | `....svg` | The workspace's plot (the plot in view: the data, or `ELEFAN`'s surface), with Plotly's `downloadImage` |
| Score surface (CSV), `ELEFAN` only | `...-score_mat.csv` | `surfaceCsv`: R's `score_mat` as `reference/r/run_reference.R` writes it, a header `K,<colnames>` (`linfNames`) and a row per `K` with its name first (`kNames`, R's 2 decimals), every digit; `NA` for a cell a stopped run did not score. Also the CSV button of the surface's table |

An `ELEFAN` run's CSV has, in place of the seed and the GA's settings: the cells of the grid,
`Linf_fix` (or `NA`), each range as typed (`Linf_range.from`, `.to`, `.length.out`, or
`Linf_range,default`; `K_range.log,TRUE`), `method_t_anchor`, `cross.date`, `cross.midLength`
and `cross.max`. Its settings JSON holds the same by R's names. The surface's toolbar saves the
plot as `...-surface.png` or `.svg` (`...-kscan` for a K-scan).

"Run it in R" (`rCall`) is `library(TropFishR)`, then `data(<example>)` or a `read.csv` of the
file made into `lfq`'s list, the samples left out (`lfq$dates[-c(...)]`,
`lfq$catch[, -c(...), drop = FALSE]`), and `ELEFAN_GA` with `MA`, `seasonalised`, the bounds
searched, `popSize`, `maxiter`, `run` and `seed`, plus `addl.sqrt`, `pmutation`, `pcrossover`
and `elitism` when not TropFishR's defaults. The Python call (`pythonCall`) is the same with
`parrotfish.LfqData.from_csv` and `parrotfish.elefan.fit_ga`. A stopped run's calls and JSON
say `maxiter = g`. Checked for #24: the example's R call, run in the reference image
(`parrotfish-r-ref`), gives R's reference `par` and `Rn_max`, and the Python call (`uv run`,
`maturin develop`) gives the same; with samples 3 and 8 of synLFQ4 left out, default bounds,
`popSize = 40`, `maxiter = 18`, seed 7, the app's estimates, its R call run in the reference
image and its Python call agree to the last bit.

For `ELEFAN_SA` the calls are `ELEFAN_SA(...)` and `parrotfish.elefan.fit_sa(...)` with `MA`,
`seasonalised`, `init_par`, `low_par` and `up_par` of the parameters searched, `SA_time`,
`maxit` when set, and `addl.sqrt`, `nb.stop.improvement` and `SA_temp` when not TropFishR's
defaults; Python's has the seed, R's cannot (its GenSA always uses 100377). R repeats a run only
with that seed and when no time limit ended it (R measures CPU time, the app the clock), so:

- a run that ended before its time limit (by `maxit`, `nb.stop.improvement` or Stop) has
  `SA_time = NULL` in its calls, with a comment, so that R replays it rather than stopping on its
  slower clock;
- a run its time limit ended keeps `SA_time` and says, in the calls and under "Run it in R", that
  another computer stops at another step;
- a run with another seed says that R gives other estimates and that the Python call gives these.

For `ELEFAN` the calls are `ELEFAN(...)` and `parrotfish.elefan.fit_rsa(...)` (`rCallRsa`,
`pythonCallRsa`) with `MA`, the grid as typed (R: `seq(a, b, length.out = n)` and
`exp(seq(log(a), log(b), length.out = n))`; Python: `parrotfish.elefan.grid(a, b, n)` and
`grid(a, b, n, log=True)`, R's values, which numpy's are not), `Linf_fix` for a K-scan,
`method = "cross"` with `cross.date = as.Date("...")` and `cross.midLength`, or `cross.max`, and
`addl.sqrt`, `C` and `ts` when not TropFishR's defaults. A default range is left out:
`ELEFAN(alba, MA = 5)` is the whole call for the defaults. R scores every cell and cannot be
stopped, so a stopped run's R call carries a comment that it gives the whole grid's estimates,
and "Run it in R" says so; its Python call ends with `progress=lambda p: p["cell"] < k`, which
stops at the same cell.

Checked for #108, on alba: five calls as the app writes them (R's example through a bin and with
`optimise`, the vignette's grid at `MA = 7`, a K-scan with `addl.sqrt`, `C`, `ts` and
`cross.max`, and the defaults), run in the reference image and as their Python calls: `Linf`,
`K`, `t_anchor`, `phiL` and `Rn_max` agree to the last digit printed (17 significant), and the
first is R's reference (`elefan/elefan_example_cross`), which the app gives at its tiers. The
Python call of a run stopped after 57 of 200 cells scores 57 cells and is `cancelled`.

Checked for #107: the documented example's call (synLFQ4, `MA = 11`, seasonalised, its start
and bounds, `SA_time = NULL, maxit = 200`), run in the reference image, gives R's reference
`par` and `Rn_max` (`elefansa/sa_synlfq4_example`), which the app gives bit for bit, and the
Python call gives the same; the call for the run stopped after step 5 (`maxit = 6`) gives the
app's stopped estimates to the last digit.

### Tests

`npm test` runs Vitest's two projects (`vite.config.ts`): **unit**, in Node.js
(`tests/*.test.ts`), and **browser**, in Chrome through Playwright (`tests/*.browser.test.tsx`),
headless, at 1440 × 900. Playwright uses the Chrome installed on the machine (`channel:
"chrome"`; GitHub's Ubuntu runners have it), so no browser is downloaded. 269 tests, in about
12 seconds. The browser tests read synLFQ4 with the package from R's copy
(`tests/browser/synLFQ4.ts`, as `loadedData`).

| File | Tests |
| --- | --- |
| `tokens.test.ts` | `tokens.css` has `DESIGN.md`'s 34 tokens, light and dark, the same dark values under `prefers-color-scheme`, and the boards' values (`build_boards.py`'s `TOKENS`); each of `DESIGN.md`'s 29 contrast pairs reaches its minimum in both themes with the CSS's values, and the ratio `DESIGN.md` prints is the one they give, to 2 decimals. This is the contrast check `build_boards.py` makes, moved into the app's tests (#21) so CI runs it; the script still makes its own |
| `csp.test.ts` | `connect-src` is `'self'`; no directive names another origin; scripts are not inline or `eval`ed; `index.html` and `theme-init.js` name no other site |
| `app.test.ts`, `plotTheme.test.ts` | The routes (`#/` and anything unknown is Home, `#/load`, `#/analysis`), the app bar's summary (dates in any order), the theme's storage key in both files; the Plotly theme's colours are the tokens, and a plot's axes merge over the theme's |
| `load.test.ts` | The checks (totals without missing counts, steps compared as printed, dates out of order and repeated, missing counts, empty samples, the smallest sample); leaving samples out and putting them back in the store; the help for each common message and none for the rest; the excerpt's lines and marked cell (lines 1 to 4, the line before and after, CRLF, a quoted cell, the mid-length, no cell for a ragged row, no excerpt without a line). The counts plot's tests are `lfq.test.ts`'s (#91) |
| `load.browser.test.tsx` | A file chosen is read by the package (the store holds `fromCsv(text).toArrays()` and the file's SHA-256, checked against `shasum`) and checked: synLFQ4's summary line, its five checks, the table's 72 rows, 25 dates and totals, and one Plotly bar per non-zero count, with no toolbar, the check's one-line legend and no caption (#91); a file dropped is read; each example has the size and years the page prints, and opens; a bad date, an `n/a` count and a bad cell after a blank line in a CRLF file show the package's message verbatim, the help, the lines (the CRLF file's line 4 marked) and the marked cell, with the focus on the error; "Show the format" opens it; R's `zero_sample` case gives the warning for R's sample, "Leave out" and "Put it back" change `leftOut` and the data in use (which `lfqRestructure` then accepts), and "Continue to analysis" opens the workspace; the workspace without data shows Load; the unit reaches the plot's axis; axe on the check, the warning, the error and the format in light and dark; no sideways scroll at 400px |
| `lfq.test.ts` | The number formats (U+2212, signs, grouping, every digit in exports, `t_anchor` as a day); `MA`'s odd steps; `plot.lfq`'s layout: R's bin edges (one class too), the samples' order and shortest gap, bar lengths and sides, the counts as the load page draws them (left of each date, the longest half the shortest gap, a missing count no bar and left out of the scale), colours, the tooltip, shading only behind the scores' bars, the heatmap's seven steps, the curves' halo; the axis's months against R's `date2yeardec` (every day of `date2yeardec/date2yeardec_2023_2024`, bit for bit); the entered curves read from the fields; the curves' drawing grid (`seq(tAs[ct], max(t.ct) + tincr, by = tincr)`); the table's CSV |
| `workspace.browser.test.tsx` | `analyse()` on synLFQ4: every score and `ASP` at `MA = 11` bit-identical to R's (`restructure/synLFQ4_ma11`), `fESP` at the true parameters bit-identical (`fitcurves/fitcurves_synLFQ4_true_flagged`), its curve points R's (`t` exactly, `Lt` within 1e-12); the rail driven as a user would: `MA` from 5 to 11 and 15 gives R's `ASP`, the entered curves give `Rn 0.453` in the rail, the estimates, the legend and the plot's `aria-label`; an `MA` of 4 shows the core's message at the field; one bar per non-zero score, and hovering one outlines it in the focus colour; Show, Style and Table; axe finds nothing on the workspace with curves, in the bars, heatmap and counts views with the table, in light and dark |
| `fit.test.ts` | TropFishR's default bounds (synLFQ4: `Linf` 45.75 to 137.25) and `elitism` (`max(1, round(popSize * 0.05))`, halves to even: 50 gives 2, 70 gives 4, 10 gives 1); `readFit`: the example's settings as `elefanGa`'s options, a bound left at its default not sent, the board's two errors and their count, each setting's type and range (`run = 0` allowed, `maxiter = 0` not, R's integers for the seed), `C` and `ts` not checked unless seasonalised; `rCall` word for word as the board's for the example, and for a file with samples left out, other settings and a stopped run (`maxiter = g`); `pythonCall` likewise; the CSV's every digit (R's `par.csv` and `result.csv`), seed, file, SHA-256 and versions; the file names; the settings JSON loaded back gives the same options; files that are not settings; how a fit ended |
| `fit.browser.test.tsx` | Section 4 driven as a user would: the `ELEFAN_GA` example (synLFQ4, `MA = 11`, seed 1111) gives R's `Linf`, `K`, `t_anchor`, `C`, `ts`, `phiL`, `Rn_max`, `ncohort`, `agemax`, `iter` and best fitness per generation bit for bit, its mean fitness per generation within `CLOSE` (`elefan_ga/elefan_ga_example`); the estimates, "Fitted" in section 3 and the curves on the plot; "Run again" repeats it. Stop, and Escape, after the third generation: the run kept equals `elefanGa` on the main thread with `maxiter` set to that generation, bit for bit; Keep and Discard. The board's invalid settings: their messages, `aria-invalid`, the count on the button. axe finds nothing folded, with errors, with the results and with a stopped run, in light and dark |
| `fitSa.test.ts` | `ELEFAN_SA`'s defaults (`init_par` `Linf` 50 on alba, outside its bounds and noted; `SA_time` 60; GenSA's seed); `readSa`: the documented example as `elefanSa`'s options, a lower bound equal to the upper rejected (GenSA's check), a start that is not a number, `C` and `ts` only when seasonalised, each setting's type and range, empty as R's `NULL`; `readSettings` follows the method; `rCall` and `pythonCall` word for word for the example (`SA_time = NULL, maxit = 200`), a run ended before its time limit (`SA_time = NULL` and why), one its time limit ended and one with another seed (what R cannot repeat, `repeatNote`), a stopped run as `maxit = k + 1`; the CSV's every digit (R's `runs.csv`), `NULL`s and GenSA's version; the settings JSON loaded back gives the same options; how an SA run ended |
| `fitSa.browser.test.tsx` | Section 4 driven as a user would, `ELEFAN_SA` in the worker: the documented example on synLFQ4 (`elefansa/sa_synlfq4_example`) and TropFishR's defaults on alba with `maxit = 200` (`elefansa/sa_alba_defaults`, the start outside its bounds, noted) give R's `Linf`, `K`, `t_anchor`, `C`, `ts`, `phiL`, `Rn_max`, `ncohort`, `agemax` and every score evaluated, bit for bit (`EXACT`); the progress panel, the estimates, the R call, the run list, "Fitted" in section 3, "Run again". Stop once three steps have run: the run kept (step *k*) equals `elefanSa` on the main thread with `maxit = k + 1`, bit for bit; Keep. GenSA's checks at their fields and the count on the button. axe finds nothing on the settings, with errors, the results and a stopped run, in light and dark |
| `fitRsa.test.ts` | `ELEFAN`'s defaults (`K_range` 0.1 to 10 in 100 steps, `Linf_range` left to R: 1,100 cells on alba; `optimise`); `readRsa`: R's example (`elefan/elefan_example_cross`) as `elefanRsa`'s options with the grid as typed, a `Linf_range` field left empty, a range that runs downwards, each field's check and message, a K-scan's `Linf_fix` and cells, the cross method's bin or `cross.max`, the limit of a million cells; `readSettings` follows the method; `rCall` and `pythonCall` word for word for the example, the defaults (`ELEFAN(alba, MA = 5)`), a K-scan with `cross.max`, `C`, `ts` and `addl.sqrt`, and a stopped run (R's comment, Python's `progress`, `repeatNote`); the file names without a seed; the CSV's every digit (R's `result.csv`) and the grid; `surfaceCsv` against R's `score_mat.csv` (the header word for word, every number) and `NA` for a cell not scored; the settings JSON loaded back gives the same options; how a run ended |
| `surfaceFigure.test.ts` | `ELEFAN`'s figures: the matrix read by row and column, viridis held over each ninth, the log axis's ticks (1, 2 and 5, the range's end, every multiple of a narrow range), the cells' edges (in log for `K`, a single cell, values not in order), the heatmap over those edges from 0 to the best score, the best cell's two marks, a chosen cell's ◇ (two markers on the surface, one on the K-scan, taking no pointer; the cells' trace first), both figures' axes fixed (`fixedrange`), the hover text by the number rules, a gap and "not scored" for NaN, the K-scan's line, log axis and mark |
| `surfaceCell.test.ts` | A cell chosen on the surface (#129): which cells can be drawn (scored, inside the grid, `K` at least `MIN_DRAWN_K`), the shown run's choice (null for nothing chosen, the best cell, another run's cell, a cell not scored, a run with no surface), `cellPar` (the grid's `Linf` and `K`, the cell's `t_anchor`, the run's `C` and `ts`), and the store: a choice and one step back to the best cell, the run untouched, a choice kept with its run while another is shown, a new run on its best cell, gone with a discarded run or other data |
| `fitRsa.browser.test.tsx` | Section 4 driven as a user would, `ELEFAN` in the worker, on alba at `MA = 5`: R's example through a bin (`elefan/elefan_example_cross`) and with `optimise` (`elefan/elefan_example_optimise`) give R's `score_mat` (200 cells each, `CLOSE`), its row and column names, `Linf`, `K`, `ncohort` and `agemax` (`EXACT`), and `t_anchor`, `phiL` and `Rn_max` (`CLOSE`); the surface with its title, legend, caption and `aria-label`, the estimates, the R call, the run list, the table of every score with the best marked, "Data and curves" with the best cell's curves and back, "Run again" (the same scores). A K-scan (`Linf_fix = 10`, 50 values of `K`) equals `elefanRsa` on the main thread, bit for bit, and draws a line. Stop once 50 of 80,000 cells are scored: the run kept (after cell *k*, *k* cells scored) equals `elefanRsa` on the main thread stopped by `progress` at cell *k*, bit for bit; Keep. The checks at their fields and the count on the button, `cross.max` in place of the bin, the limit of a million cells. axe finds nothing on the settings, with errors, the surface, its table, the data with curves, a K-scan, a running and a stopped run, in light and dark |
| `surfaceCell.browser.test.tsx` | A cell's curves (#129) on R's vignette surface (`elefan/elefan_vignette_cross`, alba, `MA = 7`, 30 × 30 cells, through a bin): for every cell, `lfqFitCurves` at `cellPar` gives the run's `espMat` bit for bit and an `Rn` within R's rounding of R's `score_mat`; a click on a cell marks it, says its parameters and `Rn` in the legend, the `aria-label`, section 3 and the data's legend, while the estimates, the run and the R call stay R's; "Back to the best cell", a click on the best cell, and None in section 3 go back; a double click chooses the cell and keeps the axes (no autorange relayout); by keyboard, the table's one Tab stop, the arrow keys, Home and End (stepping over the edges) and Enter or Space; a K-scan's point; axe finds nothing on the surface, its table, the data and a K-scan with a cell chosen, in light and dark |
| `landing.test.ts` | Home's screenshots (#180): each of the six is there in light and dark, a WebP file of exactly twice the size `shots.json` gives the page, under 300 kB |
| `landing.browser.test.tsx` | Home (#180): an empty or unknown hash shows it, with the privacy line; each demo's card has the example's size and three things to try, and opens the workspace with the package's reading of the example (`fromCsv(text).toArrays()`); the page's one primary button opens synLFQ4; the logo leads Home with the data kept, "Load your own data" then opens the load page on its drop zone, and Load reached from the workspace checks the data in use; the six screenshots are the theme's files (and the other theme's after the toggle), of this origin, with `alt`, `width` and `height`, lazy below the first, and the first one decodes to its stated shape; the page links to the repository only and requests nothing from another origin; axe finds nothing in light and dark; no sideways scroll at 900 and 400px |
| `shell.browser.test.tsx` | axe (WCAG 2.1 A and AA, and best practice, with colour contrast) finds nothing on Home, Load, the workspace without data (which shows Load) and the workspace with synLFQ4, in light and dark; the page and the app bar take each theme's colours; the privacy line on every page; the toggle switches the theme and stores it; the workspace's columns are 304px, the rest and 320px, the app bar 48px; at 900 and 400px wide they stack, with the app bar's whole line and no sideways scroll |
| `wasm.browser.test.ts` | The package on the main thread: `LfqData.fromCsv` and `lfqRestructure` of synLFQ4 with `MA = 11`, every score and `ASP` bit-identical to R's (`restructure/synLFQ4_ma11`). The worker: `elefanGa` on alba with TropFishR's defaults and seed 1 gives R's `Linf`, `K` and `t_anchor` bit for bit, R's `phiL` within `CLOSE`, R's 57 generations, and a progress message for each (`elefan_ga/elefan_ga_defaults_alba`); a fit stopped with `stopSignal` at its third generation keeps its result (`stop` `"cancelled"`). No resource was requested from another origin |
| `plot.browser.test.tsx` | The partial bundle draws a heatmap, bars and a line, in the light theme's colours and, after the toggle, the dark theme's; React's strict mode, which mounts it twice, does not purge it |
| `help.browser.test.tsx` | Help (#85): axe finds nothing on it over Home, Load, the check and the workspace, in light and dark; it opens and closes with the keyboard (the focus kept, then given back), its × and a click beside it; it links to nothing and requests nothing; its steps have the rail's numbers and titles; it fits a 400px screen. `fit.browser.test.tsx` checks that Escape closes it and leaves a running fit alone |
| `docs.test.ts` | Static documentation (#182): 11 unique slugs, titles and descriptions; valid HTML head, canonical URL, Open Graph, CSP meta and JSON-LD (`FAQPage` on `faq`); `sections` synced with article `<h2>` IDs, valid heading order, unique IDs; every relative anchor and hash resolves; no external subresources or executable inline scripts; `docs-ui.js` uses `THEME_STORAGE_KEY` and names no other origin; `sitemap.xml` and `robots.txt` list Home and every docs page |
| `docs.browser.test.tsx` | Static documentation in Chrome (#182): axe finds nothing on all 11 pages in light and dark; no sideways scroll at 900 and 400px on wide-table and diagram pages; `docs-ui.js` theme toggle, mobile nav toggle, Escape focus return and copy button |

The browser tests run the dev server's modules, not the build, so the policy is not in force
there; `csp.test.ts` checks the policy itself.

## catchCurve

`catch_curve(mid_lengths, Catch, &CatchCurveGrowth, &CatchCurveOptions)` ports `catchCurve(param,
catch_columns, cumulative, calc_ogive, reg_int, reg_num, auto, binSize)` (`R/catchCurve.R`,
lines 232-694 at the pinned commit, and its internal `rebinCatch`, lines 700-721) for
length-frequency data: total mortality Z from the length-converted catch curve (Pauly 1983,
1984) or its cumulative form (Jones and van Zalinge 1981), and the selection ogive.
`catch_curve_age(AgeClasses, Catch, &CatchCurveOptions)` ports the same function for age
composition data (`param$age`; see "Age composition data" below). `boot` is `catch_curve_boot`
("catchCurve with boot" below). Not ported: choosing the points on a plot (`identify()`) and
the plot.

| R | Rust | Meaning |
| --- | --- | --- |
| `param$midLengths` | `mid_lengths` | The length classes |
| `param$age` | `AgeClasses::Numeric(&[f64])`, `AgeClasses::Labels(&[&str])` (`catch_curve_age`) | The ages, numeric or as text (`"7+"`) |
| `param$catch` | `Catch::Vector(&[f64])`, `Catch::Matrix(ArrayView2)`, `Catch::Frame(ArrayView2)` | A catch per class, or a matrix (or data frame) with a column per sample |
| `param$par$Linf`, `K`, `t0`, `C`, `ts` (or the same in `param`) | `CatchCurveGrowth` (`new(linf, k)`: `t0`, `C`, `ts` 0, R's defaults) | Growth; `D` is 1 and `t_anchor` unused, as R passes only these to `VBGF` |
| `param$M` (a single value) | `CatchCurveOptions::m` | Natural mortality, for `FM = Z - M` |
| `catch_columns` | `CatchCurveOptions::catch_columns` (`Option<Vec<usize>>`, 0-based) | The columns to use; several are summed |
| `cumulative`, `calc_ogive` | `CatchCurveOptions::cumulative`, `calc_ogive` | |
| `reg_int` and `reg_num` | `RegressionPoints::Lines(Vec<(usize, usize)>)`, 0-based | First and last point of each line; `reg_num` is the number of pairs |
| `auto = TRUE` | `RegressionPoints::Auto` | One line, chosen as R chooses it (also `CatchCurveOptions::default()`) |
| `binSize` | `CatchCurveOptions::bin_size` (`Option<f64>`; `None` or NaN is R's `NA`) | Re-bin the classes first |
| the result's `midLengths` and `catch`, with `binSize` | `CatchCurve::rebinned`: `Rebinned { mid_lengths, catch, vector }` | The re-binned classes (the catch as a matrix; `vector` says R's was a vector) |
| `t_midL` or `ln_Linf_L`; `lnC_dt` or `lnC` (ages: `tplusdt_2` or `classes.num`; `lnC_dt` or `lnC`) | `CatchCurve::x`, `y` | The points |
| `reg_int`, `linear_mod`, `Z`, `se`, `confidenceInt`, `FM` | `CatchCurve::lines`: `RegressionLine { points, fit, intercept, slope, se_slope, z, se, conf_int, fm }` | One per line |
| `intercept`, `linear_mod_sel`, `Sobs`, `ln_1_S_1`, `Sest`, `t50`, `t75`, `t95`, `L50`, `L75`, `L95` | `CatchCurve::ogive`: `SelectionOgive` (`l50`, `l75`, `l95`: `Option<f64>`, `None` for age data) | With `calc_ogive` |
| the warning "The selection ogive could not be estimated: ..." | `SelectionOgive::warning()` (`OGIVE_NOT_ESTIMATED`) | Fewer than two classes for the ogive's regression |

The steps, with their lines in `catchCurve.R`:

0. Lines 262-269 and 700-721, `binSize` (`rebin_catch`): R stops if `binSize` is below
   `midLengths[2] - midLengths[1]`; the breaks are `seq(0, max(midLengths) + binSize, by =
   binSize)` (`lfq::rebin_breaks`, shared with `lfqModify`); each mid-length goes to class
   `findInterval(midLengths, breaks)`; `rowsum()` sums the catch rows of each class; the sums go
   into a zero matrix of one row per break (`new[as.integer(rownames(agg)), ] <- agg`); the
   mid-lengths are `breaks + binSize/2`; and the classes from the first to the last whose
   `rowSums(na.rm = TRUE)` is not 0 are kept (all of them when none is). A vector stays a
   vector, a matrix a matrix. Everything below runs on the re-binned classes.
1. Lines 272-275: the classes, `as.numeric(as.character(midLengths))` after dropping what
   follows a `+` (`rformat::as_character`, `rformat::as_numeric`): 15 significant digits, and
   NA for a mid-length R writes as `1e+05`.
2. Lines 277-286: `catch_columns` needs a catch matrix, and columns within it.
3. Lines 288-317: the catch vector: the column, or the columns' `rowSums(na.rm = TRUE)` in the
   order given (`rnum::sum` of the non-missing values); for `cumulative`,
   `rev(cumsum(rev(catch)))` (`rnum::cumsum`). A matrix without `catch_columns` is R's
   "constant parameter system", which stops for length data (lines 288-294, 321-323).
4. Lines 338-341: the catch and the classes must have the same length.
5. Lines 343-368: `Linf`, `K`, `t0`, `L50`, `L75` and `L95` start as `NULL`; for length data
   `Linf` and `K` must be given.
6. Lines 371-393: `interval = midLengths[2] - midLengths[1]`, the lower lengths `midLengths -
   interval/2`, their ages `t_L1` (`age_at_length`), `dt` between consecutive lower lengths (the
   last NA), `ln(Linf - L)` of the lower lengths, and the ages of the mid-lengths `t_midL`.
7. Lines 397-401: `lnC = log(catch)`, `lnC_dt = log(catch/dt)` with every non-finite value NA.
   The points are (`t_midL`, `lnC_dt`), or for `cumulative` (`ln_Linf_L`, `lnC`).
8. Lines 526-543 and 726-735: the lines' points: `reg_int` checked by `checkRegInt` (whole
   numbers from 1 to the number of points, not equal) and sorted; or for `auto`, `c(which(y ==
   max(y, na.rm = TRUE)) + 1, which(x == max(x[which(y > 0.2)], na.rm = TRUE)))`.
9. Lines 552-589, per line: `lm(yvar ~ xvar)` on rows `cutter[1]:cutter[2]` (`rstats::lm_line`),
   `Z = abs(coefficients[2])`, `se = abs(coefficients[4])`, the confidence interval `Z -/+
   abs(se) * qt(0.975, df.residual)` (`rstats::qt`), then for `cumulative` `Z` and `se` times
   `K`.
10. Lines 612-614: `FM = Z - M` per line when the data has one `M`.
11. Lines 620-689, `calc_ogive`: R stops for the cumulative catch curve; else it takes the
    points before the first point of the lines holding the smallest point, `Sobs = catch/(dt *
    exp(intercept - Z * t))`, warns when fewer than two of them have a finite `log(1/Sobs -
    1)` and age (`SelectionOgive::warning`), sets every value of `log(1/Sobs - 1)` that is not
    finite to NA, regresses it on `t` (`T1`, `T2`), and computes `Sest`, `t50`, `t75`, `t95`
    and, for length data, `L50`, `L75`, `L95 = Linf * (1 - exp(-K * (t - t0)))`. With fewer
    than two points the regression has no slope and the selection parameters are NaN (R's NA;
    `catchcurve_ogive_not_estimated`); with none, `lm()` stops.

### R behaviour reproduced on purpose

1. **The summary's coefficients are read by position** (lines 566-568): `coefficients[2]` and
   `[4]` are the slope and its standard error for a line, but when the slope cannot be
   estimated (one point, or every age alike), the matrix has one row and they are the
   intercept's standard error and p-value. `LineFit::summary_coefficient` indexes as R does;
   `Z` is then NaN or that standard error (`catchcurve_auto_descending`,
   `catchcurve_goatfish_cumulative_auto`, `catchcurve_ogive_first_point`).
2. **The cumulative catch curve scales `Z` and `se` by `K`, not the confidence interval**
   (lines 574-581), which stays in the units of the slope (`catchcurve_goatfish_cumulative`,
   `catchcurve_test_cumulative`).
3. **`lnC_dt` drops every non-finite value, `lnC` none** (line 401): a class without catch is a
   missing point of the catch curve, but in the cumulative one `log(0) = -Inf` reaches `lm()`,
   which stops ("NA/NaN/Inf in 'y'"; `catchcurve_lm_infinite_y`), as does a lower length at
   `Linf` ("NA/NaN/Inf in 'x'"; `catchcurve_lm_infinite_x`). Missing points are left out by
   `lm()`'s `na.omit`; a line with none left stops it ("0 (non-NA) cases";
   `catchcurve_lm_no_cases`).
4. **Ages from the VBGF's inverse**: lengths at or above `Linf` give `Inf` or NaN ages and so
   missing points (`catchcurve_goatfish_auto`, `catchcurve_test_seasonal_auto`); a single
   length class has no interval, so `VBGF` gets NA lengths and stops
   (`catchcurve_one_class`); seasonal growth takes the lookup table
   (`catchcurve_seasonal_ogive`, `catchcurve_vignette`).
5. **`auto` takes R's two `which()`s as they come**: every highest point (plus 1) and every
   point with the largest age above 0.2, the first two of which are the line, from the first to
   the second even when that goes downwards (`catchcurve_auto_descending`: points 11 to 10),
   and one past the last point, which the data frame gives as a missing row. Ties make more
   than two (`catchcurve_auto_tie`). Fewer than two make `cutter[1]:cutter[2]` stop ("NA/NaN
   argument"; `catchcurve_auto_no_points`).
6. **`reg_int` is checked for every line before any regression** (`checkRegInt`,
   `catchcurve_test_two_lines_bad`) and sorted, so either order gives the same line
   (`catchcurve_test_reversed`).
7. **The selection ogive's lines are chosen by `grep()`** (lines 624-627): `mini`, the smallest
   point of all lines (counted from 1), is matched as text against each line's points, so 3
   also selects a line from 13 (`catchcurve_two_lines_ogive_grep`). The intercepts and `Z` of
   the selected lines are recycled with the ages, as R recycles vectors; more lines than
   points make `lm()` stop ("variable lengths differ").
8. **`1:(cutter[1] - 1)` is `c(1, 0)` when the line starts at the first point**, so the ogive
   gets the first point alone (`catchcurve_ogive_first_point`), and a one-point regression with
   NaN estimates.
9. **Only `+Inf` becomes NA in the ages** (line 646), while every value of `ln_1_S_1` that is not
   finite does (lines 645 and 652): `Sobs` above 1 gives NaN and `Sobs` of exactly 1 gives
   `-Inf`, which `lm()` leaves out (`catchcurve_vignette`, `catchcurve_age_ogive_sobs_one`), and
   `lm()` stops when nothing is left (`catchcurve_ogive_no_cases`). Up to TropFishR 15cf896 only
   `+Inf` became NA, and `-Inf` stopped `lm()` ("NA/NaN/Inf in 'y'").
10. **`intercept` in the result is the last line's** (the loop variable, line 675), not the
    selected line's (`catchcurve_two_lines_ogive`).
11. **`exp()` of one value is C's, of several R's** (`Sobs`, `Sest`), as in the VBGF
    (reproduced behaviours 6 and 7).
12. **`calc_ogive` with `cumulative` is checked after the regressions** (line 620): R stops
    only once the lines are fitted, so an error of `lm()` comes first
    (`catchcurve_ogive_cumulative`).
13. **`binSize` re-bins with `rebinCatch`, not with `lfqModify`'s code.** TropFishR's comment
    says it re-bins "as lfqModify with bin_size", and its test checks that on synLFQ7
    (`catchcurve_binsize_test`), but the two agree only on the breaks and the width check
    (lines 701-703 and `lfqModify.R` 183-186, which Rust shares as `lfq::rebin_breaks`). The
    rest differs, and Rust follows `rebinCatch` step by step:

    | | `rebinCatch` (`catchCurve`) | `lfqModify(bin_size = )` |
    | --- | --- | --- |
    | Class of a mid-length | `findInterval()`: any order (`catchcurve_binsize_unsorted`) | counts per class with `which()`, then `rep(bin.breaks, counts)` against the counts in their order: only right for increasing mid-lengths |
    | Summing | `rowsum()`: in double, row by row (`catchcurve_binsize_fractional`: 2 of 10 sums differ from `sum()`'s) | `aggregate(..., sum)`: in long double |
    | Classes told apart | by number | by `as.character()` of the break (15 significant digits), merged back by exact value |
    | A missing catch | its class is missing (`na.rm = FALSE`; `catchcurve_binsize_na_catch`) | 0 |
    | Empty classes at the ends | `rowSums(na.rm = TRUE) != 0`, so catches that cancel out make an empty class | `rowSums(na.rm = TRUE) == 0` (Rust: every count 0, as counts are not negative) |
    | A negative mid-length | class 0, which `new[0, ]` drops: R stops ("number of items to replace is not a multiple of replacement length"; `catchcurve_binsize_negative`), unless every mid-length is negative, when nothing is assigned and one empty class is left | `aggregate()` stops ("arguments must have same length") |
    | A catch of another length | `rowsum()` stops ("incorrect length for 'group'"; `catchcurve_binsize_length_mismatch`) | not possible (`LfqData`) |

    So `bin_size` in `lfqModify` and `binSize` in `catchCurve` give the same classes and sums
    only for increasing mid-lengths with no missing catch and sums exact in double, which
    synLFQ7's whole numbers are.
14. **Re-binning starts the classes at 0**, as in `lfqModify` (its reproduced behaviour 6):
    `binSize = 2` moves synLFQ7's classes 8, 10, ... to 9, 11, ... (`catchcurve_binsize2_vector`),
    and `seq()`'s breaks are compared exactly with the mid-lengths, so with `binSize = 0.3` the
    break `3 * 0.3 = 0.8999999999999999` is below the mid-length 0.9, and the mid-length
    `0.1 + 2 * 0.1 = 0.30000000000000004` above the break 0.3 (`catchcurve_binsize_fuzz`).

### Age composition data

`catch_curve_age` follows the same lines of `catchCurve.R` for `param$age`, with these steps in
place of 0 and 3 to 7:

1. Lines 262-265: `binSize` stops ("binSize requires length-frequency data (midLengths).").
2. Lines 272-275: the ages, as for mid-lengths: `as.character()` (numeric ages, to 15
   significant digits) or the text as given, cut at the first `+`, then `as.numeric()`:
   `"7+"` is 7, `" 1"` is 1, `"+6"` (`""` and `"6"`) is NA.
3. Lines 277-318: `catch_columns` as for length data. A catch matrix (or data frame) without
   `catch_columns` is the catch curve with constant parameter system (`constant_dt`).
4. Lines 322-341: for the constant parameter system the catch is the cohort on the diagonal,
   `diag(as.matrix(catch))` (row `i`, column `i`; `min(rows, columns)` values), followed by NA
   up to the number of ages; `rep()` stops for a cohort longer than the ages ("invalid 'times'
   argument"). Else the catch and the ages must have the same length.
5. Lines 423-431: `dt` is the step to the next age (the last NA), or for the constant parameter
   system the first step for every age.
6. Lines 435-470: the points are (`t + dt/2`, `log(catch/dt)`); for `cumulative` (`t`,
   `log(catch)`) of `rev(cumsum(rev(catch)))`; for the constant parameter system (`t`,
   `log(catch)`) of the cohort.

Then the regression lines and `FM` as for length data (steps 8-10), without `K`, and the
selection ogive (step 11) without `L50`, `L75` and `L95`. The cases are `catchcurve_age_*`: the
documented examples (`whiting` with `catch_columns = 1` and without, `synCAA2` with `cumulative
= TRUE`, each with `auto = TRUE` for `identify()`), the same with `reg_int`, summed columns, the
cumulative constant parameter system of a data frame and of a matrix, age labels, the selection
ogive (of a catch column, of the constant parameter system, with one point, with `Sobs` of
exactly 1), and every `stop()`.

#### R behaviour reproduced on purpose (age data)

1. **No `is.finite()` for ages**: `lnC_dt` keeps `-Inf` for an age without catch (the length
   path makes it NA, reproduced behaviour 3), so `lm()` stops ("NA/NaN/Inf in 'y'";
   `catchcurve_age_zero_catch`, and `catchcurve_age_cumulative_zero` for the cumulative catch).
2. **Z is not multiplied by `K`** in the cumulative catch curve of ages (line 578 tests
   `midLengths`); its x is the age, not `t + dt/2` (`catchcurve_age_synCAA2_cumulative_auto`).
3. **The cumulative constant parameter system depends on how the catch is held** (line 309,
   `rev(cumsum(rev(res$catch)))` of a matrix or data frame). `rev()` of a data frame reverses
   its columns, `cumsum()` runs down each column (`Math.data.frame`), and `rev()` puts the
   columns back, so the cohort is the diagonal of the column sums from the youngest age down
   (`catchcurve_age_whiting_constant_cumulative`). `rev()` of a matrix is its values, column by
   column, reversed: the catch becomes one vector, `as.matrix()` one column, and `diag()` its
   first value, the sum of the whole matrix; the other ages are NA, so the line has one point
   and Z is NaN (`catchcurve_age_matrix_constant_cumulative`). `Catch::Frame` and
   `Catch::Matrix` tell the two apart; they behave alike everywhere else (also for length
   data).
4. **The constant parameter system pads a short cohort with NA** and takes no length check
   (lines 326-335): a catch matrix with fewer rows than ages gives missing points
   (`catchcurve_age_cohort_shorter`); `whiting`'s 8 ages and 7 years give 7 points and an NA
   (`catchcurve_age_whiting_constant_auto`).
5. **The selection ogive of age data has no lengths** (lines 343-349, 667-672 and 683-685): `Linf` and
   `K` are `NULL`, so the result has `t50`, `t75` and `t95` but no `L50`, `L75` or `L95`
   (`catchcurve_age_ogive`, and `catchcurve_age_ogive_constant` for the `catch.cohort` branch,
   which takes the same `catch[1:(cutter[1]-1)]` as the other; `catchcurve_age_ogive_not_estimated`
   for the warning). Up to TropFishR 15cf896 R stopped there ("object 'Linf' not found", or
   took a `Linf` from the user's workspace); tokami/TropFishR#55 (`c500ce8`) fixed it.
6. **A single age has no `dt`**: every point is NA, and `auto` stops ("NA/NaN argument";
   `catchcurve_age_single`).

### Parity

Measured on the 85 cases (4977 values: the re-binned classes and catch, points, lines, ogive),
all within `CLOSE`: every value bit-identical on x86_64 Linux (glibc 2.36, `rust:1.97.1-bookworm`
in Docker, measured 2026-12-15 at TropFishR f64e2c1), the confidence intervals included since
`pt` is R's (#48); on aarch64 macOS and wasm32 too since #103 (measured 2026-12-15). Before
#68, 4962 on aarch64 macOS, when the VBGF's ages took Apple's `exp` and `sin`; before #103, 4966:
9 points of the cumulative catch curve (`catchcurve_goatfish_cumulative` and `_auto`,
`catch_curve`'s own `log` and `exp`, Apple's) and 2 confidence intervals through `qt` in
`catchcurve_age_labels`, whose one residual degree of freedom takes `tanpi` (Apple's `tan`)
were within 1.8e-15.

## catchCurve with boot

`catch_curve_boot(lfq, boot, &CatchCurveBootOptions)` ports `catchCurve(param, boot = boot, ...)`
(`R/catchCurve.R`, lines 250-258, which hand over to `catchCurve_boot`, `R/catchCurve_boot.R`,
lines 60-183) with `ccAutoRegInt` (lines 11-57, `cc_auto_reg_int`) and the helpers of
`R/lfqBoot_internal.R`: `bootLfq` (lines 198-247), `bootGrowthPar` (251-259), `bootUniSummary`
(264-284) and `bootAddPars` (291-313), at the pinned commit. For each resample of a bootstrapped
growth analysis, it makes the resampled data again from the resample's seed and fits the
length-converted catch curve (`catch_curve`) with the resample's growth parameters.

| R | Rust | Meaning |
| --- | --- | --- |
| `param` | `lfq` (`LfqData`) | The data the growth parameters were bootstrapped from |
| `boot$seed`, `bootRaw$Linf`, `K`, `C`, `ts` | `BootResample` (`seed`, `linf`, `k`, `c`, `ts`); `BootResample::from_elefan_ga_boot` | `C` and `ts` only when `bootRaw` has both (else 0, `catchCurve`'s default) |
| `cumulative`, `calc_ogive`, `robustReg`, `yearCombine`, `CI` | `cumulative`, `calc_ogive`, `robust_reg`, `year_combine`, `ci` | `FALSE`, `FALSE`, `FALSE`, `FALSE`, 95 |
| `reg_int` | `reg_int: Option<(usize, usize)>` | 0-based; `None` (R's `NULL`) chooses per resample |
| `agerange` | `agerange: Option<[f64; 2]>` | |
| `natMort` (a column name of `bootRaw`) | `nat_mort: Option<Vec<f64>>` | The values, one per resample |
| `yearSel` | `year_sel: Vec<i32>` | Empty is R's `NA` |
| `binSize` | `bin_size: Option<f64>` | |
| `bootRaw$Z`, `FM`, `L50`, `L75` | `CatchCurveResample::z`, `fm`, `l50`, `l75` | NaN for R's NA |
| `misc$intsCC`, `knifeEdge`, `datcc` | `intercept`, `knife_edge`, `points` | |
| `skip` (internal) | `skip: Option<SkipReason>` | R's text: `SkipReason::r_name` |
| `ri` (internal) | `reg_int` | The points of the regression |
| `maxDen`, `median`, `CI` of Z, FM, `L50`, `L75` | `CatchCurveBoot::z`, `fm`, `l50`, `l75` (`BootUniSummary`: `max_den`, `median`, `ci`) | See "bootUniSummary" |
| `misc$regint` | `CatchCurveBoot::regint` | |
| `misc$binSize`, `yearSel`, `yearCombine`, `cumulative` | none | The caller's options |

For each resample `x` (lines 81-152):

1. `bootLfq`: `set.seed(boot$seed[x])`; `lfqResample(lfq)` (`lfq_resample`); the samples of the
   years in `yearSel` (after resampling every sample, so the draws are the fit's); then
   `lfqModify(vectorise_catch = TRUE, bin_size = binSize)`: re-binning (`lfq_modify` with
   `bin_size`), the stop when the re-binned catch has dropped to a vector, and the sums per
   year (`lfq_modify` with `Aggregate::Year`); one year as it is, several summed with
   `rowSums()` (`rnum::sum`) with `yearCombine`, else a stop. `lfq_modify` has no
   `vectorise_catch`: `boot_lfq` does its check.
2. `catchCurve(lfqx, cumulative, auto = TRUE)` with `Linf`, `K`, `t0 = 0` (and `C`, `ts`), for
   its points only; a stop skips the resample ("catch curve failed").
3. `reg_int`, or `ccAutoRegInt(x, y, agerange, robustReg)`: of the points with a finite x and y
   (at least 3), with `robustReg` first the last point dropped when the slope (`coef(lm)`)
   through the last three points above 0.2 is less than 0.8 of the slope from the point after
   the highest; then from the point after the highest to the one with the largest x after it
   with y above 0.5 (or the largest x), cut to the points nearest `agerange`; NA ("no
   descending limb found") unless the line has at least 3 points.
4. `catchCurve(lfqx, cumulative, calc_ogive, reg_int = ri)`, run again without the ogive if it
   stops with it; a stop skips the resample ("regression failed").
5. `coef(cc$linear_mod)[2]` missing or positive skips the resample ("positive slope"). Else Z,
   the intercept, the finite points of `ri[1]:ri[2]`, and with `calc_ogive` `cc$L50` and
   `cc$L75`; when the ogive has no finite `L50` and fewer than two classes before `ri[1]` have
   catch, both are the lower limit of class `ri[1]` (knife-edge); else they stay NA
   (`no_ogive`).

Then `FM <- Z - M`, `regint`, the range of every resample's points' x, and `bootUniSummary` of
each new column (`boot::boot_uni_summary`, see "bootUniSummary"): of its finite values, the mode
of `ks::kde()` (`maxDen`), `median()`, and `quantile()` (type 7, `rstats::quantile`) at `(100 -
CI)/2/100` and `1 - (100 - CI)/2/100`. Each resample depends only on the data, the options and
its seed.

### R behaviour reproduced on purpose

1. **The cumulative catch curve never gives an estimate**: `ln(Linf - L)` falls as the catch
   does, so `ccAutoRegInt` finds no point with a larger x after the highest, and the line is
   too short (`ccboot_alba_cumulative`); with `reg_int`, the slope is positive, and every
   resample is skipped as "positive slope" (`ccboot_alba_cumulative_reg_int`), though Z would
   be `slope * K`.
2. **The first catch curve only finds the points**: it runs with `auto = TRUE`, whose own line
   can stop R (fewer than two points above 0.2, `lm` on no case) and skip a resample that
   `ccAutoRegInt` would have given a line (`ccboot_skips`: a missing `Linf`).
3. **`reg_int` is the same for every resample** and is checked only by `catchCurve`
   (`checkRegInt`): on a resample with fewer points, or with no catch there, the regression
   stops and the resample is skipped (`ccboot_skips_reg_int`). `ri[1]` is the user's first
   number, also when larger than the second, for knife-edge selection; `datcc` then runs
   backwards.
4. **The selection ogive is dropped where it stops**: `catchCurve` runs again without it, `cc$L50`
   is `NULL`, and knife-edge selection or `no_ogive` follows (`ccboot_no_ogive`: `Sobs` above 1
   below the line, so `ln(1/Sobs - 1)` is NaN everywhere and `lm` stops). Knife-edge selection
   counts the classes with catch before `ri[1]` in the resample's catch, re-binned and summed
   (`ccboot_alba_knife_edge`, `ccboot_knife_edge_auto`).
5. **`cc$L50` is NA where the ogive has too few points, `NULL` where it stopped**: an ogive
   with one point gives NA selection parameters (`catchCurve` warns, inside
   `suppressWarnings()`), and the catch curve run again without the ogive has no `L50`; both
   lead to knife-edge selection or `no_ogive`. Up to TropFishR 15cf896, `catchCurve` renamed
   every element of its result equal to `L50`, `L75` or `L95` to 15 significant digits, so
   `cc$L50` was also `NULL` when `L75` or `L95` equalled it, and `L75[x] <- cc$L75` stopped R
   when `L75` equalled `L95` but not `L50`; `catch_curve_boot` reproduced both until the pin
   moved to f64e2c1 (#81).
6. **`bootUniSummary` drops infinite values too** (`is.finite`), where `bootSummary` keeps them.
7. **`binSize` with one sample stops** (`ccboot_one_sample_bin`): `lfqModify` re-bins into a
   one-column matrix, `catch[lowRow:upRow, ]` drops it to a vector, and `vectorise_catch`
   requires a matrix. Without `binSize` one sample is summed as a matrix (`ccboot_one_sample`).
8. **FM is `Z - M` for every resample**, NA where Z is; R warns for each FM at most 0
   (`ccboot_alba_natmort`).
9. **`yearSel` matches years as text** (`format(dates, "%Y") %in% as.character(yearSel)`): Rust
   compares the year as a number, the same for years 1000 to 9999 (see "Years before 1000 and
   after 9999").

### Parity

21 cases (`reference/cases/catchcurve_boot.csv`): `alba` with the first resamples of
`alba_boot` (TropFishR's data set, as `test-bootstrap-assessment.R`) or all 200
(`ccboot_alba_robust`, where `robustReg` drops a point in 22), `agerange`, `natMort`,
`CI = 90`, `reg_int`, the cumulative catch curve, `yearSel`, `yearCombine`, `binSize`, seasonal
growth, a boot made by hand that reaches every skip reason, the four stops, and one-sample
data with a failed ogive and with knife-edge selection. R's runner reads `ccAutoRegInt`'s
result and `catchCurve_boot`'s `skip` by `trace()`. Every regression interval, skip reason and
knife-edge flag is identical. Every value, `maxDen` of the 42 summaries included, is
bit-identical on x86_64 Linux (glibc 2.36, `rust:1.97.1-bookworm` in Docker, as CI), on
aarch64 macOS and on wasm32 (measured 2026-12-15; on aarch64 macOS 6258 before #68, when the
ages took Apple's `exp`, `sin` and `log`, and 6290 before #103, when `catchCurve`'s own `log` and
`exp` were Apple's; on wasm32 6040 before #103). `maxDen` is `EXACT`, but it moves with the last
bits of its values (see "bootUniSummary", reproduced behaviour 1), so where a column of Rust's
resamples is not R's to the bit, the test compares `bootUniSummary` of R's column with R's
`maxDen` instead, and the summary line names those columns. No column needs it now on any
platform tested (on aarch64 macOS 8 of the 42 summaries before #68, and 1 before #103, `L75` of
`ccboot_alba_year`). The family adds 0.25 s to the parity test (debug build, aarch64 macOS).

## Z_BevertonHolt

`z_beverton_holt(mid_lengths, Catch, linf, k, lprime, catch_columns)` ports
`Z_BevertonHolt(param, catch_columns = NA, Lprime_tprime)` (`R/Z_BevertonHolt.R`, lines 52-105
at the pinned commit) for length-frequency data: total mortality from the mean length of the
fish at and above `L'` (Beverton and Holt 1956). `z_beverton_holt_age(AgeClasses, Catch, tprime,
catch_columns)` ports its age-based branch (lines 107-140), from the mean age.

| R | Rust | Meaning |
| --- | --- | --- |
| `param$midLengths` | `mid_lengths` | The length classes; R takes the length branch whenever the list has them |
| `param$age`, else `param$midAge` | `AgeClasses::Numeric(&[f64])`, `AgeClasses::Labels(&[&str])` (`z_beverton_holt_age`) | The ages (R takes `age` when the list has both) |
| `param$catch` | `Catch::Vector`, `Catch::Matrix`, `Catch::Frame` (as `catchCurve`) | |
| `param$Linf`, `param$K` | `linf`, `k` | Growth (from the list itself, not `param$par`); NaN gives a NaN Z |
| `catch_columns` | `catch_columns: Option<&[usize]>` (0-based; `None` is R's `NA`) | The column of a catch matrix, or several summed |
| `Lprime_tprime` | `lprime`, `tprime` | The length (age) from which the fish are fully exploited |
| `Lmean`, `Lprime`, `Z` (`tmean`, `tprime`, `Z`) | `ZBevertonHolt { mean, prime, z }` | What R adds to `param` |

The steps, with their lines in `Z_BevertonHolt.R`:

1. Lines 56-62: a catch matrix (or data frame) needs `catch_columns` (R stops on
   `is.na(catch_columns[1])`, so on an empty vector too), and gives its column, or the columns'
   `rowSums(na.rm = TRUE)`; a column beyond it stops R's indexing. A catch vector is taken as it
   is, whatever `catch_columns` says.
2. Lines 67-71 (110-115): the classes, `as.numeric` of `as.character(classes)` up to a `+`, as
   `catchCurve` does (`length_classes`, `age_classes`); the start is
   `which.min(abs(classes.num - Lprime_tprime))` (`nearest_class`).
3. Lines 77-79 (118-120): the catch and the classes must have the same length.
4. Lines 84-85 (122-123): `Lprime = Lprime_tprime - (classes.num[2] - classes.num[1]) / 2`.
5. Lines 89-96: `Lmean = sum(C * L, na.rm = TRUE) / sum(C, na.rm = TRUE)` over the classes from
   the start (`rnum::sum`), and `Z = K * (Linf - Lmean) / (Lmean - Lprime)`. Lines 125-131:
   `tmean = sum(C * t, na.rm = TRUE) / sum(C, na.rm = TRUE)` and `Z = 1 / (tmean - tprime)`.

### R behaviour reproduced on purpose

1. **The start is the first class nearest `Lprime_tprime`** (`which.min`, NAs left out): halfway
   between two classes it is the lower one. The `synCAA1` example is such a tie (2.5 between
   2.25 and 2.75); taking the last of ties fails it, `zbh_tie` and `zbh_age_tie`. With
   `Lprime_tprime` NA, or no class with a value, `which.min` gives `integer(0)` and indexing
   from it stops R ("argument of length 0", `NoPrimeClass`), after the length check.
2. **`Lprime` is the given value less half the first class's width**, not the lower bound of the
   class the mean starts from (`zbh_not_at_class`: the class 52.5, `Lprime` 54 - 2.5); the width
   comes from the first two classes, so unsorted classes can make it negative (`zbh_unsorted`),
   and a single class makes it NA (`zbh_single_class`).
3. **The two sums leave out missing values separately**: a class with a missing mid-length (or
   age, such as the label `+6`) but a catch counts in the denominator only
   (`zbh_missing_midlength`, `zbh_age_labels`).
4. **The classes are read as `catchCurve` reads them**: a mid-length R writes as `1e+05` is cut
   at the `+` and missing (`zbh_scientific_midlength_cut`); `5+` is 5.

### Parity

Measured on the 39 cases (87 values: `Lmean` or `tmean`, `Lprime` or `tprime`, `Z`), all within
`CLOSE`: every value bit-identical on aarch64 macOS and on x86_64 Linux (`rust:1.97.1-bookworm`
in Docker, measured 2026-12-15 at TropFishR f64e2c1). The function uses `+ - * /` and R's
`sum()` only, so no maths library enters.

## powell_wetherall

`powell_wetherall(mid_lengths, Catch, catch_columns, reg_int)` ports
`powell_wetherall(param, catch_columns = NA, reg_int)` (`R/powell_wetherall.R`, lines 79-241 at
the pinned commit): `Linf` and `Z/K` from the line through `Lmean - L'` against `L'`, where
`Lmean` is the mean length of the catch at and above each length `L'` (Powell 1979, Wetherall
et al. 1987). The interactive choice of the points (`identify()`, lines 137-171) and the plot
are not ported; the plot's stops are (below).

| R | Rust | Meaning |
| --- | --- | --- |
| `param$midLengths` | `mid_lengths` | The length classes (R returns `NULL` for a list without them) |
| `param$catch` | `Catch::Vector`, `Catch::Matrix`, `Catch::Frame` (as `catchCurve`) | |
| `catch_columns` | `catch_columns: Option<&[usize]>` (0-based; `None` is R's `NA`) | The column of a catch matrix or data frame, or several summed |
| `reg_int` | `reg_int: (usize, usize)` (0-based, either order) | The first and the last row of the regression |
| `Lmean_Lprime`, `Lprime` | `PowellWetherall::lmean_lprime`, `lprime` | The points, one per length class |
| `Linf_est`, `se_Linf`, `confidenceInt_Linf` | `linf`, `se_linf`, `conf_int_linf` | |
| `ZK`, `se_ZK`, `confidenceInt_ZK` | `zk`, `se_zk`, `conf_int_zk` | |
| `lm1`, `summary(lm1)` (not returned) | `PowellWetherall::fit` (`LineFit`) | The regression |

The steps, with their lines in `powell_wetherall.R`:

1. Lines 86-95: with `catch_columns`, a catch matrix or data frame gives its column, or the
   columns' `rowSums(na.rm = TRUE)`; a column beyond it stops R's indexing. Without them
   (`is.na(catch_columns[1])`, so an empty vector too) R keeps the matrix or data frame whole. A
   catch vector is taken as it is, whatever `catch_columns` says.
2. Lines 99-112: the classes as `catchCurve` reads them (`length_classes`), and the catch (the
   rows of a matrix or data frame) must have as many.
3. Lines 117-131: `Lprime = classes.num - (classes.num[2] - classes.num[1]) / 2`
   (`half_interval`), and `Lmean[i] = sum(C * L) / sum(C)` over the classes from `i` on
   (`rnum::sum`, without `na.rm`); line 134: `Lmean_Lprime = Lmean - Lprime`.
4. Lines 172-180: `lm(Lmean_Lprime ~ Lprime)` on the rows `reg_int[1]:reg_int[2]` (`lm_line`).
5. Lines 183-213: the intercept `a`, slope `b` and their standard errors from
   `summary(lm1)$coefficients[1]` to `[4]`; `Linf = -a/b`, `se_Linf = (|se_a|/|a| + |se_b|/|b|)
   * (|a|/|b|)`, `Z/K = -(1 + b)/b`, `se_ZK = |se_b|`, and each interval the estimate
   `+ c(-1, 1) *` its standard error times `qt(0.975, df.residual)`.
6. Lines 216-222: the plot, which stops R in two cases Rust stops too (below).

### R behaviour reproduced on purpose

1. **Each mean sums every value from its class on, missing ones included**: a missing catch (or
   mid-length) makes every mean up to its class NA (`pw_column_na`, `pw_vector_na`,
   `pw_rows_with_na_class`), and `lm` leaves those rows out. No catch in the largest classes
   gives `0/0`, NaN (`pw_zero_tail`); a catch that sums to 0 from a class on gives an infinite
   mean, and `lm` stops ("NA/NaN/Inf in 'y'", `pw_infinite_mean`).
2. **`reg_int` is taken in R's order, rows beyond the classes are NA**: `c(9, 2)` regresses rows
   9 down to 2 (`pw_reversed`; in increasing order 8 of its 36 values differ in the last bits),
   and rows past the last class are left out by `lm` (`pw_partly_beyond`), which stops with none
   left (`pw_all_beyond`).
3. **The coefficients are read by position**: with one point `lm`'s slope is NA, so
   `summary()` has one row and `[2]` is the intercept's NaN standard error, which `abline()`
   cannot draw ("'a' and 'b' must be finite", `LineNotFinite`, `pw_one_point`); with every
   `Lprime` alike and more points, `[2]` is the intercept's finite standard error, used as the
   slope (`pw_equal_lprime`). Two points leave no residual degree of freedom: NaN standard errors
   and intervals (`pw_two_points`; R warns in `qt()`).
4. **A whole data frame goes through R's data frame arithmetic** (`pw_frame_no_columns`,
   `pw_frame_no_columns_na`, `pw_frame_no_columns_one`, `pw_frame_no_columns_first`):
   `catch * classes.num` multiplies each column by the mid-lengths, `length()` is the number of
   columns, and `x[i:k]` takes columns, so `Lmean[i]` is the mean length of columns `i` to the
   last (their values summed column after column) and `Lmean` is NA after the number of
   columns. A whole matrix of several columns (`pw_matrix_no_columns`,
   `pw_matrix_columns_empty`), or a whole data frame of more columns than rows
   (`pw_frame_no_columns_wide`), gives more means than `Lprime`s, and `plot()` stops ("'x' and
   'y' lengths differ"); Rust stops with `CatchColumnsRequired` before the regression. A whole
   matrix of one column is that column (`pw_matrix_one_column`).
5. **`Lprime` is each class less half the first class's width**: unsorted classes can make the
   width negative (`pw_unsorted`), and a single class makes it NA, so `lm` has no case
   (`pw_single_class`). The classes are read through `as.character`, so `1e+05` is cut at the
   `+` and missing (`pw_ascharacter`).
6. **The intercept's interval, which R does not return, uses `qt(0.975, df[1])`**, the number
   of coefficients, not the residual degrees of freedom; Rust does not compute it.

### Parity

Measured on the 38 cases (1038 values: `Lprime` and `Lmean_Lprime` of every class, and the eight
estimates), all within `CLOSE`: every value bit-identical on aarch64 macOS and on x86_64 Linux
(`rust:1.97.1-bookworm` in Docker, measured 2026-12-15 at TropFishR f64e2c1). 13 cases are R's
stops. Reading the slope from `coef()` instead of by position fails `pw_equal_lprime`; dropping
the `abline()` check fails `pw_one_point`; taking a reversed `reg_int` in increasing order
lowers `pw_reversed` to 28/36 identical.

## Z_CPUE

`z_cpue(cohort, AgeClasses, cpue, ZCpueMethod, omit_age1)` ports
`Z_CPUE(param, method = "standard", omit_age1 = FALSE)` (`R/Z_CPUE.R`, lines 52-108 at the
pinned commit): total mortality from catch per unit of effort by age (Sparre and Venema 1998),
with the standard method (Z between every pair of age groups), Heincke's or Robson and
Chapman's. The bindings (#155) are `parrotfish.mortality.z_cpue` in Python and `zCpue` in
JavaScript ("Python API", "WebAssembly API").

| R | Rust | Meaning |
| --- | --- | --- |
| `param$cohort` | `cohort: &[&str]` | The cohort labels, as `paste()` writes them (they name `Z_mat`'s columns) |
| `param$age` | `AgeClasses::Numeric(&[f64])`, `AgeClasses::Labels(&[&str])` (as `catchCurve`) | The ages, read up to a `+` |
| `param$CPUE` | `cpue: &[f64]` | |
| `method` | `ZCpueMethod::{Standard, Heincke, RobsonChapman}` (`from_str` of R's names; `Standard` the default) | |
| `omit_age1` | `omit_age1: bool` | Drops the first CPUE (Heincke and Robson and Chapman only) |
| `Z_mat` (a data frame) | `ZCpue::ZMat(ZMat { columns })`, each a `ZMatColumn { name, values }` with `ZMatValues::Cohort` or `ZMatValues::Z` | The standard method |
| `Z` | `ZCpue::Z(f64)` | Heincke's and Robson and Chapman's methods |

The steps, with their lines in `Z_CPUE.R`:

1. Lines 56-61: `classes.num`, `as.numeric` of `as.character(age)` up to a `+`
   (`age_classes`, shared with `catchCurve` and `Z_BevertonHolt`). Only the standard method
   uses it, so Rust reads the ages for it alone.
2. Lines 66-78, the standard method: `df.HZ` starts with the column `cohort` (all cohorts but
   the last); for each age group `i` from the second, a column of `n - 1` values, NA but for
   `k < i`: `round((1 / (classes.num[i] - classes.num[k])) * (log(CPUE[k] / CPUE[i])), digits
   = 2)` (`rnum::round`, glibc's `log`), named `paste(cohort[i+1])`.
3. Lines 87-90, Heincke's: `-log(sum(CPUE[2:n]) / sum(CPUE[1:n]))`, after `omit_age1`
   (`rnum::sum`).
4. Lines 98-101, Robson and Chapman's: `T = sum(CPUE[2:n] * 1:(n - 1))`, and
   `-log(T / (sum(CPUE) + T - 1))`, after `omit_age1`.

### R behaviour reproduced on purpose

1. **Each Z is rounded to two decimals with R's `round()`**, the nearer of the two doubles
   rounded down and up: `test-mortality.R` needs `500 * exp(-0.6 * age)` to give 0.6 exactly
   (`zcpue_test_standard`). Rounding to three decimals fails 18 of the 44 cases.
2. **`df.HZ[[label]] <- Zi` overwrites a column already there, in its place**: a cohort label met
   twice leaves one column, with the later age group's Z (`zcpue_duplicate_cohort`); the label
   `cohort` replaces the cohort labels with Z (`zcpue_cohort_named_cohort`).
3. **The ages are read as `catchCurve` reads them**: `5+` is 5 (`zcpue_plus_group`), blanks
   around a number are read (`zcpue_age_labels_blank`), a label that is not a number (`x`, with
   `as.numeric`'s warning) or a plus sign alone (`+`, whose text before the `+` is empty) is NA,
   and the Z it enters are NA (`zcpue_nonnumeric_age`, `zcpue_plus_only_age`).
4. **Zero, negative and NA CPUE go through `log()`**: a zero gives `Inf` or `-Inf`, a negative
   ratio NaN (R warns "NaNs produced"), an NA the Z it enters (`zcpue_zero_cpue`,
   `zcpue_negative_cpue`, `zcpue_na_cpue`); equal ages give `1/0` times the log ratio, `Inf` or
   NaN (`zcpue_equal_ages`, `zcpue_equal_ages_cpue`); Robson and Chapman's denominator less 1
   can be negative or `-0` (`zcpue_rc_below_one`, `zcpue_zero_rest_rc`: `-log(-0)` is `Inf`).
5. **`omit_age1` is not used by the standard method** (`zcpue_standard_omit1`), and Heincke's
   and Robson and Chapman's methods read neither the ages nor the cohorts.

### Parity

Measured on the 44 cases (247 values: every Z of `Z_mat`, and `Z`), all within `CLOSE`: every
value bit-identical on aarch64 macOS (measured 2026-12-21 at TropFishR f64e2c1). `Z_mat`'s
column names, the kind of each column and the cohort labels are compared exactly. Eight cases
are inputs Rust rejects (see "Input validation"); the comparison checks what R does with each:
`NULL`, NA, a stop, or a result read past the end of a vector.

## MstochThen

`m_stoch_then(boot_raw, boot_seed, &MStochThenOptions)` (`parrotfish_core::mortality`) ports
`MstochThen(boot, resid = FALSE, seed = NULL, CI = 95)` (`R/MstochThen.R`, lines 54-77 at the
pinned commit): natural mortality M for each resample of a bootstrapped growth analysis
(`ELEFAN_GA_boot`'s `lfqBoot`), with Then et al.'s (2015) growth-based model `M = a K^b
Linf^c` (`M_empirical`'s `"Then_growth"`) and, per resample, coefficients drawn from 2000
bootstrap refits of that model, optionally times a drawn residual. The bindings (#155) are
`parrotfish.mortality.m_stoch_then` in Python and `mStochThen` in JavaScript ("Python API",
"WebAssembly API").

| R | Rust | Meaning |
| --- | --- | --- |
| `boot$bootRaw` | `boot_raw: &[(&str, &[f64])]` | Its columns by name; only `Linf` and `K` are used |
| `boot$seed` | `boot_seed: &[i32]` (empty for `NULL`) | The resamples' seeds |
| `resid` | `MStochThenOptions::resid` (default `false`) | |
| `seed` | `MStochThenOptions::seed: Option<i32>` (default `None`, R's `NULL`) | Resample `x` uses `set.seed(seed + x)` |
| `CI` | `MStochThenOptions::ci` (default 95) | |
| `bootRaw$M_Then` | `MStochThen::m_then` | |
| `maxDen`, `median`, `CI` of `M_Then` | `MStochThen::summary` (`BootUniSummary`) | `bootAddPars`, `bootUniSummary` |
| `thenBoot$coef`, `thenBoot$logres` (internal data) | `then_boot()`: `ThenBoot { coef, logres }` | 2000 coefficient sets `a`, `b`, `c`; 218 residuals |

The steps, with their lines in `MstochThen.R`:

1. Line 56: `checkBoot(boot, c("Linf", "K"))` (`R/lfqBoot_internal.R`, lines 181-191), ported as
   `boot::check_boot(columns, required)`: R's message for the missing columns, in the order
   asked for. The bindings' own copies of the message (`parrotfish-py`'s and
   `parrotfish-wasm`'s `boot.rs`) predate it.
2. Lines 63-66: `n <- nrow(bootRaw)`; `seeds` are `boot$seed`, or `seed + seq_len(n)`
   (`elefan::boot::resample_seed`); R stops if there are not `n` of them.
3. Lines 68-74, for each resample: `set.seed(seeds[x])` (`RRng::set_seed`), `co <-
   coefs[sample(nrow(coefs), 1), ]` (`sample_int(2000, 1)`), `Mx <- co[["a"]] *
   bootRaw$K[x]^co[["b"]] * bootRaw$Linf[x]^co[["c"]]` (left to right, `rnum::pow` for `^`),
   and with `resid` `Mx * exp(sample(logres, 1))`: a second draw, `sample.int(218, 1)`, and C's
   `exp` (`c_exp`; byte-compiled code calls it for one value, and no residual is within
   2^-26 of 0, where R's vector `exp` would differ: the smallest is 0.0087).
4. Line 76: `bootAddPars(boot, list(M_Then = Ms), CI = CI)` (`R/lfqBoot_internal.R`, lines
   291-313): `bootUniSummary` of `M_Then` (`boot_uni_summary`, below).

### thenBoot

`thenBoot` is in TropFishR's `R/sysdata.rda` (added in `2f60fce`, "boot mort and pred mod"):
`coef` (a 2000 x 3 matrix, columns `a`, `b`, `c`), `coefFull` (the fit to all data, 4.118,
0.730, -0.333), `logres` (218 residuals), `nobs` (218) and `reference`. The script that made it,
`make_data/makedata_thenBoot.R`, is named in a comment of `MstochThen.R` but is not in the
repository at the pinned commit, and the data of Then et al. are not in TropFishR, so the
refits cannot be redone: the table is taken as R has it.

The case `mstochthen_then_boot` (`run_mstochthen` in `reference/r/run_reference.R`) writes
`coef`, `logres` and `coefFull`/`nobs` from the pinned package at `%.17g` to
`reference/output/mstochthen/mstochthen_then_boot/`. `crates/parrotfish-core/data/then_boot/`
holds copies of `coef.csv` and `logres.csv` (copied, never edited). The crate's build script
(`crates/parrotfish-core/build.rs`, #166) parses them at compile time and writes a Rust file with
two static arrays, each value as its bits (`f64::from_bits`), which `stoch_then.rs` includes. So
the library has the 6218 doubles (50 kB) on every target, wasm32 included, without the text
(124 kB), its parser or a parse at run time; until #166 it embedded the text. `%.17g` round-trips
every double and Rust's `parse` rounds correctly, so the embedded values are R's bits; the parity
case checks every one (6000 coefficients, 218 residuals) against R's output, and that `nobs` is
the number of residuals.
After a move of `TROPFISHR_COMMIT` that changes `sysdata.rda`, copy the two files again.

### R behaviour reproduced on purpose

1. **Each resample draws from its own seed**, independent of the global seed and of the other
   resamples (`mstochthen_example`); with `seed`, resample `x` uses `seed + x`, from 1
   (`mstochthen_example_seed`, `mstochthen_negative_seed`), and `boot$seed` is neither used nor
   checked (`mstochthen_seed_length_given`, `mstochthen_no_seed_given`).
2. **The residual is drawn after the coefficients, from the same stream**, so `resid = TRUE`
   keeps each resample's coefficient set (`mstochthen_example_resid`).
3. **A missing `Linf` or `K` gives a missing `M_Then`**, which `bootUniSummary` drops; a `K` of 0
   gives 0 (`mstochthen_na`, `mstochthen_na_resid`). The draws are made all the same.
4. **No resamples give an empty `M_Then` and an NA summary** (`mstochthen_empty`); one gives
   that M as `maxDen`, median and both limits (`mstochthen_one`).

### Parity

Measured on the 20 cases (7345 values: 6218 of `thenBoot`; each resample's `M_Then`, and
`maxDen`, median and `CI` of each), all bit-identical on aarch64 macOS (2026-12-21, TropFishR
f64e2c1). `M_Then`, the median and `CI` are compared at `CLOSE`, `maxDen` and `thenBoot`
`EXACT`, bit for bit (`tests/parity/m_stoch_then.rs`), R's four stops (`mstochthen_no_k`,
`mstochthen_no_linf_k`, `mstochthen_seed_length`, `mstochthen_seed_overflow`) by message. The R
runner draws each resample's row and residual again from its seed and checks that they give R's
`M_Then`, and writes them to `resamples.csv` (`row`, `res`). Evaluating `a * (K^b * Linf^c)`
instead of R's left-to-right order leaves 6943 of the 7345 values identical (the rest within
`CLOSE`), so the comparison sees the order.

## bootUniSummary

`boot_uni_summary(x, ci)` (`parrotfish_core::boot`) ports TropFishR's internal
`bootUniSummary(x, CI)` (`R/lfqBoot_internal.R`, lines 264-284 at the pinned commit), which
`bootAddPars` (lines 291-313) calls for each estimate it adds to an `lfqBoot` object:
`catchCurve(boot = )` now (`catch_curve_boot`), and `M_empirical(boot = )`, `VPA(boot = )` and
the others when they are ported. `kde_1d(x)` is the kernel density it takes the mode of.

| R | Rust | Meaning |
| --- | --- | --- |
| `x` | `x: &[f64]` | NaN for R's NA |
| `CI` | `ci` | 95 in R; the caller's option (`CatchCurveBootOptions::ci`) |
| `maxDen` | `BootUniSummary::max_den` | NaN for R's NA |
| `median` | `BootUniSummary::median` | |
| `CI` (`c(lo, up)`) | `BootUniSummary::ci` (`[lo, up]`) | |
| `k <- ks::kde(xx)`: `k$h`, `k$eval.points`, `k$estimate` | `kde_1d(xx)`: `Kde1d::h`, `eval_points`, `estimate` | R does not return them; `Err` is R's `conditionMessage` |

1. `xx <- x[is.finite(x)]`; none left: every value NA.
2. `median(xx)`; `quantile(xx, c(citmp, 1 - citmp))` (type 7), `citmp <- (100 - CI)/2/100`.
3. `maxDen`: `xx[1]` if `length(unique(xx)) == 1` (`unique()` compares with `==`, so -0 and 0
   are one value); otherwise `k$eval.points[which.max(k$estimate)]` of `k <- try(ks::kde(xx))`
   (the first highest density), NA if `kde` stops.

`ks::kde(x)` (ks 1.15.3, `R/kde.R`) with its defaults, for a vector (`ks::kde_1d`):

1. `ks.defaults`: weights 1; `binned <- default.bflag(1, n)`, which is `n > 1`;
   `bgridsize` 401. `truncate.grid` without `xmin` and `xmax` keeps every value.
2. `h <- hpi(x, nstage = 2, binned = TRUE)` (`R/selector.R`), which is KernSmooth 2.23-26's
   `dpik(x, level = 2, gridsize = 401)` (`R/all.R`; `kernsmooth::dpik`):
   - `gpoints <- seq(a, b, length.out = 401)` of `range(x)`, which stops on no value;
   - the scale `min((quantile(x, 3/4) - quantile(x, 1/4))/1.349, sqrt(var(x)))`, stopping when
     it is 0 ("scale estimate is zero for input data") or NA (one value);
   - `sx`, `sa` and `sb`: `x` and the range standardised by `mean(x)` (`rnum::mean`) and the
     scale; `linbin(sx, seq(sa, sb, length.out = 401), truncate = TRUE)` (`src/linbin.f`);
   - `psi6hat <- bkfe(gcounts, 6, alpha)`, `alpha <- (2 * sqrt(2)^9/(7 n))^(1/9)`, then
     `psi4hat <- bkfe(gcounts, 4, (-3 sqrt(2/pi)/(psi6hat n))^(1/7))`; `bkfe` of binned counts
     (`kernsmooth::bkfe`): the kernel `dnorm(arg)/h^(drv+1)` times the Hermite polynomial
     (`hmnew`, by recurrence) at `L + 1 = min(floor(tau h/delta), M) + 1` offsets, mirrored and
     zero-padded to `P = 2^ceiling(log(M + L + 1)/log(2))`, convolved with the counts by
     `fft()`, and `sum(gcounts * conv[1:M]) / n^2` (`rnum::sum`); it stops on a bandwidth
     that is not positive, or NaN (`if (NA)`);
   - `h <- scale * (4 pi)^(-1/10) * (1/(psi4hat n))^(1/5)`.
3. `kdde.binned(x, h = h, deriv.order = 0)` (`R/binning.R`, `R/kdde.R`): `binning` on
   `seq(min(x) - 3.7 sqrt(h^2), max(x) + 3.7 sqrt(h^2), length = 401)` (it stops on ends that
   are not finite), ks's linear binning `massdist1d` (`src/ks.c`), then `kdde.binned.1d`: `L
   <- min(ceiling(4 h/delta), M - 1)`, the kernel `dnorm.deriv(delta * (-(L-1):(L-1)), sigma =
   h)/n` (`dnorm`, `rstats::normal::dnorm`), convolved with the counts by `symconv.1d`
   (`fft()` of both, zero-padded to `2^ceiling(log2(M + N))`, the inverse of their product,
   `Re()/P`).
4. `contourLevels` (`compute.cont = TRUE`) runs after, on the density at the data; it cannot
   stop on finite densities, and its result is not used, so it is not ported.

`fft()` is R's (`rstats::fft`: `fourier.c` and `fft.c`, Singleton's mixed-radix transform as
Ross Ihaka translated it), for lengths that are powers of two, which is every length both
convolutions use: `fft_factor` splits them into factors 4 and 2, and the code those factors
reach is ported statement for statement (the rotation factors by Singleton's recurrence,
recomputed every 32 steps, and the permutation for square factors). The product of two
transforms is C99's complex `*` (`(a c - b d) + (a d + b c) i` for finite values), and `z/P`
of a power of two is `Re(z)/P` exactly.

### R behaviour reproduced on purpose

1. **`linbin` drops a value at the last grid point** (`trun = 1`): `li = int(lxi)` with `lxi =
   (x - a)/delta + 1`, and only `li < M` is binned, so the largest value is left out when its
   position rounds to 401 exactly, and kept (in the last two points) when it rounds below. The
   counts then sum to `n - 1` while `dpik` divides by `n = length(x)`. Which way it goes
   depends on the last bits of the values: a value one ulp off moves the bandwidth and the grid
   (8 of the 42 summaries of the `catchcurve_boot` cases on aarch64 macOS before #68, where
   Rust's resamples differed from R's in the last bits; 1 before #103, none since: "catchCurve
   with boot", "Parity"). Binning it
   anyway fails 12 of the 16 `bootunisummary` cases and 12 of the 21 `catchcurve_boot` cases.
2. **`symconv.1d` shifts the density one grid point up for an even `L`**: it places the counts
   from `round(N/2) + 1`, `N = 2L - 1`, and R's `round()` takes halves to even (`rnum::round`):
   for an even `L` that is `L + 1`, so `estimate[i]` is the density at `eval.points[i - 1]`,
   and `maxDen` is one grid step above the mode. Placing them at `L` (`floor`) fails 5
   `bootunisummary` and 7 `catchcurve_boot` cases.
3. **`bkfe`'s padding is `2^ceiling(log(M + L + 1)/log(2))`**, not `log2()`, kept as R
   writes it: in double the two first differ at `2^29`, far above the sizes here (`M + L + 1
   <= 802`).
4. **The grid's half-width is `3.7 sqrt(h^2)`**: `binning` takes `h <- sqrt(diag(H))` of `H <-
   h^2`, which can differ from `h` in the last bit; the kernel uses `h` itself.
5. **A single value stops `kde`** in its bandwidth: `var()` is NA, `min(0, NA)` is NA and `if
   (scalest == 0)` stops ("missing value where TRUE/FALSE needed"), before `kde` would take the
   exact estimator. `bootUniSummary` never gets there (one value is constant).
6. **More than half the values the same stops `kde`** (the interquartile range is 0, so the
   scale is: `bootuni_iqr_zero`), and `maxDen` is NA, though the values are not constant.

### Parity

16 cases (`reference/cases/bootunisummary.csv`): constant values (with non-finite ones), no
finite value, two and three values, more than half the same (`kde` stops), non-finite values
among others, simulated samples (normal, bimodal, skewed, rounded to one decimal, a small spread
far from 0), `alba_boot`'s 200 `Linf` and `K`, and Z and `L50` of `catchCurve` on `alba` with
them. R writes `maxDen`, the median and `CI`, and `kde`'s `h`, `eval.points` and `estimate`
(or its message). Every value (9701) is bit-identical to R on x86_64 Linux (as CI) and on
aarch64 macOS (measured 2026-12-15). Before #103, 9616 on aarch64 macOS: the other 85 densities
of `bootuni_rounded` were within 4.3e-13, relative (`exp` of Apple's libm in `dnorm`, and the
`sin` and `cos` of `fft`).
The `catchcurve_boot` cases compare `maxDen` too. `maxDen` and R's messages are `EXACT`; the
median, `CI`, `h` and the grid `CLOSE`; the density `KDE` ("Tolerance tiers").

## select_ogive

`select_ogive(&SelectivityParams, lt, lc)` ports `select_ogive(s_list, Lt, Lc = NA)`
(`R/select_ogive.R`, lines 74-133 at the pinned commit): the fraction of each length retained by
the gear, which `predict_mod` and `ypr_sel` apply to every length (see "predict_mod (ypr)").

| R | Rust | Meaning |
| --- | --- | --- |
| `s_list$selecType` | `SelectivityParams::selec_type`: `SelectionCurve` (`KnifeEdge`, `TrawlOgive`, `Lognormal`, `NormalFixed`; `from_str` of R's names, `r_name()`) | The curve |
| `s_list$Lc`, `L50`, `L75` | `lc`, `l50`, `l75` (`Option<f64>`) | Lengths at first capture, 50 % and 75 % retention |
| `s_list$meshSizes` | `mesh_sizes` (`Option<Vec<f64>>`) | The mesh sizes of the gillnet curves |
| `s_list$select_p1`, `select_p2` | `select_p1`, `select_p2` (`Option<f64>`) | mu (or the selection factor) and sigma of the gillnet curves |
| `Lt` | `lt: &[f64]` | The lengths |
| `Lc` | `lc: Option<f64>` (`None` or NaN: R's default `NA`) | A new length at first capture |
| the result | `Vec<f64>` | The selection of each length |

`None` in `SelectivityParams` is an element missing from `s_list` (`NULL`); NaN one that is there
but `NA`. Other elements of `s_list` (the example's `tc`) have no field: no curve reads them.

The steps, with their lines in `select_ogive.R`:

1. Lines 79-86, `knife_edge`: `L50` is `Lc` if given, else `s_list$L50` if the list has one,
   else `s_list$Lc`; the selection is 1 where `as.numeric(as.character(Lt)) >= L50`
   (`rnum::as_numeric_as_character`), else 0.
2. Lines 88-110, `trawl_ogive`: without `Lc`, `L50` as above and `L75 = s_list$L75`; with `Lc`,
   `L50 = Lc` and `L75 = L75old * (Lc / L50old)`, `L50old` as `L50` above. The selection is
   `1 / (1 + exp(-(Lt - L50) / ((2 * (L75 - L50)) / (log(0.75/(1 - 0.75)) - log(0.25/(1 -
   0.25))))))`.
3. Lines 112-119, `lognormal`: `(1/Lt) * exp(mu + log(m2/m1) - sigma^2/2 - (log(Lt) - mu -
   log(m2/m1))^2 / (2 sigma^2))`, `mu = select_p1`, `sigma = select_p2`, `m1` and `m2` the first
   two mesh sizes. `Lc` is not read.
4. Lines 121-126, `normal_fixed`: `exp(-((Lt - m1 * SF)^2 / (2 sigma^2)))`, `SF = select_p1`.
   `Lc` is not read.
5. Lines 128-130: any other `selecType` stops (`SelectionCurve::from_str`,
   `UnknownSelectionCurve`).

### R behaviour reproduced on purpose

1. **The knife edge compares the lengths written to 15 significant digits** (line 85,
   `as.numeric(as.character(Lt))`): a length within that rounding below `L50` is selected (`30
   - 4e-15` is written `30`), and a length equal to an `L50` that needs 17 digits may not be
   (`0.1 + 0.2` against `L50 = 0.1 + 0.2` gives 0) (`selectogive_knife_edge_ascharacter`,
   `selectogive_knife_edge_ascharacter_above`).
2. **`L50` wins over `Lc` in the list, even when `NA`** (`"L50" %in% names(s_list)`, lines 81,
   91, 98): an NA `L50` makes every knife-edge comparison NA, and `sel[NA] <- 1` assigns
   nothing, so nothing is selected (`selectogive_knife_edge_l50_na`). A missing (NaN) length is
   not selected either (`selectogive_knife_edge_special`).
3. **A new `Lc` moves the trawl ogive's `L75` by the ratio of the `L50`s** (line 103, `L75old *
   (L50/L50old)`, in that order), not by their difference, and `Lc = NaN` is no new `Lc`
   (`is.na`, `selectogive_trawl_lc_nan`).
4. **The trawl ogive's divisor is computed as R writes it**, `(2 * (L75 - L50)) / (log(3) -
   log(0.25/0.75))`, so `L75 == L50` divides by 0: 0 below `L50`, 1 above, NaN at it
   (`selectogive_trawl_equal`); `L75 < L50` gives a decreasing curve.
5. **The gillnet curves take the mesh sizes by position**, unsorted and unchecked: `meshSizes[2]`
   of one mesh size is NA, so the lognormal curve is NaN; the normal curve reads only the first
   (`selectogive_lognormal_one_mesh`, `selectogive_lognormal_three_meshes`,
   `selectogive_normal_fixed_one_mesh`). They ignore `Lc`.
6. **`exp()` of a vector is R's, of one length C's** (`rnum::exp` against `rnum::c_exp`, as
   byte-compiled R calls C's `exp` for a length-1 vector), `log()` is C's (`rnum::c_log`; see
   "Maths library"), and `x^2` is `x * x` (`rnum::pow`).
   A length of 0 gives `Inf * exp(-Inf)`, NaN, in the lognormal curve; a negative one NaN (R
   warns "NaNs produced").

### Parity

Measured on the 49 cases (18657 values): every value bit-identical on x86_64 Linux (glibc 2.36,
`rust:1.97.1-bookworm` in Docker) and on aarch64 macOS (the glibc port), measured 2026-12-15 at
TropFishR f64e2c1. With Apple's libm in place of the port, 19 values of the three examples with
4501 lengths differed on macOS, by at most 2.8e-17. The 8 cases where `s_list` lacks a parameter of the curve pass as Rust's rejection (see
"Input validation"). Removing the `as.character` rounding of the knife edge fails
`selectogive_knife_edge_ascharacter` and `selectogive_knife_edge_ascharacter_above`.

## select

`select(&SelectParams)` (`parrotfish_core::selectivity`, `src/selectivity/select.rs`) ports
`select(param, plot = FALSE)` (`R/select.R`, lines 73-178 at the pinned commit): selectivity
from experimental catches (Sparre and Venema 1998), of two gillnets of different mesh sizes
(Holt's method: normal selection curves with a common spread) or of a trawl codend with a cover
(a logistic curve). The bindings (#161) are `parrotfish.selectivity.select` in Python and
`select` in JavaScript ("Python API", "WebAssembly API").

| R | Rust | Meaning |
| --- | --- | --- |
| `param$midLengths` | `SelectParams::mid_lengths: Option<AgeClasses>` (`Numeric` or `Labels`, as `catchCurve`'s ages) | Read up to a `+`; `None` when the list has none |
| `param$type` | `SelectParams::select_type: Option<&str>` | `"gillnet"` or `"trawl_net"`; `None` when the list has none |
| `param$CatchPerNet_mat` | `SelectParams::catch_per_net: ArrayView2<f64>` | A row per length class: net 1 and net 2, or cover and codend |
| `param$meshSizes` | `SelectParams::mesh_sizes: &[f64]` | NaN (R's NA) beyond the vector |
| `res2` of `type = "gillnet"` | `Select::Gillnet(GillnetSelect)`: `classes_num`, `s_net1`, `s_net2`, `ln_net2_net1`, `linear_mod` (`coef()`), `lm_net1`, `lm_net2`, `sf`, `stand_dev` | |
| `res2` of `type = "trawl_net"` | `Select::TrawlNet(TrawlSelect)`: `classes_num`, `sl_obs`, `sl_est`, `ln_sl`, `linear_mod`, `s1`, `s2`, `l25`, `l50`, `l75`, `sf` | |

The steps, with their lines in `select.R`:

1. Lines 75-80: stop without `midLengths`; `classes.num`, the text of each mid-length up to a
   `+` (`age_classes`, shared with `catchCurve`). Line 83: stop without `type`.
2. Gillnets, lines 84-127: `lnNet2_Net1 <- log(numNet2 / numNet1)`, NA where either catch is 0
   or the logarithm is infinite; `a` and `b` of `lm(lnNet2_Net1 ~ classes.num)` from
   `summary()`; `SF <- (-2 * a) / (b * (msNet1 + msNet2))`, `LmNet1 <- SF * msNet1`,
   `LmNet2 <- SF * msNet2`, `s2 <- SF * ((msNet2 - msNet1) / b)`, `s <- sqrt(s2)`, and
   `SNet <- exp(-((classes.num - LmNet)^2 / (2 * s2)))` (`rnum::pow`; R's `exp()` of a
   vector, C's of a single class). `NNet1` and `NNet2` are not returned, so not computed.
3. Trawl nets, lines 130-173: `SLobs <- numCodend/(numCodend + numCover)` (column 2 over
   columns 2 and 1), `lnSL <- log(1/SLobs - 1)`, cleared as below; `S1` and `S2 <- abs(b)` of
   `lm(lnSL ~ classes.num)`; `L25`, `L50`, `L75` with glibc's `log(3)`; `SLest <- 1 / (1 +
   exp(S1 - S2 * classes.num))`; `SF <- L50/meshSizes[2]`.
4. Line 174: `c(res, res2)`. A `type` that is neither name leaves `res2` undefined, and R stops
   there ("object 'res2' not found").

### R behaviour reproduced on purpose

1. **`b` (and the trawl's slope) is read by position from `summary()$coefficients`**: with one
   point left, `coefficients[2]` is the intercept's NaN standard error, so `SF` and the rest
   are NaN (`select_gillnet_one_ratio`). `linear_mod` holds `coef()`, with R's NA slope.
2. **The trawl's `lnSL` is cleared by length, not by position**: every class at least as long
   as the first class with `SLobs == 1`, even with a retention between 0 and 1
   (`select_trawl_several_ones`) and wherever it is in the vector (`select_trawl_unsorted`).
   With no retention of 1 the threshold is NA and nothing is cleared (`select_trawl_no_one`).
   Then the infinite values go: a retention of 0 (`select_trawl_zero_retention`); a class with
   no fish is 0/0, NaN, and left out by `lm()` (`select_trawl_no_fish`).
3. **`S2 <- abs(b)`**: a retention falling with length gives a positive slope, the same `S2`
   and a negative `L50` and `SF` (`select_trawl_decreasing`).
4. **A negative `s2` gives a NaN spread** (R warns "NaNs produced"), and the selection curves
   `exp()` of a positive exponent (`select_gillnet_swapped`, the nets swapped).
5. **Zero, NA and negative catches**: a zero in either net makes the log ratio NA
   (`select_gillnet_zero_catch`); an NA catch and a negative one (NaN logarithm, with R's
   warning) are left out by `lm()` (`select_gillnet_na_catch`, `select_gillnet_negative_catch`).
6. **Mesh sizes and columns beyond those read**: one mesh size makes the second NA, so NaN
   results (`select_gillnet_one_mesh`, `select_trawl_one_mesh`); a third net and mesh size are
   ignored (`select_gillnet_three_nets`). Labels are read up to a `+`, and a `+` alone is NA
   (`select_gillnet_plus_group`, `select_trawl_plus_group`, `select_trawl_plus_only`).

### Parity

32 cases (`reference/cases/select.csv`): the examples and `test-selectivity.R`'s two tests
(`tilapia`, gillnet; `bream`, trawl), the quirks above, a small gillnet experiment, one length
class, and R's stops: no `midLengths`, none at all (`NULL[, 1]` is `NULL`, and `lm()` stops on
the lengths), no `type`, an unknown `type`, one column, fewer rows than classes, no log ratio
left, an infinite length. Every vector, coefficient and scalar is `CLOSE`, R's stops `EXACT`;
two inputs Rust rejects (an empty label, no `meshSizes`; see "Input validation") are checked
against what R does. All 850 values are bit-identical to R on aarch64 macOS (measured
2026-12-21 at TropFishR f64e2c1), and on wasm32 through JavaScript (#161). Every case also runs
through Python (`test_parity_prod_mod_select.py`) and JavaScript (`prodmod-select.test.mjs`).

Checked that the comparison can fail (2026-12-21): not clearing `lnSL` beyond the first full
retention fails five trawl cases, `select_trawl_unsorted` among them.

Unit tests (`selectivity::select`): hand-worked gillnet (`ln(n2/n1) = -6 + 0.5 L`) and trawl
(`SL = 1 / (1 + exp(10 - L))`) cases, zero catches, a negative `s2`, the slope read from the
standard error, the clearing by length, `abs(b)`, one mesh size, labels, and each stop.

## VPA

`vpa_age(ages, catch, params, options)` and `vpa_length(mid_lengths, catch, params, options)`
(`parrotfish_core::vpa`) port TropFishR's `VPA` (`R/VPA.R` at the pinned commit) and its helpers
`checkTerminal` (lines 760-789) and `lwUnitA` (lines 748-755): the age-based VPA and Pope's
cohort analysis of age composition data (lines 312-505), and the length-based VPA and Jones'
length-based cohort analysis of length-frequency data (lines 510-742). `vpa` is a new family
module: VPA is neither growth nor mortality estimation, and `VPA_boot` and the yield per recruit
methods that read its F at length will join it. `landings`, `sampleWeight` and `raiseBy`
(lines 249-265) raise the catch with `lfqRaise` first (see "lfqRaise" below, #109). `boot`
(`VPA_boot`) is in "VPA with boot" below; the plot is not ported. The bindings (#111) are
`parrotfish.vpa.vpa_age` and `vpa_length` in Python and `vpaAge` and `vpaLength` in JavaScript
("Python API", "WebAssembly API"), with `landings`, `sampleWeight` and `raiseBy` since #134;
`boot` is `parrotfish.vpa.vpa_boot` and `vpaBoot` (#140).

| R | Rust | Meaning |
| --- | --- | --- |
| `param$age` | `ages: AgeClasses` (`Numeric` or `Labels`, as `catch_curve_age`) | `vpa_age` |
| `param$midLengths` | `mid_lengths: &[f64]` | `vpa_length` |
| `param$catch` | `catch: Catch` (`Vector`, `Matrix`, `Frame`, as `catchCurve`) | A data frame is a matrix to `VPA` |
| `M`, `a`, `b`, `Linf`, `K` (from `param$par`, else `param`) | `VpaParams::m` (empty for `NULL`), `a`, `b`, `linf`, `k` (`None` for `NULL`) | `t0`, `C` and `ts` are read but not used |
| `catch_columns` | `VpaOptions::catch_columns` (0-based; `None` or empty for NA) | |
| `catch_unit` | `VpaOptions::catch_unit` (`Option<String>`, R's spellings) | |
| `catch_corFac`, `terminalF`, `terminalE` | `catch_cor_fac`, `terminal_f`, `terminal_e` (`None` or NaN for NA) | |
| `analysis_type`, `algorithm`, `plus_group`, `LW_unit` | `AnalysisType`, `Algorithm`, `plus_group`, `LwUnit` | R's defaults in `VpaOptions::with_terminal_e` and `with_terminal_f` |
| `classes.num`, `catch.cohort`, `FM_calc`, `Z`, `survivors_L1`, `survivors_L2`, `annualMeanNr`, `natLoss`, `meanBodyWeight`, `meanBiomassTon`, `yieldTon`, `catch_numbers` | `Vpa::classes_num`, `catch_cohort`, `fm_calc`, `z`, `survivors_l1`, `survivors_l2`, `annual_mean_nr`, `nat_loss`, `mean_body_weight`, `mean_biomass_ton`, `yield_ton`, `catch_numbers` | `catch_cohort` for age data, the weights for length data; `catch_numbers` is `plot_mat`'s `catch` row for age data |
| `plot_mat` | Not returned | The rows `survivors_l2`, `nat_loss`, `catch_numbers`, `fm_calc` (and the weights): the R runner checks it is that |
| `warning()`s, `writeLines()` | `Vpa::warnings` (`VpaWarning`), `Vpa::messages` (`VpaMessage`), with R's texts | |
| `landings`, `sampleWeight`, `raiseBy`, and `param$dates` | `VpaOptions::landings: Option<VpaLandings>` (`landings`, `sample_weight`: `PerGroup`; `raise_by`: `RaiseBy`; `dates`) | `None` for R's `NULL`; the dates are only used with landings |
| `res$raising` | `Vpa::raising: Option<Raising>` | With landings only |

The steps, in R's order:

1. `checkTerminal`: NA (or `NULL`) is not given; a value given has to be finite; `terminalF`
   has to be above 0 and wins, with a warning, over `terminalE`, which has to be in `(0, 1)`.
2. `lwUnitA`: `a / 1000` for `LW_unit = "g"`. With `landings` (lines 249-265): age data stop
   ("'landings' is only available for the length-based VPA/CA."), and so does a `catch_unit`;
   `lfqRaise(param, landings, sampleWeight, by = raiseBy, LW_unit = "kg")` raises the catch with
   `a` already in kg; a raised catch matrix with a date per column is summed per year,
   `t(rowsum(t(catch), format(dates, "%Y")))` (`raise::sum_per_year`: the years sorted, double
   sums over the samples in their order, as R's `rowsum_matrix`), a vector for one year, a matrix
   of the years for several. The catch: `res$catch`, a column of it, or
   `rowSums(na.rm = TRUE)` of several (`rnum::sum`). Then `a` and `b`, and `M`, are required,
   for age data too.
3. Age data: `classes.num` from `as.character(age)` up to a `+`; a vector of another length
   stops, a matrix of another diagonal length warns. `M_vec`: `M` if one per class, else its
   first value (with a message for several). `terminalE <- terminalF / (terminalF + M)` or
   `terminalF <- M * terminalE / (1 - terminalE)`, `terminalZ <- terminalF + M`, with the last
   `M`. A matrix without `catch_columns`: the real cohort `diag(catch)` (with a message), and the
   ages and `M_vec` cut to it. Then `catch_corFac` and `catch_unit` (thousands, millions; weights
   stop). The survivors of the last age with a catch, `C / E` (plus group) or `C / (E (1 -
   exp(-Z)))`; then Pope's `N(t) = (N(t+1) exp(M/2) + C(t)) exp(M/2)` and `F(t) = log(N(t) /
   N(t+1)) - M`, or the VPA's F of `F/Z (exp(Z) - 1) = C / N(t+1)` and `N(t) = N(t+1)
   exp(Z)`.
4. Length data: a matrix without `catch_columns` stops, a catch of another length stops; the
   class width is `classes.num[2] - classes.num[1]`, the class limits `L -/+ width / 2`, the last
   upper limit `Linf` with a plus group; `meanBodyWeight <- a ((L1 + L2) / 2)^b`; `catch_unit`
   (weights in kg or tonnes divided by the mean body weight); `dt <- (1/K) log((Linf - L1) /
   (Linf - L2))`. The survivors of the last class `C / E` or `C / (E (1 - exp(-Z dt)))`; Jones'
   `N(L1) = (N(L2) H + C) H` with `H = ((Linf - L1) / (Linf - L2))^(M / 2K)`, `F/Z = C / (N(L1) -
   N(L2))` and `F = M (F/Z) / (1 - F/Z)`; or the VPA's F of `F/Z (exp(Z dt) - 1) = C / N(L2)`.
5. Both: `Z <- M + F`, `annualMeanNr` (the deaths over Z, the last class's survivors over its
   Z), `survivors_L2` (the next class's survivors, 0 for the last), `natLoss`, and for length
   data the biomass and yield in tonnes.

The VPA's F comes from `optimise(Fcalc, c(0, 100))` (`roptim::optimize`, R's default `tol`) for
`algorithm = "new"`, and for `"old"` from Sparre and Venema's trial and error: for steps of 0.1
down to 1e-7, F runs over `seq(F, 10, step)` until the right-hand side passes the left, then goes
back one step. R builds that `seq()` (up to 10^8 values); `vpa::seq_by` generates R's values
(`pmin(from + (0:n) by, 10)`, `n = as.integer((10 - from)/by + 1e-10)`) one at a time.

### R behaviour reproduced on purpose

1. **The real cohort's terminal values come from the last `M` of all the ages** (lines 332-339,
   before the cut at lines 351-357): with `M` per age and a cohort shorter than the ages, the
   last age of the cohort gets `terminalF` (or `terminalE`) from another age's `M`
   (`vpa_whiting_m_vector`, `vpa_age_cohort_short`).
2. **Jones' last F is `M E / (1 - E)`** (line 627), not `terminalF`: with `terminalF`, `E = F /
   (F + M)` and the last F is `F` only up to rounding (`vpa_hake_terminal_f_ca`).
3. **The old length-based algorithm takes `exp(F + M) * dt - 1`** (line 654), where the new one
   and the survivors take `exp((F + M) * dt)`: its F solves another equation (`vpa_hake_old`).
   Taking `exp((F + M) * dt)` fails `vpa_hake_old` and `vpa_hake_old_noplus`.
4. **The old algorithm stops below 10**: `seq()` ends at 10, so an F above it ends one step of
   1e-7 below 10 (`vpa_age_high_f_old`); the new one finds it in `c(0, 100)` (`vpa_age_high_f`).
5. **`optimise()` of NA values**: a missing catch (or survivors) makes `Fcalc` NA; R's `fcn1`
   replaces it by `DBL_MAX` and warns at each evaluation, and Brent's search over a constant ends
   near 100 (`vpa_age_middle_na`, `vpa_length_trailing_na`, `vpa_hake_above_linf`). The old
   algorithm's `if (LHS - RHS < 0)` stops instead (`vpa_age_middle_na_old`), as it does for
   `M = 0` (`0/0` at `F = 0`, `vpa_age_m_zero_old`).
6. **One class**: `(n - 1):1` is `0:1`. Index 0 reads and writes nothing in the cohort
   analysis, and index 1 then overwrites the class's survivors with NA (`vpa_age_one_class_ca`;
   Jones' F is still `M E / (1 - E)`, `vpa_length_one_class`). The VPA stops at index 0:
   `optimise()` of an empty value ("invalid function value in 'optimize'") or the old
   algorithm's `if()` of one ("argument is of length zero"): `Error::VpaOneClass`. Without a plus
   group one length class has no width, and `if (NA > Linf)` stops.
7. **The last class with a catch**: `lastLengthClass` is the last class whose catch is not NA.
   For age data the survivors start there (`vpa_age_trailing_na`); for length data they start at
   the last class anyway, so the VPA of a catch whose last value is missing takes NA survivors
   and every F from `DBL_MAX` (`vpa_length_trailing_na`). No catch at all makes it `-Inf` (R
   warns in `max()`), which stops the loops `(lastLengthClass - 1):1` ("result would be too long
   a vector", `Error::VpaNoCatch`); Jones' cohort analysis does not use it and returns NA.
8. **`a` and `b` are required for age data**, which does not use them (line 304).
9. **The classes go through `as.character()`** (15 significant digits) and are cut at a `+`:
   `0.1 + 0.2` is 0.3 (`vpa_length_digits`), `"7+"` is 7, as in `catchCurve`.
10. **`log()` of a negative number warns**: classes above `Linf` make `t_L1`, `t_L2` (computed,
   not used) and `dt` NaN, one "NaNs produced" per `log()` call; `upperLength[n] > Linf` prints
   R's message (`vpa_hake_above_linf`).
11. **The weights of a catch in weight divide by the mean body weight at the class's centre**
   (`a ((L1 + L2) / 2)^b`, the FAO manual's), not Beyer's mean over the class (commented out in
   R).
12. **With landings, the catch is summed per year only for a matrix with a date per column**:
   a catch vector (`hake`, `vpa_landings_hake`) stays one raised sample, a matrix without dates
   stays a matrix of samples, which needs `catch_columns` (`vpa_landings_no_dates`,
   `vpa_landings_no_dates_matrix`), and fewer dates than samples leave it unsummed
   (`vpa_landings_dates_short`). Several years make a matrix of the years, which needs
   `catch_columns` too (`vpa_landings_two_years`); their columns are the years sorted, not the
   samples' order (`vpa_landings_two_years_column`).
13. **A raised data frame is a matrix**: `lfqRaise`'s `as.matrix()`, so a column beyond it stops
   with "subscript out of bounds", not "undefined columns selected"
   (`vpa_landings_frame_column_out`).
14. **No `catch_unit` warning with landings** (lines 379, 583): the raised catch is in numbers.
   `lfqRaise`'s stops come before `VPA`'s check of `a` and `b`: without them and without
   `sampleWeight` `lfqRaise` stops (`vpa_landings_no_ab`); with measured sample weights it raises
   and `VPA` then stops (`vpa_landings_no_ab_weight`).

`res$a` in R matches `res$age` partially when the data has no `a` (and `res$par$a` matches
`par$agemax`), so R finds an `a` that is the ages (`vpa_whiting_a_partial`) and goes on. Rust's
`VpaParams` has no names to match: the caller gives `a`, and the case passes it as NaN, which age
data does not use. `analysis_type` and `algorithm` other than R's values (R: an undefined
`FM_calc`, or F = 0), and `terminalF` or `terminalE` of several values (R: `checkTerminal`
stops), are not representable (`AnalysisType`, `Algorithm`, `Option<f64>`).

### Parity

89 cases (`reference/cases/vpa.csv`): `VPA`'s four examples (`whiting` age VPA and Pope's CA,
`hake` length VPA and Jones' CA), `test-VPA.R`'s calls (`LW_unit = "g"`, `checkTerminal`'s
stops), the real cohort of a data frame and a matrix, several columns (with a missing value),
the old algorithm (age and length, the cap at 10), `plus_group = FALSE`, `terminalF`, both
terminal values, `catch_corFac`, every `catch_unit` (R's spellings, weights, unknown units),
`M` per class and of another length, parameters in `par`, missing `a`, `b`, `M`, `Linf`, every
`catch_columns` stop, numeric ages, a single class, missing catches, a cohort longer or shorter
than the ages, `M = 0`, classes above `Linf`, and mid-lengths through 15 digits. R writes the
inputs it used, every output, its warnings and what it prints. Every output is `CLOSE`, R's
warnings, printed messages and errors `EXACT`, word for word and in order. Every value (5602)
is bit-identical to R on x86_64 Linux (`rust:1.97.1-bookworm` in Docker, as CI) and on aarch64
macOS (measured 2026-12-15).

25 more cases (#109) give `landings`: `VPA`'s example with landings (`synLFQ7` with a plus
group, the VPA and Jones' CA), `test-lfqRaise.R`'s calls (constant and doubled landings, the
`catch_unit` and age-data stops), `raiseBy = "year"` (one year, and two years with named
landings in another order), measured sample weights, `catch_corFac`, landings of 0, two years
(without `catch_columns`, with two columns, with the second year's column, the years
interleaved), `hake`'s catch vector, a catch matrix and data frame without dates, fewer dates
than samples, no `a` and `b` (with and without sample weights), and `lfqRaise`'s stops. The raising
table is compared too, at `lfqRaise`'s tiers. Every value (13984 with the 89 above) is
bit-identical to R on aarch64 macOS (measured 2026-12-15), and on wasm32 and through Python
(#134, measured 2026-12-17).

## lfqRaise

`lfq_raise(mid_lengths, dates, catch, options)` (`parrotfish_core::vpa`, `src/vpa/raise.rs`)
ports TropFishR's `lfqRaise` (`R/lfqRaise.R` at the pinned commit): it raises the sampled numbers
of fish per length class to the total catch, multiplying each sample (or every sample of a
year) by the landings in kg over the weight of the sample(s). `VPA(landings = )` calls it (see
"VPA"). It lives in `vpa`, the one family that uses it. The bindings (#134) are
`parrotfish.vpa.lfq_raise` in Python and `lfqRaise` in JavaScript ("Python API", "WebAssembly
API"); they return the raised catch and the raising table, not an `LfqData`.

| R | Rust | Meaning |
| --- | --- | --- |
| `lfq$midLengths`, `lfq$dates`, `lfq$catch` | `mid_lengths: &[f64]`, `dates: Option<&[NaiveDate]>` (any length), `catch: Catch` | A data frame is a matrix (`as.matrix`) |
| `landings`, `sampleWeight` | `RaiseOptions::landings`, `sample_weight` (`PerGroup`: values with R's `names()` or none; `None` for `NULL`) | |
| `by` | `RaiseOptions::by` (`RaiseBy::Sample`, `Year`) | `FromStr` takes R's names, without partial matching |
| `a`, `b` (the argument, else `lfq$par$a`, else `lfq$a`) | `RaiseOptions::a`, `b` (`None` for `NULL`) | The caller resolves them; `VPA` passes `VpaParams`' |
| `LW_unit` | `RaiseOptions::lw_unit` (`LwUnit`) | |
| `lfq$catch` | `Raised::catch` (`RaisedCatch::Vector` for a vector, else `Matrix`) | |
| `lfq$raising` (`sample` or `year`, `landings`, `sampleWeight`, `estimated`, `factor`) | `Raised::raising` (`Raising::by`, `group`, `landings`, `sample_weight`, `estimated`, `factor`) | |

The steps, in R's order:

1. The catch as a matrix (a vector is one column); its rows have to be the length classes.
2. The groups: each sample, named by its date (`as.character`, `YYYY-MM-DD`) when there is one
   date per sample, else by its number; or (`by = "year"`, which needs a date per sample) the
   years `format(dates, "%Y")`, sorted as text, each sample in its year's group.
3. `matchGroups` for `landings`: one value per group, then for `by = "year"` named values matched
   to the years (`x[groupNames]`, the first of each name), then finite and `>= 0`.
4. The sample weights: measured (`matchGroups` again), or `a * midLengths^b` with `a` in kg
   (`lwUnitA`), `colSums(catch * w, na.rm = TRUE)` per sample and `tapply(..., sum)` per group
   (both `rnum::sum`, R's long double sums, missing products left out). `a` and `b` are needed
   only here.
5. A group with weight 0 but positive landings stops, naming the groups. `factor` is
   `landings / sampleWeight`, or 0 where the weight is not positive; each count is multiplied by
   its group's factor (`sweep`), a missing count staying missing.

### R behaviour reproduced on purpose

1. **The samples are named by their numbers unless there is a date per sample**
   (`lfqraise_no_dates`, `lfqraise_dates_short`, and `lfqraise_no_dates_no_fish` in the stop).
2. **By sample, the names of `landings` are ignored** (`lfqraise_toy_sample_named`); by year
   they are matched to the years whatever their order (`lfqraise_toy_year_reordered`, and
   `lfqraise_toy_sample_weight_year` for `sampleWeight`), and unnamed values are taken in the
   order of the sorted years, not of the samples (`lfqraise_toy_year_unnamed`). The number of
   values is checked before the names.
3. **A missing count is left out of the estimated weight and stays missing**
   (`lfqraise_catch_na`); a measured weight of 0 with no landings gives factor 0
   (`lfqraise_toy_zero_weight`, `lfqraise_toy_no_fish_zero`).
4. **`a` and `b` are needed only to estimate the weights** (`lfqraise_toy_no_par_with_weight`);
   the arguments win over `lfq$par`, which wins over `lfq` (`lfqraise_toy_args_over_par`,
   `lfqraise_toy_lfq_ab`).
5. **A vector stays a vector, a data frame becomes a matrix** (`lfqraise_vector`,
   `lfqraise_frame`).

### Parity

38 cases (`reference/cases/lfqraise.csv`): `lfqRaise`'s two examples (`synLFQ7` by sample and
for the year), `test-lfqRaise.R`'s calls and stops, and one case per behaviour above, with
fractional `b` and landings for the long double sums, by sample and by two years. The raising
table's groups, its first column's name, `estimated`, whether the raised catch is a vector or a
matrix, and R's errors are `EXACT`; the raised catch and the table's numbers `CLOSE`. Every
value (2297) is bit-identical to R on aarch64 macOS (measured 2026-12-15), and on wasm32 and
through Python (#134, measured 2026-12-17).

## VPA with boot

`vpa_boot(lfq, boot, options)` (`parrotfish_core::vpa`, `src/vpa/boot.rs`) ports
`VPA(param, boot = boot, ...)` (`R/VPA.R`, lines 231-239, which hand over to the internal
`VPA_boot`, `R/VPA_boot.R`, lines 4-93) with `bootLfq` (`R/lfqBoot_internal.R`, lines 198-247,
shared with `catch_curve_boot` in `src/boot.rs`), `bootGrowthPar` (lines 251-259),
`bootUniSummary` (lines 264-284), `bootAddPars` (lines 291-313), `bootSkipWarning` (lines
319-329) and `checkSampledLfq` (`R/lfqRaise.R`, lines 156-165), at the pinned commit. For each
resample of a bootstrapped assessment, it makes the resampled length-frequency data again from
the resample's seed, optionally raises it to the landings (`lfq_raise`), sums it to one year,
adds a plus group at the resample's `Linf`, and runs `vpa_length` with the resample's growth
parameters, natural mortality and fishing mortality as `terminalF`.

| R | Rust | Meaning |
| --- | --- | --- |
| `param` | `lfq` (`&LfqData`) | The length-frequency data the growth parameters were bootstrapped from |
| `boot$seed`, `bootRaw$Linf`, `K` | `boot: &[BootResample]` (`crate::boot::BootResample`, also re-exported in `mortality`) | `C` and `ts` are not used |
| `natMort` (column name), `bootRaw$FM` | `VpaBootOptions::nat_mort`, `fm` (`Vec<f64>`) | One value per resample; NaN for R's NA |
| `param$par$a`, `param$par$b` (else `param$a`, `param$b`) | `VpaBootOptions::a`, `b` (`Option<f64>`) | `None` for R's `NULL` (stops) |
| `catch_unit`, `catch_corFac`, `LW_unit`, `analysis_type`, `algorithm` | `catch_unit`, `catch_cor_fac`, `lw_unit`, `analysis_type`, `algorithm` | R's defaults in `VpaBootOptions::new` |
| `landings`, `sampleWeight`, `raiseBy` | `VpaBootOptions::landings: Option<VpaBootLandings>` (`landings`, `sample_weight`, `raise_by`) | `None` for R's `NULL` |
| `yearSel`, `yearCombine`, `binSize`, `CI` | `year_sel`, `year_combine`, `bin_size`, `ci` | Empty `year_sel`, `FALSE`, `None`, 95 |
| `bootRaw$N`, `bootRaw$B` | `VpaBootResample::n`, `b` | NaN when skipped |
| `misc$FMvecVPA[[x]]` (`midLengths`, `FM`) | `VpaBootResample::fm_vec: Option<VpaFmVec>` (`mid_lengths`, `fm`) | `None` when skipped |
| `plus_group` (passed to `VPA`) | `VpaBootResample::plus_group: Option<bool>` | `None` when skipped before `bootLfq` |
| `skip` (internal) | `VpaBootResample::skip: Option<VpaSkipReason>` | `MNotAvailable`, `FmNotAvailable`, `VpaFailed`; R's text via `VpaSkipReason::r_name` |
| `VPA`'s warnings | `VpaBootResample::warnings: Vec<VpaWarning>` | In R's order, also when `VPA` then stops; `CatchUnitMissing` muffled |
| `maxDen`, `median`, `CI` of `N` and `B` | `VpaBoot::n`, `b` (`BootUniSummary`) | See "bootUniSummary" |
| `checkSampledLfq` non-integer warning, `bootSkipWarning` | `VpaBoot::non_integer_catch`, `VpaBoot::skip_warning()`, `VpaBoot::r_warnings()` | R's warnings, word for word and in order |

The steps, in R's order:

1. Before any resample (lines 11-31): check `nat_mort` and `fm` have one value per resample,
   require `a` and `b` (`VpaMissingLengthWeight`), flag counts more than `1e-8` from `round()`
   (`checkSampledLfq`, `non_integer_catch`), and with `landings` reject a `catch_unit`
   (`VpaLandingsWithCatchUnit`).
2. For each resample `x` (lines 39-87):
   - Non-finite `M` skips with `"M not available"` (lines 43-46); non-finite or `<= 0` `FM`
     skips with `"FM not available or <= 0"` (lines 47-50), both before `bootLfq`.
   - `bootLfq` (`boot::boot_lfq`, `R/lfqBoot_internal.R`, lines 198-247): `set.seed(seed)`,
     `lfqResample(lfq)`, with `landings` `lfqRaise` of every sample (estimating sample weights
     from each resample unless measured), `yearSel` subsetting, `catch_corFac` scaling (one
     value or one per selected sample), `lfqModify(vectorise_catch = TRUE, bin_size = binSize)`
     (re-bin, drop check, aggregate per year), and one year as a vector or several summed with
     `rowSums()` (`rnum::sum`) when `yearCombine` is true.
   - Plus group at `Linf` (lines 58-66): `interval <- midLengths[2] - midLengths[1]`,
     `upperLength <- midLengths + interval / 2`; if `Linf < max(upperLength)` (stops on NA:
     `VpaBootPlusGroup`), `pg <- midLengths[which.min(abs(upperLength - floor(Linf)))]` and
     `lfqModify(lfqx, plus_group = pg)` (`lfq::plus_group_of_vector`) with `plus_group = TRUE`,
     else `FALSE`.
   - `VPA` (lines 68-82): `vpa_length_conditions` with `t0 = 0`, `terminalF = FM`,
     `catch_unit`, `analysis_type`, `algorithm`, `plus_group`, `LW_unit`. `CatchUnitMissing` is
     muffled; other warnings are kept even when `VPA` stops, and a stopping `VPA` skips the
     resample (`"VPA failed"`).
   - `N[x] <- sum(v$annualMeanNr, na.rm = TRUE)` and
     `B[x] <- sum(v$meanBiomassTon, na.rm = TRUE)` (`rnum::sum` over non-NaN values), and
     `FMvecVPA[[x]]` (lines 84-86).
3. `bootSkipWarning` and `bootAddPars`: `boot_uni_summary` of `N` and `B` with `CI` (lines
   89-92).

### R behaviour reproduced on purpose

1. **Skipped resamples are never made** (lines 43-50): a resample with non-finite `M` or
   non-finite / `<= 0` `FM` skips before `bootLfq`, so errors in `bootLfq` or the plus group
   (several years without `yearCombine`, a missing `Linf`) do not stop R when every resample is
   skipped (`vpaboot_all_skipped`). `M` is checked before `FM` (`vpaboot_skips`).
2. **Landings raise every sample before `yearSel`, while `catch_corFac` scales the selected
   samples** (`R/lfqBoot_internal.R`, lines 206-228; `vpaboot_alba_year_landings`). A missing
   `catch_corFac` after the first turns that sample's counts to NA, which `lfqModify` replaces
   with 0 (`vpaboot_alba_corfac_samples`); a missing first value skips scaling altogether.
3. **The plus group compares `Linf` with `max(upperLength)`, then picks the upper limit nearest
   `floor(Linf)`** (lines 58-62): `Linf` equal to `max(upperLength)` gets no plus group
   (`vpaboot_skips`), while `Linf` just below it makes the last class a plus group without
   merging any class (`vpaboot_bin3_last_class`). Ties take the first minimum (`which.min`).
4. **The plus group runs outside `try()`, and goes through 15 significant digits** (lines
   60-62): a missing `Linf` or a single length class (where `midLengths[2]` is NA) stops R
   (`vpaboot_linf_na`, `vpaboot_one_length_class`), and a `binSize` whose mid-lengths do not
   round-trip through `as.numeric(as.character(pg))` stops in `lfqModify`
   (`vpaboot_plus_group_digits`) instead of skipping the resample.
5. **Only `VPA` is inside `try()`, and its warnings before a stop are not muffled** (lines
   71-82): an unknown `catch_unit` skips every resample (`vpaboot_unknown_unit`), one length
   class after the plus group skips in VPA (`vpaboot_skips`, `vpaboot_linf_below_data_vpa`) but
   succeeds with `N = 0, B = 0` in Jones' cohort analysis (`vpaboot_skips_ca`,
   `vpaboot_linf_below_data`, where `sum(NA, na.rm = TRUE)` is 0), and warnings raised before a
   stop (`max()` of no catch for one class with `catch_unit = "kg"`, `vpaboot_one_class_kg`;
   `optimise()`'s 210 warnings for `catch_corFac = 0`, `vpaboot_zero_catch`) pass through while
   `"did not specify catch_unit"` is muffled.
6. **`bootSkipWarning` sorts skip reasons alphabetically** (`table(r)`,
   `R/lfqBoot_internal.R`, line 322): `"FM not available or <= 0"`, `"M not available"`,
   `"VPA failed"`.
7. **`binSize` with one sample stops** (`vpaboot_one_sample_bin`), as in
   `catchCurve(boot = )`, while one sample without `binSize` works without `yearCombine`
   (`vpaboot_one_sample`).

### Parity

36 cases (`reference/cases/vpa_boot.csv`): `test-bootstrap-assessment.R`'s calls on `alba` with
and without `landings` and its `catch_unit` stop, all 200 resamples (`CI = 90`), cohort
analysis, the old algorithm, `catch_unit` (`'000`, `kg`, unknown), `catch_corFac` (scalar,
per-sample with NA, wrong length, zero), `LW_unit = "g"` with landings, `yearSel` (with and
without landings, missing year, several years), `binSize` (2, 3, and 1.1 for 15-digit
rounding), `raiseBy = "year"`, measured sample weights, non-integer counts, one sample (with
and without `binSize`), missing `a`/`b`, one length class, `Linf` below the first class (CA and
VPA), and hand-crafted boots reaching every skip reason and plus-group position. R's runner
reads `skip` and the `plus_group` passed to `VPA` by `trace()`. Every skip reason, plus-group
flag, length-class count, warning (in order) and error is `EXACT`; each resample's N, B,
mid-lengths and F at length, the medians and CIs are `CLOSE`; `maxDen` is `EXACT` (with the
same fallback to R's resamples as `catchcurve_boot` if a column ever differs in the last bits;
not needed). Every value (8736) is bit-identical to R on aarch64 macOS (measured 2026-12-17).

## predict_mod (ypr)

`predict_mod_ypr(&YprParams, &YprOptions)` ports `predict_mod(param, type = "ypr", ...)`
(`R/predict_mod.R`, lines 335-605 at the pinned commit) with its helpers `ypr` (`R/ypr.R`,
knife-edge selection), `ypr_sel` (`R/ypr_sel.R`, a selection ogive) and `lwUnitA` (`R/VPA.R`):
Beverton and Holt's yield and biomass per recruit for each fishing mortality and each length or
age at first capture, the reference points of each, and the state at the current exploitation.
Thompson and Bell (`type = "ThompBell"`) is `predict_mod_thomp_bell` (see "predict_mod
(ThompBell)"), and `boot` is `predict_mod_boot` (see "predict_mod with boot"). Not ported: the plot, the progress bar and
the printed messages. The bindings (#123) are `parrotfish.prediction.predict_mod_ypr` in Python
and `predictModYpr` in JavaScript ("Python API", "WebAssembly API"); with `boot`,
`predict_mod_boot` and `predictModBoot` (#147).

| R | Rust | Meaning |
| --- | --- | --- |
| `param$Linf`, `Winf`, `K`, `t0`, `M`, `a`, `b`, `tr`, `Lr`, `tc`, `Lc`, `midLengths` | `YprParams` (`k`, `m`: `f64`; the others `Option`) | `None` is an element missing from the list (`NULL`), NaN one that is `NA` |
| `FM_change`, `E_change` | `YprOptions::fm_change`, `e_change` (`Option<Vec<f64>>`) | `None` (or a single NA) is R's default `NA` |
| `Lc_change`, `tc_change` | `lc_change`, `tc_change` | |
| `s_list` | `s_list: Option<SelectivityParams>` | `None` is `NA`, or a list of one element (`length(s_list) == 1`) |
| `curr.E`, `curr.Lc`, `Lmin`, `Lincr` | `curr_e`, `curr_lc`, `lmin`, `lincr` (`Option<f64>`) | |
| `LW_unit` | `lw_unit: LwUnit` (`Kg`, `G`; `from_str` of R's names) | VPA's type (`vpa::LwUnit`, re-exported as `prediction::LwUnit`): one Rust type for `lwUnitA` |
| `FM_relative` | `fm_relative: bool` | R stops for `TRUE` |
| `FM_change`, `Lc`, `tc` | `Ypr::fm_change`, `lc`, `tc` | |
| `list_Lc_runs` | `Ypr::runs: Vec<YprRun>` (`fm`, `e`, `ty`, `ly`, `wy`, `y_r_rel`, `b_r_rel`, `y_r`, `b_r`, `b_r_percent`) | A column R leaves out is `None` |
| `df_Es` | `Ypr::ref_points: Vec<YprRefPoints>` (`lc`, `tc`, `f01`, `fmax`, `f05`, `e01`, `emax`, `e05`) | |
| `currents` | `Ypr::currents: Option<YprCurrents>` | |

The steps, with their lines in `predict_mod.R`:

1. Line 335, `lwUnitA`: `a / 1000` for `LW_unit = "g"`; `match.arg` stops for another unit.
   Line 341: `FM_relative` stops.
2. Lines 344-351: `t0` defaults to 0; `Winf <- a * Linf^b` when `Linf`, `a` and `b` are all
   in `param`, whatever `Winf` says.
3. Lines 358-372: `FM_change <- seq(0, 10, 0.1)` when neither it nor `E_change` is given;
   else, when only `E_change` is and it has other than one value, `E_change[E_change <= 0.9]`
   and `FM_change <- (E_change * M) / (1 - E_change)`.
4. Lines 375-381: `tr` or `Lr` (R stops without either); with `Linf`, the other from `VBGF`.
5. Lines 385-400: `tc` and `Lc` from `param`, and with `Linf` each from the other by `VBGF`,
   and `tc_change` and `Lc_change` likewise; `tc <- c(tc, tc_change)`, `Lc <- c(Lc,
   Lc_change)`. A run per `Lc`, or per `tc` when `Lc` is empty (line 422).
6. Lines 431-446, without `s_list`: `ypr(param, FM_change)` with knife-edge selection at the
   run's `tc`.
7. Lines 448-487, with `s_list`: the length classes `as.numeric(as.character(midLengths))`,
   else `seq(Lmin, Linf * 0.98, Lincr)` (`Lmin` 1, `Lincr` 2 by default); `P <-
   select_ogive(s_list, Lt, Lc = Lci)`; `ypr_sel(param, FM_change, Lt, P)`; `Y_R` and `B_R`
   the relative values times `Winf * exp(M * (tr - t0))`, from the left.
8. Lines 496-504: the virgin biomass `B_R[FM_change == 0]`, else at `min(FM_change)`; `B_R.percent
   <- round((B_R / Bv_R) * 100, digits = 1)` (`rnum::round`).
9. Lines 507-531: `Ty`, `Ly` and `Wy`, each left out when R's is `numeric(0)`.
10. Lines 537-552: `Nmax <- which.max(Y_R.rel)`, `N01` the derivative nearest a tenth of the
    first up to `Nmax`, `N05` the biomass percentage nearest 50; `F01`, `Fmax`, `F05` and the
    `E` at them.
11. Lines 574-604: with `curr.E` and `curr.Lc`, `curr.tc <- VBGF(L = curr.Lc)`, `curr.F <- (M
    * curr.E)/(1 - curr.E)`, and `ypr` (knife edge, for no `s_list` or a `"knife_edge"` one)
    or `ypr_sel` with the ogive moved to `curr.Lc`.

`ypr` (lines 109-154 of `ypr.R`) computes `S = exp(-K (tc - t0))` (knife edge) or `exp(-K (t -
t0))` at given ages, `Z`, the biomass `br`, the yield `yr = br F`, the relative yield `ryr`,
the relative biomass `rbr = Ox/Ol` and its derivative, recycling a scalar against a vector as R
does. `ypr_sel` (lines 103-211 of `ypr_sel.R`) takes the ages of the class bounds (`VBGF(L =
)`), the reduction factor of each class `r = S2^x / S1^x`, its running product `G` and their
derivatives, and `ypr` at the lower and upper bounds, then cumulates `P (G[i-1] Y_1[i] - G[i]
Y_2[i])` over the classes.

### R behaviour reproduced on purpose

1. **`Lc` is never taken from `s_list`** (lines 389-390): `"L50" %in% s_list` tests the list's
   values, not its names, so a run needs `tc`, `Lc` or their changes in `param` and the
   arguments (`ypr_no_tc_lc`; `lc_is_never_taken_from_s_list`).
2. **A single `E_change` is not used** (`length(E_change) != 1`, line 369): `FM_change` stays NA,
   every yield is NA and `which.max` finds nothing (`ypr_e_change_single`). Above 0.9 is dropped,
   an NA kept (`E_change[NA]` is NA), and `FM_change` wins over `E_change`
   (`ypr_e_change_cut`, `ypr_fm_and_e_change`).
3. **Any `s_list` of more than one element runs the ogive, a `"knife_edge"` one too, but the
   currents take `ypr` for it** (lines 432, 449, 585-591): `ypr_s_list_knife_edge`. An `s_list`
   of one element is knife edge (`ypr_s_list_length_one`).
4. **`tc[i]` past the end of `tc` is NA, of an empty `tc` `NULL`** (lines 425-426): with both
   `Lc_change` and `tc_change`, the runs follow `Lc` and a shorter `tc` gives NA ages (NA `Ty`,
   `Ly`, `Wy` with the ogive, `ypr_tc_shorter_ogive`; an NA yield with the knife edge, which
   stops R, `ypr_tc_shorter_knife`).
5. **The virgin biomass is the biomass at each `FM` of 0, else at each equal to the smallest
   `FM`** (lines 496-501): two zeros give two values, which `B_R / Bv_R` recycles
   (`ypr_fm_two_zeros`), and an NA `FM` compares NA, which adds an NA (`ypr_fm_na`, where R warns
   "longer object length is not a multiple of shorter object length").
6. **What R computes from `NULL` is left out** (lines 519-531): without `Winf` there are no
   `Wy`, `Y_R`, `B_R`, `B_R.percent` or `F05` (`ypr_no_winf`, `ypr_no_winf_ogive`), without `tr`
   (`Lr` and no `Linf`) no `Y_R` or `B_R` (`ypr_lr_no_linf`), without `Linf` no `Ly`; R stops
   where a data frame gets an empty column (the currents without `Winf`,
   `ypr_no_winf_currents`).
7. **`ypr` with `t` whose first age is NA is the knife edge** (`is.na(t[1])`, `ypr.R` lines
   115-116): `ypr_sel` then reads its one value per fishing mortality and NA beyond.
8. **`ypr_sel` skips what is missing**: `G[x1] <- prod(G[x1-1], r[x1], na.rm = TRUE)` multiplies
   in double, a missing factor counting as 1; `G.dev` sums `r.dev[x2b] * prod(r[1:x2a][-x2b],
   na.rm = TRUE)` with `sum(na.rm = TRUE)`, each `prod()` of a vector in long double
   (`rnum::prod_na_rm`); the relative yield is `cum_Y_R.rel[length(nonNA)]`, which is the last
   non-missing value, since a cumulated sum stays NaN once it is; the relative biomass the last
   non-missing `rbr` of the lower bounds. Classes past `Linf` have NaN ages and factors (R warns
   "NaNs produced", `ypr_ogive_past_linf`).
9. **The ogive's lengths are written to 15 significant digits** (`as.numeric(as.character(
   midLengths))`, lines 450-455; `ypr_midlengths_ascharacter`).
10. **`param`'s `Lc` and `tc` come first in R's result** (`c(res, list(..., Lc, tc))`, line
    567): `res$Lc` finds `param$Lc`. The reference runner writes `predict_mod`'s own, the last
    of each name, which `Ypr::lc` and `tc` are (`ypr_tc_in_param`, `ypr_lc_in_param`).
11. **`exp()` of one value is C's, of several R's**, as for `VBGF` (`Lc_change` from one
    `tc_change`, `ypr_tc_change_single`; from several, `ypr_tc_change_vector`); `log()` is C's,
    `^` R's (`rnum::pow`).

### Parity

Measured on the 49 cases (50159 values: `FM_change`, `Lc`, `tc`, every column of every run,
`df_Es` and `currents`), all within `CLOSE`: every value bit-identical on aarch64 macOS (the
glibc port), measured 2026-12-15 at TropFishR f64e2c1. 10 cases are R's stops. Taking the
ogive for the currents of a `"knife_edge"` `s_list` fails `ypr_s_list_knife_edge` and
`ypr_lognormal`.

## stock_sim

`stock_sim(&StockParams, &StockSimOptions)` ports `stock_sim(param, age_unit, stock_size_1,
plus_group)` (`R/stock_sim.R`, lines 81-312 at the pinned commit): from the number in the first
age or length class and the fishing mortality of each class, the numbers, deaths, catch, yield,
biomass and value per class and their totals. `predict_mod`'s Thompson and Bell model runs it
for every fishing mortality (see "predict_mod (ThompBell)").

| R | Rust | Meaning |
| --- | --- | --- |
| `param$age`, `param$midLengths` | `StockParams::classes: StockClasses` (`Ages`, `AgeLabels`, `MidLengths`) | R takes the age steps for a list with `age`, the length steps for one with `midLengths` |
| `param$meanWeight`, `meanValue`, `FM`, `Z`, `M` | `mean_weight`, `mean_value`, `fm`, `z`, `m` (`Option<Vec<f64>>`) | `None` is an element missing from the list (`NULL`), NaN a value that is `NA`; `M` has one value or one per class |
| `param$Linf`, `K`, `t0`, `tc`, `Lc`, `Lmat`, `wmat`, `a`, `b` | `linf`, `k`, `t0`, `tc`, `lc`, `lmat`, `wmat`, `a`, `b` (`Option<f64>`) | `t0`, `tc` and `Lc` are read by `predict_mod` only |
| `param$par` | `par: Option<StockPar>` (`fm`, `z`, `m`, `linf`, `k`, `t0`, `tc`, `lc`, `lmat`, `wmat`, `a`, `b`) | `None` for a list without `par` (`"par" %in% names(res)`); its `FM`, `Z`, `M`, `t0`, `tc` and `Lc` are read by `predict_mod` only |
| `age_unit` | `StockSimOptions::age_unit: AgeUnit` (`Year`, `Month`; `from_str` of R's names) | |
| `stock_size_1` | `stock_size_1: Option<f64>` | `None` or NaN is R's `NA`: 1000 |
| `plus_group` | `plus_group: Option<usize>` | The age class counted from 0 (R's row index less 1) |
| `dt`, `N`, `dead`, `C`, `Y`, `B`, `SSB`, `V` | `StockSim::dt`, `n`, `dead`, `c`, `y`, `b`, `ssb`, `v` | `dt` is `None` for length data, `ssb` for age data; a vector R leaves `numeric(0)` is empty |
| `totals` (`totC`, `totY`, `totV`, `meanB`, `meanSSB`) | `StockSim::totals: StockTotals` (`tot_c`, `tot_y`, `tot_v`, `mean_b`, `mean_ssb`) | `mean_ssb` is `None` for age data |

`stock_sim` returns what it computes, not R's copy of `param` in front of it (with a plus
group, R's copy is cut to the classes up to it and its last age gets a `+`).
`prediction::stock_sim::Stock` (`pub(super)`) holds `classes.num` and `a` for a `param` list and
runs the simulation with a given `FM` and `Z`, as `predict_mod` sets them (`param.loop$FM <-
...; param.loop$Z <- ...`) before each call.

The steps, with their lines in `stock_sim.R`:

1. Lines 89-96: `FM <- res$FM`; with `M` in `param`, `Z <- FM + M`; else `Z <- res$Z` and `nM
   <- mean(Z - FM, na.rm = T)` (`rnum::mean`).
2. Lines 98-102: `classes.num`, the ages or mid-lengths through `as.character()` and
   `as.numeric()` of what stands before a `+` (`vpa::age_classes_num`, VPA's).
3. Age data, lines 105-148: `dt <- c(diff(classes.num), NA)`, times `1/12` for months; `N[1]`
   is `stock_size_1` and `N[x] <- N[x-1] * exp(-Z[x-1] * dt[x-1])`; `dead <- c(abs(diff(N)),
   NA)`; `C <- dead * (FM / Z)`; `Y <- C * meanWeight`; `B <- dead / (Z * dt) * meanWeight`;
   `V <- Y * meanValue`; the totals are `sum(na.rm = TRUE)` (`rnum::sum` of what is not NaN),
   `meanB <- sum(B * dt) / sum(dt)`.
4. Age data with `plus_group`, lines 151-196: the classes up to it; in its row `dead <- N`,
   `C <- (FM / Z) * N`, `Y <- meanWeight * C`, `V <- Y * meanValue`, `B <- meanWeight * N /
   (Z * dt)`; the totals again.
5. Length data, lines 200-227: `Linf`, `K`, `Lmat`, `wmat`, `a` and `b` from `param$par` when
   `param` has a `par`, else from `param`.
6. Lines 231-273: the mature proportion `matP <- 1 / (1 + exp(-(mids - Lmat) / (wmat /
   (log(0.75/(1-0.75)) - log(0.25/(1-0.25))))))`; the class limits `classes.num -+ int / 2`
   with `int` the first step; `H <- ((Linf - lowL)/(Linf - upL)) ^ (nM/(2*K))`; `N[x] <-
   N[x-1] * ((1/H) - (FM/Z)) / (H - (FM/Z))` of the class before; `dead`, `C` as for ages; `W
   <- a * ((lowL + upL)/2) ^ b`; `Y <- C * W`; `V <- Y * meanValue`; `B <- (dead / Z) * W`;
   `SSB <- B * matP`.
7. Lines 278-291, the plus group: `x2` is the last class whose lower limit is below a finite
   `Linf`, else the last class; there `C <- N * FM/Z`, `W <- a * ((lowL + Linf)/2) ^ b`, `Y`,
   `B <- N / Z * W`, `V` and `SSB` from them, `dead <- NA`; every class above is NA.
8. Lines 294-298: the totals, with `meanB <- sum(B)` and `meanSSB <- sum(SSB)`.

### R behaviour reproduced on purpose

1. **`Z` is `FM + M` whenever `param` has `M`**, and `param`'s `Z` is then not read (line 92;
   `stocksim_age_m_and_z`). Without `M`, `nM` is one number, `mean(Z - FM)`, in `H`'s
   exponent (`stocksim_length_z`).
2. **The mortalities are `param`'s own, never `param$par`'s** (lines 89-95): with `M` only in
   `par`, R finds none and stops (`stocksim_length_par_m_only`). The growth, maturity and
   length-weight parameters come from `par` when there is one, and `param`'s own are then not
   read, a missing one included (`stocksim_length_par_wins`, `stocksim_length_par_no_a`).
3. **The last age has no `dt`**, so no deaths, catch or biomass; as the plus group it catches
   `(FM / Z) * N` but its biomass stays NA (`stocksim_age_plus_last`).
4. **A missing `meanWeight` or `meanValue` gives `numeric(0)`** and a total of 0 (`sum()` of
   nothing): `Y`, `B` and `V` without `meanWeight`, `V` without `meanValue`
   (`stocksim_age_no_weight`, `stocksim_age_no_value`, `stocksim_length_no_value`). For length
   classes above `Linf`, `V[above] <- NA` grows the empty `V` to an NA per class
   (`stocksim_length_no_value_past_linf`).
5. **A missing `Linf`, `K`, `Lmat`, `wmat`, `a` or `b` computes as NA** (lines 204-226:
   `ifelse(..., NA)` for the first, third and fourth; vectors of length 0, which read NA where
   they are indexed, for the others): without `Lmat` and `wmat` `SSB` is NA and `meanSSB` 0
   (`stocksim_length_default`), without `a` or `b` the yield and biomass (`stocksim_length_no_a`,
   `stocksim_length_no_b`), without `Linf` or `K` everything after `N[1]`
   (`stocksim_length_no_linf`, `stocksim_length_no_k`).
6. **`lowL < Linf` is strict, and an infinite `Linf` is no plus group** (line 279): `Linf` at a
   class limit puts the plus group in the class below (`stocksim_length_linf_at_limit`); `Linf`
   below every class leaves it in the last (`stocksim_length_linf_below`).
7. **`age_unit` other than `"month"` is years, and `age_unit` and `plus_group` are not read
   for length data** (`stocksim_age_year`, `stocksim_length_age_arguments`).
8. **The classes go through `as.character()`**: 15 significant digits
   (`stocksim_age_ascharacter`, `stocksim_length_ascharacter`).
9. **An NA `FM` is NA from the next class on**, and the sums skip it (`stocksim_age_fm_na`,
   `stocksim_length_fm_na`).
10. **`exp()` of one value is C's** (`N`'s, line 118), **of the mid-lengths R's** (`matP`); `^`
    is R's (`rnum::pow`), `log()` C's.

### Parity

Measured on the 52 cases (4316 values: every element of `dt`, `N`, `dead`, `C`, `Y`, `B`, `SSB`
and `V`, and the totals), all within `CLOSE`: every value bit-identical on aarch64 macOS (the
glibc port), measured 2026-12-17 at TropFishR f64e2c1. Which vectors R has and their lengths
are `EXACT`. 9 cases are R's stops. Taking the mid-length's weight for the plus group (`W[x2]`
without `Linf`) fails 12 cases.

## predict_mod (ThompBell)

`predict_mod_thomp_bell(&StockParams, &ThompBellOptions)` ports `predict_mod(param, type =
"ThompBell", ...)` (`R/predict_mod.R`, lines 608-1193 at the pinned commit) with `stock_sim`,
`select_ogive`, `VBGF` and `lwUnitA`: Thompson and Bell's model with changes of the fishing
mortality and of the length at first capture (`Lc_change` or `tc_change`, lines 934-1193), a
grid of catch, yield, value, biomass and spawning stock biomass, its reference points and the
current state; and with changes of the fishing mortality only (lines 701-931), the totals
for each fishing mortality and the reference points on `smooth.spline()` fits (see "Changes of
the fishing mortality only" below); `boot` is `predict_mod_boot` (see "predict_mod with boot"). Not ported: the plot, the progress bar and
the printed messages. The bindings (#123) are `parrotfish.prediction.predict_mod_thomp_bell` in
Python and `predictModThompBell` in JavaScript, which tell the two branches apart by `branch`;
with `boot`, `predict_mod_boot` and `predictModBoot` (#147).

`ThompBellSetup::new` (`pub(super)`, `prediction/thomp_bell.rs`) is what R works out before
either branch (lines 608-698): the stock (`Stock`), `FM`, `nM`, `Linf`, `K`, `t0`, the lengths
and ages at first capture, `Lmat` and `wmat` (whether they are there), the mid-lengths as given,
and `FM_change` and `E_change`; `ThompBellSetup::totals(fm)` is `stock_sim`'s totals for one
vector of fishing mortalities. Each branch's result is a variant of `ThompBell`
(`#[non_exhaustive]`).

| R | Rust | Meaning |
| --- | --- | --- |
| `param` | `StockParams`, as for `stock_sim` | |
| `FM_change`, `E_change` | `ThompBellOptions::fm_change`, `e_change` (`Option<Vec<f64>>`) | `None` (or a single NA) is R's default `NA` |
| `Lc_change`, `tc_change` | `lc_change`, `tc_change` | One of them selects the grid |
| `FM_relative` | `fm_relative: bool` | |
| `s_list` | `s_list: Option<SelectivityParams>` | `None` is `NA`, or a list of one element (`length(s_list) == 1`) |
| `stock_size_1`, `age_unit`, `plus_group` | `stock_size_1`, `age_unit`, `plus_group` | As for `stock_sim` |
| `curr.E`, `curr.Lc` | `curr_e`, `curr_lc` (`Option<f64>`) | |
| `LW_unit` | `lw_unit: LwUnit` | |
| the result with `Lc_change` or `tc_change` | `ThompBell::Grid(ThompBellGrid)` | |
| `FM_change`, `E_change`, `Lc_change`, `tc_change`, `Lt`, `sel` | `ThompBellGrid::fm_change`, `e_change`, `lc_change`, `tc_change`, `lt`, `sel` | `lc_change` and `tc_change` are `None` for R's `NULL` |
| the matrices' column names, `Lc` | `ThompBellGrid::lc` | `param`'s `Lc`, then `Lc_change` |
| `mat_FM_Lc_com.C`, `.Y`, `.V`, `.B`, `.SSB`, `.SPR` | `mat_c`, `mat_y`, `mat_v`, `mat_b`, `mat_ssb`, `mat_spr` (`Array2<f64>`) | A row per `FM_change`, a column per `Lc`, as R returns them (transposed) |
| `df_Es` | `ref_points: Vec<ThompBellRefPoints>` (`lc`, `tc`, `f01`, `fmax`, `f05`, `e01`, `emax`, `e05`) | |
| `currents` | `currents: Option<ThompBellCurrents>` (`curr_lc`, `curr_tc`, `curr_e`, `curr_f`, `curr_c`, `curr_y`, `curr_v`, `curr_b`, `curr_ssb`, `curr_spr`) | `curr_f` is a vector: R's data frame has a row per value of `M` |

The steps, with their lines in `predict_mod.R`:

1. `lwUnitA` (before the branches): `a / 1000` for `LW_unit = "g"`, `param`'s and `par`'s.
2. Lines 615-641: with a `par`, `FM`, `Z`, `M`, `Linf`, `K`, `tc` and `Lc` are `par`'s, and
   `t0` is `par`'s when `param` has a `t0` too, else 0; without, they are `param`'s, `t0` 0 by
   default.
3. Lines 645-656: `FM`, `Z` and `M` that `par` lacks come from `param`; R stops without `M`
   and `Z`; `nM` is `M`, else `Z - FM` (recycled, a value per class when either is).
4. Lines 659-671: with `Linf`, `tc` and `Lc` each from the other by `VBGF`, and `tc_change`
   and `Lc_change` likewise; `tc <- c(tc, tc_change)`, `Lc <- c(Lc, Lc_change)`.
5. Lines 681-698: `FM_change <- seq(0, 10, 0.1)` when neither it nor `E_change` is given; when
   only `E_change` is and it has other than one value, `E_change[E_change <= 0.9]` and
   `FM_change <- (E_change * nM) / (1 - E_change)`; `E_change <- FM_change / (FM_change + nM)`
   when it is not given. `Lt <- classes.num`.
6. Lines 937-944: without `s_list`, the knife edge at `Lc[1]`; `sel <- select_ogive(s_list,
   Lt)`; for each `Lc`, `select_ogive(s_list, Lt, Lc = Lc[x])`.
7. Lines 953-963: the fishing mortality of each class is that ogive times each `FM_change`,
   and times `FM` too with `FM_relative`.
8. Lines 981-1021: for each `Lc` and each `FM_change`, `stock_sim` with that `FM` and `Z <- FM
   + nM`, and its totals; `SSB0`, the `meanSSB` of `stock_sim` with `0.0` times the first
   fishing mortalities of the first `Lc`; `SPR <- meanSSB / SSB0`.
9. Lines 1025-1060: the six matrices, transposed.
10. Lines 1065-1095, the reference points of each `Lc`: `Nmax <- which.max` of its yields;
    `slopeOrg`, the slope of the yield over the first two `FM_change`; `slope01 <-
    round(0.1 * slopeOrg, 2)`; the slopes over each further pair of `FM_change` rounded to two
    decimals (`rnum::round`), the last NA; `N01`, the first slope closest to `slope01` among
    the rows before `Nmax` (NA and the rows from `Nmax` on count as `1e+11`); `N05`, the
    biomass in percent of the first row's closest to 50.
11. Lines 1097-1113: `df_Es`, `FM_change` and `E_change` at `N01`, `Nmax` and `N05`, with `Lc`
    and `tc`.
12. Lines 1148-1191, with `curr.E`: `curr.tc <- VBGF(L = curr.Lc)` (NA without `curr.Lc`);
    `curr.F <- (nM * curr.E)/(1 - curr.E)`; the selection `FM / max(FM, na.rm = TRUE)` without
    `curr.Lc`, else the knife edge at `curr.Lc`; `stock_sim` with the selection times `curr.F`,
    and with `0.0` times the selection for `SSB0`.

### R behaviour reproduced on purpose

1. **Every call with `Lc_change` or `tc_change` on age data stops** (line 1012): `stock_sim`'s
   totals have no `meanSSB` for age data, and `prev_mat[,'meanSSB']` stops ("undefined columns
   selected") after the simulations of the first `Lc` (`tbgrid_age_lc_change`,
   `tbgrid_age_both`, `tbgrid_age_linf`); earlier when `Lc` is `NULL` (`tc_change` without
   `Linf`, `tbgrid_age_tc_change`) or `stock_sim` stops (`tbgrid_age_plus_beyond`). Rust:
   `ThompBellGridWithAges`, after the same simulations. So `tc_change` is of use for length
   data only (`tbgrid_tc_change`).
2. **Without any `FM`, `FM` is `FM_relative`** (line 645): `predict_mod` puts `FM_relative`
   into `res`, and `res$FM` matches it partially, so `FM` is `FALSE` or `TRUE` and R's stop
   "Please provide fishing mortality FM (in 'param')!" is out of reach. Rust takes 0 or 1
   (`tbgrid_no_fm`, `tbgrid_no_fm_relative`, `tbgrid_no_fm_z`, where `nM` is `Z - TRUE`). The
   grid reads `FM` only with `FM_relative` and for the currents without `curr.Lc`.
3. **`par`'s `t0` counts only when `param` has a `t0` too** (line 621: `"t0" %in% names(res)`
   tests `param`): else `t0` is 0 (`tbgrid_par_t0_ignored`, `tbgrid_par_t0_gated`); with a `t0`
   in `param` and none in `par`, `ifelse(TRUE, NULL, 0)` stops (`tbgrid_par_t0_missing`,
   `ThompBellMissingParameter`).
4. **`stock_sim` reads `param`'s own `M`**, whatever `nM` `predict_mod` took from `par`:
   `E_change` and `curr.F` use `par`'s `M`, the stock `param`'s (`tbgrid_par_top_m`). With `M`
   only in `par`, `stock_sim` finds none, takes the `Z` `predict_mod` set and `mean(Z - FM)`
   for `H` (`tbgrid_par`).
5. **`Lc` is never taken from `s_list`** (lines 660-661: `"L50" %in% s_list` tests the list's
   values), as for `ypr`.
6. **Without `Linf`, or without `K`, the lengths and ages do not convert**: with `Lc_change`
   alone `tc` is `NULL` and the `if()` of `df_Es` stops; with `tc_change` alone `Lc` is `NULL`
   and `select_ogive` stops (`tbgrid_no_linf`, `tbgrid_no_linf_tc`:
   `ThompBellMissingFirstCapture`); without `K`, `VBGF` gives `numeric(0)`, and `data.frame()`
   or `select_ogive` stops (`tbgrid_no_k`: `ThompBellFirstCaptureRows`; `tbgrid_no_k_tc`). With
   both changes given it runs (`tbgrid_no_linf_both`, `tbgrid_no_k_both`), and `data.frame()`
   recycles the shorter of `Lc` and `tc` when the longer is a multiple of it
   (`tbgrid_lc_tc_recycled`, `tbgrid_tc_recycled`), else stops (`tbgrid_lc_tc_mismatch`).
7. **A single `E_change` is not used** (line 690, `length(E_change) != 1`): `FM_change` stays
   NA, a single row, and the slopes stop (`tbgrid_e_change_single`). With `FM_change` too,
   `E_change` is returned as given and `E01`, `Emax` and `E05` index it, NA past its end
   (`tbgrid_fm_and_e_change`). With `M` per class `E_change` and, from `E_change`, `FM_change`
   are recycled to a value per class (`tbgrid_m_vector`, `tbgrid_m_vector_e_change`; R warns
   "longer object length is not a multiple of shorter object length").
8. **Fewer than three `FM_change`, or a single `Lc`, stop** (lines 1070-1084): the slopes read
   rows 2 and 3 of the yields (`tbgrid_fm_two`; `ThompBellTooFewFishingMortalities`), and
   `t(apply())` of a matrix of one column is a row, so `difpot[Nmax[i]:1, i]` stops
   (`tbgrid_single_lc`, `tbgrid_single_lc_no_yield`; `ThompBellSingleFirstCapture`).
9. **The first slope is not rounded, the others and `slope01` are** (lines 1073-1078): for a
   small stock every rounded slope is 0 and the first is not, so `F01` is the second
   `FM_change` (`tbgrid_slopes_flat`); several rounded slopes tie and `which.min` takes the
   first (`tbgrid_slopes_tied`, `tbgrid_slopes_rounded`). When the largest yield is the first,
   every row counts as `1e+11` and `F01` is the first `FM_change` (`tbgrid_lc_above_linf`).
10. **`SSB0` is the same for every `Lc`**: `0.0 *` the first column of the first `Lc`'s
    fishing mortalities (line 1002), which is NaN where that is not finite.
11. **The current selection is the knife edge at `curr.Lc` whatever `s_list`** (lines
    1156-1163: the second branch of the `else if` chain holds for any `curr.Lc`, and the third,
    for an ogive, is never reached; `tbgrid_curr_ogive`, `tbgrid_lognormal`). Without `curr.Lc`
    it is `FM / max(FM)` (`tbgrid_curr_e_only`). With `M` per class `curr.F` has a value per
    class and R's `currents` a row for each (`tbgrid_m_vector`, `tbgrid_z_only`).
12. **A missing `Lc` after the first takes `s_list`'s `L50`** (`select_ogive`'s `is.na(Lc)`):
    for the knife edge, the first `Lc` (`tbgrid_lc_na_second`). A missing first one stops in
    `VBGF` (`tbgrid_lc_na_first`).
13. **`param`'s elements come first in R's result** (`c(res, list(...))`): the reference
    runner writes `predict_mod`'s own, the last of each name.
14. **`as.matrix(ogive) %*% FM_change`** is a product per cell, which Rust computes as such.

### Parity

Measured on the 71 cases (27917 values: `FM_change`, `E_change`, `Lc_change`, `tc_change`,
`Lt`, `sel`, the six matrices, `df_Es` and `currents`), all within `CLOSE`, and `F01`, `Fmax`
and `F05` `EXACT`: 27916 values bit-identical on aarch64 macOS (the glibc port), measured
2026-12-17 at TropFishR f64e2c1. The other is a yield of `tbgrid_example_hake`
(`mat_FM_Lc_com.Y[6, 25]`, 383.56978153748724 for R's 383.5697815374872, one unit in the last
place): R's 80-bit `sum()` of the 14 classes' yields rounds twice, and `rnum::sum` gives the
double nearest the exact sum (see "Summation"). 19 cases are R's stops. Rounding `slope01` to
three decimals, or not at all, fails `tbgrid_slopes_tied`; rounding the first slope too fails
`tbgrid_slopes_flat`; counting the row of `Nmax` in for `F01` fails one case.

### Changes of the fishing mortality only

Without `Lc_change` and `tc_change` (lines 701-931), `predict_mod_thomp_bell` returns
`ThompBell::FmChange(ThompBellFm)` (`fm_change_only` in `prediction/thomp_bell.rs`): the totals
of `stock_sim` for each `FM_change`, the reference points on `smooth.spline()` fits
(`rstats::smooth_spline`, see "smooth.spline") and the current state.

| R | Rust | Meaning |
| --- | --- | --- |
| the result without `Lc_change` and `tc_change` | `ThompBell::FmChange(ThompBellFm)` | |
| `FM_change`, `E_change` | `ThompBellFm::fm_change`, `e_change` | `E_change` recycled to a value per `FM_change`, as R's data frame holds it |
| `totC`, `totY`, `totV`, `meanB` | `tot_c`, `tot_y`, `tot_v`, `mean_b` | A value per `FM_change` |
| `meanSSB`, `SPR` | `mean_ssb`, `spr` (`Option<Vec<f64>>`) | Length data only |
| what `try(smooth.spline(x = FM_change, y = spr))` and `try(predict(splSPR))` catch | `spr_spline_error: Option<Error>` | |
| `df_Es` (one row) | `ref_points: ThompBellFmRefPoints` | `lc` and `tc` (both `Some` or both `None`), `f01`, `fmax`, `f05`, `f04`, `e01` ... `e04`, `ypr_f01` ... `ypr_f04`, `bpr_f01` ... `bpr_f04`, `spr_f01` ... `spr_f04`; NaN for R's `NA` |
| `currents` | `currents: Option<ThompBellCurrents>`, as for the grid | |

The steps, after the set-up's (steps 1 to 5 above), with their lines in `predict_mod.R`:

1. Lines 706-717: a single `FM` is spread over the classes: `FM <- FM * select_ogive(s_list,
   Lt)`, with the knife edge at `Lc[1]` for `s_list` when it has one element (and `s_list`
   stays that knife edge); without `s_list` or `Lc` R stops.
2. Lines 721-726: `pred_mat <- as.matrix(FM/max(FM, na.rm = TRUE)) %*% FM_change` (with
   `FM_relative`, `FM` itself), a product per cell.
3. Lines 729-751: for each `FM_change`, `stock_sim` with `FM <- pred_mat[,x7]` and `Z <- FM +
   nM`; `SSB0`, the `meanSSB` of `stock_sim` with `pred_mat[,1] * 0.0`; `SPR <- meanSSB/SSB0`
   when both are there (length data); `E_change` into the data frame of the totals, which
   recycles a divisor of its rows and stops for anything else.
4. Lines 757-768: `smooth.spline(x = FM_change, y, spar = 0.4)` of the SPR (in `try()`), the
   yield and the biomass; their values, and the yield's first derivative, at `newdat$F <-
   seq(0, max(FM_change, na.rm = TRUE), length.out = 500)` (`rnum::seq_length_out`).
5. Lines 769-808: `Nmax <- which.max(YPR)`; `N01 <- which.min(((YPR.d1/YPR.d1[1])-0.1)^2)`;
   `N05 <- which.min((BPR - BPR[1]/2)^2)`; `N04 <- try(which.min((SPR - 0.4)^2))`; each `NA`
   unless an integer; `F`, `E <- F/(F + mean(nM, na.rm = TRUE))`, the yield and the biomass at
   each.
6. Lines 810-820: the SPR at each when `Lmat` and `wmat` are numeric (`param$par`'s with a
   `par`), else `NA`.
7. Lines 832-878: `df_Es`, with `Lc` and `tc` first when neither is `NULL`.
8. Lines 883-930, with `curr.E`: as the grid's currents (step 12), but the selection is
   `FM / max(FM, na.rm = TRUE)` (`FM` after step 1) without `curr.Lc`, the knife edge at
   `curr.Lc` with it, and `select_ogive(s_list, Lt = res$midLengths)` whenever `s_list` has more
   than one element, the knife edge of step 1 or of `curr.Lc` too.

#### R behaviour reproduced on purpose

1. **Data without an `SPR` still give `F04`** (line 761): for age data `spr` is `NULL`, and
   `smooth.spline(x = FM_change, y = NULL)` fits `FM_change` on its index 1, 2, ...
   (`xy.coords`), which `predict()` then reads at the fishing mortalities `newdat$F`. Rust
   passes that index (`tbfm_example_shrimps`, `tbfm_shrimps_maturity`, whose `Lmat` and `wmat`
   then give `SPR_F*` from that spline too).
2. **A spline of the SPR that fails is kept as an error** (lines 761, 768): without `Lmat` and
   `wmat`, or with `Lmat` above every class, nothing matures, `SSB0` is 0, the SPR `0/0`, and
   `smooth.spline` stops ("missing or infinite values"); `try()` keeps the error, `F04` is `NA`,
   and where `Lmat` and `wmat` are numeric (`NA_real_` is) R's `SPR_F01`, `SPR_Fmax` and
   `SPR_F05` are the error's message (`NA` where their index is). Rust: `spr_spline_error`,
   NaN in `spr_f*` (`tbfm_example_hake`, `tbfm_hake_maturity_na`,
   `tbfm_hake_maturity_unreached`, `tbfm_hake_lmat_only`).
3. **`ifelse(is.integer(N01), N01, NA)`** (line 786): `which.min()` of nothing (every slope
   ratio NaN, as for a stock without weight whose yield is 0) is `integer(0)`, which is an
   integer, and `ifelse()` makes it `NA`: `F01`, `E01`, `YPR_F01`, `BPR_F01` are `NA`, while
   `Fmax` and `F05` are the first of their ties, `F = 0` (`tbfm_zero_yield`,
   `tbfm_no_fm_false_with_ogive`, `tbfm_df_es_lc_no_linf`).
4. **`E` uses `mean(nM, na.rm = TRUE)`** (line 796), one value whatever `M` per class or `Z -
   FM` gives (`tbfm_m_vector`, `tbfm_z_only`), while `E_change` is `FM_change / (FM_change +
   nM)` recycled; with `par$M` and `param$M`, `par`'s (`tbfm_par_top_m`).
5. **`E_change` must fill the data frame's column** (line 751): two for 21 `FM_change`, or 14
   (an `M` per class) for 9, stop ("replacement has 2 rows, data has 21";
   `tbfm_fm_and_e_change_mismatch`, `tbfm_m_vector_short_fm_stop`); two for 10 are recycled
   (`tbfm_fm_and_e_change_div`). `ThompBellExploitationRows`.
6. **The current selection is the ogive of `s_list` whenever it has more than one element**
   (line 897), on `res$midLengths` as given, not on `classes.num`, which `as.character` rounds
   to 15 digits (`tbfm_curr_e_only_with_s_list`, `tbfm_curr_midlengths_raw`); `s_list` is the
   knife edge at `Lc[1]` after a single `FM` (`tbfm_curr_e_only_scalar_fm_lc`) and at `curr.Lc`
   with one (`tbfm_curr_e_and_lc_with_s_list`).
7. **The currents of age data stop** (lines 887-919): `res$midLengths` is `NULL`, and
   `stock_sim` has no `meanSSB`, so `data.frame()` stops ("arguments imply differing number of
   rows: 1, 0"; `tbfm_curr_age_stop`, `tbfm_curr_age_lc_stop`,
   `tbfm_scalar_fm_age_lc_curr_stop`). `ThompBellCurrentsWithAges`, after `curr.tc`.
8. **`df_Es` has `Lc` and `tc` only when neither is `NULL`** (line 832): `Lc` without `Linf`
   leaves `tc` `NULL`, and `df_Es` has neither (`tbfm_df_es_lc_no_linf`); without `K`, `tc` is
   `numeric(0)` and `data.frame()` stops (`tbfm_df_es_lc_no_k_stop`,
   `ThompBellFirstCaptureRows`). `Lc` comes from `param$par` when `param` has one
   (`tbfm_par_lc`).
9. **`Lmat` and `wmat` count only as being there**: `predict_mod` tests `is.numeric()` of
   `param$par`'s when `param` has `par`, so `param`'s own are ignored then
   (`tbfm_par_no_lmat`); `stock_sim` reads its own (see "stock_sim").
10. **The splines of the yield and the biomass are not in a `try()`**: fewer than four unique
    `FM_change`, an `NA` among them (or a single `E_change`, which leaves `FM_change` `NA`) and a
    constant `FM_change` stop with `smooth.spline`'s errors (`tbfm_too_few_fm_stop`,
    `tbfm_fm_na_stop`, `tbfm_e_change_single_stop`, `tbfm_fm_constant_stop`). Four fit
    (`tbfm_four_fm`), ties are averaged (`tbfm_fm_ties`), and a decreasing `FM_change` keeps
    its order in the totals (`tbfm_fm_unsorted`).

#### Parity

Measured on the 71 cases of `predictmod_tb_fm` (19460 values: the totals, `FM_change`,
`E_change`, `df_Es` and `currents`), all within `CLOSE`, and `F01`, `Fmax`, `F05` and `F04`
`EXACT` (they are among the 500 fishing mortalities, so the same index gives the same double):
19459 values bit-identical on aarch64 macOS, measured 2026-12-18 at TropFishR f64e2c1. The
other is a value of `tbfm_scalar_fm_normal_fixed` (`totV` at `FM_change` 2, 331.51762752382666
for R's 331.5176275238267, one unit in the last place), `sum()`'s again (see "Summation"). 19
cases are R's stops. Checked that the comparison can fail (2026-12-18): `E` with the first `M`
for `mean(nM)` fails `tbfm_m_vector`; the current ogive on `classes.num` for
`res$midLengths` makes 5 values of `tbfm_curr_midlengths_raw` differ (by up to 1.4e-12,
within `CLOSE`).

Unit tests (`prediction::thomp_bell`): each total against `stock_sim`, with and without
`FM_relative`; the reference points against splines fitted by hand; `E` with `M` per class and
`E_change`'s rows; a single `FM` spread by the knife edge and by `s_list`; `F01` without a slope;
the failed spline of the SPR; age data's `F04` from the index; the current selection; and each
of R's stops.

## predict_mod with boot

`predict_mod_boot(lfq, param, boot, options)` (`parrotfish_core::prediction`,
`src/prediction/boot.rs`) ports `predict_mod(param, boot = boot, ...)` (`R/predict_mod.R`,
lines 324-332, which hand over to the internal `predict_mod_boot`, `R/predict_mod_boot.R`,
lines 3-159) with `bootGrowthPar` (`R/lfqBoot_internal.R`, lines 251-259), `bootUniSummary`
(lines 264-284), `bootAddPars` (lines 291-313) and `bootSkipWarning` (lines 319-329), at the
pinned commit. For each resample of an `lfqBoot` object it runs `predict_mod_ypr` or
`predict_mod_thomp_bell` (changes of the fishing mortality only) with the resample's `Linf`,
`K` (`t0 = 0`), natural mortality and selection, and keeps the reference points. Nothing is
drawn at random, so each resample's numbers are R's.

| R | Rust | Meaning |
| --- | --- | --- |
| `param` (`midLengths`) | `lfq` (`&LfqData`) | Only the mid-lengths are used, re-binned by `lfq_modify` with `binSize` |
| `getPar("a")`, `b`, `Lmat`, `wmat`, `Lr`, `tr` | `BootPredictParams` (`Option<f64>` each) | `param$par`'s, else `param`'s; `None` for R's `NULL` |
| `boot$bootRaw$Linf`, `K` | `boot: &[BootResample]` | `C` and `ts` are read by `bootGrowthPar` but not used |
| `type` | `BootPredictOptions::model` (`BootModel::Ypr`, `ThompBell`) | |
| `FM_change` | `fm_change` (`Vec<f64>`) | A single NaN is R's default NA (stops) |
| `natMort` (column name) | `nat_mort` (`Vec<f64>`) | One value per resample |
| `bootSel = "catchCurve"`: `bootRaw$FM`, `L50`, `L75` | `selection: BootSelection::CatchCurve { fm, l50, l75 }` | One value each per resample |
| `bootSel = "VPA"`: `boot$misc$FMvecVPA` | `BootSelection::Vpa(Vec<Option<VpaFmVec>>)` | `None` for R's `NULL` |
| `stock_size_1`, `age_unit`, `plus_group`, `LW_unit`, `binSize`, `CI` | `stock_size_1`, `age_unit`, `plus_group`, `lw_unit`, `bin_size`, `ci` | R's defaults in `BootPredictOptions::new` |
| `skip`, `FMcurr` (internal) | `BootPredictResample::skip: Option<BootPredictSkip>`, `fm_curr` | R's text via `BootPredictSkip::r_name` |
| `res[x, ]`: `SPR`, `F01`, `Fmax`, `F05`, `F04` | `BootPredictResample::spr`, `f01`, `fmax`, `f05`, `f04` | NaN for R's NA |
| `misc$totY[[x]]`, `misc$meanB[[x]]` | `BootPredictResample::tot_y`, `mean_b` (`Option<Vec<f64>>`) | `None` when skipped |
| the columns added to `bootRaw`, with `maxDen`, `median`, `CI` | `BootPredict::estimates` (`BootPredictEstimate`: `name`, `values`, `summary`) | In R's order; `BootPredict::estimate(name)` |
| `misc$FM_change`, `misc$predType` | `BootPredict::fm_change: Option<Vec<f64>>`, `model` | |
| `bootSkipWarning`, `approx()`'s warning | `BootPredict::skip_warning()`, `r_warnings()` | R's warnings, word for word and in order |

`Lmin` and `Lincr` are passed on by R but never read: the model's `p` always has `midLengths`.

The steps, in R's order:

1. Before any resample (lines 10-41): `FM_change` must not be a single NA
   (`PredictModBootNoFmChange`); Thompson and Bell needs `a` and `b`
   (`PredictModBootMissingLengthWeight`), ypr `Lr` or `tr`
   (`PredictModBootMissingRecruitment`); `bootSel = "VPA"` is for Thompson and Bell only
   (`PredictModBootVpaWithYpr`). Rust checks that every column has a value per resample
   (`PredictModBootColumnLength`). With `binSize`, the mid-lengths of `lfqModify(param,
   bin_size = binSize)` (line 45).
2. For each resample `x` (lines 56-141):
   - A natural mortality that is not finite skips it (`"M not available"`).
   - `"catchCurve"`: an `FM` that is not finite or not above 0 skips it (`"FM not available or
     <= 0"`); then `!is.finite(L50) || !is.finite(L75) || L50 < 0 || L75 < L50 || L75 >=
     Linf` (`"selectivity not available or invalid"`). The selection is the knife edge at
     `L50` when `L50 == L75`, else the trawl ogive; `FMcurr` is `FM`, and ypr's `Lc` is `L50`.
   - `"VPA"`: a `NULL` VPA, or one with no finite fishing mortality at length, skips it
     (`"VPA estimates not available"`); the model runs on the VPA's mid-lengths with its
     fishing mortality at length, without `s_list`, and `FMcurr` is the largest finite one.
   - The model, `predict_mod(p, type, FM_change, s_list, stock_size_1, age_unit, plus_group,
     LW_unit)` with `p = list(midLengths, Linf, K, t0 = 0, M, a, b, Lmat, wmat, FM, Lc, Lr,
     tr)`, inside `try()`: a stop skips the resample (`"prediction model failed"`), with its
     `FMcurr` already set.
   - `F01`, `Fmax`, `F05` and `F04` of the first row of `df_Es` (ypr has no `F04`, nor `F05`
     without `a` and `b`); `FM_grid`, `totY[[x]]` and `meanB[[x]]` (Thompson and Bell's
     `FM_change`, `totY`, `meanB`; ypr's run `FM`, `Y_R`, `B_R`); for Thompson and Bell with a
     finite `SPR`, `approx(FM_change, SPR, xout = FMcurr)` (`rstats::approx`).
3. `bootSkipWarning`; `FF01 <- FMcurr / F01`, and so on; `SPR`, `F04` and `FF04` dropped for
   ypr and without `Lmat` or `wmat`; `bootAddPars` with `boot_uni_summary` of each column and
   `misc = list(FM_change = FM_grid, totY, meanB, predType = type)`.

`rstats::approx(x, y, xout)` ports `approx()` with its defaults (stats, R 4.6.1, `approx.R`,
`regularize.values()` and `approx1()` in `approx.c`): pairs with an NA dropped, ordered by `x`
(stable) when unsorted, the `y` of equal `x` averaged with `rnum::mean` (R warns "collapsing
to unique 'x' values"), fewer than two pairs stopping R, then linear interpolation on the
interval bisection finds, NA outside the range (`rule = 1`).

### R behaviour reproduced on purpose

1. **`M` is checked before `FM`, and `FM` before the selection** (lines 61-84), and the
   selection test stops at its first `TRUE`: a missing `Linf` stops R (`if (NA)`, outside
   `try()`) only when `L50` and `L75` pass the earlier tests (`pmboot_linf_na`,
   `PredictModBootMissingLinf`). `"VPA"` does not test `Linf`, and the model runs with it
   missing (`pmboot_linf_na_vpa`: `F01` NA, `Fmax` and `F05` 0, `FFmax` infinite).
2. **`FMcurr` is set before the model runs**, so a resample whose model failed keeps it
   (`pmboot_fm_change_empty`, where an `FM_change` of length 0 passes R's check and every model
   then fails).
3. **ypr without `a` and `b` keeps the relative yield and biomass in `misc`**: the run has no
   `Y_R` or `B_R` column, and `run$Y_R` partially matches `Y_R.rel` (`$.data.frame`; likewise
   `B_R.rel`), so `totY` and `meanB` are the relative curves, never `NULL`
   (`pmboot_ypr_no_ab`). R's `totY[[x]] <- NULL` would delete list elements; it never happens.
4. **`misc$FM_change` is the last analysed resample's grid**, and `NULL` when every resample
   was skipped (`pmboot_all_skipped`).
5. **`approx()` is outside `try()` and its warning is not muffled**: unsorted `FM_change` with
   a repeated value is ordered, the SPR of the ties averaged, and R warns once per resample
   (`pmboot_tb_fm_ties`); a fishing mortality outside `FM_change` has an NA SPR
   (`pmboot_tb_fm_range`).
6. **The prediction models' own warnings and messages are muffled** (`suppressWarnings`,
   `capture.output`), and their `stop()`s skip the resample instead of stopping R.
7. **`bootSkipWarning` sorts the reasons as R's `table()` does in `en_US.UTF-8`**:
   `"FM not available or <= 0"`, `"M not available"`, `"prediction model failed"`,
   `"selectivity not available or invalid"`, `"VPA estimates not available"`
   (`pmboot_skips_tb`, `pmboot_skips_vpa`).
8. **`F05` and `FF05` stay NA for ypr without `a` and `b`** (no `B_R.percent`, so no `F05` in
   `df_Es`), and `SPR` is dropped by the arguments, not by whether it was estimated: Thompson
   and Bell with `Lmat` and `wmat` keeps the column where a resample's SPR is NA
   (`pmboot_skips_vpa`, resample 5, whose fishing mortality at length has an NA).

### Parity

27 cases (`reference/cases/predictmod_boot.csv`): ypr and Thompson and Bell over the first 15
resamples of `alba_boot` after `M_empirical` and `catchCurve(boot = , calc_ogive = TRUE)`
(`vb_chain`), `bootSel = "VPA"` after `VPA(boot = )` (`pm_vpa`), with and without `Lmat` and
`wmat`, ypr without `a` and `b`, with `tr`, with seasonal `C` and `ts`, `FM_change` without 0,
outside the resamples' `FM` and with ties, all 200 resamples of both models (ypr with `CI =
90`), `binSize = 2`, `LW_unit = "g"`, `stock_size_1`, boots made by hand reaching every skip
reason, a knife edge, a VPA with a missing fishing mortality at length and a missing `Linf`,
`FM_change` of length 0, every resample skipped, and R's five representable stops. R's runner
reads `skip` and `FMcurr` by `trace()` on exit of `predict_mod_boot`. The skip reasons, the
added columns, the warnings (in order), which curves exist, `maxDen` (bit for bit) and the
errors are `EXACT`; each resample's `FMcurr`, added columns and curves, `misc$FM_change`, the
medians and CIs are `CLOSE`. 76147 of the 76154 values are bit-identical to R on aarch64
macOS (measured 2026-12-18); the other seven are `stock_sim`'s `totY` sums, one unit in the
last place off (see "Summation").

Checked that the comparison can fail (2026-12-18): `totY` without the partial match of
`Y_R.rel` fails `pmboot_ypr_no_ab`.

Unit tests (`prediction::boot`, `rstats::approx`): the skip reasons in R's order and the
warning, the VPA path and every resample skipped, a failed model keeping `FMcurr`, ypr's
relative curves, each of R's stops and Rust's column check; `approx()`'s interpolation, NA
outside, NaN `xout`, dropped NA pairs, ordering and averaged ties, and its stop.

## prod_mod

`prod_mod(&ProdModData)` (`parrotfish_core::production`, `src/production/prod_mod.rs`) ports
`prod_mod(data, plot = FALSE)` (`R/prod_mod.R`, lines 79-151 at the pinned commit): the
equilibrium surplus production models of Schaefer (1954) and Fox (1970), fitted by linear
regression of the catch per unit of effort (Schaefer) and of its logarithm (Fox) on the effort.
The bindings (#161) are `parrotfish.production.prod_mod` in Python and `prodMod` in JavaScript
("Python API", "WebAssembly API").

| R | Rust | Meaning |
| --- | --- | --- |
| `data$year` | `ProdModData::year: &[f64]` | Returned as it is |
| `data$Y` | `ProdModData::y: &[f64]` | The catch in weight per year |
| `data$f` | `ProdModData::f: Option<&[f64]>` | The effort; `None` when `data` has no `f` |
| `data$CPUE` | `ProdModData::cpue: Option<&[f64]>` | The CPUE; `None` when `data` has no `CPUE` |
| `year`, `Y`, `f`, `CPUE`, `ln_CPUE` | `ProdMod::year`, `y`, `f`, `cpue`, `ln_cpue` | |
| `Schaefer_lm`, `Fox_lm` | `ProdMod::schaefer_lm`, `fox_lm: [f64; 2]` | `a` and `b` of each regression |
| `Schaefer_MSY`, `Schaefer_fMSY`, `Schaefer_Bv` | `ProdMod::schaefer_msy`, `schaefer_fmsy`, `schaefer_bv` | |
| `Fox_MSY`, `Fox_fMSY`, `Fox_Bv` | `ProdMod::fox_msy`, `fox_fmsy`, `fox_bv` | |

The steps, with their lines in `prod_mod.R`:

1. Lines 83-88: `f <- Y/res$CPUE` without `f`, `CPUE <- Y/f` without `CPUE`; with both, `Y`
   is not used.
2. Line 94: `log(CPUE)` (glibc's `log`).
3. Lines 101-107, Schaefer and then Fox: `summary(lm(CPUEi ~ f))` (`rstats::lm_line`, which
   leaves out the years with an NA, as `na.omit`), `a <- coefficients[1]` and
   `b <- coefficients[2]` (`LineFit::summary_coefficient`).
4. Lines 116-123: Schaefer's `MSY <- -0.25 * a^2/b` (`rnum::pow`, R's operand order) and
   `fMSY <- -0.5 * a/b`; Fox's `MSY <- -(1/b) * exp(a-1)` and `fMSY <- -1/b` (C's `exp` of a
   scalar, byte code's `FastMath1`).
5. Line 143: `Fox_Bv = exp(as[2])`; `Schaefer_Bv` is Schaefer's `a`.

Lines 90-91 and 103-114 (`mean.f`, `sd.f`, `mean.CPUEi`, `sd.CPUEi`, `sb2`, `sb`, `qt`,
`conf.b`, `sa2`, `sa`, `conf.a`) compute values R never returns, and no returned value depends
on them; they never stop R (`qt(0.975, 0)` only warns "NaNs produced"), so Rust leaves them out.

### R behaviour reproduced on purpose

1. **`b` is read by position from `summary()$coefficients`**: when the slope cannot be
   estimated (every effort alike, or one year left), `summary()` has no row for it, and
   `coefficients[2]` is the intercept's standard error. Every effort alike gives a finite `b`
   and a negative MSY (`prodmod_equal_f`); one year a NaN `b`, MSY and fMSY
   (`prodmod_one_row`).
2. **Missing values are left out year by year, and each model separately**: an NA yield, effort
   or CPUE drops the year from both regressions (`prodmod_na_y`, `prodmod_na_f`,
   `prodmod_na_cpue_only`); a negative CPUE has a NaN logarithm (R warns "NaNs produced") and is
   dropped from Fox's regression only (`prodmod_negative_cpue`).
3. **An infinite value stops `lm()`**, the Schaefer model first: a zero effort gives an
   infinite CPUE ("NA/NaN/Inf in 'y'", `prodmod_zero_f`), a zero CPUE an infinite logarithm
   (`prodmod_zero_cpue`), an infinite effort "NA/NaN/Inf in 'x'" (`prodmod_inf_f`).
4. **Neither `f` nor `CPUE`**: `Y/NULL` is `numeric(0)`, and `lm()` stops with "0 (non-NA)
   cases" (`prodmod_no_effort`), as for every year missing (`prodmod_all_na`).

### Parity

18 cases (`reference/cases/prodmod.csv`): the example and `test-selectivity.R`'s two tests
(one call, `trawl_fishery_Java`, `prodmod_example`), the data as a list, CPUE only, both
given, a small data set, the quirks above, two years (an exact line, no residual degree of
freedom), and lengths that differ (Rust rejects, see "Input validation"). Every vector, the
coefficients, MSY, fMSY and the virgin biomass are `CLOSE`; R's stops `EXACT`. All 490 values
are bit-identical to R on aarch64 macOS (measured 2026-12-21 at TropFishR f64e2c1), and on
wasm32 through JavaScript (#161). Every case also runs through Python
(`test_parity_prod_mod_select.py`) and JavaScript (`prodmod-select.test.mjs`).

Checked that the comparison can fail (2026-12-21): reading `b` from `coef()` instead of
`summary()$coefficients[2]` fails `prodmod_equal_f`.

Unit tests (`production::prod_mod`): a hand-worked Schaefer and Fox fit (`CPUE = 4 - f`), the
`f` and `CPUE` rules, missing and negative values, the slope read from the standard error, and
each stop.

## recruitment

`recruitment(&RecruitmentParams, tsample, catch_column)` (`parrotfish_core::growth`,
`src/growth/recruitment.rs`) ports `recruitment(param, tsample, catch_column = NA, plot = FALSE)`
(`R/recruitment.R`, lines 108-199 at the pinned commit): the seasonal recruitment pattern
(Pauly 1982, Moreau and Cuende 1991). Each length class is projected back along the
generalised, seasonalised VBGF to the time it had length 0, relative to the sampling time; the
fraction of the year of that time gives its month, and the catch is summed by month for each
catch set, then averaged over the sets. No bindings yet.

| R | Rust | Meaning |
| --- | --- | --- |
| `param$midLengths` | `RecruitmentParams::mid_lengths: AgeClasses` (`Numeric` or `Labels`, read up to a `+` by `catchCurve`'s `age_classes`) | The length classes |
| `param$catch` | `RecruitmentParams::catch: Catch` | A vector (one catch set), or a matrix or data frame, a column per set |
| `param$Linf`, `param$K` | `linf`, `k: Option<f64>` | `None` for a list without them (R stops) |
| `param$t0` | `t0: Option<f64>` | `None`: R takes 0, and returns no `months_abb` |
| `param$D`, `param$C`, `param$ts` | `d`, `c`, `ts: f64` | R's defaults 1, 0 and 0 (`RecruitmentParams::new`) |
| `tsample` | `tsample: &[f64]` | The sampling time of each set, as a fraction of the year |
| `catch_column` | `catch_column: Option<&[usize]>` | 0-based; `None` is R's `NA` (every column) |
| `ti`, `tS_frac`, `cor_months` | `Recruitment::ti`, `ts_frac`, `cor_months: Array2<f64>` | A row per catch, a column per set |
| `months`, `months_abb` | `months: [u32; 12]`, `months_abb: Option<[&str; 12]>` | `1:12`; `month.abb` when `param` has `t0` |
| `all_recruits` | `all_recruits: Array2<f64>` | The catch of each month (a row) in each set (a column) |
| `mean_recruits`, `per_recruits` | `mean_recruits`, `per_recruits: Vec<f64>` | Mean over the sets, and its percentage of the total |
| one set: `ti[,1]`, ... | `vectors: bool` | R returns `ti`, `tS_frac`, `cor_months` and `all_recruits` as vectors for one set |

The steps, with their lines in `recruitment.R`:

1. Lines 110-120: `Linf`, `K`, and `t0`, `D`, `C`, `ts` with `ifelse()` and their defaults;
   `classes.num`, the text of each mid-length up to a `+`.
2. Lines 122-131: the catch, or its column `catch_column`; `len_catch` and `catch_sets` (the
   rows and columns of a matrix or data frame, or the length of a vector and 1).
3. Lines 139-146: for each set, its catch column and `tsample[i]`; for one set, the catch and
   the whole `tsample`.
4. Lines 156-157: `ti[,i] <- (log(1 - (classes.num/Linf)^D) + C * ((K*D)/2*pi)*sin(2*pi)*((t0-tsampli)-ts))/(-K*D) + t0 - tsampli`
   (`rnum::pow`, C's `log` and `sin`).
5. Lines 160-162: `tS_frac <- ti - floor(ti)`, the month `floor(tS_frac * 12 + 1)`.
6. Lines 164-168: `aggregate(catchi, by = month, sum, na.rm = TRUE)` (`rnum::sum` in the order
   of the rows), merged into the months 1 to 12, a month without catch 0.
7. Lines 171-174: `apply(N_months_loop, 1, mean, na.rm = TRUE)` (`rnum::mean`), and
   `(N_months_final / sum(N_months_final, na.rm = TRUE)) * 100`.
8. Lines 176-194: `months_abb` only when `param` has `t0`; one set's matrices become vectors.

### R behaviour reproduced on purpose

1. **`ifelse()` keeps the first element** of `t0`, `D`, `C` and `ts`
   (`recruitment_param_vectors`): the core takes scalars, and the parity test passes it the
   first element.
2. **`((K*D)/2*pi)` is `((K*D)/2)*pi`**, not `(K*D)/(2*pi)`, and **`sin(2*pi)` is not 0** but
   C's `sin` of the double nearest 2 pi, -2.4492935982947064e-16. The seasonal term is so
   small that it is lost in rounding in every case but where `ti` is otherwise 0: a length 0
   sampled at `t0`, whose `ti` is -2.8e-17, so `tS_frac` rounds to 1 and its month is 13
   (`recruitment_month13`, `recruitment_all_month13`). `-K*D` is `(-K)*D`.
3. **Month 13 is dropped**: `merge(..., all.x = TRUE)` keeps the months 1 to 12 only, so that
   catch counts in no month (and every month is 0 when all the catch is there).
4. **Lengths at and above `Linf`**: `log(0)` makes `ti` infinite, and `log()` of a negative
   number NaN (R warns "NaNs produced"); their month is NaN and `aggregate()` drops them
   (`recruitment_at_linf`, synLFQ4's longest classes).
5. **A NaN sum becomes 0**: `is.na(NaN)` is `TRUE`, so the `numbers[is.na(numbers)] <- 0` that
   fills the months without catch also clears a sum of `Inf` and `-Inf`. NA catches are left out
   of the sums (`recruitment_na_catch`); a zero total makes every percentage 0/0, NaN
   (`recruitment_zero_catch`).
6. **Recycling**: with one set, the whole `tsample` is used, recycled with the length classes
   (`recruitment_tsample_recycled`, R warns that the lengths are not multiples); catches that
   are a multiple of the classes recycle the classes (`recruitment_catch_recycled`). With
   several sets, a sampling time beyond `tsample` is NA (`recruitment_tsample_short`, which
   stops) and one beyond the sets is unused (`recruitment_tsample_long`).
7. **Sums in long double**: several lengths in one month add up in the order of the rows,
   `1e16 + 1 + 1` being `1e16 + 2` (`recruitment_ties`).

R's warnings are not reproduced: the core returns no warnings.

### Parity

28 cases (`reference/cases/recruitment.csv`): the two examples (a catch vector; synLFQ4's 25
samples, `tsample` from their dates), no `t0`, the seasonal and generalised VBGF, `D = 2`, the
parameters as vectors, `catch_column`, a matrix of one column, a data frame, the quirks above,
labels with a plus group, and R's stops: every length above `Linf`, `tsample` too short or NA
(no month), several columns, a column of a vector or beyond the matrix, fewer catches than
classes, no `Linf`. `cor_months`, `months`, `months_abb` and the vector or matrix shape are
`EXACT`; `ti`, `tS_frac`, `all_recruits`, `mean_recruits` and `per_recruits` `CLOSE`; R's stops
`EXACT`. All 8139 values are bit-identical to R on aarch64 macOS (measured 2026-12-21 at
TropFishR f64e2c1).

Checked that the comparison can fail (2026-12-21): taking `sin(2*pi)` as 0, or
`(K*D)/(2*pi)`, fails `recruitment_month13` and `recruitment_all_month13`, and only those: in
every other case the term is below the rounding of `ti`.

Unit tests (`growth::recruitment`): a hand-worked case (`Linf = 100`, `K = 0.5`, `ti = 2 ln 2 -
0.25` for length 50, month 2), the long-double sum and no `months_abb` without `t0`,
`sin(2*pi)` and month 13, lengths at and above `Linf`, a NaN sum and a zero total, recycling,
a matrix and `catch_column`, and each stop.

## R's statistics (rstats)

`parrotfish_core::rstats` ports what the methods call from R's `stats` package, for R 4.6.1.

`lm_line(x, y)` is `lm(y ~ x)` (`lm` and `lm.fit` in `src/library/stats/R/lm.R`, lines 20 and
93; `Cdqrls` in `src/library/stats/src/lm.c`, line 42) with `summary()` of it (`summary.lm`,
line 264):

1. `na.omit`: pairs with a missing `x` or `y` are left out; none left stops ("0 (non-NA)
   cases"); an infinite value stops `Cdqrls` ("NA/NaN/Inf in 'x'", then `'y'`).
2. The QR decomposition of `[1, x]` by LINPACK's `dqrdc2` (`src/appl/dqrdc2.f`: Householder
   reflections; a column whose norm falls below `1e-7` of its original moves to the end, and
   the rank drops), then `dqrsl` with job 1110 (`Q'y`, the coefficients, the residuals),
   through `dqrls`. The Fortran's loops and BLAS calls (`dnrm2`, `ddot`, `daxpy`, `dscal`;
   `rstats::blas`, from R's `blas.f`, netlib 3.12) are kept in order.
3. `summary.lm`: `rss` and `mss` with `sum()` and `mean()` (`rnum`), `resvar = rss/rdf`, the
   standard errors from `chol2inv` (LAPACK's `dpotri`: `dtrti2` and `dlauu2`, as LAPACK takes
   them for fewer than 64 columns), `t` and `2 * pt(|t|, rdf, lower.tail = FALSE)`;
   `r.squared` 0 when only the intercept is estimated. The coefficient matrix has `rank` rows,
   stored by column (`LineFit::summary_coefficients`).

`pt(x, n, lower_tail, log_p)`, `qt(p, df, lower_tail, log_p)` and `pbeta(x, a, b, lower_tail,
log_p)` port R's functions of the same names with all their arguments (`src/nmath/`):

- `pt` (`pt.c`): `pnorm` (`pnorm.c`, Cody) for infinite `n`; Abramowitz and Stegun 26.5.4 with
  `lbeta` where `x^2 > 1e100 n`; otherwise `pbeta(x^2/(n + x^2), 1/2, n/2)` (upper tail) for
  `n > x^2`, else `pbeta(1/(1 + x^2/n), n/2, 1/2)`, halved. `summary.lm` calls it for its
  p-values, `qt` for its Taylor steps.
- `pbeta` (`pbeta.c`): the point masses where `a` or `b` is 0 or infinite, then `bratio`
  (`toms708.c`, Didonato and Morris's ACM TOMS 708 with R's `log_p` additions), ported function
  by function (`rstats::toms708`): `bpser`, `bup`, `bfrac`, `bgrat` with `grat_r`, `basym`,
  `fpser`, `apser`, and the file's own helpers (`alnrel`, `rexpm1`, `rlog1`, `gam1`, `gamln1`,
  `gamln`, `algdiv`, `bcorr`, `betaln`, `gsumln`, `psi`, `erf__`, `erfc1`, `esum`, `exparg`),
  as R's comment at the top of the file asks, not R's general versions.
- `qt` (`qt.c`): bisection on `pt` for `df < 1`; `qnorm` (AS 241, `qnorm.c`, with R's
  asymptotic tail for `log.p`) above `1e20`; `df` within `1e-12` of 2 in closed form, below
  `1 + 1e-12` through `tanpi` (R's `Rtanpi`: glibc 2.39 has none); else Hill's (1970)
  approximation, with the `log.p` branches where `P` underflows, then at most 10 Taylor steps
  of order 2 with `dt` (`dt.c`, with Loader's `stirlerr` and `bd0`) and `pt`, stopping once a
  step is below `1e-14 * |q|`.
- The helpers outside `toms708.c` (`rstats::gamma`): `gammafn`, `lgammafn`, `lgammacor`,
  `chebyshev_eval`, `lbeta`, `sinpi`, `lgamma1p`, `log1pmx`, `logcf`, `logspace_add`,
  `stirlerr`, `bd0`. `stirlerr` (for `n <= 5.25` not a multiple of 1/2, which `dt` meets with
  fractional `df`) and `lbeta` (for arguments below `1e-306`) call the C library's `lgamma`,
  not R's `lgammafn`: `rstats::gamma::libm_lgamma` ports glibc 2.39's
  (`sysdeps/ieee754/dbl-64/e_lgamma_r.c`, fdlibm's) for positive arguments, with `rnum::c_log`.

R's warnings (`MATHLIB_WARNING`, `ML_WARN_return_NAN`) are not reproduced; `bratio`'s error
codes are returned to `pbeta_raw`, which ignores them as R does after warning.

#### R behaviour reproduced on purpose

1. **No normal approximation for large `n`**: `pt.c`'s Abramowitz and Stegun 26.7.8 for
   `n > 4e5` is compiled out in R 4.6.1 (`#ifdef R_version_le_260`), so `pt(3, 4e5)` and
   `pt(3, 400001)` both come from `pbeta` (`pt_large_df`). The ticket (#48) asked for the
   approximation; the pinned R code wins.
2. **`gammafn` always takes `stirlerr` above 10**: `(2*y == (int)2*y) ? stirlerr(y) :
   lgammacor(y)` casts the 2, not `2*y`, so the test is always true (`gamma.c`; reached through
   `lbeta` in `pt`'s far tail, `pt_far_tail`).
3. **`qt` is not symmetric**: `P` is `2 p` below 1/2 and `2 (1 - p)` above, so `qt(0.025, 2)` is
   -4.3026527297494637 and `qt(0.975, 2)` 4.3026527297494619 (`qt_grid`).
4. **`exparg(1)` is -708.3893**, not the -709.0825 of R's comment: `Rf_i1mach(15)` is
   `DBL_MIN_EXP` (-1021), and `exparg` takes one less.
5. **`bpser` on the log scale underflows to `-Inf`** where its series sum is at most -1 (R warns),
   so the other tail is `log(1) = -0` (`pbeta_grid_upper_log`).
6. **C's loop conditions**: TOMS 708's `do ... while (fabs(t) > tol)` loops stop on NaN, and
   `bfrac` stops after 1000 terms; the Rust loops test the same conditions.

### median and quantile

`quantile::median(x)` and `quantile::quantile7(x, probs)` are `median()` (the middle value, or
the `mean()` of the two middle ones, `rnum::mean`) and `quantile.default(x, probs, type = 7)`
(`src/library/stats/R/quantile.R`): `index <- 1 + (n - 1) * probs`, the order statistics at
`floorF(index)`, `floor(index * (1 + 4 * .Machine$double.eps))` (so 29.999999999999996 is 30,
not 29 and an interpolation), and at `ceiling(index)`, and `(1 - h) * qs + h * x[hi]` only where `x[hi] != qs` (so a tie gives the
value exactly). `bootSummary` drops NA first (`na.rm = TRUE`), `bootUniSummary` (`catchCurve(boot
= )`) every value that is not finite.

### smooth.spline

`smooth_spline(x, y, spar)` ports `smooth.spline(x, y, spar = spar)`, and
`SmoothSpline::predict(x, deriv)` `predict()` of it (R 4.6.1,
`src/library/stats/R/smspline.R`: `.nknots.smspl`, line 19; `smooth.spline`, line 38;
`predict.smooth.spline`, line 329; `predict.smooth.spline.fit`, line 341). `predict_mod`'s
Thompson and Bell model takes its reference points from such splines (`R/predict_mod.R`, lines
760-767 at the pinned commit): `smooth.spline(x = FM_change, y = ..., spar = 0.4)` of the
yield, the biomass and the spawning potential ratio, then `predict(spl, x)` and `predict(spl, x,
deriv = 1)` at `seq(0, max(FM_change), length.out = 500)`: `predict_mod_thomp_bell` calls the
port there (see "Changes of the fishing mortality only"). The C and Fortran under it (`src/library/stats/src/`: `qsbart.f`, `sbart.c`,
`sgram.f`, `stxwx.f`, `sslvrg.f`, `sinerp.f`, `bsplvd.f`, `bvalue.f`, `bvalus.f`;
`src/appl/`: `interv.c`, `dpbfa.f`, `dpbsl.f`) are in `rstats/sbart.rs` (crate-private),
routine by routine, with the Fortran's names, 1-based indices and order of operations.

Ported: a given `spar`, no weights, R's own knots (`all.knots = FALSE`, `nknots =
.nknots.smspl`), the generalised cross-validation criterion (`cv = FALSE`), `penalty = 1`,
`df.offset = 0`, and every `deriv`. Not ported: the search for `spar` (when none of `spar`,
`df` and `lambda` is given: `sbart.c`'s golden-section loop, and `sslvrg`'s criteria for `cv =
TRUE` and for a given `df`), `w`, `lambda`, `all.knots`, `nknots`, `tol` and `control.spar`
given, `keep.stuff`, and `predict()` without `x`.

| R (`smooth.spline` object) | Rust (`SmoothSpline`) | Meaning |
| --- | --- | --- |
| `x`, `w`, `yin` | `x`, `w`, `yin` | The unique `x`, sorted; the number of observations at each; the mean of their `y` |
| `y`, `lev` | `y`, `lev` | The fitted values and the leverages at the unique `x` |
| `n`, `tol` | `n`, `tol` | The number of observations; `1e-6 * IQR(x)` |
| `df`, `lambda`, `ratio`, `spar` | `df`, `lambda`, `ratio`, `spar` | `sum(lev)`; the penalty's weight `ratio * 256^(3 spar - 1)`; `tr(X'WX) / tr(SIGMA)`; `spar` as given |
| `cv.crit`, `pen.crit`, `crit` | `cv_crit`, `pen_crit`, `crit` | The GCV score of the observations, the weighted residual sum of squares, and the Fortran's GCV score of the unique points |
| `iparms[["errorI"]]` | `ier` (`Option<usize>`) | LINPACK's `info` where the factorisation failed with `spar >= 0.5` (R warns); `None` for R's `NA` |
| `fit` (`knot`, `nk`, `min`, `range`, `coef`) | `fit`: `SmoothSplineFit`, with getters of the same names | The knots on `x` scaled to `[0, 1]`, the number of coefficients, the smallest `x`, the range of `x`, the B-spline coefficients |
| `predict(spl, x, deriv)$y` | `SmoothSpline::predict`, `SmoothSplineFit::predict` | The spline's value or derivative at `x` |
| `.nknots.smspl(n)` | `nknots_smspl` | The number of inner knots for `n` unique `x` |

Not kept: `data`, `no.weights`, `cv`, `auxM`, `call`, and the other `iparms` (`icrit` 1,
`ispar` 1, `iter`).

1. Lines 57-61: `xy.coords(x, y)` stops for lengths that differ; any `x` or `y` that is not
   finite stops. For `y = NULL`, `xy.coords` takes the index 1, 2, ... as `x` and the vector as
   `y`: the caller passes those (`predict_mod` does it for data without `SPR`).
2. Lines 42 and 76: `tol = 1e-6 * IQR(x)` (`quantile(type = 7)`, `rstats::quantile`), which
   must be positive and finite.
3. Lines 78-84: `xx <- round((x - mean(x))/tol)` (R's `mean()`, `rnum::mean`; halves to even).
   The observations are ordered by `x` when they are not already (`sort.list`, stable), and a
   new point starts where `xx` rises: `ux` is the first `x` of each. Fewer than four stop.
4. Lines 86-105: without ties `wbar = 1` and `ybar = y`, in the order of `ux`. With ties, per
   unique `x` and in the data's order, the count, `sum(y)` and `sum(y^2)` (R's `sum()`,
   `rnum::sum`); `ybar = sum(y)/wbar`. `yssw = sum(sum(y^2) - wbar * ybar^2)` is what the ties
   add to the residual sum of squares.
5. Lines 113-148: `xbar = (ux - ux[1])/r.ux`. The knots are `xbar[1]` three times, `xbar[seq.int(1,
   nx, length.out = nknots)]`, and `xbar[nx]` three times, with `nknots = .nknots.smspl(nx)`:
   `nx` below 50, then `trunc()` of a count that grows with `log2`: `2^(a1 + (a2 - a1) (n -
   50)/150)` below 200 (`a1 = log2(50)`, `a2 = log2(100)`), the like from 100 to 140 knots
   below 800 and from 140 to 200 below 3200, and `200 + (n - 3200)^0.2` from there
   (`rnum::pow`, `CMath::c_log2`). `nk = nknots + 2` coefficients.
6. Line 184: `.Fortran(C_rbart, ...)`, which checks that `xbar`, `ybar`, `yssw` and `spar` are
   finite, then `sbart` with `ispar = 1` and `icrit = 1`:
   - `ws = sqrt(ws)` for the weights above 0;
   - `sgram`: the banded penalty matrix `SIGMA` (`sg0` to `sg3`), the integrals of the products
     of the B-splines' second derivatives (`bsplvd` with `nderiv = 3`, on `bsplvb`);
   - `stxwx`: the banded `X'WX` (`hs0` to `hs3`) and `X'Wz` (`xwy`), from `bsplvd` at each
     `x`;
   - `ratio = t1/t2`, the sums of `hs0` and `sg0` over the coefficients 3 to `nk - 3`, and
     `lambda = ratio * R_pow(16., spar * 6. - 2.)` (`rnum::pow`);
   - `sslvrg`, once: `abd = hs + lambda * sg`, LINPACK's `dpbfa` (the banded Cholesky
     factorisation; the reference BLAS's `ddot`), `dpbsl` (the coefficients; `ddot` and
     `daxpy`, `rstats::blas`), `bvalue` at each `xbar` (the fitted values), `sinerp` (the
     elements of the inverse inside the band), the leverages from them and `bsplvd`, and `crit
     = (rss/sumw) / (1 - (dofoff + penalt * df)/sumw)^2` with `rss = ssw + sum(((y - sz)
     w)^2)`.
7. Lines 209-226: `df = sum(lev)`; a NaN stops. Where `dpbfa` failed (`ier > 0`), a `spar`
   below 0.5 stops, and one of 0.5 or more warns (reproduced behaviour 5).
8. Lines 227-249: `cv.crit = mean(r^2) / (1 - df/n)^2` with `r = y - ty[ox]`, the residuals of
   the observations (`rnum::mean`); `pen.crit = sum(wbar * (ybar - ty)^2)`.

`predict.smooth.spline.fit` (lines 341-382): `xs = (x - min)/range`; inside `[0, 1]`
`bvalus` calls `bvalue(knot, coef, nk, 4, xs, deriv)`, which finds the knot interval with
`interv`, differences the coefficients `deriv` times and evaluates what is left (de Boor's
`BVALUE`). Outside, for `deriv = 0`,
`end.object + end.slopes * xs` on the left and `end.object + end.slopes * (xs - 1)` on the
right, the value and the slope at that end of the data (`Recall(object, xrange)` and
`Recall(object, xrange, 1)$y * range`); for `deriv = 1` the end slope; for more, 0. A
derivative is then divided by `range^deriv` (`rnum::pow`).

#### R behaviour reproduced on purpose

1. **Ties are judged on `round((x - mean(x))/tol)`**, not on `x`: `x` within `1e-6 * IQR(x)`
   of each other are one point when they round alike, the point's `x` is the smallest of them
   and its `y` their mean (`ss_ties_tol`, `ss_ties_exact`, `ss_ties_fm`). `-0` and `0` are
   one `x`, and `sort.list` keeps them in the data's order (`ss_ties_zero_sign`).
2. **`tol` is checked before the unique `x` are counted**: a constant `x`, a single point, no
   point, and `x` with more than three quarters of the values equal (`IQR(x) = 0`) all stop on
   `tol` ("'tol' must be strictly positive and finite"), not on the count (`ss_constant_x`,
   `ss_one_point`, `ss_empty`, `ss_iqr_zero`). A constant `y`, or zeros, is fitted
   (`ss_constant_y`, `ss_zero_y`).
3. **50 unique `x` take 49 knots, and 200 take 99**: `2^log2(50)` is 49.999999999999986 and
   `2^log2(100)` 99.99999999999997 before `trunc()` (`ss_n50`: `nk` is 51, as for `ss_n49`;
   `ss_shrimps_ypr`, with `FM_change = seq(0.1, 20, 0.1)`: `nk` is 101). The subscripts
   `seq.int(1, nx, length.out = nknots)` are truncated, not rounded, by `[`.
4. **`.Fortran`'s check comes before any arithmetic of the Fortran**: R stops with "NA/NaN/Inf
   in foreign function call (arg N)" for the first argument that is not finite, in the order
   of the call: `xbar` (3; the range of `x` overflows, `ss_range_overflow`), `ybar` (4;
   `ss_ybar_overflow`), `yssw` (6; a `y^2` overflows, `ss_yssw_overflow`), `spar` (15;
   `ss_spar_na`, `ss_spar_inf`).
5. **A `spar` too large does not stop below the overflow**: where `dpbfa` fails with `spar >=
   0.5` R warns ("smoothing parameter value too large", "setting df = 1  __use with care!__"),
   sets the fitted values to `mean(y)` and `df` to 1, and leaves `lev` and `crit` at 0 and the
   coefficients unsolved (`X'Wy`), which `predict()` then evaluates (`ss_spar_large_df1`, `spar
   = 10`; `SmoothSpline::ier`). With `spar` below 0.5 it stops ("smoothing parameter value too
   small", `ss_spar_small_stop`). A `spar` for which `lambda` overflows gives NaN leverages,
   and R stops on those first ("NA lev[]; probably smoothing parameter 'spar' way too large!",
   `ss_spar_na_lev`).
6. **`sgram` takes 0.3330 for 1/3** in the integral of the product of two linear pieces
   (`sgram.f`, `yw2(ii)*yw2(jj)*0.3330d0`), so `SIGMA`, and with it `lambda` and every fitted
   value, is not the exact penalty matrix.
7. **The leverage of the last point is taken just inside the knots**: `sslvrg` evaluates the
   B-splines at `knot(nk+1) - 1e-11` for an `x` at or beyond the last knot (`mflag = 1`), not at
   the knot. `stxwx` instead tests `x <= xknot(ileft) + 1e-10` and keeps the `x`.
8. **`bvalue` and `bsplvb` keep state between calls** (`data i/1/`; `save j, deltal, deltar`):
   `interv` starts from the last interval, and `bsplvb` with `index = 2` goes on from the last
   call's order. The Rust passes that state (`Bsplvb`, `bvalue`'s `i`); the results do not
   depend on where `interv` starts.
9. **`predict()` at the right end takes the last interval**: for `xs` equal to the last knot,
   `bvalue` takes `i = n` without calling `interv`, and gives the value (and the derivatives
   from the left) there, not the 0 of a point outside the knots.
10. **Outside the data the spline is a straight line, and its derivatives are constants**: the
    second and higher derivatives are 0 there, though the spline's own second derivative at
    the ends is not (2.96 and 0.49 in `ss_predict_outside`, whose yield is of the order of
    100). An infinite `x` gives an infinite value,
    or NaN where the end slope is 0. `deriv` of 4 or more gives 0 inside too (`bvalue`: `jderiv
    >= k`).
11. **`predict()` at a missing `x` stops**, with one of two messages: "vector size cannot be
    NA" when another `x` is inside the data (`.Fortran`'s `n = sum(interp)` is NA,
    `ss_predict_nan`), "missing value where TRUE/FALSE needed" otherwise (`if(any(interp))`,
    `ss_predict_nan_only`, `ss_predict_na_outside`). Rust has one error for both
    (`SmoothSplinePredictMissing`). No `x` gives no value (`ss_predict_empty`).

#### Parity

59 cases (`reference/cases/smoothspline.csv`): `predict_mod`'s own splines for the two
Thompson and Bell `@examples` (the shrimps' yield and biomass per recruit on 200 fishing
mortalities, and the `y = NULL` spline their missing `SPR` gives; the hake's, with its all-NaN
`SPR`, with `Lmat` and `wmat`, and with a selection ogive), `spar` from -1.5 to 3 and the
values where R warns or stops, ties (exact, within `tol`, of opposite zeros, as repeated
fishing mortalities), unsorted `x`, 49, 50, 250, 1000 and 3300 unique `x` (each branch of
`.nknots.smspl`), four points, a straight line, constant and zero `y`, each of R's stops, and
`predict()` outside the data, in reverse order, at NaN and at no point. Each fit is compared
in full (the unique `x`, weights, means, fitted values, leverages, every scalar, the knots and
the coefficients), and `predict()` for `deriv` 0 to 4 at 500 points (`predict_mod`'s, or the
case's own). The counts (`n`, the unique `x`, `nk`), `errorI`, whether R warns and R's errors
are `EXACT`; the rest is `CLOSE`. Every value (142438) is bit-identical to R on x86_64 Linux
(`rust:1.97.1-bookworm` in Docker, as CI) and aarch64 macOS (measured 2026-12-17). The port
calls the maths library only for the number of knots of 50 or more unique `x` (`log2`, `pow`),
for `lambda` (`pow`) and for `range^deriv` (`pow`), through `rnum`; the rest is `+ - * /` and
`sqrt`.

Checked that the comparison can fail (2026-12-17): `sgram` with 1/3 for its 0.3330 fails the
41 cases that fit (`lambda` of `ss_line` 0.0010185 for R's 0.0010213), and `sslvrg` with the
last point's leverage taken at the knot fails 39 of them (the last `lev` and `df`, from about
the tenth significant digit).

Unit tests (`rstats::smooth_spline`, `rstats::sbart`): a straight line is fitted exactly, the
cubic B-splines on uniform knots by hand, `bvalue` of constants and lines, `interv` from every
start, `dpbfa` and `dpbsl` on a band matrix factored by hand, ties, each of R's stops in R's
order, the warning's fit, the extrapolation, and `.nknots.smspl` against R at 15 sizes.

## Performance

#14 made the fits fast without changing a result: every value of the parity summary is the
same, bit for bit, before and after, with and without the `parallel` feature, in debug and
release builds. Two changes do most of it: the optimisers (`ELEFAN_GA`, `ELEFAN`,
`ELEFAN_SA`) score with `FitCurvesData::score` instead of `fit`, and, with the `parallel`
feature, `ELEFAN_GA` evaluates each generation and `ELEFAN` its grid of cells on all cores.
`ELEFAN_SA` stays sequential: GenSA's steps depend on each evaluation.

### The score (`FitCurvesData::score`)

The optimisers read only `fESP` or `ESP` of each fit. `FitCurvesData::score(&par,
options)` returns those (`FitScore`: `esp`, `fasp`, `fesp`, `agemax`, `ncohort`), bit-identical
to `fit`'s and with the same errors, without building the curve points, the anchors or `hit`.
`fit` stays the reference implementation, written in R's order, and gives the full result.

| `fit`, as R | `score` | Why the bits are the same |
| --- | --- | --- |
| Each cohort scans every time for `rel.age > 0 & rel.age <= agemax` | `FitCurvesData::new` sorts the times once; a cohort's times are a run of them, found by binary search with the same two comparisons | `rel.age = t - tAs[ct]` never decreases with `t`; the number of times found still picks R's or C's `exp` and `sin` (lfqFitCurves, reproduced behaviour 8) |
| `VBGF` per cohort: the sine of every time, for every cohort | The sines of the sampling times once per parameter set, R's and C's (`rnum::sin_r_and_c`); the cohort's constants once (`growth::vbgf::Vbgf`) | The same expressions in R's order; the sine depends on `t` and `ts` only |
| The sines with `C = 0` | Skipped when `(C*K*D)/(2*pi)` is 0 and the sine's argument is finite | The seasonal terms are then ±0, which changes at most the sign of a zero exponent, and `exp(±0) = 1` |
| `findInterval` | `find_bin`: a guess from the mean bin width, then steps to the bin | The same bin for sorted limits (unit test `find_bin_is_find_interval`); unsorted limits fall back to `fit` |
| `hit`, a matrix of `tabulate` counts; flagging out rewrites it; `sum(Fs * hit, na.rm = TRUE)` over every cell | Counts in a buffer kept per thread, with a bitset of the cells hit; the sum over the cells hit, in column-major order; a flagged peak adds its highest score once, where its first cell hit is | `rnum::sum` (compensated, R's long double) gives the same result without the zero terms. A peak is a run of cells in one column, and after flagging its only nonzero term is at its highest cell, so the term keeps its place among the others |

`score` falls back to `fit` for a NaN `Linf` and for limits out of order. `score_is_fit_bit_for_bit`
(unit test) compares the two on 1200 random parameter sets of three data sets, with and without
flagging out and `agemax`, and on edge cases (NaN, infinite and tiny parameters, `K = 0`,
one length class); the parity test checks `score` against `fit` on every parameter set of every
`lfqFitCurves` case.

### The `parallel` feature

`parrotfish-core`'s `parallel` feature, off by default, runs on rayon's thread pool (`par.rs`):

- `ELEFAN_GA`: `ga::ga_parallel` evaluates the missing fitness values of each generation at
  once. The fitness draws nothing and the draws happen between evaluations, so the run is the
  same; the first error in the population's order stops it, as in R. The monitor is called
  between generations, on the calling thread.
- `ELEFAN`: the cells (each an `optimise` or a cross fit) in batches of four per thread; after
  each batch, the observer sees its fits, and the progress hook (`elefan_with_progress`) its
  cells, in R's order, on the calling thread. The first error stops the fit, after the
  observer has seen the cells before it; a stop from the hook keeps the cells up to the one it
  was called for and drops the rest of the batch, so the result is the sequential run's.

`parrotfish-py` enables the feature. `wasm32` never runs threads: rayon is not a dependency
there, and the code takes the sequential path; the Web Worker is the way to fit off the main
thread. Cargo unifies features across a workspace, so `cargo test --workspace` builds
`parrotfish-core` with `parallel` (through `parrotfish-py`) and runs the parity cases on the
parallel path, and `cargo test -p parrotfish-core` builds it without; both give the same parity
summary. Unit tests compare the two paths bit for bit: `ga_parallel_is_ga_bit_for_bit` and
`ga_parallel_fails_at_ga_s_first_error` (`ga`), `parallel_evaluation_is_sequential_bit_for_bit`
(`elefan::ga`) and `parallel_cells_are_sequential_bit_for_bit` (`elefan::rsa`). CI runs only
the `parallel` build (#73): those unit tests cover the sequential path, and so do the Node tests,
since wasm32 always takes it; `cargo test -p parrotfish-core` stays a local check.

### Benchmarks

`cargo bench -p parrotfish-core` (add `--features parallel` for the thread pool) runs
`benches/elefan.rs` (divan) on alba, synLFQ4 and synLFQ5, with the reference cases' data and
settings:

| Benchmark | What it times | alba | synLFQ4 | synLFQ5 |
| --- | --- | --- | --- | --- |
| `restructure` | `lfq_restructure` | `MA = 7` | `MA = 11` | `MA = 11` |
| `fit_curves_data` | `FitCurvesData::new` | as above | as above | as above |
| `fit_50`, `score_50` | `fit`, `score` on the 50 parameter sets of `fitcurves_*_bulk` | | | |
| `elefan_ga_run` | `elefan_ga` | `elefan_ga_defaults_alba` | `elefan_ga_example` | `elefan_ga_defaults_synLFQ5` |
| `elefan_rsa` | `elefan` | `elefan_example_optimise` (200 cells) | `elefan_seasonal` (9 cells) | `elefan_default_k` (100 cells) |

`reference/bench_r.sh` times the same calls in TropFishR (`reference/bench/bench.R`, in the
reference image; `PLATFORM=linux/arm64` to run natively on Apple Silicon). The benchmarks run
locally only, never in CI.

Measured 2026-12-09 on an Apple M2 Max (8 performance and 4 efficiency cores, 32 GB), macOS
26.6.2, Rust 1.97.1 (release profile); R 4.6.1 and TropFishR 1.7.7 in the reference image,
natively (linux/arm64, Docker 29.0.1). The fastest of 10 to 100 runs (R: of 3 or 20); other
work was running on the machine, so the parallel times in particular vary from run to run.

| Benchmark | Data | R | R, amd64 emulated | Rust before #14 | Rust | Rust, `parallel` | R / Rust (`parallel`) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `restructure` | alba | 0.62 ms | 1.24 ms | 2.75 µs | 2.75 µs | | 226 |
| | synLFQ4 | 6.84 ms | 12.9 ms | 46.3 µs | 46.7 µs | | 147 |
| | synLFQ5 | 6.79 ms | 12.3 ms | 45.9 µs | 47.7 µs | | 142 |
| `fit_50` | alba | 17 ms | 36 ms | 115 µs | 118 µs | | 144 |
| | synLFQ4 | 31 ms | 64 ms | 475 µs | 431 µs | | 72 |
| | synLFQ5 | 31 ms | 61 ms | 466 µs | 422 µs | | 73 |
| `score_50` | alba | (as `fit_50`) | | | 38.2 µs | | 445 |
| | synLFQ4 | | | | 121 µs | | 256 |
| | synLFQ5 | | | | 121 µs | | 257 |
| `elefan_ga_run` | alba | 1.76 s | 3.76 s | 12.9 ms | 5.30 ms | 5.88 ms | 333 (300) |
| | synLFQ4 | 1.58 s | 2.82 s | 19.2 ms | 5.67 ms | 3.31 ms | 278 (476) |
| | synLFQ5 | 13.1 s | 23.5 s | 229 ms | 80.8 ms | 19.5 ms | 163 (674) |
| `elefan_rsa` | alba | 1.21 s | 2.65 s | 9.49 ms | 3.25 ms | 0.86 ms | 372 (1409) |
| | synLFQ4 | 141 ms | 240 ms | 1.78 ms | 0.56 ms | 0.25 ms | 251 (557) |
| | synLFQ5 | 1.25 s | 2.12 s | 17.4 ms | 4.89 ms | 1.05 ms | 256 (1194) |

"R" is the native arm64 image; "R, amd64 emulated" the default reference image (x86_64, run by
Docker's emulation), for scale only. R's `system.time()` counts whole milliseconds, so
`restructure` is timed over 100 calls.

`fit_50`'s Rust after #14 is `fit`; `score_50` is the optimisers' path. `lfq_restructure` and
`FitCurvesData::new` run once per fit and were left as they were (`FitCurvesData::new` is a
little faster without its hash map). The parallel times depend on the work per generation or
batch: alba's generations (100 fits of under a microsecond) are too small to share among
threads, and its `ELEFAN_GA` is slower with `parallel`; synLFQ5's are four times faster.

#68's port of glibc's `exp`, `log`, `sin`, `pow` and `log10` (see "Maths library"), which
aarch64 macOS now calls in place of Apple's libm, left the times where they were, measured
2026-12-15 the same way against `main` (in brackets): `score_50` 35.2, 110 and 106 µs (36.5,
119, 114), `elefan_ga_run` 4.82, 5.36 and 75.3 ms (4.91, 5.68, 79.0), `elefan_rsa` 3.00, 0.51
and 4.59 ms (3.34, 0.54, 4.99). The port alone is slower than Apple's libm (`score_50` 65.7 µs
on alba), and `c_pow(x, 1)`'s shortcut, which skips the VBGF's commonest `pow`, makes up for
it. On x86_64 the port takes 2.2 to 2.9 times as long as glibc itself, where `mul_add` calls
`fma()` without the `fma` target feature (Docker's emulation on the same Mac, for the ratio
only): `elefan_rsa` 21.7 against 9.9 ms (alba), 3.44 against 1.42 (synLFQ4) and 28.8 against
13.5 (synLFQ5), `score_50` 339 against 115 µs, 891 against 333 and 944 against 351. That is
why x86_64 Linux with FMA and AVX2 keeps glibc's own functions, which give the same results.

## Parity testing

### Reference outputs

`reference/run_r_reference.sh` runs the pinned TropFishR in Docker on the reference cases and
writes the outputs to `reference/output/`, which are committed (`reference/README.md`). The cases
come in families, one per TropFishR function (`restructure`, `vbgf`, `date2yeardec`,
`mempirical`, `fitcurves`, `lfqcreate`, `lfqmodify`, `elefan_ga`, `elefan`, `ageatlength`,
`catchcurve`, `elefansa`, `lfqresample`, `elefan_ga_boot`, `elefan_sa_boot`, `bootsummary`, `catchcurve_boot`,
`bootunisummary`, `selectogive`, `zbevertonholt`, `zcpue`, `mstochthen`, `powellwetherall`, `vpa`, `predictmod_ypr`,
`lfqraise`, `stocksim`, `predictmod_tb_grid`, `vpa_boot`, `predictmod_tb_fm`, `predictmod_boot`, `prodmod`, `select`; `gensa` for GenSA's `GenSA()`, `tdist` for R's `pt()`, `qt()` and `pbeta()`, `rrandom` for R's
random numbers and `GA::ga()`'s draws, `optimise` for R's `optimize()`, `ascharacter` for R's
`as.character()` and `as.numeric()` of doubles, `smoothspline` for R's `smooth.spline()` and
`predict()` of it): a cases
file `reference/cases/<family>.csv` with the function's arguments as columns, a runner in
`RUNNERS` of `reference/r/run_reference.R`, and outputs in `reference/output/<family>/<case>/`.
R writes the inputs it used next to its results (the data, the `param` list, the ages and
lengths, the measurements, and the arguments of `lfqCreate`, `lfqModify` and `catchCurve`), and
`crates/parrotfish-core/tests/parity.rs`, which has one comparison per family (`FAMILIES`),
reads them, runs the port and compares at the family's tiers. One summary covers every family.
The tests also check that the outputs come from the pinned commit, that every cases file has a
comparison, that case names are unique across families, and that every output folder has a
case.

The cases in `SLOW_CASES` (`parity.rs`) run only with `PARROTFISH_FULL_PARITY=1`; otherwise
the summary lists each as `skip` and its family's line counts it as skipped (`13/13 reference
cases match R, 0 failing, 1 skipped`). CI does not set it; the release workflow does (#145, the
`parity` job of "Releases"), with Python's and Node.js's slow cases, and publishes nothing if one
fails. The one slow case is
`bootsummary_binned3_blocks` (#95; see "Kernel density (ks)"): about 70 s of a debug build,
which would more than double CI's test step. Optimising `parrotfish-core` in the dev profile
(`[profile.dev.package.parrotfish-core] opt-level = 2`) was measured instead and left out: it
changes no value (the parity summary was the same line for line, the slow case included) and
cuts the parity run from 21 s to 2.9 s, but the slow case still takes about 19 s optimised, and
compiling the crate at `opt-level = 2` adds about 20 s to a cold build of the workspace's
crates on 4 jobs (6 s to 26 s; aarch64 macOS, `CARGO_INCREMENTAL=0` as in CI, 2026-12-18),
more on CI's runner, and to `maturin develop` and both wasm-pack builds too. With the case, the
test step would have grown by well over the 10 s #95 allows; without it, the gate costs
nothing.

The measurements of the `lfqcreate` cases are simulated in R with fixed seeds
(`reference/r/simulate_measurements.R`, run by `reference/simulate_measurements.sh`) or written
by hand, and committed to `reference/input/` in the long layout; two cases read the example
files of TropFishR's vignette "Length-frequency data" (`inst/extdata/lfq1.csv`, `lfq2.csv`)
as the vignette does.

### The pinned commit

`reference/TROPFISHR_COMMIT` is `f64e2c1` (2026-12-09, version 1.7.8), upstream `master`'s
head when it was pinned. Each move diffs the R source between the two commits, reruns every
reference case and records here what changed.

| Move | R source changed | Ported functions touched | Reference outputs |
| --- | --- | --- | --- |
| `15cf896` (1.7.7) to `f64e2c1` (1.7.8), #81 | `R/catchCurve.R`: `Linf`, `K`, `t0`, `L50`, `L75`, `L95` start as `NULL`, so the selection ogive of age data gives `t50` to `t95` (tokami/TropFishR#55, `c500ce8`) and no workspace variable is used; every value of `ln_1_S_1` that is not finite is NA, with a warning when fewer than two classes are left; the result is no longer renamed by value (`names(ret2)[which(ret2 %in% L50)] <- "L50"`). `R/plot.catchCurve.R`: the age ogive's plot and an empty selection panel (not ported). `DESCRIPTION` (version, date), `NEWS.md`, `tests/testthat/` (`helper.R`, `test-mortality.R`), `.Rbuildignore`, CI workflows, `README.md`, `docs/`. `NAMESPACE` unchanged | `catchCurve` (`catch_curve`, `catch_curve_age`) and through it `catchCurve(boot = )` (`catch_curve_boot`) | Every family but `catchcurve` byte-identical, `catchcurve_boot` included (its resamples never had an `L75` or `L95` equal to `L50`). `catchcurve`: `catchcurve_age_ogive` and `catchcurve_age_ogive_constant` now give the ogive where R stopped; `catchcurve_two_lines_ogive_grep` and `catchcurve_ogive_first_point` keep the names of `t50` to `L75` (R called them all `L95`) and warn; `catchcurve_ogive_no_cases` and `catchcurve_age_ogive_no_cases` warn before `lm()` stops; in `catchcurve_vignette`, `catchcurve_seasonal_ogive`, `catchcurve_binsize4_matrix_ogive` and `catchcurve_two_lines_ogive_grep` R writes the `ln_1_S_1` of `Sobs` above 1 as `NA`, not `NaN` (the same missing value); `provenance.txt` and `r-package-versions.csv` name the new commit. Added: `catchcurve_ogive_not_estimated`, `catchcurve_age_ogive_not_estimated`, `catchcurve_age_ogive_sobs_one` |

### Tolerance tiers

| Tier | Applies to | Pass condition |
| --- | --- | --- |
| `EXACT` | `peaks_mat`; which scores are positive, negative and zero; `date2yeardec`; `M_empirical`'s row names, which estimates are NA, and Gislason's `Bl`; `lfqFitCurves`'s `agemax`, `ncohort`, number of curve points, curve times and cohorts, and the cells hit; `lfqCreate`'s and `lfqModify`'s mid-lengths, dates and catch; every value of `rrandom` (draws, samples, the GA's populations, fitness and solutions, and the generator's state after each call); `ELEFAN_GA`'s estimates (`par`), bounds, `ncohort`, `agemax`, generations, solutions, last population and the generator's state after the run; every value of `optimise` (the points evaluated, the result) and `ascharacter` (the strings, the numbers read back); `ELEFAN`'s `Linf`, `K` and `agemax` of each fit (except `K` of the default grid), the names of `score_mat`, and the estimates' `Linf`, `K`, `ncohort` and `agemax`; `catchCurve`'s regression points and residual degrees of freedom, whether it has a selection ogive, whether the ogive has `L50` to `L95`, R's names of its values, and whether it warns that the ogive could not be estimated; `lfqResample`'s counts and the generator's state after it; `ELEFAN_GA_boot`'s seed, `Linf`, `K`, `t_anchor`, `C`, `ts` and `agemax` of each resample, and with `parallel = FALSE` its data, generations, `ncohort` and the generator's state after its `ELEFAN_GA`; `ELEFAN_SA_boot`'s seed and `agemax` of each resample, and with `parallel = FALSE` its data, `ncohort`, number of evaluations and the generator's state after its `ELEFAN_SA`; `bootSummary`'s (and `ELEFAN_GA_boot`'s summary's) rounded `Rn_max`, `maxDen` and `multiCI` but their `phiL`, the unwrapped `t_anchor` and `ts`, and its warning, word for word; `catchCurve(boot = )`'s regression points of each resample (`ccAutoRegInt`'s or `reg_int`), the reason a resample is skipped, knife-edge selection, the number of points of each regression and of failed ogives, and `maxDen` of its summaries; `bootUniSummary`'s `maxDen` and R's message where `ks::kde()` stops; `select_ogive`'s knife-edge selection (0 or 1); `Z_CPUE`'s column names and kinds of `Z_mat`, its cohort labels, and what R does with the inputs Rust rejects (`NULL`, NA, a stop); `recruitment`'s `cor_months`, `months`, `months_abb` and which outputs are vectors; `MstochThen`'s `maxDen` of `M_Then`, and every coefficient and residual of the embedded `thenBoot` against R's (bit for bit); `VPA`'s warnings and printed messages, word for word and in order; `VPA(boot = )`'s skip reasons, plus-group flags, length-class counts, warnings (word for word and in order) and `maxDen` of N and B; `smooth.spline`'s number of observations, of unique `x` and of coefficients (`nk`), LINPACK's `info` where R warns, and whether it warns; which of `stock_sim`'s vectors and totals R has, and their lengths; `predict_mod(type = "ThompBell")`'s reference points `F01`, `Fmax` and `F05`, the shape of its matrices, and whether it has `Lc_change`, `tc_change` and `currents`; with `FM_change` only, its `F01`, `Fmax`, `F05` and `F04` (among the 500 fishing mortalities of the splines), which of the totals and of `df_Es`'s columns R has, and where R keeps the error of the spline of the SPR; every value of `gensa` and `elefansa`, and `ELEFAN_SA_boot`'s estimates, `phiL`, `Rn_max` and first resample's scores, on x86_64 Linux (else `PATH`); whether R stops, and why | identical (`rrandom`, `ELEFAN_GA`, `optimise`, `ascharacter`, `lfqResample`, `ELEFAN_GA_boot`, `gensa`, `elefansa`, `ELEFAN_SA_boot`: bit for bit, -0 apart from 0) |
| `CLOSE` | `rcounts`, `ASP`, the VBGF's lengths, `M_empirical`'s estimates; `lfqFitCurves`'s lengths, relative ages, `ESP`, `fASP` and `fESP`; `ELEFAN_GA`'s `Rn_max`, `phiL`, the best and mean fitness of each generation and the last generation's fitness; `ELEFAN`'s `t_anchor` and `ESP` of each fit, `K` of the default grid (from `exp()`), `score_mat`, and the estimates' `t_anchor`, `phiL`, `Rn_max` and `ASP`; the VBGF's ages at length; `catchCurve`'s re-binned mid-lengths and catch (`binSize`), points, each line's coefficients, `r.squared`, `Z`, `se`, confidence interval and `FM`, and the ogive's `T1`, `T2`, `Sobs`, `ln_1_S_1`, `Sest`, `t50` to `t95` and `L50` to `L95`; `ELEFAN_GA_boot`'s `phiL` and `Rn_max` of each resample; `bootSummary`'s `median` and `CI`, and `phiL` of `maxDen` and `multiCI`; `catchCurve(boot = )`'s Z, FM, `L50`, `L75`, intercept and points of each resample, its medians, `CI` and `regint`; `bootUniSummary`'s `median` and `CI`, and its `ks::kde()`'s bandwidth `h` and grid; `Z_BevertonHolt`'s `Lmean`, `tmean`, `Lprime`, `tprime` and `Z`; `Z_CPUE`'s Z of `Z_mat` and `Z`; `select`'s vectors, regression coefficients and scalars of both experiments; `prod_mod`'s `year`, `Y`, `f`, `CPUE`, `ln_CPUE`, both regressions' `a` and `b`, MSY, fMSY and virgin biomass; `recruitment`'s `ti`, `tS_frac`, `all_recruits`, `mean_recruits` and `per_recruits`; `MstochThen`'s `M_Then` of each resample, its median and `CI`; `select_ogive`'s trawl ogive and gillnet curves; `powell_wetherall`'s `Lprime`, `Lmean_Lprime`, `Linf_est`, `ZK`, their standard errors and confidence intervals; every output of `VPA` (`classes.num`, `catch.cohort`, `catch_numbers`, `FM_calc`, `Z`, the survivors, `annualMeanNr`, `natLoss`, the mean body weight, biomass and yield); `VPA(boot = )`'s N, B, mid-lengths and fishing mortality at length of each resample, its medians and `CI`; every value of `predict_mod(type = "ypr")` (`FM_change`, `Lc`, `tc`, the runs, `df_Es`, `currents`) and which columns it has; every value of `stock_sim` (`dt`, `N`, `dead`, `C`, `Y`, `B`, `SSB`, `V` and the totals); `predict_mod(type = "ThompBell")`'s `FM_change`, `E_change`, `Lc_change`, `tc_change`, `Lt`, `sel`, six matrices and `currents`, and `df_Es`'s `Lc`, `tc`, `E01`, `Emax` and `E05`; with `FM_change` only, its totals per fishing mortality (`totC`, `totY`, `totV`, `meanB`, `meanSSB`, `SPR`, `FM_change`, `E_change`), `df_Es`'s `Lc`, `tc`, `E*`, `YPR_F*`, `BPR_F*` and `SPR_F*`, and `currents`; every value of `tdist` (`pt`, `qt`, `pbeta`; the summary gives the largest difference in units in the last place); `smooth.spline`'s unique `x`, weights, `yin`, fitted values and leverages, `tol`, `df`, `lambda`, `ratio`, `spar`, `cv.crit`, `pen.crit`, `crit`, knots, coefficients, `min` and `range`, and `predict()`'s values for `deriv` 0 to 4 | `abs(rust - r) <= 1e-12 * abs(r) + 1e-12` |
| `KDE` | `bootSummary`'s kernel density: the bandwidth matrix `H` of `ks::Hpi` and the density `ks::kde` gives at each resample; `bootUniSummary`'s: the density on `ks::kde()`'s grid | Densities `abs(rust - r) <= 1e-9 * abs(r)`; `H[i, j]` `abs(rust - r) <= 1e-9 * sqrt(H[i, i] * H[j, j])`; `bootUniSummary`'s alike |
| `PATH` | `gensa`, `elefansa` and `elefan_sa_boot` on platforms where they were not measured to replay R's runs. On x86_64 Linux (the platform R ran on), aarch64 macOS and wasm32 they are `EXACT`, bit for bit (#104): every point and score evaluated; `value` and `par`; `Linf`, `K`, `t_anchor`, `C`, `ts`, `phiL` and `Rn_max` (of each resample) | The evaluations identical up to the first that differs, if any (the summary says where); the number of evaluations, `ncohort` and `agemax` identical; the results within `abs(rust - r) <= 1e-6 * abs(r) + 1e-12` |

`gensa` and `elefansa` are `EXACT` on x86_64 Linux, aarch64 macOS and wasm32. On x86_64 Linux every point GenSA evaluates, every
score and every result is bit-identical to R (measured 2026-12-09, `rust:1.97.1-bookworm` in
Docker, as CI). A search is chaotic: GenSA's visiting step calls `exp`, `log` and `sin`, and a
last-bit difference in one visit, magnified by the heavy-tailed distribution and wrapped into
the box, sends the search down another path from there. Before #68 that happened on aarch64
macOS in 3 of the 10 `gensa` runs and 5 of the 15 `elefansa` cases, and through JavaScript
(wasm32) in 11 of the 12 `elefansa` runs. Since #68 those functions are glibc's on every
platform (see "Maths library"), and every run replays R's on aarch64 macOS and wasm32 too, so
since #104 those are held to `EXACT` as well (decided with the user, 2026-12-21): `REPLAYS_R` in
`tests/parity/gensa.rs`, and in the Python tests; the Node.js tests know no other tier. A
compiler that contracted other arithmetic, or a maths function that is not ported, now fails
there. Any other platform keeps `PATH`, until its runs are measured: the Python tests of the
release's Linux aarch64 and Windows wheels are at `PATH`. Two changes were tried on
2026-12-09: evaluating `f(x - e)` before `f(x + e)` in the gradient, and not copying the point
into the state in `fObjective` (reproduced behaviours 3 and 4 of "GenSA::GenSA() (gensa)"). On
x86_64 Linux each fails 9 of the 10 `gensa` cases and 11 of the 15 `elefansa` cases; the rest
are R's errors and `maxit = 1`. On aarch64 macOS before #68, at `PATH`, each still failed the same 11
`elefansa` cases, but only 1 `gensa` case (`gensa_step2`): the smooth test functions reach the
same minimum, with the same counts, by another path.

An `OUTCOME` tier (#61) accepted `elefansa` runs through JavaScript that failed `PATH`: on
wasm32 Rust's port of musl's libm left R's path within 5 to 80 evaluations, and 5 of the 12
runs ended at other estimates. #68 removed it: every case through JavaScript now passes `EXACT` (#104),
with every value bit-identical to R's (measured 2026-12-15, Node.js 24).

These tiers are the acceptance criteria. A case may move to a looser tier only with an entry under
"Differences between Rust and R" explaining why.

`CLOSE` is not `EXACT` because R's own results differ between platforms in the last bits (see
"Summation"), and C's maths functions are glibc's only where `src/glibc/` ports them (see
"Maths library"). Its margin is wide on both sides: platform noise is about 1e-15,
while a real change of the algorithm shows up at 1e-2 or more. Moving step F's sums after the
clearing of the -1 scores (`lfqRestructure`, reproduced behaviour 4) fails 15 of the 18 cases;
leaving out the VBGF's `S(t0)` term fails 13 of the 26, and ignoring `t_anchor` 12. Storing
Gunderson and Dygert's estimate fails 5 of the 33 `M_empirical` cases, and scaling Pauly's
estimates for `schooling` before rounding fails 1. In `lfqFitCurves`, the cells hit are `EXACT`
because a single bin that differs changes `ESP` by a whole score: anchoring at `t_anchor`
without R's `+ 1e6` fails 3 of the 38 cases, right-closed bins 1, counting a relative age of 0
as a curve point 1, and flagging out at the last cell of a peak instead of its highest 17. In
`rrandom`, leaving out `ga()`'s hidden `rnorm(10)` fails all four `ga()` cases, a stable sort instead of `revsort` fails 10 cases,
counting bits instead of R's `ceil(log2(n))` fails `rrandom_sample_replace_2p49p1`, and drawing
for `runif(a, a)` fails `rrandom_runif_equal`. In `ELEFAN_GA`, the estimates are `EXACT`
because the GA's own arithmetic is `+ - * /` (#10): the score reaches the draws only through
comparisons and the selection probabilities, so a last-bit difference in it changes no draw,
while any change in the algorithm moves the estimates by far more than a bit. Rounding the
default elitism with `f64::round` fails `elefan_ga_options`, drawing the mating pairs when
`pcrossover = 0` fails `elefan_ga_no_crossover`, and leaving out the rounding of tied solutions
fails 10 `elefan_ga` cases and three `rrandom` runs. In `ELEFAN`, every fit is compared in R's
order, so a change in the search shows up as a different number of fits or a different point:
Brent's `fu < fx` instead of `fu <= fx` fails 4 of the 22 `optimise` cases and 12 of the 25
`ELEFAN` cases, taking the last best cell instead of the first fails 4, and leaving `K`
unrounded in the row names fails 5. `t_anchor` read back without R's 15 digits stays within
`CLOSE` and lowers the identical count by 38. In `lfqModify`, setting the missing counts to 0 also after
`minDate` fails 5 of the 72 cases, summing the plus group with its larger classes in one go 1,
dating the aggregated samples in the order of the groups 4, and aggregating a vector 2.
In `lfqResample`, rounding the sample size half away from zero (`f64::round`) fails 2 of the 15
cases. In `ELEFAN_GA_boot`, each resample's estimates are `EXACT` for the reason `ELEFAN_GA`'s
are, and the resampled data and the generator's state after each resample are compared too.
In `ELEFAN_SA_boot`, fitting the data instead of the resample fails the 6 cases that fit.
In `catchCurve(boot = )`, not running the catch curve again without the selection ogive when it
stops with it fails 3 of the 21 cases, and ignoring `robustReg`'s test fails
`ccboot_alba_robust`. In `bootUniSummary`'s kernel density, binning the value at `linbin`'s last
grid point fails 12 `bootunisummary` and 12 `catchcurve_boot` cases, and `symconv.1d` without
R's half-to-even `round()` 5 and 7. In `bootSummary`'s binned density, placing `symconv.nd`'s
counts from `L` instead of `round(N/2) + 1` fails `bootsummary_binned3`. In `VPA`, taking
`exp((F + M) * dt)` in the old length-based algorithm fails `vpa_hake_old` and
`vpa_hake_old_noplus`. In `lfqRaise`, sorting the years the other way fails 5 of the 38
`lfqraise` cases and `vpa_landings_two_years_by_year`. In `smooth.spline`, 1/3 for `sgram`'s
0.3330 fails the 41 of the 59 `smoothspline` cases that fit, and the last point's leverage
taken at the knot 39 (see "smooth.spline", "Parity"). In `stock_sim`, the mid-length's weight
for the plus group fails 12 of the 52 `stocksim` cases; in the Thompson and Bell grid, another
rounding of the slopes for `F01` fails `tbgrid_slopes_tied` or `tbgrid_slopes_flat` (see
"predict_mod (ThompBell)", "Parity").

`KDE` is not `CLOSE` because the bandwidth comes from a BFGS search over a function computed
with eigen and singular value decompositions that are not LAPACK's (see "Kernel density" under
"Differences"): R's own bandwidth moves by about 7e-12, relative, when one input moves by an
ulp. Measured 2026-12-09 on aarch64 macOS, the largest difference of the exact estimators is
2.2e-12 of the scale (`bootsummary_seasonalised`), 450 times inside the tier; densities differ
by at most about 1e-11. The binned ones (`bootsummary_binned3`, 2026-12-15) are within 2.2e-11,
45 times inside (5.9e-12 before #68: ks's `pow` is glibc's on aarch64 macOS since, and the
search for the bandwidth lands a few ulp elsewhere). `H[i, j]` is judged against `sqrt(H[i, i] H[j, j])`, the scale of its variances, because a
covariance near 0 has a large relative difference from a tiny absolute one (1.2e-10 relative
in `bootsummary_alba_boot`, 1.1e-12 of its scale). `maxDen` and `multiCI` stay `EXACT`: they
are values of the resamples, chosen by comparing densities, and Rust's densities keep R's order.
The closest two different densities of a case are 3.4e-11 apart, relative
(`bootsummary_minimal`, where Rust's are within 1e-13 of R's), and repeated resamples have
equal densities in both (`bootsummary_ties`). Two densities closer than Rust's error would make
`maxDen` or `multiCI` differ from R's: that would be a case to record, not a tier to loosen.

`bootUniSummary`'s density is bit-identical to R's on x86_64 Linux. It is `KDE`, not `CLOSE`,
for other platforms: `dnorm`'s `exp` and `fft()`'s `sin` and `cos` come from the maths library,
and the convolution by `fft()` spreads a last-bit difference over the whole grid, so the
densities far below the largest one (the grid's ends, about 1e-5 of it) take a relative
difference larger than their own rounding. On aarch64 macOS the largest is 4.3e-13, relative
(`bootuni_rounded`, 1.4e-16 of its largest density), 2300 times inside the tier. `maxDen` stays
`EXACT`: it is a grid point, the grid comes from `h` and the range, and Rust's densities keep
R's order. Two grid densities closer than Rust's error would make it differ: none is in the
cases. `maxDen` does move with the last bits of the values themselves ("bootUniSummary",
reproduced behaviour 1), so the `catchcurve_boot` and `vpa_boot` comparisons use R's resamples for a column
whose values Rust does not give to the bit, rather than loosening the tier.

Every `rcounts` value, `ASP`, decimal year, `M_empirical` estimate, `lfqCreate` and `lfqModify`
value, and
`rrandom`, `optimise` and `ascharacter` value is bit-identical to R, and so is every cell
`lfqFitCurves` hits, and every `ELEFAN_GA` estimate, solution and population. Every `ELEFAN`
fit, score and estimate is bit-identical to R, and so is every `lfqResample` count, every
`ELEFAN_GA_boot` resample's data, estimates, generator state and `phiL`, and `bootSummary`'s
`maxDen`, `multiCI`, `median` and `CI`, but no value of its kernel density (`KDE`). The VBGF's
lengths and ages, and `lfqFitCurves`'s lengths, relative ages and scores, are all bit-identical
on x86_64 Linux, aarch64 macOS and wasm32 (since #68; see "Maths library"). The
summary reports the identical values per case and per family, the platform Rust ran on and, for
the VBGF, the largest difference in units in the last place and as a share of `CLOSE`'s
margin. A fall in an
identical count is worth a look even while `CLOSE` passes. R's `exp()` and `sin()` shortcuts
(VBGF, reproduced behaviours 6 and 7) move lengths by about 1e-16, below `CLOSE`'s margin: the
identical counts and the unit tests catch a change there, not the tier.

### Running

```sh
cargo test --workspace                                       # everything, parity included
cargo test -p parrotfish-core --test parity -- --nocapture       # parity only, printing the summary
cargo test --release -p parrotfish-core --test parity -- --ignored --nocapture   # ELEFAN_SA's statistical test
cat .parity-summary.txt                                      # the summary of the last run
cd crates/parrotfish-py && uv run maturin develop && uv run pytest   # the Python tests, parity included
cd crates/parrotfish-wasm && npm run build:node && npm test          # the JavaScript tests, parity included
```

The parity test writes its summary, with the R provenance, to `.parity-summary.txt` at the
repository root (git-ignored). The Python and JavaScript parity tests (see "Python API" and
"WebAssembly API") pass or fail at the same tiers and write no summary file: the values are
Rust's, so their identical counts are the Rust run's on native targets. On wasm32 the maths
library differs, and the JavaScript tests print their own counts (`node --test` diagnostics).

## Differences between Rust and R, and how they are handled

### Summation

R accumulates `sum()` and `mean()` of doubles in `long double` (80-bit on x86_64 Linux and
Windows, 128-bit on aarch64 Linux, 64-bit, so plain double, on macOS arm64), and `mean()` makes a
second pass to correct the first (`real_mean`, R's `summary.c`). `parrotfish_core::rnum` computes both
with compensated (double-double) arithmetic, which gives the double nearest the exact result, as
R's extended accumulator does in almost every case. `colSums()` (R's `do_colsum` in
`array.c`) also sums each column in long double, and `lfqCreate` and `lfqModify` take
`rnum::sum` for it. `prod()` (`rprod` in `summary.c`) multiplies a vector in long double too:
`rnum::prod_na_rm`, for `ypr_sel`, in double-double, with an infinite partial product
staying infinite (R's long double can come back from beyond the double range; no case).

Effect: identical to R on x86_64 for all 18 cases. With plain double reductions instead (R's own
two-pass mean, as R computes on macOS arm64), 64-100% of the scores per case were identical, the
others differed by at most 8.9e-16, and `ASP` by at most 1.4e-14 (measured 2026-11-24).

One value of the reference cases shows the difference between the two (#120, measured
2026-12-17 on x86_64 Linux and aarch64 macOS): `stock_sim`'s `totY <- sum(Y, na.rm = TRUE)` for
one cell of `tbgrid_example_hake` (`predict_mod(type = "ThompBell")`, `FM_change` 0.5 and `Lc`
44). R's accumulator rounds each partial sum of the 14 yields to 64 bits and the last to 53,
which gives 383.5697815374872; the exact sum of those doubles is nearer 383.56978153748724,
one unit in the last place above, which is what `rnum::sum` (and a plain double sum) returns.
It is within `CLOSE`, and the only one of the 27917 values of `predictmod_tb_grid` and the 4316
of `stocksim` that is not bit-identical. A second (#122, measured 2026-12-18 on aarch64 macOS)
is `totV <- sum(V, na.rm = TRUE)` of `tbfm_scalar_fm_normal_fixed` at `FM_change` 2: the 14
values summed in R's 80-bit accumulator give 331.5176275238267, the exact sum rounds to
331.51762752382666 (checked with exact rational arithmetic), `rnum::sum`'s; the only one of the
19460 values of `predictmod_tb_fm`. `predictmod_boot` (#124, measured 2026-12-18 on aarch64
macOS) has seven more, all `stock_sim`'s `totY` sums at one fishing mortality of one resample,
one unit in the last place off: `totY[[11]][19]` of `pmboot_tb`, `pmboot_tb_no_mat`,
`pmboot_tb_lw_g` and `pmboot_tb_stock_size` (the same resample, 22.456871278428853 for R's
22.45687127842885), and three of the 200 resamples of `pmboot_tb_200`; the reference points
read off the splines of those yields are bit-identical. An accumulator that rounds as the x87's
does would close them (#138).

### Long double in as.character and as.numeric

R's `as.character()` of a double (`scientific`, `format.c`) and `as.numeric()` of a string
(`R_strtod5`, `util.c`) scale by powers of ten in `long double` and round twice (see "R's
as.character and as.numeric of doubles"). `long double` is the x87 80-bit format on x86_64
Linux and Windows, 128-bit on aarch64 Linux, and plain double on aarch64 macOS, so R's own
strings and numbers differ between platforms in about 1 in 3000 values. `rformat` emulates
x86_64's format with integer arithmetic, so Rust gives the reference platform's results on every
platform. `lfqCreate` and `lfqModify` use it too, through `rnum::as_character_key` and
`rnum::as_numeric_as_character`.

Effect: every `ascharacter` value (2778 strings, 2778 numbers), every `ELEFAN` name and
estimate, and every `lfqCreate` and `lfqModify` count and mid-length (including the four
`*_long_double*` cases, which fail with correctly rounded text) is bit-identical to R on x86_64. Against R on aarch64 macOS, about 1 in 3000 estimates
of `Linf` or `t_anchor` would differ in the 15th digit or by one unit in the last place (not
measured on an aarch64 R).

### Maths library

R's `exp`, `log`, `log10`, `log2`, `log1p`, `expm1`, `sin`, `cos`, `tan` and `pow` come from
the C library: glibc 2.39 in the reference image (Ubuntu 24.04, x86_64). There glibc's IFUNC
resolver picks the builds compiled with `-mfma -mavx2` (`__exp_fma`, `__log_fma`, `__pow_fma`,
`__sin_fma`, `__cos_fma`, `__tan_fma`, `__expm1_fma`, `__log1p_fma`, `__log2_fma`; `log10` has
no FMA build and calls `log`), because the processor (and Docker's emulation) has FMA and AVX2.
Other C libraries round some results differently in the last bit: Rust's `f64::exp` and the
others call the platform's C library on native targets (Apple's libm on macOS) and a Rust port
of musl's libm on wasm32. In the VBGF that difference grows where `1 - exp(...)` cancels (ages
near `t0`); in GenSA one different visit sends the search down another path (see "Tolerance
tiers").

So `parrotfish_core` has its own port of those ten functions from glibc 2.39, crate-private, in
`src/glibc/`: `exp`, `log`, `pow` (#68) and `log2` (#103) from Arm's optimized-routines code in
glibc (`e_exp.c`, `e_log.c`, `e_pow.c`, `e_log2.c` and their tables), `sin` (#68), `cos` and
`tan` (#103) from the IBM Accurate Mathematical Library (`s_sin.c`, `sincostab.c`, `branred.c`;
`s_tan.c`, `utan.h`, `utan.tbl` and `dla.h`), and `log10` (#68), `expm1` and `log1p` (#103) from
Sun's fdlibm (`e_log10.c`, `s_expm1.c`, `s_log1p.c`). `cos` shares `s_sin.c`'s `do_cos`,
`do_sin`, `reduce_sincos` and `branred` with `sin`. The port follows the FMA builds: each
multiply-add that GCC fused in `libm.so.6` of the reference image (read from its disassembly) is
an `f64::mul_add`, which rounds once on every target (software on wasm32), and every other
operation is unfused. The tables (`exp_data.rs`, `log_data.rs`, `pow_log_data.rs`,
`log2_data.rs`, `sincostab.rs`, `utan_tbl.rs`) and the constants were checked against the bytes
of the reference image's `libm.so.6` (for #103: `log2`'s 146 table values, `utan.tbl`'s 744,
and every constant of `utan.h`, `s_expm1.c` and `s_log1p.c`). The port sets no `errno` and
supports only round-to-nearest, as R uses.

`rnum::c_exp`, `c_log`, `c_log10`, `c_log2`, `c_log1p`, `c_expm1`, `c_sin`, `c_cos`, `c_tan`
and `c_pow` are C's functions as the ported R and C code calls them (`rnum::exp`, `sin` and
`pow`, R's vector `exp()`, `sin()` and `^`, call them in turn); the crate-private trait
`rnum::CMath` gives them as methods (`x.c_exp()`), so a call reads as the `f64` method it
replaces. On x86_64 Linux with glibc and a processor with FMA and AVX2 they call the C library,
which gives glibc's FMA results; everywhere else (macOS, wasm32, other Linux targets, an x86_64
processor without FMA) they call the port. The port costs 2.2 to 2.9 times the C library's time
in `elefan_rsa` and `score_50` on x86_64 (emulated, see "Benchmarks"), where `mul_add` calls
`fma()` without the `fma` target feature, so R's platform keeps its C library. Since #103 every
C maths call of `parrotfish_core` goes through them: `rstats` (`toms708`, `t_dist`, `normal`,
`gamma`, `fft`, `smooth_spline`, `sbart`), `mortality` (`catch_curve`, `empirical`), `ks`, `kernsmooth`, `rlinalg`,
`rformat` (`log10`), `rrandom` (`log2`), as well as the ELEFAN path, growth, GenSA, the
selectivity, VPA and `predict_mod`. `crates/parrotfish-core/clippy.toml` forbids `f64::exp`, `ln`, `log10`,
`log2`, `ln_1p`, `exp_m1`, `sin`, `cos`, `tan` and `powf` (`disallowed-methods`), so a new port
cannot call the platform's by mistake; only the dispatchers in `rnum` and the tests that compare
with the platform allow them.

`c_pow(x, 1)` returns `x` without a call, on every target. The VBGF's `^(1/D)` with `D = 1`
makes it the commonest call by far, and the port takes 1.8 times as long in the score without
it. glibc computes it as `exp(1 * log(x))` with an error before the last rounding under 0.01
ulp, so it returns `x`: no argument tried gives anything else (2e8 random arguments through the
reference image's glibc, 1e9 and every power of two and its neighbours through the port;
`glibc::tests::pow_of_x_and_1_is_x`).

Checks (`src/glibc/tests.rs`, measured 2026-12-15):

- `exp`, `log`, `sin`, `pow` and `log10` (#68), against the reference image's glibc 2.39: every
  argument the ported R code passes to them in the reference cases (about 16 million, traced in
  R on x86_64), and 5 million random arguments over every branch, special values included: no
  result differs.
- `cos`, `tan`, `expm1`, `log1p` and `log2` (#103), against the same glibc: 16.75 million random
  arguments over every branch (`cos` 4,125,012, `tan` 4,500,012, `expm1` 2,625,012, `log1p`
  2,750,012, `log2` 2,750,012: random bit patterns, each branch's range, near multiples of
  pi/2 and huge arguments through `branred` for `cos` and `tan`, near the overflow and underflow
  limits for `expm1`, near 1 for `log1p` and `log2`, subnormals and special values), and the
  7104 distinct arguments `parrotfish-core`'s tests pass to them (logged from the port): no
  result differs.
- `port_is_bit_identical_to_the_system_glibc` compares 40,000 arguments per function (the ten)
  with the C library's on x86_64 Linux with FMA and AVX2 (CI; skipped without them). It passes
  on glibc 2.36 (`rust:1.97.1-bookworm`) and 2.39 (the reference image), in Docker.
- `port_gives_glibcs_results_on_this_platform` checks the same results' digests (#68's five
  functions, and #103's) on every platform the tests run on, so the port cannot drift from
  glibc's on macOS or wasm32 unseen. `values_are_close_to_the_true_ones` checks each against the
  platform's library (within 2e-16 to 5e-16, relative; absolute for `sin` and `cos`).
- Breaking one fused operation on purpose makes results differ: the last `scale + scale * tmp`
  of `exp` unfused, 204 of #68's traced results; for #103's random arguments, `do_cos`'s
  correction unfused, 444 `cos` results; `tan`'s `DIV2` without its `uu`, 109,704; `expm1`'s `t`
  unfused, 140; `log1p`'s `LP1` step, 354; `log2`'s `r`, 14,134.

Before #68, measured 2026-12-15 on the traced arguments: wasm32's musl port rounds 9.8% of
`exp`'s, 7% of `log`'s and 3% of `sin`'s otherwise than glibc, `pow`'s 0.03% to 0.09% (1.6% in
the VBGF); Apple's libm 0.2% of `exp`'s, 0.1% to 0.2% of `log`'s, about 4% of `sin`'s and almost
no `pow`. Every difference was 1 ulp. #68's issue has the counts per family.

Effect, measured 2026-12-15 (`cargo test --workspace` on aarch64 macOS; Node.js 24 for wasm32,
with `PARROTFISH_FULL_PARITY=1`). On x86_64 Linux (`rust:1.97.1-bookworm` in Docker, as CI)
nothing changed with #68 or #103: every value of every family is bit-identical to R, but
`bootSummary`'s kernel density (`KDE`).

| Family | aarch64 macOS before #68 | before #103 | now | wasm32 before #103 | wasm32 now |
| --- | --- | --- | --- | --- | --- |
| VBGF | 21188/21221 (45 ulp at most) | 21221/21221 | 21221/21221 | 21221/21221 | 21221/21221 |
| `VBGF(L = )` | 1268/1270 | 1270/1270 | 1270/1270 | 1270/1270 | 1270/1270 |
| `lfqFitCurves` | 5321/5324 | 5324/5324 | 5324/5324 | 5324/5324 | 5324/5324 |
| `ELEFAN_GA` | 16631/16633 | 16633/16633 | 16633/16633 | 6008/6008 (the values JavaScript gets) | 6008/6008 |
| `ELEFAN` | 36583/36598 | 36598/36598 | 36598/36598 | 6447/6447 | 6447/6447 |
| `GenSA` | 6976/7016 (3 runs part from R's path) | 7016/7016 | 7016/7016 | not bound | not bound |
| `ELEFAN_SA` | 7497/7513 (5 runs part) | 7513/7513 | 7513/7513 | 7464/7464 (12 of 12 runs on R's path) | 7464/7464 |
| `ELEFAN_GA_boot` | 43210/43216 | 43216/43216 | 43216/43216 | 19424/19424 (#80) | 19424/19424 |
| `ELEFAN_SA_boot` | 33359/33363 (1 resample parts from R's path) | 33363/33363 | 33363/33363 | 14581/14581 (#101) | 14581/14581 |
| `bootSummary` | 7096/8908 | 7103/8908 | 7103/8908 (the rest `KDE`) | 3231/5034 (#80) | 3229/5034 (the rest `KDE`) |
| `catchCurve` | 4962/4977 | 4966/4977 | 4977/4977 | 4893/4977 (4485 before #68) | 4977/4977 |
| `catchCurve(boot = )` | 6258/6291 | 6290/6291 | 6291/6291 | 6040/6291 (#80) | 6291/6291 |
| `pt`, `qt`, `pbeta` | 19080/19175 | 19080/19175 | 19175/19175 | not bound | not bound |
| `bootUniSummary` | 9616/9701 | 9616/9701 | 9701/9701 | 64/64 (#80: the summaries) | 64/64 |
| `Z_BevertonHolt` | (ported after) | 87/87 | 87/87 | 87/87 (#117) | 87/87 |
| `Z_CPUE` | (ported after) | (ported after) | 247/247 (#151) | (bound after) | 247/247 (#155) |
| `MstochThen` | (ported after) | (ported after) | 7345/7345 (#153) | (bound after) | 1127/1127 (#155; the values JavaScript gets: `thenBoot` has no binding) |
| `powell_wetherall` | (ported after) | 1038/1038 | 1038/1038 | 1032/1038 (#117; `qt`, at most 7.1e-15) | 1038/1038 |
| `select_ogive` | (ported after) | 18657/18657 | 18657/18657 | 18657/18657 (#117) | 18657/18657 |
| `prod_mod` | (ported after) | (ported after) | 490/490 (#157) | (bound after) | 490/490 (#161) |
| `select` | (ported after) | (ported after) | 850/850 (#158) | (bound after) | 850/850 (#161) |
| `recruitment` | (ported after) | (ported after) | 8139/8139 (#162) | not bound | not bound |
| `VPA` | (ported after) | 5602/5602 | 13984/13984 (#109: landings) | (bound after) | 13984/13984 (#111; #134: landings) |
| `lfqRaise` | (ported after) | (ported after) | 2297/2297 (#109) | (bound after) | 2297/2297 (#134) |
| `predict_mod(type = "ypr")` | (ported after) | 50159/50159 | 50159/50159 | not bound | not bound |
| `smooth.spline` | (ported after) | (ported after) | 142438/142438 (#121) | not bound | not bound |
| `stock_sim` | (ported after) | (ported after) | 4316/4316 (#120) | not bound | not bound |
| `predict_mod(type = "ThompBell")`, the grid | (ported after) | (ported after) | 27916/27917 (#120; the other is `sum()`'s, as on x86_64 Linux: see "Summation") | not bound | not bound |
| `predict_mod(type = "ThompBell")`, `FM_change` only | (ported after) | (ported after) | 19459/19460 (#122; the other is `sum()`'s: see "Summation") | not bound | not bound |
| `VPA(boot = )` | (ported after) | (ported after) | 8736/8736 (#110) | (bound after) | 8684/8684 (#140; the values JavaScript gets) |
| `predict_mod(boot = )` | (ported after) | (ported after) | 76147/76154 (#124; the other seven are `sum()`'s: see "Summation") | (bound after) | 75976/75983 (#147; the values JavaScript gets, the same seven off) |

Every `rrandom`, `M_empirical`, `lfqCreate`, `lfqModify`, `optimise`, `ascharacter`,
`lfqRestructure`, `date2yeardec` and `lfqResample` value was bit-identical before #68 and still
is, and every `select_ogive`, `Z_BevertonHolt`, `powell_wetherall`, `VPA` and `predict_mod`
value before #103 and since. All 60 of R's statistical `ELEFAN_SA` runs replay bit for bit on aarch64 macOS too
since #68 (before: 13, 15 and 9 of 20), and through JavaScript (before: 0, 10 and 0 of 20; see
"ELEFAN_SA", "Acceptance").

What #103 removed, on aarch64 macOS: `catchCurve`'s 11 (its own `log` and `exp`, in the
cumulative catch curve, at most 1.8e-15, and 2 confidence intervals through `qt`'s `tanpi`),
`catchCurve(boot = )`'s 1, `pt`, `qt` and `pbeta`'s 95 (`exp`, `log`, `log1p`, `expm1`, `pow`,
`sin`, `cos`, `tan`; most within 2 ulp, the largest 24 ulp for one `pt` of 6.8e-10,
`pt_summary_lm`), and `bootUniSummary`'s 85 densities of `bootuni_rounded` (`dnorm`'s `exp`,
`fft()`'s `sin` and `cos`; within 4.3e-13, relative). On wasm32, `catchCurve`'s 84 (within
1.4e-14), `catchCurve(boot = )`'s 251 and `powell_wetherall`'s 6 (`qt`, within 7.1e-15). The `catchcurve_boot` cases' 42 `bootUniSummary`
summaries now all come from resamples identical to R's on aarch64 macOS (before: 1, `L75` of
`ccboot_alba_year`; 8 before #68), so the parity test's fallback to R's resamples is not needed
there. In the README's bootstrap example, `catchCurveBoot`'s `maxDen` through JavaScript is now
the native one (`L75` 3.92973052317401, `Z` 2.0216087450431814; before #103, 3.9344804005723786
and 2.021608745043182: a resample's `L75` one ulp off moved the mode to another grid point).
`rstats::gamma::libm_lgamma`, glibc's `lgamma`, which Rust has not, is computed on `c_log`.

One count fell: on wasm32, `bootSummary` 3231 to 3229. It is one density value of a summary
the test compares twice, `estimate` 44: R's 0.70648332802995, 0.7064833280299105 now (5.5e-14,
relative; `KDE` allows 1e-9). It had matched R's by chance under musl's `exp`: no `bootSummary`
density is bit-identical to R natively on any platform, x86_64 Linux with glibc included (`H`
and density 0 of 209 in `bootsummary_alba_boot`), because the bandwidth search differs (see
"Kernel density" under "Differences"). What is left on every platform is that kernel density.

`M_empirical` (`exp`, `log`, `log10`, `pow`) rounds its estimates to 3 decimals, so its 464
estimates were bit-identical everywhere before the port too. `rrandom` calls the maths library
once: `R_unif_index`'s `ceil(log2(n))` (rrandom, reproduced behaviour 6), which depends on the
library only where `log2(n)` is within rounding of an integer, for `n` above about 2^48.

The time did not move with #103: `catch_curve_boot` on the README's bootstrap example with 200
resamples took 6.7 ms on aarch64 macOS before and after (median of 7, release build through
Python), `boot_summary` of the same resamples 2.1 and 2.0 ms. The ELEFAN benchmarks call none of
#103's functions.

A last-bit difference could still change a fit where a length falls within a rounding of a bin
limit (a whole score in or out of `ESP`), where `ceiling` of the default `agemax` meets a whole
number, or where two individuals of the GA, or two anchors of the cross method, tie. None does
in the cases, and with the port there is no such difference left in these functions.

**Optimised builds and `10^x`.** LLVM rewrites `powf(10.0, y)` as `exp10(y)` when it optimises
and the target's C library has `exp10` (glibc, Apple's libm). `exp10` is a different function
and can round differently from `pow`: before #14, a release build (`cargo test --release`, the
Python wheel) on aarch64 macOS matched R in 5319 of the 5324 `lfqFitCurves` values, two fewer
than a debug build, through `fESP = 10^(ESP/ASP)/10`. `rnum::c_pow` passes the base of the C
library's `pow` through `std::hint::black_box`, so it is called whatever the base, and release
and debug builds give the same parity summary; the port is plain Rust, which LLVM does not
rewrite.

`VPA` calls C's `exp` and `log` on scalars (the survivors, `Fcalc`, Pope's F: `rnum::c_exp`,
`rnum::c_log`) and R's `log` and `^` on vectors (`dt`: `rnum::c_log`, which `R_log` calls for a
positive value and matches at 0 and below; Jones' `H` and the mean body weight: `rnum::pow`).
Its 89 cases without `landings` (5602 values) are bit-identical to R on x86_64 Linux, aarch64
macOS and wasm32 (through Python and Node.js too, #111; measured 2026-12-15). `lfqRaise` calls
`^` (`rnum::pow`) for the weight at length and no other maths library function; its 38 cases
(2297 values) and `VPA`'s 25 with `landings` (13984 values with the 89) are bit-identical to R
on aarch64 macOS and wasm32, through Python and Node.js too (#134; measured 2026-12-17).
`VPA(boot = )` calls `lfqResample`, `lfqRaise`, `VPA` and `bootUniSummary`; all 36 cases (8736
values) are bit-identical to R on aarch64 macOS (#110; measured 2026-12-17).

### Linear algebra

R's `lm()` does its QR decomposition with BLAS calls (`dnrm2`, `ddot`, `daxpy`, `dscal`) and
`summary.lm()`'s `chol2inv()` with LAPACK (`dpotri`). `rocker/r-ver` links R to OpenBLAS, whose
kernels are chosen for the CPU at run time and sum in other orders than the reference BLAS, so
its last bits depend on the machine (and, on Apple Silicon, on what the emulator reports): with
OpenBLAS, `lm(c(2.1, 3.9, 8.2, 9.8, 14.1) ~ c(1, 2, 4, 5, 7))` gave an intercept of
0.016666666666664626, with the reference BLAS 0.016666666666666215. The reference image switches
R to Ubuntu's reference BLAS and LAPACK 3.12.0 (`reference/r/Dockerfile`, recorded in
`output/provenance.txt`), the algorithms of R's own internal BLAS (CRAN's Windows and macOS
builds), and `rstats` ports those routines in their order. Rerunning every existing case with
the reference BLAS gave byte-identical outputs (no earlier family calls BLAS). gfortran keeps
the Fortran's order of operations on x86_64 (no fused multiply-add in the baseline), so Rust's
`a * b + c` matches.

Effect: every coefficient, standard error and `r.squared` of the `catchcurve` cases is
bit-identical to R on aarch64 macOS where the points are. An R linked to an optimised BLAS
(OpenBLAS, Accelerate, MKL) can differ from Rust in the last bits of a fit.

`rlinalg` ports the reference BLAS and LAPACK routines `bootSummary`'s kernel density reaches
(`dgemm`, `dpotrf2`, `dpotri`, `dgetrf2`, `dtrsm`) the same way, and `var()` from `cov.c` (see
"Kernel density").

`smooth.spline()` solves its banded system with LINPACK's `dpbfa` and `dpbsl` (`src/appl/`),
which call the BLAS's `ddot` and `daxpy` on at most three elements; `rstats::sbart` ports them
on `rstats::blas`, and the rest of the Fortran (`sgram`, `stxwx`, `sslvrg`, `sinerp`, `bsplvd`,
`bvalue`) as plain loops in its order. Effect: every value of the `smoothspline` cases is
bit-identical to R on x86_64 Linux and aarch64 macOS. An R linked to an optimised BLAS could
differ in the last bits here too.

### Kernel density

R: `ks::Hpi` (ks 1.15.3) takes matrix square roots (`matrix.sqrt`: `svd()`, LAPACK's `dgesdd`)
and eigenvalues (`nu()`: `eigen(symmetric = TRUE)`, `dsyevr`), and minimises with
`optim(method = "BFGS")`; `bootKde` (`R/lfqBoot_internal.R`) calls it.

Rust: `rlinalg::sym_eigen` decomposes the symmetric matrices by cyclic Jacobi rotations, and
`matrix_sqrt` builds the square root from them (`u = v`, `d` the eigenvalues, for a symmetric
positive semi-definite matrix); LAPACK's divide-and-conquer and MRRR algorithms are thousands of
lines and were not ported. The values agree to a few ulp, not bit for bit. Everything else on the
path is R's order of operations (`rlinalg`, `ks`, `roptim::optim_bfgs`), and `var()` emulates
R's long double sums: each cross-product is summed exactly and rounded once, which matches R's
80-bit sum but in rare cases.

Effect, measured 2026-12-09 on aarch64 macOS over the 7 `bootsummary` cases with a density
(696 values): the bandwidth matrix within 2.2e-12 of the scale of its variances, the densities
within about 1e-11, relative; none bit-identical. The BFGS search magnifies the first
differences (in R, an input moved by one ulp moves `H` by about 7e-12). `maxDen` and `multiCI`,
which only compare densities, are identical to R in every case (`KDE` tier, "Tolerance tiers").

The binned estimators (`bootsummary_binned3`, 1100 resamples, measured 2026-12-15 on aarch64
macOS) inherit the same source: the sphered data, and so the binning grid, differ from R's by
up to 2.6e-14, relative; the binned fourth-order functional by 3.2e-13; the bandwidth matrix
and the densities at the resamples by at most 2.2e-11 (`KDE`; 5.9e-12 before #68, when ks's `pow`
was Apple's). Given R's bandwidth matrix,
Rust's binned density at all 1100 resamples is bit-identical to R's (measured before #68): the binning, the kernel on
the grid, `fft()` of the arrays and the interpolation add no difference of their own there.
`maxDen` and `multiCI` are identical.

Not reproduced, with no effect on the cases:

- mvtnorm's `dmvnorm` checks `isSymmetric(sigma, tol = sqrt(.Machine$double.eps))` and stops
  ("sigma must be a symmetric matrix"). `H` comes out of `S12 %*% H %*% S12`, symmetric to the
  last bits, far inside that tolerance, so `ks::dmvnorm` skips the check.
- With more than 4 parameters (seasonalised) and more than 1000 resamples, R computes `Hpi`
  without binning, then `kde` stops ("Binned estimation for d>4 not implemented ..."), and
  `bootSummary` warns. `ks::hpi_kde_at_data` runs only `Hpi`'s first steps, the `chol()`s that
  can stop on such data, and then gives `kde`'s stop: the rest of `Hpi` takes seconds (5 s in a
  debug build for 1001 resamples) for a bandwidth R throws away, and stops only on values that
  are not finite. The warning is R's (`bootsummary_binned5`).
- R's `unique()` tells NA from NaN; `bootKde`'s check for a parameter with one value treats
  every NaN as the same value (Rust has no NA). Only a parameter missing in every resample but
  NA in some and NaN in others would differ, and then `chol()` stops either way.
- R's `x %% 1` (`myfmod`) computes `x - floor(x)` in long double. `bootSummary`'s `maxDen` and
  `median` of `t_anchor` and `ts` (`mod_one`) take it in double: the same double for the values
  here, except a negative `x` within 2^-11 of 0, where rounding twice can differ in the last
  bit, and within 2^-65 of 0, where R gives 0 and Rust 1. No time of the year a fit returns is
  there.

### Student's t distribution

R's `pt` and `qt` are ported with `pbeta` (TOMS 708), so the algorithms are R's; only the maths
library can make them differ (see "Maths library"). Two departures, neither reachable from R's
own results: `dt` returns NaN for infinite `n`, where R calls `dnorm` (`qt` returns `qnorm`
above `1e20` and never asks for it), and `libm_lgamma` returns NaN for negative arguments, where
glibc reflects (R's `stirlerr` and `lbeta` call it with positive ones only).

Until #48, `pt` summed closed-form series for whole degrees of freedom, a few ulp from R's
`pbeta`, so `qt` (whose Newton steps stop once a step is below `1e-14 * |q|`) was up to about
20 ulp from R's quantile and 6 of catchCurve's 43 cases had confidence intervals 1 to 3 ulp
off.

### Years before 1000 and after 9999

`lfqModify` groups the samples per year and per month by text, `format(dates, "%Y")` and
`format(dates, "%Y-%m")`, sorted as text, and `years` matches that text. R writes years before
1000 without leading zeros ("999", which sorts after "2016") and years after 9999 as NA.
`lfq_modify` sorts the groups by date and matches `years` against the year as a number. Effect:
the same for years 1000 to 9999; no reference case has other years.

`lfqRaise` (and `VPA`'s sum per year) names the samples `as.character(dates)` and groups them by
`format(dates, "%Y")`, sorted as text, as `lfqModify` does. `lfq_raise` and
`raise::sum_per_year` write the years with chrono's `%Y`, four digits with leading zeros
("0999"), and sort that text. Effect: the same group names and order for years 1000 to 9999;
before 1000 the names have a leading zero and sort before later years (R: after); no reference
case has other years.

### Integer arithmetic

R keeps whole-number columns read by `read.csv` as integers (the lengths of
`inst/extdata/lfq1.csv`, the frequencies of `lfq2.csv`), and `sum()` of integers stops being
exact at 2^31 - 1: it gives NA with a warning, so `lfqCreate` would count that class as 0. Rust
reads every number as a double, whose sums of whole numbers are exact to 2^53. Effect: none
below 2147483647 fish in one class; above that R's count is 0 and Rust's the sum.

### Warnings

R's `warning()`s are recorded by the reference script (`warnings.txt`) and shown in the parity
summary; Rust has no warnings, but for `VPA` (below). Seven cases warn. Two warn "NaNs produced": `VBGF` with infinite
ages (`sin(Inf)`), and `M_empirical` with a negative temperature (`log10(-2)`,
`mempirical_negative_temp`); `length_at_age` and `m_empirical` return the same NaN without a
warning. `runif(n, a, b)` with `b < a` warns "NAs produced", where `RRng::runif` returns NaN;
and `set.seed(-2147483648)` warns "NAs introduced by coercion to integer range" before it stops.
`lfqCreate` with no measurements left warns in `max()` ("no non-missing arguments to max;
returning -Inf") before it stops (`lfqcreate_no_lengths`).
`GA::ga()` warns "The population size is less than 10." for `popSize < 10` and runs on; Rust
runs on without a warning (no case covers it).
`optimize()` warns when the function is not finite ("Inf replaced by maximum positive value",
`optimise_inf`; R's `fcn1` warns for NaN and -Inf too, but those cases never evaluate there),
where `roptim::optimize` replaces the value silently. `ELEFAN` warns "no non-missing arguments to
max; returning -Inf" before it stops on data without a positive peak (`elefan_no_peaks`).
`VBGF` warns "NaNs produced" for lengths above `Linf` in the closed form, and so `catchCurve`
does for most data sets (lengths above `Linf`, and `log(1/Sobs - 1)` of `Sobs` above 1);
`qt(0.975, 0)` warns too, and `catchcurve_auto_no_points` and `catchcurve_age_single` warn in
`min()` and `max()`. `powell_wetherall` with two points or one warns in `qt(0.975, 0)` too (`pw_two_points`,
`pw_frame_no_columns_na`, and `pw_one_point` before `abline()` stops), `as.numeric()` of the
mid-length `1e` warns "NAs introduced by coercion" (`pw_ascharacter`), and the means of a wide
data frame warn of recycling before `plot()` stops (`pw_frame_no_columns_wide`);
`powell_wetherall` returns the same NaN, or the same stop, without a warning. `pt`, `qt` and
`pbeta` warn "NaNs produced" for `df <= 0` or a negative shape (`pt_edge`, `qt_edge`,
`pbeta_edge`), and `pbeta(*, log.p = TRUE)` warns when `bpser` underflows to `-Inf`
(`pbeta_grid_upper_log`); `rstats` returns the same values without a warning. `age_at_length` and
`catch_curve` return the same NaN without a warning. `catchCurve` with `calc_ogive` warns "The
selection ogive could not be estimated: ..." when fewer than two classes are left for the ogive's
regression (`catchcurve_ogive_not_estimated`, `catchcurve_age_ogive_not_estimated`, and before
`lm()` stops in `catchcurve_ogive_no_cases`); `SelectionOgive::warning` gives the same text, and
the parity tests check that Rust and R warn for the same cases. The Python and WebAssembly
bindings return it as the ogive's `warning` (`None` or `null` otherwise), and their parity tests
check it word for word.
`ELEFAN_GA_boot`, `ELEFAN_SA_boot` and `bootSummary` warn when the summary cannot estimate the
kernel density (no more resamples than parameters: `boot_seasonalised`, `boot_bin_size`,
`boot_options`, `boot_fixed_t_anchor`, `sa_boot_seasonalised`, `sa_boot_options`,
`bootsummary_too_few`; a parameter with one value:
`bootsummary_constant`; a stop in ks: `bootsummary_binned5`); `BootSummary::warning` holds the
same text, and the parity tests compare it word for word. `ELEFAN_GA_boot`'s and `ELEFAN_SA_boot`'s
`set.seed(seed + x)` warns "NAs introduced by coercion to integer range" before it stops
(`boot_seed_overflow`, `sa_boot_seed_overflow`), and `checkSampledLfq` warns when the
counts are not whole numbers (no case covers it); Rust does not warn.
`catchCurve(boot = )` warns when resamples are skipped (`bootSkipWarning`: their number and
reasons), when the selection ogive fails for some (`noOgive`), when FM is at most 0
(`ccboot_alba_natmort`) and, through `checkSampledLfq`, for counts that are not whole numbers;
it writes a message for knife-edge selection. `CatchCurveBoot` holds what they count
(`CatchCurveResample::skip`, `knife_edge`, `fm`; `no_ogive`, `non_integer_catch`), and the
parity tests compare the skip reasons and `no_ogive`. The Python and WebAssembly bindings (#80)
return `bootSummary`'s warning as its `warning` (`None` or `null` otherwise), compared word for
word, and `catchCurve(boot = )`'s as fields: `skip` (R's reason per resample), `reg_int`/`regInt`,
`no_ogive`/`noOgive`, `non_integer_catch`/`nonIntegerCatch` and `knife_edge`/`knifeEdge`, rather
than texts, as the core does.
`select_ogive`'s lognormal curve warns "NaNs produced" for a negative length (`log(-1)`,
`selectogive_lognormal_special`); `select_ogive` returns the same NaN without a warning.
`smooth.spline` warns "smoothing parameter value too large", "setting df = 1  __use with
care!__" where LINPACK cannot factorise the matrix for a `spar` of 0.5 or more
(`ss_spar_large_df1`); `smooth_spline` returns the same fit with `SmoothSpline::ier` set to
LINPACK's `info` (R's `iparms[["errorI"]]`), and the parity test checks that R warns exactly
where it is set. `bvalue`'s `rwarn('bvalue()  mflag != 0: should never happen!')` cannot be
reached from `predict()`, which evaluates only inside the knots.
`VPA` is the one port that returns R's warnings and printed messages (`writeLines`) as they are
(`Vpa::warnings`, `Vpa::messages`, with R's texts): `checkTerminal`'s, the real cohort's, the
missing `catch_unit`'s (not given with landings), `log()`'s "NaNs produced", `max()`'s for no catch, and one
`optimize()` warning ("NA/NaN replaced by maximum positive value") per evaluation of a value
that is not finite (390 in `vpa_hake_above_linf`). The R script writes the printed messages to
`messages.txt`; the parity tests compare both, word for word and in order. A case that stops
keeps only R's error (`Error` carries no warnings). The Python and WebAssembly bindings (#111;
with `landings`, #134)
return them as the result's `warnings` and `messages`, lists (arrays) of R's texts, not as
Python `warnings.warn` (as the ogive's `warning` of #79), and their parity tests compare them
word for word. `VPA(boot = )` likewise returns each resample's `VPA` warnings
(`VpaBootResample::warnings`, with `"did not specify catch_unit"` muffled and warnings emitted
before a stop preserved), `checkSampledLfq`'s non-integer flag (`VpaBoot::non_integer_catch`),
`bootSkipWarning` (`VpaBoot::skip_warning()`), and all of them in R's order
(`VpaBoot::r_warnings()`), which the parity tests compare word for word and in order.
`predict_mod(type = "ThompBell")` warns "longer object length is not a multiple of shorter
object length" where it recycles `E_change` or `FM_change` over an `M` per class (`tbgrid_z_only`,
`tbgrid_m_vector`, `tbgrid_m_vector_e_change`), and "NaNs produced" for an `Lc` above `Linf`
(`VBGF`'s `log()`; `tbgrid_lc_above_linf`, `tbgrid_single_lc_no_yield`); before two of its stops,
`ifelse()` warns "'x' is NULL so the result will be NULL". With `FM_change` only it warns the
same where it recycles (`tbfm_m_vector`, `tbfm_z_only`, `tbfm_m_vector_short_fm_stop`) and
before the stop of `curr.Lc` without `Linf` (`tbfm_curr_no_linf_stop`). `predict_mod_thomp_bell`
and `stock_sim` return the same values without a warning.

### Input validation

TropFishR does not check its input. `LfqData::new` rejects data R would accept but compute
nonsense from:

| Input | R | Rust |
| --- | --- | --- |
| No length classes or no samples; shapes that disagree | Not checked | `EmptyData`, `ShapeMismatch` |
| Mid-lengths not finite or not strictly increasing | Not checked; `lfqFitCurves` derives its length bins from them | `InvalidMidLength` |
| Negative or infinite counts | Not checked; scored like any other count | `InvalidCount` |
| `MA` negative or not an integer | Passes the `MA %% 2 == 0` check | Not representable (`usize`); Python raises `ParrotfishError` (negative) or `TypeError`; JavaScript throws `InvalidArgument` |
| `K` or `Linf` left out of `VBGF`'s `param` | Stops ("Please provide a K parameter", "You have to provide either Linf or Winf.") | Not representable: `VbgfParams::new` takes both; the bindings (#78) stop as R, with R's message for `K` and `MissingLinf` for `Linf` |
| An unknown name in `VBGF`'s `param` (a typo such as `linf`), or `Winf`, `b`, `L0` | Ignored; `Winf`, `b` and `L0` select the VBGF for weight or the form with `L0` | Not representable (`VbgfParams`); the bindings raise `ParrotfishError` or throw `InvalidArgument`, and ignore `phiL` |
| An unknown name in `M_empirical`'s `method` (a typo such as `"Then_max"`) | Adds an NA row, silently | Not representable: `EmpiricalMethod` lists the 12 methods, and `from_r_name` returns `None` for any other name; the bindings (#79) raise `ParrotfishError` or throw `InvalidArgument`, listing the methods |
| `M_empirical`'s inputs other than `Bl` as vectors | Recycled, or an error when the matrix is filled ("number of items to replace ...") | Not representable: one `f64` each |
| `M_empirical`'s `schooling` as NA | Stops (`if (NA)`) | Not representable: `bool` |
| Rcpp's `sample()` of an empty vector, `size > 0` | Indexes past the end (undefined) | `RRng::rcpp_sample_index`: `InvalidPopulationSize` |
| A seed, `n` or `size` that is not a whole number, negative or NA | `set.seed` and `sample` truncate or stop | Not representable (`i32`, `u64`, `usize`) |
| `Linf`, `K` or `t_anchor` left out of `lfqFitCurves`'s `par` | Stops ("Linf, K and t_anchor have to provided in par.") | Not representable: `GrowthParams` has all five; Python's `fit_curves` raises `ParrotfishError` with R's message |
| An unknown name in `par`, `low_par` or `up_par` (a typo such as `linf`) | `ELEFAN_GA` ignores it, and the parameter takes its default bound | Not representable (`GrowthParams`, `PartialGrowthParams`); Python raises `ParrotfishError` (`par` ignores `phiL`) |
| Other entries of `lfqFitCurves`'s `par` (`D`, `t0`) | Passed on to `VBGF` (`D` changes the curves; `t0` is replaced by the anchor) | Not representable: `D` is always 1, as ELEFAN sets it |
| `ELEFAN_GA`'s `seed = NULL` | Seeds from the clock: the run cannot be reproduced | Not representable: the seed is required; the bindings draw one and report it (see "ELEFAN_GA", "The seed") |
| `GA::ga()`'s `popSize = 0` (with `elitism = 0`), or no variables | Runs into undefined indexing | `InvalidGaSetting`: `EmptyPopulation`, `NoVariables` |
| A generation whose fitness is all missing, as `ELEFAN_GA` on data without positive peaks (`ASP = 0`, so every `fESP` is NaN) | Goes on for one generation, then stops when `object@run` becomes NA (or, with `run = 1`, returns no solution) | `NoFitness` at the first such generation |
| `GA::ga()`'s `pmutation` as a function (`ga_pmutation`) | Called each generation | Not representable: `f64` |
| `ELEFAN_GA`'s `parallel = TRUE` | doParallel, and doRNG's streams if installed, so R's own results differ from `parallel = FALSE` | Not representable; the `parallel` feature (#14) evaluates the fitness in parallel without changing the draws (see "Performance") |
| `rcounts` and `peaks_mat` of another shape than the catch matrix | Cannot happen: `lfqRestructure` adds them to the same `lfq` list | `FitCurvesData::new` takes them separately, and returns `ShapeMismatch` |
| `lfqCreate`'s columns of different lengths | Not possible in a data frame | `MeasurementsMismatch` |
| `bin_size` 0, negative, missing or infinite | `seq()` stops for 0, NA and most negative sizes; a negative size with `Lmin` above the largest length gives decreasing breaks | `InvalidBinSize` (both stop in `lfqcreate_bin_zero`, `lfqcreate_bin_negative`) |
| `bin_size` so large that the largest length plus it overflows | `seq()` stops ("'to' must be a finite number") | `InvalidBinSize` |
| More than 1000000 length classes (`MAX_LENGTH_CLASSES`) | Computed up to 2147483647, as memory allows | `TooManyLengthClasses`, like R above 2147483647 (`lfqcreate_bin_tiny`) |
| Negative or infinite frequencies | Summed; a class can come out negative, infinite or, for `Inf - Inf`, 0 | `InvalidFrequency` |
| `length_unit` other than `"cm"`, `"mm"`, `"m"` | Taken as cm | Not representable (`LengthUnit`); the bindings raise `ParrotfishError` or throw `InvalidArgument` |
| Dates with a fraction of a day (`Date` is a double) | Separate samples that print as the same day | Not representable (`chrono::NaiveDate`) |
| `plus_group = TRUE` without a mid-length | Asks for one on the console | Not ported; the bindings raise `ParrotfishError` for `plus_group=True` (which Python would otherwise read as the mid-length 1) or throw `InvalidArgument` for `plusGroup: true` |
| An empty `K_range`, or no `Linf` (an empty `Linf_range` takes the default, as in R) | `1:length(Ks)` is `c(1, 0)`: R scores `K = NA` and stops in `seq()`, or later | `EmptyElefanGrid` |
| `ELEFAN`'s `method` other than `"optimise"` or `"cross"` | Scores nothing: every score NA, then stops ("subscript out of bounds") | Not representable: `TAnchorMethod` |
| `method = "cross"` without `cross.date` or `cross.midLength`, and `cross.max = FALSE` | Stops ("Must define both 'cross.date' and 'cross.midLength' when 'cross.max' equals FALSE") | Not representable: `CrossBin::At` has both |
| `Linf_fix` with more than one value | Stops (`if` of a vector, R 4.2 and later) | Not representable: `Option<f64>` |
| `cross.date` with more than one date | Recycled into the lookup | Not representable: `NaiveDate` |
| `lfqModify`'s `aggregate` other than year, quarter or month | Stops ('aggregate has to be either NA, "year", "quarter", or "month"'), unless the catch is a vector | Not representable (`Aggregate`); the bindings raise R's message, even where the catch is a vector |
| `lfqModify`'s `years` that are not whole numbers, or NA after the first | Never match a year | Not representable (`i32`); the bindings raise `ParrotfishError` or throw `InvalidArgument` |
| `lfqModify`'s subsets leaving no sample or no length class | Returns data without samples or length classes (`lfqmodify_alba_years_none`, `lfqmodify_alba_lmin_all`, `lfqmodify_alba_max_before_min`), or stops in a later step (`lfqmodify_alba_lmin_all_bin`) | `EmptySelection` |
| `lfqResample` with one length class | Stops in `hist()` or `sample()` (see "lfqResample") | `ResampleSingleLengthClass`, before any draw |
| `ELEFAN_GA_boot`'s and `ELEFAN_SA_boot`'s `nresamp = 0` | Fits nothing and stops in `bootSummary` ("undefined columns selected", `boot_nresamp0`, `sa_boot_nresamp0`) | `NoResamples` |
| `ELEFAN_GA_boot`'s and `ELEFAN_SA_boot`'s `seed = NULL` | Draws `round(runif(1, 0, 1e6))` from a generator seeded by the clock | Not representable: the seed is required, as for `ELEFAN_GA` |
| `ELEFAN_GA_boot`'s and `ELEFAN_SA_boot`'s `parallel = TRUE` | A PSOCK cluster; the same fits as `parallel = FALSE` (`boot_example_parallel`, `sa_boot_example_parallel`) | Not representable; `elefan_ga_boot_resample` and `elefan_sa_boot_resample` fit one resample |
| `bootSummary`'s `CI` outside `[0, 100]`, or NA | `quantile()` stops ("'probs' outside [0,1]") beyond its fuzz of 100 ulp, after the density; `CI` NA gives NA limits | `InvalidCi`, before anything is computed |
| `bootSummary` on no resamples | Stops ("undefined columns selected") | `NoResamples` |
| `lfqModify`'s plus group of one length class over several samples | Adds the samples' counts together, and returns one count with every sampling date (`lfqmodify_alba_one_class_plus`) | `PlusGroupAcrossSamples` |
| `VBGF(L = )` with `C > 1` and a missing length, or a missing `D` | `which.min` finds no length and drops it, so the ages no longer line up with the lengths | `MissingLengthNonMonotonic`, `MissingVbgfParameter` |
| `VBGF(L = )`'s lookup table of more than 10^7 ages (`MAX_LOOKUP_AGES`, about 10^4 years) | Computed up to 2^31 - 1, as memory allows | `InvalidLookupTable`, `LookupTableError::TooMany` |
| `VBGF(L = )`'s lookup table of a single age with `C <= 1` (`t0 - 1` within rounding of `tmax + 10`) | Returns a result of the wrong length | `InvalidLookupTable`, `LookupTableError::TooFew` |
| `catchCurve`'s `catch_columns` or `reg_int` not whole, below 1 or NA | Stops ("catch_columns has to contain column numbers ...", "reg_int has to contain ...") | Not representable (`usize`); 0-based, so R's column or point 1 is Rust's 0. The bindings (#79) count from 1, as R, and raise `ParrotfishError` or throw `InvalidArgument` for these before the core runs (R stops after re-binning); so do those of `Z_BevertonHolt` and `powell_wetherall` (#117) for their `catch_columns` |
| `reg_int` and `auto = TRUE` together | `reg_int` is checked (and can stop R), then `auto` replaces it | Not representable: `RegressionPoints` is one or the other; the bindings raise or throw `InvalidArgument` |
| `reg_num` other than the number of lines in `reg_int` | Fewer: the extra lines are ignored (but count for the ogive's `grep()`); more: "subscript out of bounds", or a single `reg_int` vector used for every line | Not representable: one line per pair; an empty list is `NoRegressionLine` |
| `reg_int` and `auto` both missing | Asks for points on a plot (`identify()`), or returns `NULL` outside an interactive session | Not representable; the bindings raise or throw `InvalidArgument` ("choose the points of the regression line") |
| An unknown name in `catchCurve`'s growth parameters (a typo such as `linf`, or `D`) | Ignored: `catchCurve` passes only `Linf`, `K`, `t0`, `C` and `ts` to `VBGF` | Not representable (`CatchCurveGrowth`); the bindings raise or throw `InvalidArgument`, and ignore `t_anchor` (`tAnchor`) and `phiL`, as R ignores them |
| `catchCurve` with no mid-lengths | Stops in `strsplit` | `EmptyData` |
| `catchCurve` with no ages | Stops in `strsplit` or later | `EmptyData` |
| An empty age label (`""`) | `strsplit()` gives `character(0)`, which `rbind()` drops, so the ages no longer line up with the catch (R recycles one against the other) | `EmptyAgeLabel` (no case) |
| `param` with both `midLengths` and `age` | Takes the ages as classes, and runs both the length and the age steps | Not representable: `catch_curve` or `catch_curve_age` |
| A `catch` of integers (`integer` vector) | `inherits(catch, 'numeric')` is false, so the catch and the classes are not checked for length | Not representable: `f64` |
| `catchCurve`'s `binSize` 0 or negative | 0: `seq()` stops ("invalid '(to - from)/by'"); negative: stops at the width check unless the mid-lengths decrease, then stops in `seq()` or `findInterval()`, or leaves a single empty class | `InvalidBinSize`, after the width check as R (no case) |
| `catchCurve(boot = )`'s `natMort`: the name of a column of `boot$bootRaw` | `checkBoot` stops when the column is missing | `CatchCurveBootOptions::nat_mort` holds the values; `NatMortLength` when their number is not the resamples' |
| `catchCurve(boot = )` with `Linf`, `K`, `M` or `par` in `param` | `c(lfqx, bootGrowthPar(boot, x))` keeps `param`'s first, so `Linf` and `K` in `param` replace the resample's | Not representable: `LfqData` has no growth parameters |
| `ELEFAN_SA`'s bounds infinite (`low_par = list(Linf = -Inf)`) | GenSA runs, and its visits wrap with `dMod` into an infinite range: NaN parameters | `InfiniteBound` |
| `ELEFAN_SA`'s `init_par`, `low_par`, `up_par` with an unknown name (a typo such as `linf`) | Ignored: the default applies | Not representable (`SaParams`) |
| `ELEFAN_SA`'s `SA_time` and GenSA's `max.time` | CPU time (`clock()`) | The clock in `SaHooks::clock`, or the system's monotonic (wall) clock; `ClockRequired` on wasm32 without one |
| GenSA's `control$seed` | Ignored: always 100377 | `ElefanSaOptions::seed`, `GenSaControl::seed`, honoured (default 100377, R's) |
| GenSA's options `ELEFAN_SA` cannot reach (`threshold.stop`, `smooth = FALSE`, `high.dim = FALSE`, `simple.function`, a constraint function) | As GenSA | Not ported |
| A parameter of the curve missing from `select_ogive`'s `s_list` (`L50` or `Lc`, `L75`, `select_p1`, `select_p2`, `meshSizes`) | Computes with `NULL`: an empty selection (`numeric(0)`), or all zeros for the knife edge | `MissingSelectivityParameter` (8 `selectogive_*_missing_*` cases) |
| `Z_CPUE` with one age group (the standard method), or one CPUE left (Heincke and Robson and Chapman, also after `omit_age1`) | `2:length(...)` counts down: the standard method stops ("attempt to select less than one element in OneIndex <real>"), the others give NA | `TooFewCpueAgeGroups` (`zcpue_one_group`, `zcpue_one_group_heincke`, `zcpue_one_group_rc`, `zcpue_omit1_two_groups_heincke`, `zcpue_omit1_two_groups_rc`) |
| `Z_CPUE` with a `method` other than `"standard"`, `"Heincke"` and `"RobsonChapman"` (`"heincke"`) | `switch()` has no default branch: returns `NULL` | `ZCpueMethod::from_str`: `UnknownZCpueMethod` (`zcpue_unknown_method`) |
| `Z_CPUE`'s standard method with cohorts, ages and CPUE of different lengths | Fewer CPUE: NA past the end, so NA Z (`zcpue_cpue_short`); fewer cohorts: `[[<-.data.frame` stops ("replacement has 3 rows, data has 2", `zcpue_cohort_short`), or recycles | `CpueLengthMismatch` |
| `Z_CPUE`'s standard method with an empty age label (`""`) | `rbind()` drops it, as for `catchCurve` | `EmptyAgeLabel` (no case) |
| `prod_mod` with `f` and `CPUE` of different lengths, or `Y` of another length than the one of them given | `f` and `CPUE`: `lm()` stops ("variable lengths differ (found for 'f')", `prodmod_length_mismatch`); `Y`: `Y/f` or `Y/CPUE` recycles it (warning when the lengths are not multiples), and `lm()` then stops, but for a `Y` of length 1, which gives a result | `ProdModLengthsDiffer`; `year` is not checked, as R does not use it |
| `select` with an empty mid-length label (`""`) | `rbind()` drops it, and `lm()` stops ("variable lengths differ") | `EmptyAgeLabel` (`select_empty_label`) |
| `select` without `meshSizes` | Computes with `NULL`: every result but `classes.num` and the log ratios of length 0 | `SelectNoMeshSizes`, after the regression (`select_no_mesh_sizes`) |
| `recruitment` with an empty mid-length label (`""`) | `rbind()` drops it, and the classes no longer line up with the catch | `EmptyAgeLabel` (no case) |
| `recruitment`'s `t0`, `D`, `C`, `ts`, `Linf` or `K` as vectors | `ifelse()` keeps the first element of `t0`, `D`, `C` and `ts` (`recruitment_param_vectors`); a vector `Linf` or `K` is recycled with the classes | Not representable: scalars (`RecruitmentParams`); give the first element |
| `recruitment`'s `catch_column` | 1-based; `NA` for every column | 0-based (`usize`), `None` for every column |
| `select` without `CatchPerNet_mat`, or a `type` that is NA or not one string | `NULL[,1]` stops ("incorrect number of dimensions"); `if (NA)` and `if` of several values stop | Not representable: `catch_per_net` is required, `select_type` one string |
| `Z_BevertonHolt`'s catch of integers (`synLFQ5`'s) | `inherits(catch, 'numeric')` is false, so R does not check its length against the classes, and recycles a shorter one | The catch is `f64`: the length is always checked (`CatchLengthMismatch`) |
| `Z_BevertonHolt` without `Linf`, `K` (length data) or `Lprime_tprime` | `NULL` gives `Z = numeric(0)`; a missing `Lprime_tprime` stops ("argument ... is missing, with no default") | Not representable: `f64` arguments. The bindings (#117) raise `ParrotfishError` or throw `InvalidArgument` ("par needs Linf and K") for a `Linf` or `K` left out or `None`/`null`, and require `Lprime_tprime` (`LprimeTprime`) |
| An unknown name in `Z_BevertonHolt`'s `param` or `select_ogive`'s `s_list` (a typo such as `l50`) | Ignored | Not representable (`f64` arguments, `SelectivityParams`); the bindings (#117) raise or throw `InvalidArgument`, and ignore what R does not read but a caller may pass: `t0`, `C`, `ts`, `t_anchor` (`tAnchor`) and `phiL` of an ELEFAN fit's `par`, and `s_list`'s `tc` |
| `select_ogive`'s `s_list` without `selecType` | `switch(NULL, ...)` stops ("EXPR must be a length 1 vector") | Not representable: `SelectivityParams::selec_type` is required; the bindings (#117) raise or throw `InvalidArgument` |
| `powell_wetherall`'s catch of integers | `inherits(catch, 'numeric')` is false, so R does not check its length against the classes, and recycles a shorter one | The catch is `f64`: the length is always checked (no case) |
| `powell_wetherall`'s `reg_int` not whole, below 1, NA, or not two numbers | Fractions are truncated by indexing, 0 and negatives drop rows, NA stops in `:`; other than two numbers stops ("You have to provide 2 numbers in reg_int.") | Not representable (`(usize, usize)`, 0-based). The bindings (#117) count from 1, as R, and raise or throw `InvalidArgument` for numbers below 1 or not whole and for other than two |
| `powell_wetherall` without `reg_int` | Asks for points on a plot (`identify()`), or returns `NULL` outside an interactive session | Not representable: `reg_int` is required |
| `VPA`'s `param` without `a` (or with `par` but no `a` in it) | `res$a` matches `res$age` (or `par$agemax`) partially, and is taken as `a` | Not representable: `VpaParams::a` is given or `None`; `vpa_whiting_a_partial` passes R's ages as NaN, which age data does not use |
| `VPA` of length data without `K` | Computes NA from an empty `K` (`1/NULL`), with `optimise()`'s warnings | `VpaMissingK` |
| `VPA`'s `analysis_type` or `algorithm` other than R's values, `terminalF` or `terminalE` of several values, `catch_columns` not whole | An undefined `FM_calc` (stops), F = 0 (`algorithm`), `checkTerminal` stops, `[` truncates | Not representable (`AnalysisType`, `Algorithm`, `Option<f64>`, `usize`, 0-based). The bindings (#111) raise `ParrotfishError` or throw `InvalidArgument` for an `analysis_type` or `algorithm` other than R's values, and for column numbers below 1 or not whole. `LW_unit` goes through `match.arg()` in R's `lwUnitA` (`VPA.R`, line 749), which stops for other values and matches a prefix; the bindings take `"kg"`, `"g"` and R's one other prefix, `"k"` (`"kg"`), and raise or throw for anything else, as R stops |
| An unknown name in `VPA`'s `par` (a typo such as `m`) | `$` finds nothing (`NULL`, so VPA stops for `M`, `a`, `b`), or matches partially | Not representable (`VpaParams`); the bindings (#111) raise or throw `InvalidArgument`, and ignore what R reads but does not use, or an ELEFAN fit's `par` carries: `t0`, `C`, `ts`, `t_anchor` (`tAnchor`) and `phiL` |
| `VPA` with no ages or mid-lengths | Stops in `strsplit` or later | `EmptyData` |
| `VPA(boot = )`'s `natMort` column name, `boot$bootRaw$FM` and non-`lfqBoot` `boot` | `checkBoot` stops if a column is missing or `boot` is not `lfqBoot` | `VpaBootOptions::nat_mort` and `fm` hold the values (`NatMortLength`, `BootFmLength` when their length differs from `boot.len()`) |
| `predict_mod(boot = )`'s `natMort` column name, `bootRaw$FM`, `L50`, `L75`, `boot$misc$FMvecVPA`, `type`, `bootSel` | `checkBoot` and `predict_mod_boot` stop if a column is missing, `natMort` is `NULL`, or `type` or `bootSel` is unknown | `BootPredictOptions` holds the values (`nat_mort`, `BootSelection`) and the enums (`BootModel`); `PredictModBootColumnLength` when a column's length differs from `boot.len()`. `param` without `midLengths` is not representable (`LfqData`) |
| `MstochThen`'s `boot`: an `lfqBoot` object (`bootRaw`, a data frame, and `seed`) | `checkBoot` stops if `boot` is not `lfqBoot`; `bootRaw`'s columns have one length | `m_stoch_then` takes `bootRaw`'s columns by name (`&[(&str, &[f64])]`) and `boot$seed` (`&[i32]`, empty for `NULL`): the class is not representable, and columns of different lengths are `BootRawColumnLength` (no case) |
| `MstochThen`'s seeds (`boot$seed`, or `seed`) not whole, or NA | `set.seed` truncates a fraction (`as.integer`) and stops for NA | Not representable: `i32` (`mstochthen_seed_overflow` covers R's stop past 2^31 - 1) |
| `VPA(boot = )` on age data (no `midLengths`) | Stops: "The bootstrapped VPA requires length-frequency data (midLengths)." | Not representable: `LfqData` always has `midLengths` |
| `VPA(boot = )` with negative or infinite `catch_corFac`, or raised counts overflowing to infinity | Computes with negative or infinite counts | `InvalidCount` (from `LfqData::new` inside `boot_lfq`) |
| `lfqRaise` of data already raised (`lfq$raising`), and so `VPA(landings = )` of it | Stops: "The catch in lfq has already been raised (lfq$raising)." | Not representable: the Rust input (`mid_lengths`, `dates`, `catch`) carries no raising table, so a raised catch passed again is raised again. `lfqResample`'s and `checkSampledLfq`'s checks of `lfq$raising` have no counterpart either (`LfqData` holds none) |
| `lfqRaise` without `midLengths` or `catch` | Stops: "lfq has to contain midLengths and catch." | Not representable (both are arguments) |
| `lfqRaise`'s `by`, `VPA`'s `raiseBy`, abbreviated (`"y"`) | `match.arg` matches it partially | `RaiseBy`'s `FromStr` takes R's full names only (`UnknownRaiseBy`); the bindings (#134) parse `by` and `raise_by` (`raiseBy`) with it, so an abbreviation raises or throws `UnknownRaiseBy`, as any other value does where R stops. `lfqRaise`'s `LW_unit` is `VPA`'s (above: `"kg"`, `"g"` and the prefix `"k"`), checked only when R's `lwUnitA` runs, without sample weights |
| `landings` or `sampleWeight` named by numbers, or in a JavaScript object | `names()` are text, in the order written | The bindings (#134) name a Python dict's or pandas Series' values by `str()` of its keys or index (`2016` is `"2016"`; a float `2016.0` is `"2016.0"`, no year), and a JavaScript object's by its keys, which JavaScript lists whole numbers first, ascending. By year R matches by name, so the order changes nothing; by sample R ignores the names and takes the order, which only a list or an array keeps for whole-number keys |
| `predict_mod(type = "ypr")` with `s_list` and no `Linf` | Stops in `seq()` without `midLengths`; with them, `VBGF(L = )` without `Linf` but with `Winf` takes the lengths for weights (`VBGF.R`, line 155) | `YprMissingParameter` ("Linf", for the ogive; no case for the second) |
| `predict_mod(type = "ypr")` without `K` or `M` | `NULL` gives empty vectors, and R stops building a data frame | Not representable: `f64`; the bindings (#123) raise `ParrotfishError` or throw `InvalidArgument` ("param needs K and M") |
| An unknown name in `predict_mod`'s `param` or `param$par` (a typo such as `linf`) | Ignored, or matched partially | Not representable (`YprParams`, `StockParams`); the bindings (#123) raise or throw `InvalidArgument`, and ignore an ELEFAN fit's `C`, `ts`, `t_anchor` (`tAnchor`) and `phiL` |
| `predict_mod(type = "ypr")`'s `tc`, `Lc` in `param` as vectors, other elements under partial names (`$` matches `res$a` to `age`) | Vectors are concatenated with the changes; partial matching reads another element | Not representable: `Option<f64>` fields |
| `predict_mod`'s `LW_unit` abbreviated (`"k"`) | `match.arg` accepts it | `UnknownLwUnit`; the bindings (#123) take `"k"` for `"kg"`, as `VPA`'s do, and raise or throw `InvalidArgument` for any other value |
| `stock_sim` (and through it `predict_mod(type = "ThompBell")`) with `FM`, `Z`, `meanWeight` or `meanValue` of another length than the classes, or `M` of neither one value nor one per class | Recycles the shorter vector, or reads NA past its end: the stock is NA from the second or third class on, with or without a warning | `StockSimLengthMismatch`. So `predict_mod`'s currents with a single `FM` and no `curr.Lc` (`sel <- FM / max(FM)`, one value) are rejected, where R returns the grid and currents of NA and 0 |
| `stock_sim` without `FM` | Age data: `N` is NA after the first age and every total 0; length data stops ("replacement has length zero") | `StockSimMissingFm` |
| `stock_sim` without any age or length class | Stops in `strsplit()` or computes on `numeric(0)` | `EmptyData` |
| `stock_sim`'s `age_unit` other than `"year"` and `"month"` | Anything but `"month"` is years | `AgeUnit::from_str`: `UnknownAgeUnit` (the enum has the two) |
| `stock_sim`'s `param` with both `age` and `midLengths`; `plus_group` that is not a whole number of at least 1; `Linf` and the other parameters as vectors; elements under partial names (`res$M` finds `MA`, `res$a` finds `age`) | Runs the age steps, then the length steps over them; indexes with the fraction cut off, or from the end; recycles; reads the other element | Not representable: `StockClasses` is one or the other, `plus_group` a `usize`, the parameters `Option<f64>` under their own names. The reference runner refuses a case that would match partially. `predict_mod_thomp_bell`'s bindings (#123) count `plus_group` from 1 and raise or throw `InvalidArgument` below 1 or for a fraction, and for a `param` with both `age` and `mid_lengths` (`midLengths`) or neither |
| `predict_mod(type = "ThompBell")` without `FM`, where another element's name starts with `FM` (`FM_calc`, VPA's) | `res$FM` no longer matches `FM_relative` alone, is `NULL`, and R stops: "Please provide fishing mortality FM (in 'param')!" | Not representable: `StockParams` has no such element, so `FM` is `FM_relative`, as for R without one (reproduced behaviour 2) |
| `predict_mod(type = "ThompBell")` with `FM_change` only, where the spline of the SPR fails and `Lmat` and `wmat` are numeric | `df_Es`'s `SPR_F01`, `SPR_Fmax` and `SPR_F05` hold the error's message (a character column) | Not representable in an `f64`: NaN, with the error in `ThompBellFm::spr_spline_error` (`tbfm_hake_maturity_na`). `Lmat` and `wmat` are `f64`, so always numeric when given: R's logical `NA` is not representable |
| `smooth.spline(x, y = NULL)`, a list or a matrix as `x` | `xy.coords()` takes the vector as `y` and its index 1, 2, ... as `x` (or the list's `x` and `y`, a matrix's columns) | Not representable: `x` and `y` are slices. The caller passes the index and the vector (`ss_shrimps_spr_null`) |
| `smooth.spline`'s `w`, `df`, `lambda`, `cv`, `all.knots`, `nknots`, `tol`, `control.spar`, or no `spar` | The weighted fit, the search for `spar`, other knots | Not representable: `smooth_spline(x, y, spar)` takes R's defaults for the rest (not ported; `predict_mod` gives `spar` alone) |
| `predict()` of a smoothing spline with a `deriv` that is negative or not whole | Not checked: the Fortran gets `as.integer(deriv)`, and the result is divided by `range^deriv` | Not representable: `deriv` is a `usize` |
| `predict()` of a smoothing spline outside the data, where the ends of the data do not scale to 0 and 1 (`((min + range) - min)/range` not 1) | `predict.smooth.spline.fit` asks itself for the values at the ends (`Recall`), which would then be outside too: it would call itself until R's limit on nested calls stops it | `SmoothSplineEndOutsideRange`. No input is known to reach it: none among about 160 million pairs of `min` and `max` in each of single and double precision (random and near-tie mantissas, exponents up to the mantissa's width apart, both signs; 2026-12-17) |

No reference case covers the others, since R has no defined result for them, or Rust cannot
express them. `length_at_age` does not check the values of the parameters (a negative `K`, `D = 0`):
R computes a result from them, and so does Rust, with the same NaN or infinities.

### Errors

The ported functions fail where R stops, with reworded messages:

| R function | R `stop()` | Rust |
| --- | --- | --- |
| `lfqRestructure` | "MA must be an odd integer" (even `MA`, including 0) | `InvalidMovingAverage` |
| `lfqRestructure` | "Sample i (Date: d) contains only zeros! ..." | `EmptySample` (sample counted from 1 in the message) |
| `VBGF` | "Either length L or age t has to be provided to calculate the corresponding." (`t` empty, or `t[1]` NA) | `MissingFirstAge` |
| `VBGF` | "You have to provide either Linf or Winf." (`Linf` NA) | `MissingLinf` |
| `M_empirical` | "AlversonCarney requires K_l and tmax", and one such message per method (lines 145-168) | `MissingMortalityInput { method, requires }`, with R's message, except two corrected: "RikhterEfanov requires tm50" (R: "... requires K_l and tm50", though it checks only `tm50`) and "Then_tmax requires tmax" (R: "Then_max requires tmax") |
| `set.seed` | "supplied seed is not a valid integer" (-2^31, R's `NA_integer_`) | `InvalidSeed` |
| `sample` | "invalid first argument" (`n = 0` with `size > 0`; `n > 4.5e15`; more than 2^31 - 1 probabilities) | `InvalidPopulationSize` |
| `sample` | "invalid 'size' argument" (`size > 2^31 - 1` where R takes it as an integer: with `prob`, or through the hash) | `InvalidSampleSize` |
| `sample` | "cannot take a sample larger than the population when 'replace = FALSE'" | `SampleLargerThanPopulation` |
| `sample` with `prob` | "NA in probability vector", "negative probability", "too few positive probabilities" | `NonFiniteProbability`, `NegativeProbability`, `TooFewPositiveProbabilities` |
| Rcpp's `sample` with `prob` | "Probabilities must be finite and non-negative!", "Too few positive probabilities!" | The same three variants |
| `lfqCreate` | `seq()`: "'from' must be a finite number" (`Lmin` missing) | `InvalidLmin` |
| `lfqCreate` | `seq()`: "'to' must be a finite number" (no measurements left, after `max()` warns) | `NoMeasurements` |
| `lfqCreate` | `seq()`: "'to' must be a finite number" (an infinite length) | `InfiniteLength` |
| `lfqCreate` | `seq()`: "wrong sign in 'by' argument" (`Lmin` above the largest length plus `bin_size`) | `LminAboveLengths` |
| `lfqCreate` | `seq()`: "'by' argument is much too small" (more than 2147483647 classes) | `TooManyLengthClasses` |
| `lfqCreate` | `aggregate()`: "arguments must have same length" (a length below `Lmin`) | `LengthBelowLmin` (the first sample with one, and its smallest length) |
| `lfqCreate` | "argument of length 0" (the plus group is not a mid-length) | `PlusGroupNotMidLength` |
| `lfqModify` | "The specified bin_size is smaller than the bin size in your data. This is not possible!" | `BinSizeBelowClassWidth` |
| `lfqModify` | "missing value where TRUE/FALSE needed" (`bin_size` with one length class: `midLengths[2]` is NA) | `SingleLengthClass` |
| `lfqModify` (`seq`) | "'to' must be a finite number" (an infinite `bin_size`) | `InvalidBinSize` |
| `lfqModify` (`seq`) | "'by' argument is much too small" (more than 2147483647 classes; Rust allows 1000000) | `TooManyLengthClasses` |
| `lfqModify` (`aggregate()`, `seq`) | "arguments must have same length", or "wrong sign in 'by' argument" (`bin_size` with a negative mid-length) | `NegativeMidLength` |
| `lfqModify` (`aggregate()`) | "arguments must have same length" (`bin_size` with two samples of one date) | `DuplicateSampleDate` |
| `lfqModify` | "incorrect number of dimensions", or `colSums()`: "'x' must be an array of at least two dimensions" (a step on a catch R dropped to a vector) | `CatchIsVector` (with the step) |
| `lfqModify` | "missing value where TRUE/FALSE needed" (aggregated counts all 0 or missing) | `AggregatedCountsMissing` |
| `lfqModify` | "`<pg>` is not an element of midLengths. ..." | `PlusGroupNotMidLength` |
| `lfqFitCurves` (`seq`) | "'from' must be a finite number" (`agemax` infinite or NaN, as from `K = 0`) | `InvalidCohortCount`, `CohortSeqError::NotFinite` |
| `lfqFitCurves` (`seq`) | "wrong sign in 'by' argument" (fewer than 0 cohorts, from a negative `agemax`) | `InvalidCohortCount`, `CohortSeqError::WrongSign` |
| `lfqFitCurves` (`seq`) | "'by' argument is much too small" (more than 2^31 - 1 cohorts, from a tiny `K`) | `InvalidCohortCount`, `CohortSeqError::TooMany` |
| `lfqFitCurves` (`VBGF`) | "You have to provide either Linf or Winf." (`Linf` NA and `agemax` given) | `MissingLinf` |
| `lfqFitCurves` (`findInterval`) | "'vec' must be sorted non-decreasingly and not contain NAs" (one length class) | `LengthBinsUnsorted` |
| `lfqFitCurves` | "Linf, K and t_anchor have to provided in par." | Not representable in Rust (`GrowthParams`); Python's `fit_curves` raises `ParrotfishError`, "Linf, K and t_anchor have to be provided in par" |
| `GA::ga` | "The maximum number of iterations must be at least 1." | `InvalidGaSetting(MaxIterBelowOne)` |
| `GA::ga` | "The elitism cannot be larger that population size." | `InvalidGaSetting(ElitismAbovePopSize)` |
| `GA::ga` | "Probability of crossover must be between 0 and 1." (NaN: R's `if (NA)` stops with "missing value where TRUE/FALSE needed") | `InvalidGaSetting(CrossoverProbability)` |
| `GA::ga` | "If numeric probability of mutation must be between 0 and 1." (NaN as above) | `InvalidGaSetting(MutationProbability)` |
| `GA::ga` | "lower and upper must be vector of the same length!" (not reachable from `ELEFAN_GA`) | `InvalidGaSetting(BoundsLength)` |
| `ELEFAN_GA` (in its fitness, `lfqFitCurves`) | `lfqFitCurves`'s errors at the first individual that fails (a `K` bound of 0: `agemax` is infinite) | The same variants, from `elefan_ga` |
| `optimize` | "invalid 'xmin' value", "invalid 'xmax' value" (not finite), "'xmin' not less than 'xmax'", "invalid 'tol' value" (not finite and positive) | `InvalidOptimizeInterval`, with R's message |
| `ELEFAN` (`lfqFitCurves`) | The anchors' `seq()` stops for a cell (`K = 0`) | `InvalidCohortCount` |
| `seq(from, to, length.out)` (`elefan::grid`) | "'from' must be a finite number", "'to' must be a finite number" (an end not finite; on a log scale, an end of 0 or below, whose `log()` is `-Inf` or `NaN`) | `SeqNotFinite` |
| `ELEFAN` (cross, `seq`) | "'from' must be a finite number" (`K = 0`), "wrong sign in 'by' argument" (a negative `K`), "'by' argument is much too small" (a tiny `K`), for the lookup's anchors | `InvalidCrossGrid`, with `CohortSeqError` |
| `ELEFAN` (`[1, ]`) | "subscript out of bounds" (no finite score: `ASP = 0`) | `NoElefanScore` |
| `VBGF(L = )` | "Either length L or age t has to be provided to calculate the corresponding." (`L` empty, or `L[1]` NA) | `MissingFirstLength` |
| `VBGF(L = )` | "You have to provide either Linf or Winf." | `MissingLinf` |
| `VBGF(L = )` | `if`: "missing value where TRUE/FALSE needed" (`C` or `D` NA) | `MissingVbgfParameter` |
| `VBGF(L = )` (`seq`) | "'from' must be a finite number", "wrong sign in 'by' argument", "'by' argument is much too small" (the lookup table) | `InvalidLookupTable` with `LookupTableError::NotFinite`, `WrongSign`, `TooMany` |
| `VBGF(L = )` (`findInterval`) | "'vec' must be sorted non-decreasingly and not contain NAs" (`D != 1`) | `LookupTableUnsorted` |
| `catchCurve` (`rebinCatch`) | "The specified binSize is smaller than the bin size in your data. This is not possible!" | `BinSizeBelowClassWidth` |
| `catchCurve` (`rebinCatch`) | "missing value where TRUE/FALSE needed" (`binSize` with one length class) | `SingleLengthClass` |
| `catchCurve` (`rebinCatch`) | "missing value where TRUE/FALSE needed" (a missing first or second mid-length), `seq()`: "'to' must be a finite number" (a missing or infinite mid-length) | `NonFiniteMidLength` |
| `catchCurve` (`rebinCatch`, `seq`) | "'to' must be a finite number" (an infinite `binSize`) | `InvalidBinSize` |
| `catchCurve` (`rebinCatch`) | "number of items to replace is not a multiple of replacement length" (a negative mid-length with others), `seq()`: "wrong sign in 'by' argument" (every mid-length below `-binSize`) | `NegativeMidLength` |
| `catchCurve` (`rowsum`) | "incorrect length for 'group'" (`binSize` with a catch of another length than the mid-lengths) | `CatchLengthMismatch` |
| `catchCurve` | "catch_columns selects columns of a catch matrix, but the catch is a vector ..." | `CatchColumnsWithVector` |
| `catchCurve` | "catch_columns has to contain column numbers of the catch matrix (between 1 and n)." | `InvalidCatchColumn` |
| `catchCurve` | "The catch curve with constant time interval is not applicable to length-frequency data. Please provide a catch vector." (a matrix without `catch_columns`) | `CatchMatrixWithoutColumns` |
| `catchCurve` | "Age/length classes and catch vector do not have the same length!" | `CatchLengthMismatch` |
| `catchCurve` | "binSize requires length-frequency data (midLengths)." | `BinSizeWithAges` |
| `catchCurve` (`rep`) | "invalid 'times' argument" (the constant parameter system: a cohort longer than the ages) | `CohortLongerThanAges` |
| `catchCurve` | "You need to assign values to Linf and K for the catch curve based on length-frequency data! ..." | `MissingGrowthParameters` |
| `catchCurve` (`checkRegInt`) | "reg_int has to contain the numbers of the first and last point used for the regression line (whole numbers between 1 and n, ...)" | `InvalidRegressionPoints` |
| `catchCurve` (`auto`) | `:`: "NA/NaN argument" (fewer than two points) | `AutoRegressionFailed` |
| `catchCurve` (`lm`) | "0 (non-NA) cases"; "NA/NaN/Inf in 'x'" or `'y'` | `RegressionNoCases`, `RegressionNotFinite` |
| `catchCurve` | "It is not possible to estimate the selection ogive for the cumulative catch curve." | `OgiveWithCumulative` |
| `catchCurve` (`model.frame`) | "variable lengths differ (found for 't_ogive')" | `OgiveLengthsDiffer` |
| `ELEFAN_SA` (`GenSA`) | "Lower and upper bounds are not consistent (lower >= upper)" (a bound pair not increasing, or NaN) | `InconsistentBounds` |
| `ELEFAN_SA` (`GenSA`) | "par contains NA, NAN or Inf" (a starting value not finite) | `NonFiniteStart` |
| `GenSA` | "Lower bounds vector size does not match with par size" and the like (not reachable from `ELEFAN_SA`) | `BoundsLengthMismatch` |
| `ELEFAN_SA` (in its score, `lfqFitCurves`) | `lfqFitCurves`'s errors at the first point that fails (a `K` bound of 0) | The same variants, from `elefan_sa` |
| `lfqResample` (`sample`) | "invalid 'size' argument" (a sample size that is NA, from a missing count, negative or above 2^31 - 1) | `ResampleSize` |
| `lfqResample` (`sample`) | "NA in probability vector", "too few positive probabilities" (a missing count with `sampSize`; a sample of zeros) | `NonFiniteProbability`, `TooFewPositiveProbabilities` |
| `lfqResample` | "number of items to replace is not a multiple of replacement length" (bin limits that differ in the last bit) | `ResampleBins` |
| `lfqResample` (`hist`, `sample`) | "invalid number of 'breaks'", "incorrect number of probabilities" (one length class) | `ResampleSingleLengthClass` |
| `ELEFAN_GA_boot`, `ELEFAN_SA_boot` (`set.seed`) | "supplied seed is not a valid integer" (`seed + x` above 2^31 - 1) | `SeedOutOfRange` |
| `ELEFAN_GA_boot`, `ELEFAN_SA_boot` (`bootSummary`) | "undefined columns selected" (`nresamp = 0`) | `NoResamples` |
| `MstochThen` (`checkBoot`) | "The boot object requires the column(s) Linf, K (in boot$bootRaw). Please run the corresponding step of the assessment first." (the missing ones of `Linf` and `K`) | `BootMissingColumns`, from `boot::check_boot`, with R's message |
| `MstochThen` | "The boot object has to contain one seed per resample (boot$seed)." (no `seed`, and `boot$seed` of another length than `bootRaw`) | `BootSeedCount`, with R's message |
| `MstochThen` (`set.seed`) | "supplied seed is not a valid integer" (`seed + x` above 2^31 - 1, after `as.integer`'s warning; a seed of -2^31) | `SeedOutOfRange`, `InvalidSeed` |
| `catchCurve(boot = )` (`bootLfq`) | "The selected year(s) ... are not in the lfq data!" | `YearsNotInData` |
| `catchCurve(boot = )` (`bootLfq`) | "The lfq data spans several years, please subset for one year (yearSel) at a time or use yearCombine = TRUE!" | `SeveralYears` |
| `catchCurve(boot = )` (`lfqModify(vectorise_catch = TRUE)`) | "Catch is not of class matrix. To vectorise catch, it has to be a matrix." (`binSize` with one sample, or re-binned into one class) | `VectoriseCatchNotMatrix` |
| `catchCurve(boot = )` | "It is not possible to estimate the selection ogive for the cumulative catch curve." (before any resample) | `OgiveWithCumulative` |
| `catchCurve(boot = )` (`ccAutoRegInt`) | "missing value where TRUE/FALSE needed" (`robustReg` and no finite point above 0.2; unreachable after a catch curve that did not stop, no case) | `RobustRegressionNoPoints` |
| `VPA` (`checkTerminal`) | "Please provide either the terminal exploitation rate (terminalE) or the terminal fishing mortality rate (terminalF)!" | `VpaNoTerminal` |
| `VPA` (`checkTerminal`) | "'terminalF' has to be > 0.", "'terminalE' has to be > 0 and < 1.", "'terminalF' has to be a finite number." | `VpaTerminalFNotPositive`, `VpaTerminalEOutOfRange`, `VpaTerminalNotFinite` |
| `VPA` (`[`) | "incorrect number of dimensions" (`catch_columns` of a catch vector), "subscript out of bounds" or "undefined columns selected" (a column beyond a matrix or data frame) | `CatchColumnsWithVector`, `InvalidCatchColumn` |
| `VPA` | "VPA requires information about the length-weight relationship. Please provide 'a' and 'b' estimates in res.", "Please provide a natural mortality estimate 'M' in res." | `VpaMissingLengthWeight`, `VpaMissingM` |
| `VPA` | "Age/length classes and catch do not have the same length!", "Midlengths and catch do not have the same length!" | `CatchLengthMismatch` |
| `VPA` (`rep`) | "invalid 'times' argument" (a real cohort longer than the ages) | `CohortLongerThanAges` |
| `VPA` | "The age-based VPA/CA is not applicable to catch in weight. ...", "<unit> not known. Please use either ..." (two messages, age and length data) | `VpaCatchInWeightForAges`, `UnknownCatchUnit` |
| `VPA` | "The length-based Cohort analysis is not applicable to length frequency data. Please provide catch as vector or use the argument 'catch_columns'." | `VpaCatchMatrixWithoutColumns` |
| `VPA` | "replacement has length zero" (no `Linf`, plus group), "argument is of length zero" (no `Linf`, none) | `VpaMissingLinf` |
| `VPA` (`:`) | "result would be too long a vector" (no catch, after `max()` warns) | `VpaNoCatch` |
| `VPA` (`optimize`, `if`) | "invalid function value in 'optimize'", "argument is of length zero" (the VPA of one class) | `VpaOneClass` |
| `VPA` (`if`) | "missing value where TRUE/FALSE needed" (the old algorithm of a missing catch or `M = 0`; one length class without plus group) | `VpaMissingCondition` |
| `VPA` | "'landings' is only available for the length-based VPA/CA.", "With 'landings', the catch is raised to numbers of fish: please leave catch_unit = NA." | `VpaLandingsForAges`, `VpaLandingsWithCatchUnit` |
| `VPA(boot = )` (`VPA_boot`) | "VPA requires information about the length-weight relationship. Please provide 'a' and 'b' estimates in param.", "With 'landings', the catch is raised to numbers of fish: please leave catch_unit = NA." | `VpaMissingLengthWeight`, `VpaLandingsWithCatchUnit` |
| `VPA(boot = )` (`bootLfq`) | "catch_corFac has to be a single value or one value per sample." (plus `bootLfq`'s, `lfqResample`'s, `lfqRaise`'s and `lfqModify`'s stops above) | `CatchCorFacLength` |
| `VPA(boot = )` (`if`) | "missing value where TRUE/FALSE needed" (a missing `Linf` or a single length class at the plus group) | `VpaBootPlusGroup` |
| `predict_mod(boot = )` (`predict_mod_boot`) | "Please provide FM_change (E_change is not available with boot, ...).", "The Thompson and Bell model requires information about the length-weight relationship. ...", "The yield per recruit model requires the length or age at recruitment ('Lr' or 'tr' in param).", "bootSel = 'VPA' is only available for type = 'ThompBell'." | `PredictModBootNoFmChange`, `PredictModBootMissingLengthWeight`, `PredictModBootMissingRecruitment`, `PredictModBootVpaWithYpr`, with R's messages |
| `predict_mod(boot = )` (`if`) | "missing value where TRUE/FALSE needed" (a missing `Linf` at the selection test) | `PredictModBootMissingLinf` |
| `approx()` (in `predict_mod(boot = )`) | "need at least two non-NA values to interpolate" | `ApproxTooFewValues` (unit tests; no reference case reaches it) |
| `lfqRaise` | "The number of rows of the catch matrix does not match the number of length classes." | `RaiseRowsMismatch` |
| `lfqRaise` | "by = 'year' requires the dates of the samples (lfq$dates)." | `RaiseByYearWithoutDates` |
| `lfqRaise` | "'landings' has to have one value per sample (2), but has 1." (or `sampleWeight`, per year) | `RaiseWrongLength` |
| `lfqRaise` | "The names of 'landings' do not match the years of the lfq data (2020)." | `RaiseNamesNotYears` |
| `lfqRaise` | "'landings' has to be finite and >= 0." (or `sampleWeight`) | `RaiseNotFinite` |
| `lfqRaise` | "Please provide the sample weight (sampleWeight) or the parameters of the length-weight relationship (a and b)." | `RaiseMissingLengthWeight` |
| `lfqRaise` | "The following samples have no fish (or weight) but positive landings and cannot be raised: 2021-06-01." | `RaiseNoFish` |
| `smooth.spline` (`xy.coords`) | "'x' and 'y' lengths differ" | `SmoothSplineLengthsDiffer` |
| `smooth.spline` | "missing or infinite values in inputs are not allowed" (an `x` or `y` that is NA, NaN or infinite: `predict_mod`'s all-NaN `SPR`) | `SmoothSplineNotFinite` |
| `smooth.spline` | "'tol' must be strictly positive and finite" (`IQR(x)` 0 or NA: a constant `x`, one point, none, three quarters of the `x` equal) | `SmoothSplineTolNotPositive` |
| `smooth.spline` | "need at least four unique 'x' values" | `SmoothSplineTooFewUniqueX` |
| `smooth.spline` (`.Fortran`) | "NA/NaN/Inf in foreign function call (arg 3)" (the range of `x` overflows), "(arg 4)" (a mean of tied `y`), "(arg 6)" (a `y^2`), "(arg 15)" (`spar` NA or infinite) | `SmoothSplineArgumentNotFinite`, with R's argument number |
| `smooth.spline` | "NA lev[]; probably smoothing parameter 'spar' way too large!" | `SmoothSplineLeveragesMissing` |
| `smooth.spline` | "smoothing parameter value too small" (`dpbfa` fails with `spar` below 0.5) | `SmoothSplineSparTooSmall` |
| `predict()` of a `smooth.spline` | "vector size cannot be NA", "missing value where TRUE/FALSE needed" (an `x` that is NA or NaN) | `SmoothSplinePredictMissing`, one error for both, with the index of the first missing `x` |
| `optim(method = "BFGS")` | "initial value in 'vmmin' is not finite", "non-finite finite-difference value [i]", "non-finite value supplied by optim", "'ndeps' is of the wrong length" | `OptimStopped`, with R's message |
| `select_ogive` | "`<type>` not recognised, possible curve types are "knife_edge", "trawl_ogive", "lognormal" and "normal_fixed"" (lines 128-130) | `UnknownSelectionCurve`, from `SelectionCurve::from_str` |
| `select` | "The method requires midpoints of length classes (midLengths)." | `SelectMissingMidLengths` |
| `select` | "Please indicate if a gillnet or trawl selectivity experiment was peroformed (see 'param$type')." | `SelectMissingType` (R's typo corrected) |
| `select` | "object 'res2' not found" (a `type` other than `"gillnet"` and `"trawl_net"`) | `UnknownSelectType` |
| `select` | "subscript out of bounds" (`CatchPerNet_mat` of one column) | `SelectTooFewNets` |
| `select` (`lm`) | "variable lengths differ (found for 'classes.num')"; "0 (non-NA) cases"; "NA/NaN/Inf in 'x'" | `SelectLengthsDiffer`, `RegressionNoCases`, `RegressionNotFinite` |
| `Z_BevertonHolt` | "Please provide numbers indicating which column of the catch matrix should be analysed!" (a catch matrix without `catch_columns`) | `CatchColumnsRequired` |
| `Z_BevertonHolt` | "subscript out of bounds" or "undefined columns selected" (a column beyond the catch matrix or data frame) | `InvalidCatchColumn` |
| `Z_BevertonHolt` | "Ages and catch do not have the same length!" | `CatchLengthMismatch` |
| `Z_BevertonHolt` | "argument of length 0" (`Lprime_tprime` NA, or no class with a value: `which.min()` is `integer(0)`) | `NoPrimeClass` |
| `powell_wetherall` | "subscript out of bounds" or "undefined columns selected" (a column beyond the catch matrix or data frame) | `InvalidCatchColumn` |
| `powell_wetherall` | "Ages and catch do not have the same length!" | `CatchLengthMismatch` |
| `powell_wetherall` (`lm`) | "0 (non-NA) cases", "NA/NaN/Inf in 'y'" | `RegressionNoCases`, `RegressionNotFinite` |
| `powell_wetherall` (`plot`) | "'x' and 'y' lengths differ" (a whole catch matrix of several columns, or a whole data frame of more columns than rows; R stops after the regression, so `lm`'s stop comes first where it has one) | `CatchColumnsRequired`, before the regression |
| `powell_wetherall` (`abline`) | "'a' and 'b' must be finite" (one point) | `LineNotFinite` |
| `prod_mod` (`lm`) | "0 (non-NA) cases" (no year left, or neither `f` nor `CPUE`); "NA/NaN/Inf in 'x'" or `'y'` (an infinite effort, CPUE or log CPUE) | `RegressionNoCases`, `RegressionNotFinite` |
| `recruitment` (`if`) | "the condition has length > 1" (`catch_column` of several columns) | `RecruitmentCatchColumns` |
| `recruitment` (`[`) | "incorrect number of dimensions" (a column of a catch vector); "subscript out of bounds" (a column beyond the matrix) | `CatchColumnsWithVector`, `InvalidCatchColumn` |
| `recruitment` (`ti[,i] <-`) | "replacement has length zero" (no `Linf`, `K`, length classes or sampling times); "number of items to replace is not a multiple of replacement length" (catches not a multiple of the classes) | `RecruitmentEmpty`, `RecruitmentLengthsDiffer` |
| `recruitment` (`aggregate`, `apply`) | "dim(X) must have a positive length" or "incorrect number of subscripts on matrix" (a set with no month: every length above `Linf`, a sampling time NA or missing) | `RecruitmentNoMonths` |
| `predict_mod` (`lwUnitA`) | "'arg' should be one of “kg”, “g”" | `UnknownLwUnit`, from `LwUnit::from_str` |
| `predict_mod(type = "ypr")` | "ypr does not work with relative changes in FM, please provide absolute values." | `YprRelativeFishingMortality` |
| `predict_mod(type = "ypr")` | "Either the age or the length at recruitment (tr or Lr) has to be provided in param!" | `MissingRecruitment` |
| `predict_mod(type = "ypr")` | "replacement has 0 rows" (no `tc` for a knife-edge run: no `tc`, `Lc` or changes, or `Lc` without `Linf`) | `MissingFirstCapture` |
| `predict_mod(type = "ypr")` | "argument of length 0", "arguments imply differing number of rows", "replacement has 0 rows" (no `Fmax`, `F01` or `F05`: every value NA, as for a single `E_change`) | `YprNoReferencePoint` |
| `predict_mod(type = "ypr")` | "replacement has length zero" (`curr.Lc` without `Linf`), "arguments imply differing number of rows" (the currents without `Winf` or `tr`) | `YprMissingParameter` |
| `predict_mod(type = "ypr")` (`ypr_sel`) | "replacement has length zero" (fewer than 3 length classes) | `TooFewLengthClasses` |
| `predict_mod(type = "ypr")` (`seq`) | "wrong sign in 'by' argument" and `seq()`'s other stops (`Lmin` above `Linf * 0.98`) | `InvalidOgiveLengths` |
| `stock_sim` | "replacement has length zero" (one class: `for(x1 in 2:1)` reaches `N[0]`) | `StockSimTooFewClasses` |
| `stock_sim` | "invalid argument to unary operator" (age data), "replacement has length zero" (length data): neither `M` nor `Z` in `param` | `StockSimMissingMortality` |
| `stock_sim` | "incorrect number of dimensions" (`plus_group = 1`: the one row left is a vector), "subscript out of bounds" (beyond the ages) | `StockSimPlusGroup` |
| `stock_sim` | "subscript out of bounds" (a plus group without `meanWeight` or `meanValue`: `cbind()` drops the empty column) | `StockSimPlusGroupMissing` |
| `predict_mod(type = "ThompBell")` | "Either M or Z has to be provided (in 'param$par' or 'param')!" | `ThompBellMissingMortality`, with R's message |
| `predict_mod(type = "ThompBell")` | "replacement has length zero" (`t0` in `param` but not in `par`; `curr.Lc` without `Linf`), "arguments imply differing number of rows: 1, 0" (`curr.Lc` without `K`) | `ThompBellMissingParameter` |
| `predict_mod(type = "ThompBell")`, the grid | "argument is of length zero" (no `Lc`, in `select_ogive`'s `if(is.na(Lc))`; no `tc`, in the `if()` of `df_Es`: one of `Lc_change` and `tc_change` without `Linf`, or `tc_change` without `K`) | `ThompBellMissingFirstCapture` |
| `predict_mod(type = "ThompBell")`, the grid | "undefined columns selected" (age data: no `meanSSB`) | `ThompBellGridWithAges` |
| `predict_mod(type = "ThompBell")`, the grid | "subscript out of bounds" (fewer than three `FM_change`, as for a single `E_change`) | `ThompBellTooFewFishingMortalities` |
| `predict_mod(type = "ThompBell")`, the grid | "subscript out of bounds", "NA/NaN argument" (a single `Lc`) | `ThompBellSingleFirstCapture` |
| `predict_mod(type = "ThompBell")`, the grid | "arguments imply differing number of rows" (`Lc` and `tc` of lengths that do not divide; `tc` of length 0 without `K`) | `ThompBellFirstCaptureRows` |
| `predict_mod(type = "ThompBell")`, the grid | an error of `Nmax[i]:nrow(difpot)` on a list (every yield of an `Lc` NaN, so `which.max` finds nothing; no case) | `YprNoReferencePoint` (`Fmax`) |
| `predict_mod(type = "ThompBell")` with `FM_change` only | "Please provide either fishing mortality FM (in 'param') per length class or a Lc value!" (a single `FM` without `s_list` or `Lc`) | `ThompBellMissingSelection`, with R's message |
| `predict_mod(type = "ThompBell")` with `FM_change` only | "subscript out of bounds" (no `FM_change`: `pred_mat[,1]` of an empty matrix) | `ThompBellNoFishingMortality` |
| `predict_mod(type = "ThompBell")` with `FM_change` only | "replacement has N rows, data has M" (`E_change` that does not fill the totals' column) | `ThompBellExploitationRows` |
| `predict_mod(type = "ThompBell")` with `FM_change` only | "arguments imply differing number of rows: 1, 0" (`curr.E` on age data; R would stop before it, in `select_ogive`'s `log()` of a `NULL`, for a gillnet curve in `s_list`, which no case covers) | `ThompBellCurrentsWithAges` |
| `predict_mod(type = "ThompBell")` with `FM_change` only | "arguments imply differing number of rows: 1, 0" (`Lc` with `Linf` but no `K`: `tc` is `numeric(0)`) | `ThompBellFirstCaptureRows` |
| `predict_mod(type = "ThompBell")` with `FM_change` only | `smooth.spline`'s stops for the yield or the biomass (fewer than four unique `FM_change`, an `NA`, a constant one); the spline of the SPR is in a `try()` | `smooth_spline`'s errors |

`bootSummary` itself does not stop where `bootKde` does: it warns and returns the medians and
univariate intervals (see "bootSummary", reproduced behaviour 6). Inside the kernel density,
R's stops (`chol()`'s "the leading minor of order k is not positive", `chol2inv()`'s, `optim`'s,
`kde`'s binned stop) become that warning, with R's message.

`sample` checks `n`, then `size`, then `size > n`, then the probabilities, and so do `sample_int`
and `sample_int_prob`. No case reaches `InvalidSampleSize` (R would allocate 2^31 values to get
there); a unit test does.

`ELEFAN_GA` stops in R's order: `lfqRestructure`, then `ga()`'s settings, then `set.seed`
(`InvalidSeed`), then the fitness; `ga()` checks `maxiter`, `elitism`, `pcrossover`,
`pmutation`, then the bounds, and so does `GaOptions::check`.

`VBGF` checks the ages before `Linf`, and so does `length_at_age`; `age_at_length` checks the
lengths, `Linf`, then `C` and `D`. `vpa_age` and `vpa_length` stop in R's order: `checkTerminal`, the
landings (age data, `catch_unit`, then `lfqRaise`'s stops in its order: the rows, the dates for
`by = "year"`, `landings`, `a` and `b`, `sampleWeight`, the empty samples), the
catch columns, `a` and `b`, `M`, then the analysis's own stops in the order of `VPA.R` (for
length data a missing `Linf` with a plus group before `catch_unit`, without one after it).
`vpa_boot` checks `nat_mort` and `fm` lengths, `a` and `b`, and `landings` with `catch_unit`
before any resample, then for each resample not skipped for `M` or `FM` stops in R's order:
`bootLfq` (`lfqResample`, `lfqRaise`, `yearSel`, `catch_corFac`, `lfqModify`), then the plus
group (`VpaBootPlusGroup`, `PlusGroupNotMidLength`); `VPA`'s own stops are caught and skip the
resample.
`catch_curve` stops in R's order: the catch columns, the
catch's length, `Linf` and `K`, the VBGF, every line's points, each line's regression, then the
selection ogive. `M_empirical` checks the
methods in a fixed order (Reproduced behaviour 6), and so does `m_empirical`. `lfqFitCurves`
stops in R's order: the anchors (`seq`), then the curves (`VBGF`), then the bins
(`findInterval`). `lfq_create` stops in R's order too: `seq()`'s checks,
then the samples in date order, then the plus group, after its own input validation.
(`findInterval`). `optimize` checks `lower`, `upper`, their order, then `tol`, as `do_fmin`.
`ELEFAN` restructures first (`lfqRestructure`'s errors), then scores the cells in R's order, so it
stops at the first cell R stops at. Where every length of the cross lookup is NaN (a NaN `Linf`
or `K` with a given `agemax`), R stops later, storing an empty `t_anchor` ("replacement has length
zero"), and Rust returns `NoElefanScore`; no case covers it.
`ELEFAN_SA` stops in R's order: `lfqRestructure`, then GenSA's checks (the lengths of `par`,
`lower` and `upper`, then the bounds' order, then `par` finite; Rust's `InfiniteBound` comes
after `InconsistentBounds`), then the score at each point the search evaluates.
`lfq_modify` takes R's steps in R's order (subsets, re-binning, aggregation, plus group) and
stops at the step where R stops, with an empty subset rejected at once.
`lfq_resample` stops at the first sample where R stops, checking its size, then its
probabilities, then the bins, as R does (one length class first). `elefan_ga_boot` stops at the
first resample where R stops: its seed, then `lfqResample`, `lfqModify` and `ELEFAN_GA`;
`elefan_sa_boot` likewise, with `lfqResample` and `ELEFAN_SA` (`sa_boot_zero_sample`).
`m_stoch_then` stops in R's order: `checkBoot`, then the number of seeds, then `set.seed` at the
first resample whose seed is not a valid integer (`mstochthen_seed_overflow`).
`smooth_spline` stops in R's order: the lengths, the values that are not finite, `tol`, the
number of unique `x`, `.Fortran`'s arguments in their order, the leverages, then the
factorisation. Its messages are R's, with the value that caused the stop added, so that
`predict_mod`'s `try(smooth.spline(...))` can tell them apart by variant
(`ThompBellFm::spr_spline_error`).

## Notes for Phase 2

Read from the pinned R source: points where the project brief and TropFishR differ (TropFishR
is followed), and the decisions taken for the ports still to come.

- **The optimisers: decided in #10 (2026-12-09), option C.** `ELEFAN_GA` is matched to R draw
  for draw; `ELEFAN_SA` is accepted by its outcome. The GA is cheap to match exactly: R's
  generator and both `sample()`s are ported (`rrandom`), a replay of `ga()` matches whole R runs,
  and nothing in the GA's own path calls the maths library. GenSA is about 5,800 lines of C++
  (most of it L-BFGS-B), calls `exp` and `log` at every step, and R's default run stops on CPU
  time, so it cannot be matched draw for draw. (#13 found that, with `maxit` and GenSA's own
  generator, it can be on x86_64 Linux: see "ELEFAN_SA".) The answers to #10's questions:
  1. **A, B or C:** C. The deterministic part, the score of given parameters (`lfqFitCurves`),
     is compared at `CLOSE` either way.
  2. **A GA case that diverges from R** is a failure to investigate. If the cause is the maths
     library inside `lfqFitCurves` (a growth curve within about 1e-14 of a bin edge), record it
     under "Differences between Rust and R" and replace that case with another seed; don't
     loosen the tier or add a statistical check for one case. `ELEFAN_GA` (#11) is done: see
     "ELEFAN_GA"; no case diverged.
  3. **`ELEFAN_SA` (#13)** is accepted against R runs limited by `maxit` (`SA_time = NULL`), 20
     seeds on `synLFQ5` and `alba`: Rust's median best `Rn` is at least R's median minus 0.01,
     and Rust's best `Linf` and `K` of each run lie within the range of R's runs, widened by
     10%. These tests are `#[ignore]`d (run locally with `--ignored`); CI runs one small seed.
     #13 may refine the numbers from what the R runs show, recording them here. **Done
     (#13):** the median rule as written, over five seeds per start; the range rule made
     relative to R's own algorithm from other starts, because R's own runs fail the rule as
     written; and a replay of every R run with GenSA's seed, which is bit for bit on x86_64
     Linux. CI's parity test replays the first start of each data set (`EXACT`). See
     "ELEFAN_SA", "Acceptance".
  4. **`ELEFAN_SA` keeps GenSA's algorithm** (visiting distribution, acceptance, temperature
     schedule, and its local search with L-BFGS-B on finite differences), without exact draws.
     **Done (#13):** with GenSA's own generator and its fixed seed, so the draws are exact too
     (see "ELEFAN_SA", "The seed"). The L-BFGS-B port was about 1,100 lines of Rust and stayed
     within the ticket.
  5. **`seed = NULL`:** R seeds from the clock. Every run reports the seed it used, so it can
     be reproduced. The core requires the seed and the bindings draw one when none is given
     (see "ELEFAN_GA", "The seed", for why).

  The bootstrap: `ELEFAN_GA_boot` (#30) matches R resample by resample (see
  "ELEFAN_GA_boot"), and so does its summary (#53, see "bootSummary"), but for the kernel
  density's last bits (`KDE`). `ELEFAN_SA_boot` (#97) is compared resample by resample with
  GenSA's seed, which R always uses (see "ELEFAN_SA_boot").

## Development

- Rust 1.97.1, pinned in `rust-toolchain.toml` (minimal profile) with `rustfmt`, `clippy` and
  the `wasm32-unknown-unknown` target; `rustup toolchain install` installs them.
- `parrotfish-core` has `#![forbid(unsafe_code)]` and compiles to wasm32. The binding crates may
  contain the unsafe code the PyO3 and wasm-bindgen macros generate, and no ELEFAN arithmetic.
- Before committing: `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D
  warnings`, `cargo test --workspace`, and for doc comments `RUSTDOCFLAGS="-D warnings" cargo doc
  --no-deps -p parrotfish-core -p parrotfish-wasm`; after a change to `parrotfish-wasm`, its
  Node tests and type check (below). CI runs the same checks (see below).
  `PARROTFISH_FULL_PARITY=1 cargo test --workspace` adds the slow parity cases (`SLOW_CASES`
  in `parity.rs`, see "Parity testing"); run it after a change to what they cover (ks's binned
  `Hpi`).
- `parrotfish-core`'s `parallel` feature (off by default; `parrotfish-py` enables it) runs
  `ELEFAN_GA` and `ELEFAN` on rayon's thread pool with the same results. `cargo test
  --workspace` builds it with the feature; `cargo test -p parrotfish-core` without. `cargo bench
  -p parrotfish-core` runs the benchmarks, and `reference/bench_r.sh` times R on the same calls
  (see "Performance").
- Python, from `crates/parrotfish-py`, through uv only (nothing installed globally):
  `uv run maturin develop` builds the module (debug profile) into `.venv`; then `uv run pytest`
  (`-m slow` for the slow parity cases, `-m ""` for all),
  `uv run ruff check`, `uv run ruff format --check` and `uv run python -m mypy.stubtest
  parrotfish` (the stubs against the module). `uv.lock` pins the dev tools. The project sets
  `tool.uv.package = false`, so `uv run` never starts a (release) build of its own; `uv sync`,
  being exact, uninstalls the module, so run `maturin develop` again after it. The wheel: `uvx
  maturin build --release` (abi3, Python 3.10 and later; numpy 1.24 and later). PyO3's
  `extension-module` feature is enabled by maturin only. `parrotfish-py` has no Rust test
  harness (`test = false`), since one would link libpython; clippy still checks it.
- WebAssembly: wasm-pack 0.15.1, which fetches the wasm-bindgen of `Cargo.lock` and wasm-opt.
  In `crates/parrotfish-wasm`, `npm run build:web` (`wasm-pack build --release --target web`,
  then the Web Worker of `js/` copied in) writes the package to `pkg/` (git-ignored). Its tests
  need Node.js 20 or later, and npm only for TypeScript (pinned in
  `crates/parrotfish-wasm/package-lock.json`, installed in the crate's `node_modules`, never
  globally): in `crates/parrotfish-wasm`, `npm ci`, then `npm run build:node` (a debug build for
  Node.js, in `pkg-node/`, git-ignored), `npm test` (`npm run test:full` adds the slow
  `ELEFAN_GA` and `ELEFAN_SA` cases) and `npm run typecheck`. `elefan_sa_statistics.test.mjs`
  runs only with `PARROTFISH_SA_STATISTICS=1`, on a release build in `pkg-node/` (see its
  header).
- The web app, in `web/` (see "Web app"): Node.js 22.12 or later, npm only into
  `web/node_modules` (`npm ci`, as `package-lock.json` pins it; never globally), and Google
  Chrome for the browser tests. Build the package first (`npm run wasm`, which is `npm run
  build:web` in `crates/parrotfish-wasm`, again after Rust changes); then `npm run dev` (the dev
  server), `npm run lint` (Biome; `npm run format` fixes), `npm test` (`test:unit`,
  `test:browser`), `npm run typecheck` and `npm run build` (`tsc -b`, then `vite build` into
  `web/dist/`, git-ignored; `npm run preview` serves it with its Content-Security-Policy).
  `npm run screenshots` makes Home's screenshots again (see "Home"): run it, and commit the
  files, when a screen they show changes.
- Licence: GPL-3.0-only, as TropFishR (`GPL-3`); the port is a derivative work.
  `parrotfish-core`'s `src/glibc/` is ported from the GNU C Library 2.39 (`sysdeps/ieee754/dbl-64/`),
  which is under the LGPL 2.1 or later: Copyright (C) 2018-2024 Free Software Foundation, Inc.
  (`exp`, `log`, `pow`, `log2`, from Arm's optimized-routines), Copyright (C) 2001-2024 Free
  Software Foundation, Inc. (`sin`, `cos`, `tan`, `branred`: IBM Accurate Mathematical Library),
  and Copyright (C) 1993 by Sun Microsystems, Inc. (`log10`, `expm1`, `log1p`, with Sun's
  permission notice). Section 3 of the LGPL 2.1
  lets that code be used under the GNU GPL instead, so it is part of this GPL-3.0 work;
  `src/glibc/mod.rs` keeps the notices.

### Continuous integration

`.github/workflows/ci.yml` is one job on `ubuntu-24.04` (#6), whose steps share one build of
the workspace. Until 2026-12-21 the repository was private and Actions minutes were billed,
which is why everything is steps of one Linux job. It is public now, and GitHub's standard
runners are free for public repositories (#168): a job, a matrix or a macOS or Windows runner
may be added where it checks something this job cannot (parity on another platform, say).
Larger runners are still billed, and are not used.

| Step | Command |
| --- | --- |
| Toolchain | `rustup toolchain install --no-self-update` (from `rust-toolchain.toml`) |
| Cache | `Swatinem/rust-cache`, saved only from `main`; pull requests restore `main`'s cache |
| Format | `cargo fmt --all --check` |
| Clippy | `cargo clippy --workspace --all-targets --locked -- -D warnings` |
| Tests | `cargo test --workspace --locked`, unit and R parity; the parity summary goes to the run's summary page |
| Docs | `cargo doc --no-deps -p parrotfish-core -p parrotfish-wasm --locked` with `RUSTDOCFLAGS=-D warnings`: broken intra-doc links (to private items too) and stray HTML in doc comments fail |
| WebAssembly | `cargo check -p parrotfish-core --target wasm32-unknown-unknown --locked` |
| uv | `astral-sh/setup-uv`, uv pinned (0.13.8); its cache saved only from `main` |
| Python lint | `uv run --locked ruff check`, `uv run --locked ruff format --check` |
| Python build | `uv run --locked maturin develop --locked` (debug profile, into `crates/parrotfish-py/.venv`) |
| Python tests | `uv run --locked pytest`: conversions, errors, fits, and the reference cases of `lfqRestructure`, `lfqFitCurves`, `ELEFAN`, `ELEFAN_GA` and `ELEFAN_SA` but the three marked `slow`, and of the bootstrap (`lfqResample`, `ELEFAN_GA_boot`, `bootSummary` but `bootsummary_binned3_blocks`, marked `slow` too, `bootUniSummary`, `catchCurve(boot = )`) |
| Python stubs | `uv run --locked python -m mypy.stubtest parrotfish` |
| wasm-pack | `taiki-e/install-action` installs the prebuilt wasm-pack 0.15.1 |
| WebAssembly API | In `crates/parrotfish-wasm`: `npm ci`, `npm run build:node`, `npm test` (the Node tests: R parity of `lfqRestructure`, `lfqFitCurves`, `ELEFAN`, 20 of the 21 `ELEFAN_GA` cases, 13 of the 15 `ELEFAN_SA` cases and the bootstrap's but `bootsummary_binned3` and `bootsummary_binned3_blocks`, and the Web Worker in `worker_threads`) and `npm run typecheck`; Node.js is the runner's |
| Web app changed? | Whether `web/`, `crates/`, `Cargo.toml`, `Cargo.lock`, `rust-toolchain.toml` or this workflow differ from `HEAD^1` (main: the checkout is two commits deep); always by hand. The next three steps run only if so |
| Node.js | `actions/setup-node`, Node.js 24 (Vitest 5 and Plotly.js 4 need 22.12 or later), with npm's cache keyed on `web/package-lock.json` |
| Package for the web | In `crates/parrotfish-wasm`: `npm run build:web` (`wasm-pack build --release --target web`, and the worker), into `pkg/` |
| Web app | In `web/`: `npm ci`, `npm run lint` (Biome), `npm test` (Vitest: unit tests, and the browser tests in the runner's Google Chrome) and `npm run build` (`tsc -b`, `vite build`) |

| When | Runs? |
| --- | --- |
| Pull request opened, pushed to, reopened, or marked ready for review | Yes |
| Draft pull request | No (the job is skipped) |
| Push to `main` | Yes (and saves the cache) |
| Push to another branch | No: its pull request covers it |
| Only `*.md`, `.claude/` or `LICENSE` changed | No (`paths-ignore`; for a pull request, judged on its whole diff) |
| Neither `web/`, the crates nor the workflow changed | The job runs, but not the web app's steps |
| A newer push to the same pull request or branch | Cancels the older run (`concurrency`) |
| By hand | `workflow_dispatch` |

R and Docker never run in CI: the parity tests read the committed outputs in `reference/output/`.
Actions are pinned to commit SHAs, which the repository requires (see "Repository security").
The check is not required by `main`'s ruleset: if it ever is, docs-only pull requests would wait
for it forever, because `paths-ignore` skips them.

A pull request from a fork starts no run until the maintainer approves it. It then runs this
job with a read-only token and no secrets (the workflow names none), and what it caches stays
with that pull request: `rust-cache` and `setup-uv` save only from `main`, and GitHub keeps a
pull request's caches out of reach of `main` and of the release, which restores none.

### Releases

`.github/workflows/release.yml` runs on version tags (`v*`) and by hand, never on pull
requests: what it builds is public. One release runs at a time (`concurrency`, not cancelled).
A tag publishes the Python package to PyPI (#19) and deploys the web app (#25). By hand, its
`target` chooses a part: `build` (build and test everything, publish nothing), `testpypi` (the
Python package to TestPyPI, the rehearsal) or `web` (the web app). There is no npm package and
no crate on crates.io: the web app bundles its own WebAssembly build, and `parrotfish-core`'s
API is not promised stable (decided in #19).

Building and publishing are separate jobs (#168), so the code of the repository and of its
dependencies (build scripts, npm packages' install scripts, the tests) never runs where
something can be published. No job restores a cache: a release is built from the checkout and
the lock files alone. The workflow's token has no permissions but `contents: read` in the jobs
that check out, and `id-token: write` alone in the two that publish to (Test)PyPI.

To release: set `version` under `[workspace.package]` in `Cargo.toml` (and run `cargo check`, for
`Cargo.lock`), describe it in `CHANGELOG.md` under `## X.Y.Z`, merge; run the workflow by hand
with `target: testpypi` on `main` and try the package from there; then tag `main` `vX.Y.Z`.
A version can be uploaded only once to each index, even if it is deleted.

| Job | Step | Command |
| --- | --- | --- |
| `check` | Version | A tag must be `v` and the workspace's version, and `CHANGELOG.md` must have a section for it |
| | Licences | `crates/parrotfish-py/LICENSE` is the repository's, and `THIRD_PARTY_LICENSES.txt` is current (`tools/third_party_licenses.py --check`; run it without arguments after a change of `Cargo.lock`): the notices of the Rust crates compiled into the wheels |
| `parity` | Rust, Python, JavaScript | Every R parity case on x86_64 Linux, the slow ones CI leaves out included (#145): `PARROTFISH_FULL_PARITY=1 cargo test --workspace --locked` (its parity summary goes to the run's summary page), `uv run --locked pytest -m ""` on a debug build, `npm run test:full` on `npm run build:node`. `testpypi`, `pypi` and `web-deploy` need it, so a case that fails stops the release. 7.6 minutes (measured 2026-12-22; standard runners are free for a public repository), beside the wheels rather than after them |
| `wheels` | Build | maturin, locked by `crates/parrotfish-py/uv.lock`, in the release profile. One abi3 wheel per platform, for every Python from 3.10: Linux x86_64 and aarch64 (`manylinux2014`, glibc 2.17, linked with zig 0.16.0 from the `zig` dependency group), macOS (`universal2`) and Windows x86_64, each on its own runner |
| | Test | The wheel installed: the whole of pytest on Python 3.10, R parity included, on that platform; then installed with its newest dependencies on Python 3.14, the README's example (`tests/test_readme.py`) |
| `sdist` | Build, test | `maturin sdist`; compiled and installed from the archive, the README's example |
| `testpypi`, `pypi` (an environment each) | Upload | Downloads the wheels and the sdist and runs `uv publish --trusted-publishing always`, nothing else. No token is stored: the index trusts this repository's `release.yml` in that environment (OIDC). `testpypi` by hand only, `pypi` on tags only |
| `web-build` (no secrets) | Toolchain, wasm-pack, Node.js | As in CI (`rust-toolchain.toml`, wasm-pack 0.15.1, Node.js 24), without caches |
| | Package for the web | In `crates/parrotfish-wasm`: `npm run build:web` (release profile) |
| | Web app | In `web/`: `npm ci`, `npm run lint`, `npm test`, `npm run build`; the build must contain `dist/_headers` |
| | Artifact | `actions/upload-artifact`: `web/dist` as `web-dist`, kept 7 days |
| `web-deploy` (the `production` environment) | Checkout | `.github/deploy` only (a sparse checkout) |
| | Artifact | `actions/download-artifact`: `web-dist` into `dist/` |
| | Wrangler | In `.github/deploy`: `npm ci --ignore-scripts`. Wrangler 4.169.1 and its 77 dependencies at the versions and hashes of `package-lock.json`; no install script runs |
| | Deploy | `wrangler pages deploy dist --project-name parrotfish --branch main`: every release deploys to the project's production branch, at `https://parrotfish.app`, the project's custom domain, set in Cloudflare (#178), not in the workflow. The project's own address, `https://parrotfish.pages.dev`, serves the same site and stays: parrotfish 0.1.0's page on PyPI links to it. The project was made by the first deploy |

The `production` environment (see "Repository security") holds the two secrets the web deploy
reads, `CLOUDFLARE_API_TOKEN` (a token with the account's "Cloudflare Pages: Edit" permission
only) and `CLOUDFLARE_ACCOUNT_ID`; lets only `main` and `v*` tags deploy; and waits for the
maintainer to approve each deployment (on the run's page: "Review deployments").

To move wrangler: change its version in `.github/deploy/package.json` to one at least two weeks
old, run `npm install --package-lock-only --ignore-scripts` there, and read the lock file's
diff.

### Repository security

The repository is public (since 2026-12-21), so anyone can fork it and open a pull request.
These settings (#168) are GitHub's, not files: `gh api` reads them back, and the table gives
the endpoint under `repos/geoffwalmsley/parrotfish`. Changing one is the maintainer's decision.

| What | Setting | Endpoint |
| --- | --- | --- |
| Workflows from forks | Approval required for **all** outside contributors, every time: a fork's pull request starts no run until the maintainer approves it (`all_external_contributors`) | `actions/permissions/fork-pr-contributor-approval` |
| Which actions may run | GitHub's own, and `Swatinem/rust-cache`, `astral-sh/setup-uv`, `taiki-e/install-action`; none else, and every one pinned to a full commit SHA (`sha_pinning_required`). A new action is added to the list before the workflow that uses it merges | `actions/permissions`, `actions/permissions/selected-actions` |
| The workflow token | Read-only by default; cannot create or approve pull requests. Each workflow also sets `permissions` itself | `actions/permissions/workflow` |
| `main` | Ruleset `main`: changes by pull request only, merged with a merge commit only (no squash, no rebase), no force push, no deletion; no one bypasses it, the admin included | `rulesets` |
| Release tags | Ruleset `release tags`: only the repository's admin creates, moves or deletes a `v*` tag | `rulesets` |
| Deploying | Environment `production`: only `main` and `v*` tags deploy, the maintainer approves each deployment, and the Cloudflare secrets are the environment's. The repository has no secrets of its own, so no other workflow, job or branch can read one | `environments/production`, `environments/production/deployment-branch-policies` |
| Publishing to PyPI | Environments `pypi` (`v*` tags only) and `testpypi` (`main` only), each waiting for the maintainer's approval and holding no secret. On each index the project's trusted publisher names this repository, `release.yml` and that environment, so nothing else can upload | `environments/pypi`, `environments/testpypi` |
| Secrets pushed by mistake | Secret scanning, with push protection: GitHub refuses a push that contains a credential it recognises | `security_and_analysis` of the repository |
| Vulnerable dependencies | Dependabot alerts (no automatic pull requests) | `vulnerability-alerts` |
| Reports | Private vulnerability reporting (`SECURITY.md`) | `private-vulnerability-reporting` |

What a pull request from a fork can do once its run is approved: run its code on a GitHub
runner for at most 15 minutes, with a token that reads this public repository and nothing else.
It reads no secret (pull requests from forks get none, and the repository has none), writes
nothing to the repository, and cannot reach the caches `main` and the release use. So read a
fork's changes to `.github/` and to build scripts (`build.rs`, `package.json` scripts, test
set-up) before approving its run, and always before merging.

The workflows are written for this: `pull_request`, never `pull_request_target` or
`workflow_run` (which would run with secrets and a writing token on a fork's behalf); no
`${{ }}` expression of a pull request's text inside a `run:` script; `persist-credentials:
false` on every checkout. `uvx zizmor --pedantic .github/workflows` (zizmor 1.33.1, a static
check of workflows for these mistakes) reports nothing; run it after changing a workflow.

What these settings cannot do: protect against the maintainer's GitHub account being taken
over (an admin can change every one of them), so that account needs two-factor authentication;
or against a malicious release of a dependency that a lock file is then moved to, which is why
lock-file changes are read like code.

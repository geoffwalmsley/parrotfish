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
| `VBGF` | `parrotfish_core::growth::length_at_age` | Ported: length at age (not age at length, weight, `L0`, `na.rm`) | 26/26 reference cases; every length bit-identical to R on x86_64 Linux, 21188/21221 on aarch64 macOS |
| `date2yeardec` (for `Date`) | `parrotfish_core::date_to_year_decimal` | Ported | 6/6 reference cases (1981 dates); every value bit-identical to R |
| `M_empirical` (without `boot`) | `parrotfish_core::mortality::m_empirical` | Ported: every method | 33/33 reference cases; every estimate bit-identical to R |
| `lfq` object | `parrotfish_core::LfqData` | Ported (`midLengths`, `dates`, `catch`) | Read from each case's `input.csv` |
| `lfqCreate` | none | Not ported: input is a ready catch matrix in the wide CSV layout | |
| `lfqFitCurves` | none | Phase 2 | |
| `ELEFAN_GA`, `ELEFAN_SA`, `ELEFAN` | none | Phase 2 | |

The binding crates are stubs that only expose the version; Phase 3 adds their APIs.

## Repository layout

```
Cargo.toml                    workspace: parrotfish-core, parrotfish-py, parrotfish-wasm
rust-toolchain.toml           Rust 1.97.1 with rustfmt, clippy and the wasm32 target
crates/
  parrotfish-core/            pure Rust, compiles to wasm32; all the arithmetic lives here
    src/lfq.rs                LfqData (TropFishR's lfq object), date_to_year_decimal
    src/wide.rs               the wide CSV layout (read_wide_csv)
    src/rnum.rs               R's sum() and mean(), and its exp(), sin(), ^ and round()
    src/error.rs              Error, the crate's error type
    src/growth/               growth functions that several families use
      vbgf.rs                 length_at_age (VBGF.R)
    src/elefan/               ELEFAN
      restructure.rs          lfq_restructure (lfqRestructure.R)
    src/mortality/            natural and total mortality
      empirical.rs            m_empirical (M_empirical.R)
    tests/parity.rs           R parity tests over reference/cases/
    examples/                 restructure_mock.rs: the README example
  parrotfish-py/              PyO3 bindings, built with maturin (package parrotfish, module parrotfish._core)
  parrotfish-wasm/            wasm-bindgen bindings, built with wasm-pack
.github/workflows/ci.yml      CI: one Linux job (see "Continuous integration")
reference/                    R reference setup and committed outputs (reference/README.md)
  cases/                      the reference cases, a file per TropFishR function
  TROPFISHR_COMMIT            the pinned TropFishR commit
  TropFishR/                  the R source at that commit (git-ignored; fetch_tropfishr.sh)
.claude/skills/               port-from-r, update-technical-docs, ticket
```

Each family of TropFishR methods gets a module of `parrotfish-core` (`elefan` and `mortality`
now; selectivity and the rest later). What they share stays at the root: `LfqData`, the CSV layout,
`rnum`, `Error`, and `growth` (the VBGF, which ELEFAN, the catch curve, VPA and yield per recruit
all use).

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
sum. Not ported, for other tickets: age at length (`VBGF(param, L = L)`, with its lookup table
when `C > 0` or `D != 1`; #29), the VBGF for weight (`Winf`, `b`), the form with `L0`, and
`na.rm`.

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

## M_empirical

`m_empirical(&EmpiricalInputs, &[EmpiricalMethod])` ports `M_empirical(Linf, Winf, K_l, K_w,
temp, tmax, tm50, GSI, Wdry, Wwet, Bl, schooling, method)` (`R/M_empirical.R`, lines 121-264 at
the pinned commit): natural mortality from empirical formulas. Not ported: `boot` (estimates
for each bootstrap resample, lines 127-142; #30) and `MstochThen`.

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

## Parity testing

### Reference outputs

`reference/run_r_reference.sh` runs the pinned TropFishR in Docker on the reference cases and
writes the outputs to `reference/output/`, which are committed (`reference/README.md`). The cases
come in families, one per TropFishR function (`restructure`, `vbgf`, `date2yeardec`,
`mempirical`): a cases
file `reference/cases/<family>.csv` with the function's arguments as columns, a runner in
`RUNNERS` of `reference/r/run_reference.R`, and outputs in `reference/output/<family>/<case>/`.
R writes the inputs it used next to its results (the data, the `param` list, the ages), and
`crates/parrotfish-core/tests/parity.rs`, which has one comparison per family (`FAMILIES`),
reads them, runs the port and compares at the family's tiers. One summary covers every family.
The tests also check that the outputs come from the pinned commit, that every cases file has a
comparison, that case names are unique across families, and that every output folder has a
case.

### Tolerance tiers

| Tier | Applies to | Pass condition |
| --- | --- | --- |
| `EXACT` | `peaks_mat`; which scores are positive, negative and zero; `date2yeardec`; `M_empirical`'s row names, which estimates are NA, and Gislason's `Bl`; whether R stops, and why | identical |
| `CLOSE` | `rcounts`, `ASP`, the VBGF's lengths, `M_empirical`'s estimates | `abs(rust - r) <= 1e-12 * abs(r) + 1e-12` |

These tiers are the acceptance criteria. A case may move to a looser tier only with an entry under
"Differences between Rust and R" explaining why.

`CLOSE` is not `EXACT` because R's own results differ between platforms in the last bits (see
"Summation"), and the VBGF calls `exp`, `sin` and `pow`, whose last bit depends on the maths
library (see "Maths library"). Its margin is wide on both sides: platform noise is about 1e-15,
while a real change of the algorithm shows up at 1e-2 or more. Moving step F's sums after the
clearing of the -1 scores (`lfqRestructure`, reproduced behaviour 4) fails 15 of the 18 cases;
leaving out the VBGF's `S(t0)` term fails 13 of the 26, and ignoring `t_anchor` 12. Storing
Gunderson and Dygert's estimate fails 5 of the 33 `M_empirical` cases, and scaling Pauly's
estimates for `schooling` before rounding fails 1.

Every `rcounts` value, `ASP`, decimal year and `M_empirical` estimate is bit-identical to R. The VBGF's lengths are all
bit-identical on x86_64 Linux, and 21188 of 21221 on aarch64 macOS (see "Maths library"). The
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
cat .parity-summary.txt                                      # the summary of the last run
```

The parity test writes its summary, with the R provenance, to `.parity-summary.txt` at the
repository root (git-ignored).

## Differences between Rust and R, and how they are handled

### Summation

R accumulates `sum()` and `mean()` of doubles in `long double` (80-bit on x86_64 Linux and
Windows, 128-bit on aarch64 Linux, 64-bit, so plain double, on macOS arm64), and `mean()` makes a
second pass to correct the first (`real_mean`, R's `summary.c`). `parrotfish_core::rnum` computes both
with compensated (double-double) arithmetic, which gives the double nearest the exact result, as
R's extended accumulator does in almost every case.

Effect: identical to R on x86_64 for all 18 cases. With plain double reductions instead (R's own
two-pass mean, as R computes on macOS arm64), 64-100% of the scores per case were identical, the
others differed by at most 8.9e-16, and `ASP` by at most 1.4e-14 (measured 2026-11-24).

### Maths library

R's `exp`, `sin` and `pow` come from the C library: glibc 2.39 in the reference image (Ubuntu
24.04, x86_64). Rust's `f64::exp`, `f64::sin` and `f64::powf` call the platform's C library on
native targets (glibc on Linux, Apple's libm on macOS) and a Rust port of musl's libm on wasm32.
Two libraries can round a result differently in the last bit. In the VBGF, that difference grows
where `1 - exp(...)` cancels (ages near `t0`), and through `^ (1/D)`.

Effect, measured 2026-11-24 on the 26 VBGF cases (21221 lengths), all within `CLOSE`:

| Rust on | Lengths bit-identical to R | Largest difference |
| --- | --- | --- |
| x86_64 Linux, glibc 2.39 (as CI) | 21221/21221 | none |
| aarch64 macOS | 21188/21221 | Relative 7.1e-15 (45 ulp), at lengths near 0 where `1 - exp(...)` cancels; at most 0.17% of `CLOSE`'s margin |
| wasm32 (musl's libm) | not measured | |

`M_empirical` (`exp`, `log`, `log10`, `pow`) rounds its estimates to 3 decimals, which hides
such last-bit differences unless one falls on a rounding boundary: its 464 estimates are
bit-identical to R on x86_64 Linux and on aarch64 macOS (measured 2026-12-09).

### Warnings

R's `warning()`s are recorded by the reference script (`warnings.txt`) and shown in the parity
summary; Rust has no warnings. Two cases warn, both "NaNs produced": `VBGF` with infinite ages
(`sin(Inf)`), and `M_empirical` with a negative temperature (`log10(-2)`,
`mempirical_negative_temp`). `length_at_age` and `m_empirical` return the same NaN without a
warning.

### Input validation

TropFishR does not check its input. `LfqData::new` rejects data R would accept but compute
nonsense from:

| Input | R | Rust |
| --- | --- | --- |
| No length classes or no samples; shapes that disagree | Not checked | `EmptyData`, `ShapeMismatch` |
| Mid-lengths not finite or not strictly increasing | Not checked; `lfqFitCurves` derives its length bins from them | `InvalidMidLength` |
| Negative or infinite counts | Not checked; scored like any other count | `InvalidCount` |
| `MA` negative or not an integer | Passes the `MA %% 2 == 0` check | Not representable (`usize`) |
| `K` or `Linf` left out of `VBGF`'s `param` | Stops ("Please provide a K parameter", "You have to provide either Linf or Winf.") | Not representable: `VbgfParams::new` takes both |
| An unknown name in `M_empirical`'s `method` (a typo such as `"Then_max"`) | Adds an NA row, silently | Not representable: `EmpiricalMethod` lists the 12 methods, and `from_r_name` returns `None` for any other name |
| `M_empirical`'s inputs other than `Bl` as vectors | Recycled, or an error when the matrix is filled ("number of items to replace ...") | Not representable: one `f64` each |
| `M_empirical`'s `schooling` as NA | Stops (`if (NA)`) | Not representable: `bool` |

No reference case covers these, since R has no defined result for them, or Rust cannot express
them. `length_at_age` does not check the values of the parameters (a negative `K`, `D = 0`):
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

`VBGF` checks the ages before `Linf`, and so does `length_at_age`. `M_empirical` checks the
methods in a fixed order (Reproduced behaviour 6), and so does `m_empirical`.

## Notes for Phase 2

Read from the pinned R source; each is a point where the project brief and TropFishR differ, and
TropFishR is followed.

- **The score** (`R/lfqFitCurves.R`): `Rn = fESP = 10^(ESP / ASP) / 10`, not `ESP / ASP` (that is
  `fASP`). `ESP` counts each positive peak at most once per cohort (`flagging.out = TRUE`).
- **The optimisers** (`ELEFAN_GA` with the GA package, `ELEFAN_SA` with GenSA) use R's random
  numbers, so their results cannot match R's draw for draw. The deterministic part, the score of
  given parameters (`lfqFitCurves`), can be compared at `CLOSE`; how to accept the optimiser
  itself is to be decided in Phase 2.
- **VBGF per cohort**: `lfqFitCurves` calls `VBGF` once per cohort with the sampling times in
  its range (`t.ct`). Pass `length_at_age` exactly that vector: a single time takes C's `exp`
  and `sin` (VBGF, reproduced behaviour 7).

## Development

- Rust 1.97.1, pinned in `rust-toolchain.toml` (minimal profile) with `rustfmt`, `clippy` and
  the `wasm32-unknown-unknown` target; `rustup toolchain install` installs them.
- `parrotfish-core` has `#![forbid(unsafe_code)]` and compiles to wasm32. The binding crates may
  contain the unsafe code the PyO3 and wasm-bindgen macros generate, and no ELEFAN arithmetic.
- Before committing: `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D
  warnings`, `cargo test --workspace`. CI runs the same checks (see below).
- Python wheel: `cd crates/parrotfish-py && uvx maturin build --release` (abi3, Python 3.10 and
  later). PyO3's `extension-module` feature is enabled by maturin only. `parrotfish-py` has no
  Rust test harness (`test = false`), since one would link libpython; clippy still checks it,
  and its Python tests come with the Python API (#15).
- WebAssembly: `wasm-pack build crates/parrotfish-wasm --target web` (writes `crates/parrotfish-wasm/pkg`,
  git-ignored).
- Licence: GPL-3.0-only, as TropFishR (`GPL-3`); the port is a derivative work.

### Continuous integration

`.github/workflows/ci.yml` is one job on `ubuntu-24.04` (#6). The repository is private, so
Actions minutes are billed: Linux runners are the cheapest, and each job's time is rounded up to
whole minutes, so one job with sequential steps costs least. Later checks (Python tests, the web
app) are added as steps of this job, not as new jobs.

| Step | Command |
| --- | --- |
| Toolchain | `rustup toolchain install --no-self-update` (from `rust-toolchain.toml`) |
| Cache | `Swatinem/rust-cache`, saved only from `main`; pull requests restore `main`'s cache |
| Format | `cargo fmt --all --check` |
| Clippy | `cargo clippy --workspace --all-targets --locked -- -D warnings` |
| Tests | `cargo test --workspace --locked`, unit and R parity; the parity summary goes to the run's summary page |
| WebAssembly | `cargo check -p parrotfish-core --target wasm32-unknown-unknown --locked` |

| When | Runs? |
| --- | --- |
| Pull request opened, pushed to, reopened, or marked ready for review | Yes |
| Draft pull request | No (the job is skipped) |
| Push to `main` | Yes (and saves the cache) |
| Push to another branch | No: its pull request covers it |
| Only `*.md`, `.claude/` or `LICENSE` changed | No (`paths-ignore`; for a pull request, judged on its whole diff) |
| A newer push to the same pull request or branch | Cancels the older run (`concurrency`) |
| By hand | `workflow_dispatch` |

R and Docker never run in CI: the parity tests read the committed outputs in `reference/output/`.
Actions are pinned to commit SHAs. If the check is ever made required by branch protection,
docs-only pull requests would wait for it forever, because `paths-ignore` skips them.

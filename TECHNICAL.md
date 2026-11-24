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
| `lfqRestructure` | `parrotfish_core::elefan::lfq_restructure` | Ported | 18/18 reference cases; every score bit-identical to R on x86_64 |
| `date2yeardec` (for `Date`) | `parrotfish_core::date_to_year_decimal` | Ported | Unit tests only; reference cases come with `lfqFitCurves` |
| `lfq` object | `parrotfish_core::LfqData` | Ported (`midLengths`, `dates`, `catch`) | Read from each case's `input.csv` |
| `lfqCreate` | none | Not ported: input is a ready catch matrix in the wide CSV layout | |
| `VBGF`, `lfqFitCurves` | none | Phase 2 | |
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
    src/rnum.rs               R's sum() and mean()
    src/error.rs              Error, the crate's error type
    src/elefan/               ELEFAN
      restructure.rs          lfq_restructure (lfqRestructure.R)
    tests/parity.rs           R parity tests over reference/cases.csv
    examples/                 restructure_mock.rs: the README example
  parrotfish-py/              PyO3 bindings, built with maturin (package parrotfish, module parrotfish._core)
  parrotfish-wasm/            wasm-bindgen bindings, built with wasm-pack
.github/workflows/ci.yml      CI: one Linux job (see "Continuous integration")
reference/                    R reference setup and committed outputs (reference/README.md)
  TROPFISHR_COMMIT            the pinned TropFishR commit
  TropFishR/                  the R source at that commit (git-ignored; fetch_tropfishr.sh)
.claude/skills/               port-from-r, update-technical-docs, ticket
```

Each family of TropFishR methods gets a module of `parrotfish-core` (`elefan` now; mortality,
selectivity and the rest later). What they share stays at the root: `LfqData`, the CSV layout,
`rnum` and `Error`.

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

## Parity testing

### Reference outputs

`reference/run_r_reference.sh` runs the pinned TropFishR in Docker on the cases of
`reference/cases.csv` and writes the outputs to `reference/output/`, which are committed
(`reference/README.md`). `crates/parrotfish-core/tests/parity.rs` reads each case's `input.csv`,
runs the port and compares. It also checks that the outputs come from the pinned commit and that
every output folder has a case.

### Tolerance tiers

| Tier | Applies to | Pass condition |
| --- | --- | --- |
| `EXACT` | `peaks_mat`; which scores are positive, negative and zero; whether R stops, and why | identical |
| `CLOSE` | `rcounts`, `ASP` | `abs(rust - r) <= 1e-12 * abs(r) + 1e-12` |

These tiers are the acceptance criteria. A case may move to a looser tier only with an entry under
"Differences between Rust and R" explaining why.

`CLOSE` is not `EXACT` because R's own results differ between platforms in the last bits (see
"Summation"), and the later phases call `exp` and `sin`, whose last bit depends on the maths
library. Its margin is wide on both sides: platform noise is about 1e-15, while a real change of
the algorithm shows up at 1e-2 or more. Moving step F's sums after the clearing of the -1 scores
(reproduced behaviour 4) fails 15 of the 18 cases.

At present every `rcounts` value and `ASP` is bit-identical to R; the summary reports the count
of identical values per case. A fall in that count is worth a look even while `CLOSE` passes.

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

### Input validation

TropFishR does not check its input. `LfqData::new` rejects data R would accept but compute
nonsense from:

| Input | R | Rust |
| --- | --- | --- |
| No length classes or no samples; shapes that disagree | Not checked | `EmptyData`, `ShapeMismatch` |
| Mid-lengths not finite or not strictly increasing | Not checked; `lfqFitCurves` derives its length bins from them | `InvalidMidLength` |
| Negative or infinite counts | Not checked; scored like any other count | `InvalidCount` |
| `MA` negative or not an integer | Passes the `MA %% 2 == 0` check | Not representable (`usize`) |

No reference case covers these, since R has no defined result for them.

### Errors

`lfq_restructure` fails where `lfqRestructure` stops, with reworded messages:

| R `stop()` | Rust |
| --- | --- |
| "MA must be an odd integer" (even `MA`, including 0) | `InvalidMovingAverage` |
| "Sample i (Date: d) contains only zeros! ..." | `EmptySample` (sample counted from 1 in the message) |

## Notes for Phase 2

Read from the pinned R source; each is a point where the project brief and TropFishR differ, and
TropFishR is followed.

- **Seasonal VBGF** (`R/VBGF.R`): Somers (1988) with the `t0` term,
  `L(t) = Linf * (1 - exp(-(K * (t - t0) + S(t) - S(t0))))` with
  `S(t) = (C K / 2 pi) sin(2 pi (t - ts))`. The brief's equation leaves out `S(t0)`. ELEFAN
  anchors the curves with `t_anchor` (the time of year a cohort has length 0) rather than `t0`.
- **The score** (`R/lfqFitCurves.R`): `Rn = fESP = 10^(ESP / ASP) / 10`, not `ESP / ASP` (that is
  `fASP`). `ESP` counts each positive peak at most once per cohort (`flagging.out = TRUE`).
- **The optimisers** (`ELEFAN_GA` with the GA package, `ELEFAN_SA` with GenSA) use R's random
  numbers, so their results cannot match R's draw for draw. The deterministic part, the score of
  given parameters (`lfqFitCurves`), can be compared at `CLOSE`; how to accept the optimiser
  itself is to be decided in Phase 2.
- **Maths library**: R's `exp` and `sin` come from the platform's C library (glibc in the
  reference image); Rust's come from the platform's on native targets and from a Rust port of
  musl's libm on wasm32. The last bits can differ.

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

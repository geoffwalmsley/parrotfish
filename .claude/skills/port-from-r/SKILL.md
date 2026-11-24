---
name: port-from-r
description: Use when porting a TropFishR (R) function to Rust in parrotfish, or changing the Rust counterpart of one (lfqRestructure, lfqFitCurves, VBGF, ELEFAN_GA, ELEFAN_SA, ...). Covers reading the pinned R source, cataloguing R's quirks, adding R reference cases before porting, mirroring R's arithmetic, unit and parity tests, and recording differences in TECHNICAL.md.
---

# Porting a TropFishR function to Rust

The goal is the same numbers as R: bit-identical where possible, within the `CLOSE` tier
everywhere, with every difference explained. A port that "does what the paper says" but not
what TropFishR computes is wrong.

## 1. Read the R, not your memory

1. Run `reference/fetch_tropfishr.sh` (once; it checks out the pinned commit) and read
   `reference/TropFishR/R/<function>.R` in full.
2. Read every function it calls: `grep -n "<name> *<-" reference/TropFishR/R/*.R`. TropFishR
   helpers are small and often carry the subtle parts (`date2yeardec`, `VBGF`).
3. Read its tests (`reference/TropFishR/tests/testthat/`) and its examples (the `#'
   @examples` block): they name the data sets and arguments the reference cases must cover.
4. Read its history: `git -C reference/TropFishR log -p -- R/<function>.R`. Recent fixes tell
   you which behaviour is intended (e.g. `7ef59e4` fixed `addl.sqrt`).
5. Use papers (Gayanilo 1997, Pauly and David 1981, Somers 1988), the vignettes and the project
   brief only to understand intent, never as the specification. Where they disagree with the
   code, follow the code and note the disagreement for `TECHNICAL.md`.

## 2. Catalogue the quirks before writing code

Write down, line by line, every R behaviour a direct Rust translation would get wrong. Check at
least:

- **Indexing**: 1-based; `seq(x)` of a length-1 vector is `1:x`; `1:0` is `c(1, 0)`;
  `x[-which(...)]` with an empty `which` drops everything; `x[length(x) - 1]` of a length-1
  vector is `numeric(0)`; `col()` and `row()` are 1-based.
- **Missing and special values**: `which()` drops `NA`; `is.na(NaN)` is `TRUE`; `x == Inf`
  misses `-Inf`; `if (NA)` stops; `max()` of nothing is `-Inf` with a warning; `0/0` is `NaN`.
- **Sign and rounding**: `sign(-0)` is 0 (`f64::signum(-0.0)` is -1); R's `round()` takes
  halves to even (`round(2.5)` is 2), Rust's `f64::round` away from zero; `%%` is floored
  (Rust's `%` truncates); `seq(a, b, by)` computes `a + i * by`, not a running sum.
- **Reductions**: `sum()` and `mean()` accumulate in long double, `mean()` in two passes: use
  `rnum::sum` and `rnum::mean`. For any other reduction (`cumsum`, `prod`, `colSums`,
  `rowSums`, `var`), look up how R accumulates (R's `src/main/summary.c`, `cum.c`, `array.c`)
  before choosing, and add a helper to `rnum` if it needs one.
- **Order of evaluation**: vectorised R computes a whole vector before the next line changes it
  (`SPV` and `SNV` are taken before the -1s are cleared). Keep R's operand order too: `a / b /
  c` is not `a / (b * c)` in floating point.
- **Library semantics**: `findInterval` (left-closed, `rightmost.closed`), `rle`, `tabulate`,
  `which.max` (first maximum), `ifelse`, `order` (stable), recycling.
- **Errors**: every `stop()` becomes a `parrotfish_core::Error` variant, tested against R's message in a
  reference case. `warning()`s are recorded by the R script (`warnings.txt`).
- **Randomness**: anything that draws random numbers (GA, SA, resampling) cannot match R draw
  for draw. Separate the deterministic core (compare it at `CLOSE`) from the random search, and
  agree with the user how to accept the search before porting it.

Each quirk you keep gets a comment in the Rust, a unit test, and a line in `TECHNICAL.md`, "R
behaviour reproduced on purpose".

## 3. Add R reference cases first

1. Add rows to the function's `reference/cases/<family>.csv`: the defaults, every documented
   example and test call, and one case per quirk. When no TropFishR data set reaches a quirk,
   add a small CSV to `reference/input/`, small enough to work by hand.
2. A new function needs its own cases file `reference/cases/<family>.csv` (its arguments as
   columns), a runner in `RUNNERS` of `reference/r/run_reference.R` and a comparison in
   `FAMILIES` of `crates/parrotfish-core/tests/parity.rs`: write every output at `%.17g`, and the
   inputs R actually used, so Rust reads the same numbers.
3. Run `./reference/run_r_reference.sh <cases>` and commit the outputs. Never edit them by hand.

## 4. Port

- One Rust function per R function, in the `parrotfish-core` module of its method family
  (`elefan`, ...; a new family gets a new module). The doc comment names the R function and
  file; comments keep R's variable names and quote the R line for each non-obvious step.
- Follow R's structure and operation order before tidying anything. Clarity refactors come
  after parity, and must keep it bit-for-bit.
- Depart from R only to reject input R has no defined result for, with a `parrotfish_core::Error` variant.

## 5. Test

- **Unit tests** in the module: a hand-worked example with exact fractions (as
  `elefan/restructure.rs` does for the mock data), one test per kept quirk, each R `stop()`.
- **Parity**: `cargo test --workspace`, then `cat .parity-summary.txt`. Every new case passes
  its tier. Note the "identical" counts: a port that is right but not bit-identical usually has
  a reduction or operand order that differs from R.
- **Check the test can fail**: break the port on purpose once (reverse a quirk) and confirm the
  parity test catches it, then restore it.
- `cargo fmt --all --check` and `cargo clippy --workspace --all-targets -- -D warnings`.

## 6. Record

Update `TECHNICAL.md` with the `update-technical-docs` skill: Status, the function's section
(R-to-Rust names, quirks kept), "Differences between Rust and R", and the parity results. Report
the parity summary in your answer or pull request.

# parrotfish

Rust port of the length-based stock assessment methods of the R package TropFishR, starting with
ELEFAN, with Python (PyO3) and WebAssembly bindings and a client-side web app. See `README.md` for setup and `TECHNICAL.md`
for the architecture, the parity testing and every difference between the Rust and R results.

## The R source is the specification

- The port follows TropFishR at the commit in `reference/TROPFISHR_COMMIT` (the GitHub
  development version, not CRAN). `reference/fetch_tropfishr.sh` puts that source in
  `reference/TropFishR/` (git-ignored). Read it; never edit it.
- **Use the `port-from-r` skill** for any work that ports an R function or changes the Rust
  counterpart of one. Read the R function, and every helper it calls, before writing or changing
  Rust. Never port from memory, papers, the TropFishR docs, CRAN's older release, other ELEFAN
  implementations or the project brief. Where they disagree with the pinned R code (the brief's
  VBGF and Rn do), the R code wins and `TECHNICAL.md` records the difference.
- Reproduce R's behaviour, quirks included, in R's order of operations. `TECHNICAL.md`, "R
  behaviour reproduced on purpose", lists the quirks kept so far; don't "fix" one in Rust. Depart
  from R only to reject input R has no defined result for (a `parrotfish_core::Error` variant), and record
  every departure under "Differences between Rust and R".
- R's `sum()` and `mean()` accumulate in long double: use `rnum::sum` and `rnum::mean`, not
  `.iter().sum()`, wherever R calls them. R's `sign(-0)` is 0: compare with `0.0`, never use
  `f64::signum` for an R `sign()`.
- Moving `TROPFISHR_COMMIT` is a change of its own: diff the R source between the two commits,
  rerun every reference case, and record what changed.

## Reference outputs and parity tests

- `reference/run_r_reference.sh` runs the pinned TropFishR in Docker on `reference/cases/` (a
  cases file per function) and writes `reference/output/`, which is committed
  (`reference/README.md`). Add the R reference cases for a function **before** porting it.
- Never edit reference outputs by hand, and never regenerate them to make a failing test pass. A
  Rust/R difference is fixed in Rust, or recorded in `TECHNICAL.md` with the user's agreement.
- The tolerance tiers (`TECHNICAL.md`, "Tolerance tiers") are the acceptance criteria. Moving a
  case to a looser tier needs a "Differences" entry saying why.
- Run `cargo test --workspace` once, then read the parity summary from `.parity-summary.txt`
  (git-ignored) instead of re-running. Check its timestamp is from your run. Report the summary,
  before and after, for every change that touches ported code. Every value is currently
  bit-identical to R on x86_64 Linux (as CI), but one yield of `predictmod_tb_grid`, one
  value of `predictmod_tb_fm` and seven yields of `predictmod_boot` (`TECHNICAL.md`, "Summation";
  #138); on macOS, 33 VBGF lengths differ in the last bits
  (`TECHNICAL.md`, "Maths library"). Say so if a change lowers an "identical" count, even within
  `CLOSE`.

## Working rules

- The workspace has three crates: `parrotfish-core` (all the arithmetic; pure Rust,
  `#![forbid(unsafe_code)]`, must compile to wasm32), `parrotfish-py` and `parrotfish-wasm` (thin
  bindings: conversions only, never arithmetic). In `parrotfish-core`, each family of TropFishR
  methods gets its own module (`elefan` now); what they share (`LfqData`, `wide`, `rnum`,
  `Error`) stays at the crate root. Run Python through `uv`/`uvx`
  (`uvx maturin build`); never install packages globally.
- Before saying work is done: `cargo fmt --all --check`, `cargo clippy --workspace --all-targets
  -- -D warnings` and `cargo test --workspace` pass. Report failures with their output.
- CI (`.github/workflows/ci.yml`) runs on GitHub's standard runners, which are free now that
  the repository is public. Add a job, a matrix or a macOS or Windows runner where it checks
  something the Linux job cannot, and keep CI fast; never use larger runners, which are billed.
  Publishing and expensive builds belong in the release workflow, on tags only. Don't re-run CI
  without a reason. Draft pull requests start no run: mark one ready when it needs CI.
- The repository is public and locked down (`TECHNICAL.md`, "Repository security"). Keep it
  so: workflows use `pull_request`, never `pull_request_target`; actions are pinned to commit
  SHAs and on the repository's allow-list; secrets live only in the `production` environment
  and are read only by the release workflow's deploy job. Never loosen a ruleset, an Actions
  setting or the environment's protection, and never approve a deployment or a fork's workflow
  run: those are the user's.
- Doc comments on ported items name the R function and file; comments keep R's variable names
  and Gayanilo's step letters, so the Rust reads side by side with the R.
- Changes go through pull requests from `<issue>-<slug>` branches; never commit to `main`.
  **Only the user merges pull requests**, always with a merge commit (never squash or rebase):
  never run `gh pr merge`, even when CI is green; say the pull request is ready instead. Every
  commit on a branch lands on `main`, so keep each one signed, with a meaningful message, and
  fold fixups away before the pull request is ready. If signing fails, stop and say so; never
  commit unsigned. Commit and push only for a ticket the user asked you to work on, or when asked.

## Tickets

All work is tracked as GitHub issues on the [parrotfish board](https://github.com/users/geoffwalmsley/projects/4).
**Always use the `ticket` skill** to add a ticket, pick what to work on, and move cards through
the workflow: Backlog → Ready → In progress → In review → Done.

- Don't start work that has no issue: file one first, unless the user asks for something quick
  and one-off.
- Branches are named `<issue>-<slug>`; pull requests say `Closes #N`, so the issue closes on merge.
- Every ticket has a **Parity coverage** section naming the R reference cases it adds or
  changes, and its pull request reports the parity summary before and after.

## The web app's design

`DESIGN.md` holds the web app's design rules and `docs/design/` its boards (#20). **Use the
`build-to-design` skill** for any web ticket that changes what users see: read the ticket's
Design section, `DESIGN.md` and the boards before building, and compare in light and dark
before the pull request.

## Keep TECHNICAL.md up to date

`TECHNICAL.md` must describe the code as it is. Update it in the same change whenever you port a
function, change a calculation, find or introduce a Rust/R difference, keep an R quirk, change
the data model, the reference cases or the tiers, or change the development workflow. Use the
`update-technical-docs` skill. If a change needs no update, say so explicitly.

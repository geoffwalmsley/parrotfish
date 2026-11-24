---
name: update-technical-docs
description: Update TECHNICAL.md so it matches the code. Use after porting a TropFishR function, changing a calculation, finding or resolving a Rust/R difference, keeping an R quirk, changing the data model, the reference cases, the tolerance tiers or the pinned TropFishR commit, and before handing work back or opening a pull request in parrotfish.
---

# Update TECHNICAL.md

`TECHNICAL.md` is the technical record of the port, and above all the record of every
difference between the Rust and R implementations. Every statement must be checked against the
code or a test run, never written from memory.

## 1. Find what changed

```sh
git status --short
git diff --stat main...HEAD      # on a branch
git diff main...HEAD -- crates reference Cargo.toml rust-toolchain.toml
```

List the changes that affect documented behaviour. Pure refactors that change no names,
behaviour or results need no update.

## 2. Get the current parity numbers

```sh
cargo test --workspace 2>&1 | tail -n 20
cat .parity-summary.txt
```

Check the summary's timestamp is from this run. Never copy numbers from an earlier run.

## 3. Update each affected section

| Change | Sections to update |
| --- | --- |
| Function ported | Status table; the function's own section (R-to-Rust names, steps with R line numbers, quirks kept); Repository layout |
| Calculation changed | The function's section; "Differences between Rust and R" if results move |
| New Rust/R difference, or one resolved | "Differences between Rust and R" (entry format below) |
| R quirk kept | The function's "R behaviour reproduced on purpose" list |
| Input rejected that R accepts | "Input validation" |
| New R `stop()` mirrored | "Errors" |
| Reference cases added or changed | Status (case counts), and `reference/README.md` if the layout changed |
| Tolerance tiers | "Tolerance tiers" (and say why: tiers are acceptance criteria) |
| Pinned TropFishR commit moved | Status, every function section whose R changed, `reference/README.md` |
| Toolchain, crates, bindings, workflow | Development, Repository layout |
| A "Notes for Phase N" item is done | Move it into the function's section, or delete it |

### Entry format for differences

Each difference states, in this order:

1. **The R behaviour**, with the R function and file at the pinned commit.
2. **What Rust does**, and where (module and function).
3. **The effect on results**: identical, within which tier, or how outputs differ, with
   measured numbers (e.g. "64-100% of scores identical, the rest within 8.9e-16").

## 4. Check the document

- Every module, function, type and file named exists:
  `grep -oE '`[A-Za-z_][A-Za-z0-9_:./-]*`' TECHNICAL.md | sort -u`, then look each up with
  `grep -rn` in `crates/` and `reference/`.
- R line numbers still point at the right lines of `reference/TropFishR/R/<file>.R`.
- The Status table, the parity counts and the case list agree with each other and with the run
  from step 2.
- Nothing describes behaviour the code no longer has.
- Keep the style: short sentences, tables for comparisons, no marketing language.

## 5. Report

Say which sections of `TECHNICAL.md` changed, or that none needed to and why.

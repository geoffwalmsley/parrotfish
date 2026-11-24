---
name: ticket
description: Use when adding, planning or breaking down work into tickets, when picking the next thing to work on, and when starting, opening a PR for, or finishing a ticket in parrotfish. Tickets are GitHub issues on the parrotfish board (GitHub Project #4). Covers the issue template (with Parity coverage), board fields, epics, labels and moving cards through the workflow.
---

# Tickets on the parrotfish board

All planned work lives on the **[parrotfish board](https://github.com/users/geoffwalmsley/projects/4)**, a GitHub Project (user project #4, owner `geoffwalmsley`). Each card is an issue in `geoffwalmsley/parrotfish`. Don't keep tickets as files in the repository.

`gh` needs the `project` scope (`gh auth status` lists it). If it is missing, ask the user to run `gh auth refresh -h github.com -s project` in their own terminal, since it needs a browser login.

## Board reference

```
Project node ID: PVT_kwHOAFbo984Bs-cV
Status   field PVTSSF_lAHOAFbo984Bs-cVzhrKB04  Backlog f75ad846 | Ready 61e4505c | In progress 47fc9ee4 | In review df73e18b | Done 98236657
Priority field PVTSSF_lAHOAFbo984Bs-cVzhrKB9w  P0 79628723 | P1 0a877460 | P2 da944a9c
Size     field PVTSSF_lAHOAFbo984Bs-cVzhrKB90  XS 6c6483d2 | S f784b110 | M 7515a9f1 | L 817d0097 | XL db339eb2
```

If an edit fails with an unknown ID, re-read the fields: `gh project field-list 4 --owner geoffwalmsley --format json`.

- **Status:** Backlog (blocked, or not wanted yet) → Ready (can start now) → In progress → In review (pull request open) → Done.
- **Priority:** P0 (the critical path: ELEFAN fitting that matches R, and the infrastructure it needs), P1 (in the planned scope: the APIs, the web app, mortality), P2 (later, or nice to have).
- **Size:** XS (< 1 hour), S (half a day), M (1–2 days), L (3–5 days), XL (too big: split it; only epics are XL).

**The board adds every new repository issue by itself.** `gh project item-add` then fails with "Content already exists in this project", so look the item up with `item-list` (step 5 below), set Status, Priority and Size explicitly, and verify they stuck. A pull request with `Closes #N` closes the issue when it merges; check afterwards that the card reached Done, and move it if not.

**Epics** (label `epic`). Make every ticket a sub-issue of the right one:

| # | Epic | Covers |
|---|------|--------|
| #1 | Project infrastructure and releases | CI, the ticket workflow, release builds |
| #2 | ELEFAN growth fitting (Phase 2) | VBGF, the score (`lfqFitCurves`), `ELEFAN`, `ELEFAN_GA`, `ELEFAN_SA`, performance |
| #3 | Python and WebAssembly APIs (Phase 3) | `parrotfish-py`, `parrotfish-wasm` |
| #4 | Web app (Phase 4) | design, scaffold, screens, hosting |
| #5 | More of TropFishR beyond ELEFAN | `lfqCreate`, `lfqModify`, mortality, bootstrap; later selectivity, VPA, yield per recruit |

**Labels:** `enhancement` (a ported function or new feature), `bug`, `documentation`, `question`, `epic`, `parity` (adds or changes R reference cases), `decision` (needs the user: bring the options and a recommendation, record the decision in the issue and in `TECHNICAL.md`, then close it), `infra`, `python`, `wasm`, `web`, `performance`.

## Adding a ticket

1. **Check for duplicates first:** `gh issue list --repo geoffwalmsley/parrotfish --state all --search "<keywords>"`.
2. **Read the code**: the Rust (`crates/...`) and the R it ports (`reference/TropFishR/R/<file>.R` at the pinned commit; run `reference/fetch_tropfishr.sh` first), so the paths, functions, arguments and defaults in the ticket are real. Read `TECHNICAL.md` and `CLAUDE.md`. Don't reopen decisions the user has already made.
3. **Plan the parity coverage.** Every ticket gets a **Parity coverage** section: the R reference cases it adds (names such as `vbgf_*`, the data sets and arguments) and the tier of each output (`EXACT`, `CLOSE`), or "No change: everything that passes now still passes".
4. **Write the body** with the template below, to a temporary file.
5. **Create it, find its board item and set the fields**, one ticket at a time, recording each issue number before the next (a retried batch creates duplicates):
   ```bash
   R=geoffwalmsley/parrotfish; P=PVT_kwHOAFbo984Bs-cV
   url=$(gh issue create --repo $R --title "<Title>" --body-file "$TMPDIR/body.md" --label enhancement,parity)
   # The board auto-adds the issue, so item-add usually fails; look the item up, retrying until it appears.
   item=$(gh project item-add 4 --owner geoffwalmsley --url "$url" --format json --jq .id 2>/dev/null)
   for i in 1 2 3 4 5; do [ -n "$item" ] && break; sleep 3
     item=$(gh project item-list 4 --owner geoffwalmsley --format json --limit 300 --jq ".items[] | select(.content.url==\"$url\") | .id"); done
   gh project item-edit --id "$item" --project-id $P --field-id PVTSSF_lAHOAFbo984Bs-cVzhrKB04 --single-select-option-id <status-option>
   gh project item-edit --id "$item" --project-id $P --field-id PVTSSF_lAHOAFbo984Bs-cVzhrKB9w --single-select-option-id <priority-option>
   gh project item-edit --id "$item" --project-id $P --field-id PVTSSF_lAHOAFbo984Bs-cVzhrKB90 --single-select-option-id <size-option>
   ```
6. **Make it a sub-issue of its epic** (this takes the issue's database `id`, not its number):
   ```bash
   gh api -X POST repos/geoffwalmsley/parrotfish/issues/<epic>/sub_issues -F sub_issue_id=$(gh api repos/geoffwalmsley/parrotfish/issues/<N> --jq .id)
   ```
7. **Verify:** `gh project item-list 4 --owner geoffwalmsley --format json --limit 300 --jq '.items[] | "#\(.content.number) \(.status) \(.priority) \(.size)"'`. Fix any card whose fields are `null`.
8. **Report the issue links** to the user, with the Status, Priority and Size you set.

### Issue template

```markdown
## Context
Why this exists and where it fits, in 2–5 sentences. Name the R it ports (`R/<file>.R`, the function,
at the pinned commit). Link related issues; state dependencies as "Depends on #N".

## Scope
Concrete bullets: the Rust module (`parrotfish_core::<family>`), the R arguments and their defaults,
the outputs. Non-obvious design decisions and their reasons.

## Out of scope            (optional)

## Implementation notes    (optional: R quirks to reproduce, floating-point and tie risks,
                            maths-library differences, edge cases)

## Open questions for the user   (optional)

## Parity coverage
The reference cases to add (names, data sets, arguments), the tier of each output, and how R
produces them; or "No change: everything that passes now still passes".

## Design                  (web tickets that change what users see: the boards and DESIGN.md
                            sections from #20)

## Acceptance criteria
- [ ] Observable, testable outcomes (the named cases pass at their tiers)
- [ ] Unit tests: hand-worked examples, each R quirk kept, each R `stop()`
- [ ] `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings` and `cargo test --workspace` pass
- [ ] `TECHNICAL.md` updated (`update-technical-docs` skill)
```

**Sizing:** one ticket is one reviewable pull request (S–L); split anything bigger. Say what and why, and enough of how to remove ambiguity, but don't write the implementation. Call out risk explicitly: random numbers, ties, maths-library differences, anything that needs a user decision or new R reference cases. Put open questions in the issue and bring them to the user instead of guessing.

## Working a ticket

1. **Pick:** the highest-priority **Ready** card, or the one the user names. Check its "Depends on" issues are Done. If a Backlog card's blockers are cleared, move it to Ready.
   ```bash
   gh project item-list 4 --owner geoffwalmsley --format json --limit 300 \
     --jq '.items[] | select(.status=="Ready") | "#\(.content.number) \(.priority) \(.size) \(.title)"'
   ```
2. **Start:** move the card to **In progress**. Branch from an up-to-date `main`, named `<issue>-<slug>` and not tracking `main`: `git fetch -q && git switch -c 8-vbgf --no-track origin/main`. Re-read the issue, since comments may have changed the scope. If it has no Parity coverage section, add one (`gh issue edit <N> --body-file`).
3. **Build:** follow `CLAUDE.md`, and the `port-from-r` skill for anything ported from R. Save `.parity-summary.txt` from `main` first if the pull request needs a before and after. Run `cargo test --workspace` once and read the summary from the file. Extra work, or a Rust/R difference you can't resolve, becomes a new ticket rather than a bigger scope. Tick acceptance criteria in the issue body as you meet them.
4. **Docs:** update `TECHNICAL.md` in the same branch with the `update-technical-docs` skill.
5. **Pull request:** commits are signed (if signing fails, stop and say so; never commit unsigned). Push and open the pull request against `main` with **`Closes #N`** in the body, the parity summary (before and after) and the Documentation note. Open it as a **draft** while it may still change: CI minutes are paid, and drafts start no run. Mark it ready for review when it is done, and move the card to **In review**. Link the pull request in T3 (`link_pull_request`).
6. **CI:** take the pull request to green CI. Every commit on the branch lands on `main` (merge commits), so keep each one signed and meaningful, and fold fixups away (force-push the branch, never `main`) before marking it ready.
7. **Done:** **only the user merges, always with a merge commit. Never run `gh pr merge`.** Once CI is green, say the pull request is ready. After the user merges, check the issue closed and the card is in Done; move any Backlog cards it unblocked to Ready; comment anything left over, and file follow-ups as new tickets.

Report honestly: an acceptance criterion that wasn't verified stays unticked, with the reason in the issue.

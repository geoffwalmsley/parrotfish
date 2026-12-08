#!/usr/bin/env bash
# Simulate the individual length measurements of the lfqCreate reference cases in R, with fixed
# seeds, and write them to reference/input/ (reference/r/simulate_measurements.R). Uses the R
# reference image of run_r_reference.sh.
#
#   ./reference/simulate_measurements.sh
#
# The files are committed: rerun this only to add or change a data set, then rerun the
# lfqcreate cases with run_r_reference.sh.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
COMMIT="$(tr -d '[:space:]' < "$HERE/TROPFISHR_COMMIT")"
PLATFORM="${PLATFORM:-linux/amd64}"
# The tag names the image's build context (reference/r/: the Dockerfile and the R scripts), so
# checkouts with different R files (worktrees running reference cases at the same time) build and
# run different images instead of retagging one another's.
if command -v sha256sum >/dev/null; then SHA=(sha256sum); else SHA=(shasum -a 256); fi
CONTEXT="$(cd "$HERE/r" && find . -type f -print | LC_ALL=C sort \
  | while IFS= read -r f; do printf '%s\0' "$f"; cat "$f"; done | "${SHA[@]}" | cut -c1-12)"
IMAGE="parrotfish-r-ref:${COMMIT:0:7}-${PLATFORM#linux/}-${CONTEXT}"

docker build --platform "$PLATFORM" --build-arg TROPFISHR_COMMIT="$COMMIT" -t "$IMAGE" "$HERE/r"

docker run --rm --platform "$PLATFORM" \
  -v "$HERE/r:/reference/r:ro" \
  -v "$HERE/input:/reference/input" \
  --entrypoint Rscript \
  "$IMAGE" /reference/r/simulate_measurements.R

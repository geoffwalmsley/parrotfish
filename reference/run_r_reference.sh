#!/usr/bin/env bash
# Build the R reference image and run TropFishR on the reference cases.
#
#   ./reference/run_r_reference.sh                     build, then run every case in cases.csv
#   ./reference/run_r_reference.sh mock_ma3 alba_ma7   build, then run only the named cases
#
# Outputs go to reference/output/ and are committed: the Rust parity tests read them, so
# nobody needs R or Docker to run the tests. Only commit a re-run when the R outputs are
# meant to change (new cases, a new pinned TropFishR commit), never to make a test pass.
#
# Runs on linux/amd64 by default (emulated on Apple Silicon), where R's long double is the
# 80-bit x87 format. Set PLATFORM=linux/arm64 to run natively; R's sum() and mean() then
# accumulate in 128-bit long double and can differ in the last bit (TECHNICAL.md, "Summation").
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
COMMIT="$(tr -d '[:space:]' < "$HERE/TROPFISHR_COMMIT")"
PLATFORM="${PLATFORM:-linux/amd64}"
IMAGE="parrotfish-r-ref:${COMMIT:0:7}-${PLATFORM#linux/}"

docker build --platform "$PLATFORM" --build-arg TROPFISHR_COMMIT="$COMMIT" -t "$IMAGE" "$HERE/r"

mkdir -p "$HERE/output"
docker run --rm --platform "$PLATFORM" \
  -v "$HERE/cases.csv:/reference/cases.csv:ro" \
  -v "$HERE/input:/reference/input:ro" \
  -v "$HERE/output:/reference/output" \
  "$IMAGE" "$@"

#!/usr/bin/env bash
# Time TropFishR on the calls the Rust benchmarks time (bench/bench.R; TECHNICAL.md,
# "Performance"), in the R reference image, which it builds as run_r_reference.sh does.
#
#   ./reference/bench_r.sh                         linux/amd64 (emulated on Apple Silicon)
#   PLATFORM=linux/arm64 ./reference/bench_r.sh    native on Apple Silicon
#
# BENCH_REPS_FAST and BENCH_REPS_SLOW set the repetitions (default 20 and 3), BENCH_ONLY a
# regular expression of the benchmarks to run (default all). bench/ is outside
# the image's build context (r/), so the benchmark script never changes the image tag.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
COMMIT="$(tr -d '[:space:]' < "$HERE/TROPFISHR_COMMIT")"
PLATFORM="${PLATFORM:-linux/amd64}"
if command -v sha256sum >/dev/null; then SHA=(sha256sum); else SHA=(shasum -a 256); fi
CONTEXT="$(cd "$HERE/r" && find . -type f -print | LC_ALL=C sort \
  | while IFS= read -r f; do printf '%s\0' "$f"; cat "$f"; done | "${SHA[@]}" | cut -c1-12)"
IMAGE="parrotfish-r-ref:${COMMIT:0:7}-${PLATFORM#linux/}-${CONTEXT}"

docker build --platform "$PLATFORM" --build-arg TROPFISHR_COMMIT="$COMMIT" -t "$IMAGE" "$HERE/r"

docker run --rm --platform "$PLATFORM" \
  -e BENCH_REPS_FAST="${BENCH_REPS_FAST:-20}" -e BENCH_REPS_SLOW="${BENCH_REPS_SLOW:-3}" \
  -e BENCH_ONLY="${BENCH_ONLY:-}" \
  -v "$HERE/output:/reference/output:ro" \
  -v "$HERE/bench:/reference/bench:ro" \
  --entrypoint Rscript "$IMAGE" /reference/bench/bench.R

#!/usr/bin/env bash
# Clone TropFishR at the pinned commit into reference/TropFishR (git-ignored), so its R
# source can be read while porting. It is the specification of the port: read it, never
# edit it. The R reference image (reference/r/Dockerfile) installs the same commit.
#
#   ./reference/fetch_tropfishr.sh          clone, or move an existing clone to the pinned commit
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
COMMIT="$(tr -d '[:space:]' < "$HERE/TROPFISHR_COMMIT")"
DEST="$HERE/TropFishR"
URL=https://github.com/tokami/TropFishR.git

if [[ ! -d "$DEST/.git" ]]; then
  git clone --quiet "$URL" "$DEST"
fi
git -C "$DEST" fetch --quiet origin
git -C "$DEST" -c advice.detachedHead=false checkout --quiet --detach "$COMMIT"
[[ "$(git -C "$DEST" rev-parse HEAD)" == "$COMMIT" ]] || { echo "checkout of $COMMIT failed" >&2; exit 1; }
echo "TropFishR at $(git -C "$DEST" log -1 --format='%h %cs %s') in $DEST"

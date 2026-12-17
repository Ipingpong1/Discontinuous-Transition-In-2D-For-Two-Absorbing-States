#!/usr/bin/env bash
# sync.sh CAMPAIGN...   (workstation)  Fetches out/ and status.tsv of the named campaigns and the job logs.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
C="$HERE/.."
mkdir -p "$HERE/logs"
rsync -a "$REMOTE:$ROOT/logs/" "$HERE/logs/"
for c in "$@"; do
    mkdir -p "$C/$c/out"
    rsync -a "$REMOTE:$ROOT/firstorder/$c/out/" "$C/$c/out/"
    rsync -a "$REMOTE:$ROOT/firstorder/$c/status.tsv" "$C/$c/" || true
done

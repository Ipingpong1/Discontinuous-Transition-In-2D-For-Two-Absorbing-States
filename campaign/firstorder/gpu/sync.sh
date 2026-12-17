#!/usr/bin/env bash
# sync.sh   (run on the workstation)  Fetches time series, reduced correlations and logs, not the
# checkpoints or snapshots, into gpu/out and gpu/logs.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
mkdir -p "$HERE/out" "$HERE/logs"
rsync -a --include='*.txt' --include='*.corr.npz' --include='*.log' --exclude='*' "$REMOTE:$RUNROOT/out/" "$HERE/out/"
rsync -a "$REMOTE:$RUNROOT/logs/" "$HERE/logs/"
echo "synced $(date '+%F %T'): $(ls "$HERE/out" | grep -c '\.txt$') time series, $(grep -l '^# done' "$HERE"/out/*.txt | wc -l) complete, $(ls "$HERE/out" | grep -c '\.npz$') reduced"

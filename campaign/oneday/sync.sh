#!/usr/bin/env bash
# sync.sh   (run on the workstation)  Fetches time series, block maps, reduced correlations and logs,
# not the checkpoints or snapshots, into oneday/out and oneday/logs.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
mkdir -p "$HERE/out" "$HERE/logs"
rsync -a --include='*.txt' --include='*.corr.npz' --include='*.blk.npz' --include='*.log' --exclude='*' -e 'ssh -o BatchMode=yes' "$REMOTE:$RUNROOT/out/" "$HERE/out/"
rsync -a -e 'ssh -o BatchMode=yes' "$REMOTE:$RUNROOT/logs/" "$HERE/logs/"
echo "synced $(date '+%F %T'): $(ls "$HERE/out" | grep -c '\.txt$') time series, $(grep -l '^# done' "$HERE"/out/*.txt 2>/dev/null | wc -l) complete, $(ls "$HERE/out" | grep -c 'blk\.npz$') block maps"

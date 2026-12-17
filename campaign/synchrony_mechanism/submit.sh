#!/usr/bin/env bash
# Explicit invocation; never submits recursively or from the watcher.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
DEPENDENCY=${1:?build job ID}; WORKERS=${2:-4}
mkdir -p "$RUNROOT/logs"
if [ ! -f "$RUNROOT/manifest.jsonl" ]; then
    cp "$CODE/campaign.jsonl" "$RUNROOT/manifest.jsonl"
else
    cmp "$CODE/campaign.jsonl" "$RUNROOT/manifest.jsonl"
fi
sbatch --parsable -A "$ACCOUNT" -p "$PARTITION" --gres="$GRES" --array="1-$WORKERS" \
  --dependency="afterok:$DEPENDENCY" -J sync_mechanism -o "$RUNROOT/logs/worker_%A_%a.log" \
  --export="ALL,CODE=$CODE" "$CODE/worker.sbatch"

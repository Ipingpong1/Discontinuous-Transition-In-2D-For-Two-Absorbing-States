#!/usr/bin/env bash
# submit.sh FAMILY [WORKERS [SLOTS [TIME]]]     (run on the cluster, in this folder)
#   FAMILY   pilot | r025_L4096 | r025_L8192 | r025_L16384 | xi_r
#   WORKERS  number of GPU jobs sharing the family (default 1)
#   SLOTS    simulations at a time on one GPU (default 1; 4 is useful at L = 4096)
#   TIME     time limit of each job (default 06:00:00)
# Extra sbatch options can be given in SBATCH_EXTRA, e.g. SBATCH_EXTRA="--qos=..." ./submit.sh pilot
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
FAMILY=${1:?family}; WORKERS=${2:-1}; SLOTS=${3:-1}; TIME=${4:-06:00:00}
grep -q "^$FAMILY	" "$HERE/manifest.tsv" || { echo "no family $FAMILY in manifest.tsv"; exit 1; }
mkdir -p "$RUNROOT/logs"
# shellcheck disable=SC2086
sbatch -A "$ACCOUNT" -p "$PARTITION" --gres="$GRES" -J "r025_$FAMILY" --array="1-$WORKERS" --time="$TIME" \
  --cpus-per-task=$(( SLOTS > 4 ? SLOTS : 4 )) -o "$RUNROOT/logs/%x_%A_%a.log" \
  --export="ALL,CODE=$HERE,FAMILY=$FAMILY,SLOTS=$SLOTS" ${SBATCH_EXTRA:-} "$HERE/gpu_worker.sbatch"

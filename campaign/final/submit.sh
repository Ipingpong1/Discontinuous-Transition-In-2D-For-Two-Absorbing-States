#!/usr/bin/env bash
# submit.sh FAMILY [WORKERS [SLOTS [TIME]]]     (run on the cluster, in this folder)
#   FAMILY   a family of manifest.tsv (make_manifest.py lists them by stage)
#   WORKERS  number of GPU jobs sharing the family (default 1)
#   SLOTS    simulations at a time on one GPU (default 1)
#   TIME     time limit of each job (default 04:30:00)
# Another partition and GPU type: PART=h200_public GPU=gpu:h200:1 ./submit.sh FAMILY ...
# Extra sbatch options can be given in SBATCH_EXTRA, e.g. SBATCH_EXTRA="--qos=..." ./submit.sh pilot
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
FAMILY=${1:?family}; WORKERS=${2:-1}; SLOTS=${3:-1}; TIME=${4:-04:30:00}
PARTITION=${PART:-$PARTITION}; GRES=${GPU:-$GRES}; ACCOUNT=${ACCT:-$ACCOUNT}   # e.g. ACCT=torch_pr_1342_courant PART=h200_courant GPU=gpu:h200:1 ./submit.sh FAMILY ...
grep -q "^$FAMILY	" "$HERE/manifest.tsv" || { echo "no family $FAMILY in manifest.tsv"; exit 1; }
mkdir -p "$RUNROOT/logs"
# shellcheck disable=SC2086
sbatch -A "$ACCOUNT" -p "$PARTITION" --gres="$GRES" -J "fin_$FAMILY" --array="1-$WORKERS" --time="$TIME" \
  --cpus-per-task=$(( SLOTS > 4 ? SLOTS : 4 )) -o "$RUNROOT/logs/%x_%A_%a.log" \
  --export="ALL,CODE=$HERE,FAMILY=$FAMILY,SLOTS=$SLOTS" ${SBATCH_EXTRA:-} "$HERE/gpu_worker.sbatch"

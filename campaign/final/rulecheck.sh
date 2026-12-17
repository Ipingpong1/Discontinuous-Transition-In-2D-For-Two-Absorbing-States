#!/usr/bin/env bash
# rulecheck.sh CPU_BINARY GPU_BINARY WORKDIR
# One flip table per condition of this campaign (rulecheck_tables.txt, written by make_manifest.py) on
# both backends, with the options of the production runs (outputs, snapshots, checkpoint): time series,
# snapshots and checkpoint must agree byte for byte.  Any two v1.5 binaries can be compared this way.
set -euo pipefail
CPU=$1; GPU=$2; W=$3
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
while IFS=$'\t' read -r COND FTAB; do
  mkdir -p "$W/$COND/cpu" "$W/$COND/gpu"
  ARGS=(--rule B3678/S34678 --ftab "$FTAB"
        --L "${RULECHECK_L:-1024}" --T "${RULECHECK_T:-6000}" --every 500 --ppd 20 --stop-absorbed --seed 2026120199
        --out out.txt --snap out.snap --snap-every 2000 --snap-from 2000 --ckpt out.ckpt --ckpt-every 3000)
  (cd "$W/$COND/cpu" && "$CPU" "${ARGS[@]}" > log 2>&1)
  (cd "$W/$COND/gpu" && "$GPU" "${ARGS[@]}" > log 2>&1)
  diff <(grep -v '^#' "$W/$COND/cpu/out.txt") <(grep -v '^#' "$W/$COND/gpu/out.txt") > /dev/null || { echo "rulecheck $COND: time series differ"; exit 1; }
  cmp "$W/$COND/cpu/out.snap" "$W/$COND/gpu/out.snap" || { echo "rulecheck $COND: snapshots differ"; exit 1; }
  cmp "$W/$COND/cpu/out.ckpt" "$W/$COND/gpu/out.ckpt" || { echo "rulecheck $COND: checkpoints differ"; exit 1; }
  echo "RULECHECK_PASSED $COND $(grep -vc '^#' "$W/$COND/cpu/out.txt") rows, $(stat -c %s "$W/$COND/cpu/out.snap") snapshot bytes"
done < "$HERE/rulecheck_tables.txt"

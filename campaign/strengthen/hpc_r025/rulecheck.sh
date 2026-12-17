#!/usr/bin/env bash
# rulecheck.sh CPU_BINARY GPU_BINARY WORKDIR
# The flip table of this series (r = 1/4, q = 0.03972) on both backends, with the options of the
# production runs (outputs, snapshots, checkpoint): time series, snapshots and checkpoint must agree
# byte for byte.  Any two v1.5 binaries can be compared in the same way.
set -euo pipefail
CPU=$1; GPU=$2; W=$3
mkdir -p "$W/cpu" "$W/gpu"
ARGS=(--rule B3678/S34678 --ftab "0,0.015625,0.04118,0.109375,0.0625,0.078125,0.15625,0.171875,0.1875;0.1875,0.171875,0.15625,0.078125,0.0625,0.109375,0.04118,0.015625,0"
      --L "${RULECHECK_L:-1024}" --T "${RULECHECK_T:-6000}" --every 500 --ppd 20 --stop-absorbed --seed 2026111699
      --out out.txt --snap out.snap --snap-every 2000 --snap-from 2000 --ckpt out.ckpt --ckpt-every 3000)
(cd "$W/cpu" && "$CPU" "${ARGS[@]}" > log 2>&1)
(cd "$W/gpu" && "$GPU" "${ARGS[@]}" > log 2>&1)
diff <(grep -v '^#' "$W/cpu/out.txt") <(grep -v '^#' "$W/gpu/out.txt") > /dev/null || { echo "rulecheck: time series differ"; exit 1; }
cmp "$W/cpu/out.snap" "$W/gpu/out.snap" || { echo "rulecheck: snapshots differ"; exit 1; }
cmp "$W/cpu/out.ckpt" "$W/gpu/out.ckpt" || { echo "rulecheck: checkpoints differ"; exit 1; }
echo "RULECHECK_PASSED $(grep -vc '^#' "$W/cpu/out.txt") rows, $(stat -c %s "$W/cpu/out.snap") snapshot bytes"

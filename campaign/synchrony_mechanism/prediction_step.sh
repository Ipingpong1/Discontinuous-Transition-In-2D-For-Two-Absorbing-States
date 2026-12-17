#!/usr/bin/env bash
# Test frozen predictions as soon as training completes, inside an allocation.
set -euo pipefail
CODE=/scratch/mo2273/dn_sync_mechanism/code
source "$CODE/config.sh"
sha256sum -c "$CODE/build/VALIDATED"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "PREDICTION_STEP_START $(date -Is) job=$SLURM_JOB_ID step=${SLURM_STEP_ID:-unknown} host=$(hostname)"
apptainer exec --nv --bind /scratch,/home "$IMG" python3 "$CODE/runner.py" \
  --root "$RUNROOT" --build "$CODE/build" --budget 21600 --experiments 4

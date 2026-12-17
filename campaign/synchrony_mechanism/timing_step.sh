#!/usr/bin/env bash
# A bounded follow-up step inside one already allocated GPU job.
set -euo pipefail
CODE=/scratch/mo2273/dn_sync_mechanism/code
source "$CODE/config.sh"
STAGE_ROOT=/scratch/mo2273/dn_sync_mechanism/timing_quench
sha256sum -c "$CODE/build/VALIDATED"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "TIMING_STEP_START $(date -Is) job=$SLURM_JOB_ID step=${SLURM_STEP_ID:-unknown} host=$(hostname)"
apptainer exec --nv --bind /scratch,/home "$IMG" python3 "$CODE/runner.py" \
  --root "$STAGE_ROOT" --build "$CODE/build" --budget 6900

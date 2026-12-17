#!/usr/bin/env bash
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --signal=B:USR1@180
set -euo pipefail
source "${CODE:?}/config.sh"
test -s "$CODE/build/VALIDATED"
sha256sum -c "$CODE/build/VALIDATED"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
echo "WORKER_START $(date -Is) job=$SLURM_JOB_ID host=$(hostname)"
apptainer exec --nv --bind /scratch,/home "$IMG" python3 "$CODE/runner.py" \
  --root "$RUNROOT" --build "$CODE/build" --budget 85500 --experiments "${EXPERIMENTS:-1,2,3,4}" &
pid=$!
trap 'kill -USR1 "$pid" 2>/dev/null || true' USR1 TERM
set +e
wait "$pid"
rc=$?
if kill -0 "$pid" 2>/dev/null; then wait "$pid"; rc=$?; fi
exit "$rc"

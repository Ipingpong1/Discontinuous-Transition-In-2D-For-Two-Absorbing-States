#!/usr/bin/env bash
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --signal=B:USR1@180
set -euo pipefail
source "${CODE:?}/config.sh"
test -d "${STAGE_ROOT:?}"
sha256sum -c "$CODE/build/VALIDATED"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
echo "STAGE_START $(date -Is) job=$SLURM_JOB_ID host=$(hostname) root=$STAGE_ROOT"
worker_args=(--root "$STAGE_ROOT" --build "$CODE/build" --budget "${STAGE_BUDGET:-6900}")
if [[ -n "${STAGE_ROLES:-}" ]]; then worker_args+=(--roles "$STAGE_ROLES"); fi
apptainer exec --nv --bind /scratch,/home "$IMG" python3 "$CODE/runner.py" "${worker_args[@]}" &
pid=$!
trap 'kill -USR1 "$pid" 2>/dev/null || true' USR1 TERM
set +e
wait "$pid";rc=$?
if kill -0 "$pid" 2>/dev/null; then wait "$pid";rc=$?;fi
exit "$rc"

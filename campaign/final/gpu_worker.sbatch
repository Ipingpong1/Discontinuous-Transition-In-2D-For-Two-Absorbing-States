#!/usr/bin/env bash
#SBATCH --job-name=dn_final
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:30:00
#SBATCH --signal=B:USR1@180
# One GPU worker of the final experiments (job set copied from ../firstorder/gpu2).  Submit with submit.sh (it supplies account,
# partition, GPU, log file and the variables CODE, FAMILY, SLOTS).  The job
#   1. builds the CPU reference (dnsim v1.5) and the CUDA backend in node-local storage,
#   2. runs the bit-for-bit CPU/GPU validation and a check with the flip table of this series,
#   3. writes the initial states of FAMILY (prep_init.py: final states of earlier runs, with seeded discs, bands or patches),
#   4. runs the tasks of FAMILY (runner.py) until they are complete or the time is used up.
# Resubmitting is always safe: complete tasks are skipped and unfinished ones resume from a checkpoint.
set -euo pipefail
source "${CODE:?submit with submit.sh}/config.sh"
FAMILY="${FAMILY:?}"
SLOTS="${SLOTS:-1}"
LOCAL="$(mktemp -d "${SLURM_TMPDIR:-/tmp}/dn-final-${SLURM_JOB_ID}-XXXXXX")"
trap 'rm -rf -- "$LOCAL"' EXIT
mkdir -p "$RUNROOT/out" "$RUNROOT/claims" "$RUNROOT/logs" "$LOCAL/build"
export CODE RUNROOT FAMILY SLOTS CUDA_ARCH BUILD_DIR="$LOCAL/build" CPU_SOURCE="$CODE/src/dnsim.c"
export OMP_NUM_THREADS=$(( ${SLURM_CPUS_PER_TASK:-4} / SLOTS > 0 ? ${SLURM_CPUS_PER_TASK:-4} / SLOTS : 1 )) OPENBLAS_NUM_THREADS=1
echo "job $SLURM_JOB_ID host $(hostname) family $FAMILY slots $SLOTS threads/run $OMP_NUM_THREADS $(date '+%F %T')"
nvidia-smi --query-gpu=name,uuid,driver_version,memory.total --format=csv
case "$(nvidia-smi --query-gpu=name --format=csv,noheader | head -1)" in   # nvcc architecture of this GPU
  *L40S*) CUDA_ARCH=89 ;; *H200*) CUDA_ARCH=90 ;; *H100*) CUDA_ARCH=90 ;; *A100*) CUDA_ARCH=80 ;;
esac
export CUDA_ARCH
echo "CUDA_ARCH $CUDA_ARCH"
df -h "$LOCAL" "$RUNROOT" | sed 1d

# time budget of the runner: what is left of the job, minus three minutes
to_s() { local d=0 t=$1; [[ $t == *-* ]] && { d=${t%%-*}; t=${t#*-}; }; IFS=: read -r a b c <<<"$t"
         if [ -z "${c:-}" ]; then c=$b; b=$a; a=0; fi; echo $(( 10#$d * 86400 + 10#$a * 3600 + 10#$b * 60 + 10#$c )); }
LEFT="$(squeue -h -j "$SLURM_JOB_ID" -o %L 2>/dev/null | head -1 || true)"
BUDGET=0
if [[ $LEFT =~ ^[0-9:-]+$ ]]; then
  BUDGET=$(( $(to_s "$LEFT") - 180 ))
  # release claims left behind by jobs that no longer exist (only if squeue answers for this job)
  for c in "$RUNROOT"/claims/*/job; do
    [ -f "$c" ] || continue
    j="$(cat "$c")"
    if [ -z "$(squeue -h -j "$j" -o %A 2>/dev/null)" ]; then rm -f "$c"; rmdir "$(dirname "$c")" 2>/dev/null || true; echo "released stale claim $(basename "$(dirname "$c")") of job $j"; fi
  done
fi
echo "runner budget ${BUDGET}s"

apptainer exec --nv --bind /scratch,/home,"$LOCAL" "$IMG" bash -s <<'EOF'
set -euo pipefail
sha256sum "$CPU_SOURCE"
gcc -O3 -march=x86-64-v3 -fopenmp -Wall -Wextra -std=gnu11 -o "$BUILD_DIR/dnsim_cpu" "$CPU_SOURCE" -lm
bash "$CODE/gpu/build.sh"
python3 "$CODE/gpu/validate.py" --cpu "$BUILD_DIR/dnsim_cpu" --gpu "$BUILD_DIR/dnsim_gpu" --work "$BUILD_DIR/validation"
bash "$CODE/rulecheck.sh" "$BUILD_DIR/dnsim_cpu" "$BUILD_DIR/dnsim_gpu" "$BUILD_DIR/rulecheck"
echo VALIDATION_PASSED
EOF

apptainer exec --bind /scratch,/home,"$LOCAL" "$IMG" python3 "$CODE/prep_init.py" \
  --inits "$CODE/inits.tsv" --family "$FAMILY" --src "$SRC_STATES" --out "$RUNROOT/out"

KEEP=()
[ -n "${KEEP_SNAP:-}" ] && KEEP=(--keep-snap)
apptainer exec --nv --bind /scratch,/home,"$LOCAL" "$IMG" python3 "$CODE/runner.py" \
  --manifest "$CODE/manifest.tsv" --family "$FAMILY" --binary "$BUILD_DIR/dnsim_gpu" \
  --root "$RUNROOT" --slots "$SLOTS" --budget-s "$BUDGET" ${KEEP[@]+"${KEEP[@]}"} &
PID=$!
trap 'kill -USR1 $PID 2>/dev/null || true' USR1 TERM
while kill -0 $PID 2>/dev/null; do wait $PID || true; done
echo "JOB_END $(date '+%F %T')"

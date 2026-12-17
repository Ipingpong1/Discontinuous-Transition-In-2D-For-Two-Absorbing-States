#!/usr/bin/env bash
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:40:00
set -euo pipefail
source "${CODE:?}/config.sh"
export BUILD_DIR="$CODE/build" CPU_SOURCE="$CODE/src/dnsim.c" CUDA_ARCH RUNROOT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p "$BUILD_DIR" "$RUNROOT/bench"
apptainer exec --nv --bind /scratch,/home "$IMG" bash -s <<'EOF'
set -euo pipefail
gcc -O3 -fopenmp "$CPU_SOURCE" -lm -o "$BUILD_DIR/dnsim_cpu"
bash "$CODE/gpu/build.sh"
python3 "$CODE/gpu/validate.py" --cpu "$BUILD_DIR/dnsim_cpu" --gpu "$BUILD_DIR/dnsim_gpu" --work "$BUILD_DIR/validation" --quick
python3 "$CODE/tests/validate_schedule.py" --build "$BUILD_DIR"
python3 "$CODE/benchmark.py" --binary "$BUILD_DIR/dnsim_gpu" --out "$RUNROOT/bench"
sha256sum "$BUILD_DIR/dnsim_gpu" "$BUILD_DIR/micro" > "$BUILD_DIR/VALIDATED"
EOF

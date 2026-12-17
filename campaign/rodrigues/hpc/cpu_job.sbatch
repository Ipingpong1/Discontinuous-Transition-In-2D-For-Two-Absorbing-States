#!/bin/bash
# Submitted by submit.sh, which sets the account, partition, CPUs, memory, time and log file and exports ROOT and IMG.
#SBATCH --ntasks=1
set -euo pipefail
exec apptainer exec --bind /scratch:/scratch "$IMG" bash "$ROOT/rodrigues/hpc/job_body.sh" "$ROOT" "$SLURM_CPUS_PER_TASK" "$@"

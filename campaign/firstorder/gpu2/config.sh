# Cluster settings for the second batch of first-order tests at r = 1 (Torch, GPU): seeded droplets and
# quenches on 16384^2 lattices.  Edit here only; every script reads this file.
ACCOUNT=torch_pr_1342_courant        # Slurm account of the GPU jobs
PARTITION=h200_courant               # GPU partition
GRES=gpu:h200:1                      # one GPU per worker
CUDA_ARCH=90                         # nvcc -gencode architecture of that GPU
IMG=/share/apps/images/cuda12.8.1-cudnn9.8.0-ubuntu24.04.2.sif   # apptainer image (gcc, nvcc, python3 + numpy)
CODE=/scratch/mo2273/dn_fo/gpu_code2 # this folder on the cluster (written by push.sh); /home is at its file-count quota
RUNROOT=/scratch/mo2273/dn_fo/gpu2   # outputs: out/, claims/, logs/
SRC_STATES=/scratch/mo2273/dn_fo/gpu/out   # stationary states (final checkpoints of the series seeds_L16384)
REMOTE=torch                         # ssh alias of the cluster on the workstation (push.sh, sync.sh)
SOURCE_SHA256=dd56be11b1e7865b52ec4607432eb5733f2306b4a714312690df801793f22784   # campaign/round2/dnsim.c (v1.5)

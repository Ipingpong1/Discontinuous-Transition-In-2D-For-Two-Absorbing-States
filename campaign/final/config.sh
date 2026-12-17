# Cluster settings of the final experiments before submission (Torch, GPU).  Edit here only; every script
# reads this file.  Account: the general one (the user's choice of 2026-12-01).  The scheduler accepts that
# account only on the public partitions (l40s_public, h200_public); h200 and h200_courant refuse it.
# submit.sh takes another partition and GPU type from the environment (PART=h200_public GPU=gpu:h200:1);
# the worker picks the nvcc architecture from the GPU it gets (CUDA_ARCH below is the fallback).
ACCOUNT=torch_pr_1342_general        # Slurm account of the GPU jobs
PARTITION=l40s_public                # GPU partition
GRES=gpu:l40s:1                      # one GPU per worker
CUDA_ARCH=89                         # nvcc -gencode architecture (L40S: 89, H200: 90, A100: 80)
IMG=/share/apps/images/cuda12.8.1-cudnn9.8.0-ubuntu24.04.2.sif   # apptainer image (gcc, nvcc, python3 + numpy)
CODE=/scratch/mo2273/dn_final/code   # this folder on the cluster (written by push.sh); /home is at its file-count quota
RUNROOT=/scratch/mo2273/dn_final/run # outputs: out/, claims/, logs/
SRC_STATES=/scratch/mo2273/dn_fo/gpu/out   # stationary states of the series of 2026-11-20 (sources "fo:...")
REMOTE=torch                         # ssh alias of the cluster on the workstation (push.sh, sync.sh)
SOURCE_SHA256=dd56be11b1e7865b52ec4607432eb5733f2306b4a714312690df801793f22784   # campaign/round2/dnsim.c (v1.5)

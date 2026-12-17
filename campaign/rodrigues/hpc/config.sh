# Cluster settings for the Rodrigues-model series (Torch, CPU).  Every script here reads this file.
ACCOUNT=torch_pr_1342_general        # Slurm account (as for the CPU jobs of 2026-11-03)
PARTITION=cs                         # CPU partition, 128 cores per node
IMG=/share/apps/images/cuda12.8.1-cudnn9.8.0-ubuntu24.04.2.sif   # apptainer image with gcc 13 and python3
ROOT=/scratch/mo2273/dn_rod          # on the cluster: rodrigues/ (this campaign), strengthen/pool.py, bin/, logs/
REMOTE=torch                         # ssh alias of the cluster on the workstation

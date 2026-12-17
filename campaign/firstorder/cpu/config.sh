# Cluster settings for the CPU part of the first-order tests (Torch).  Every script here reads this file.
ACCOUNT=torch_pr_1342_general        # Slurm account of the CPU jobs
PARTITION=cs                         # CPU partition, 128 cores per node
IMG=/share/apps/images/cuda12.8.1-cudnn9.8.0-ubuntu24.04.2.sif   # apptainer image with gcc 13 and python3
ROOT=/scratch/mo2273/dn_fo           # on the cluster: firstorder/ (this campaign), strengthen/pool.py, bin/, logs/
REMOTE=torch                         # ssh alias of the cluster on the workstation
SOURCE_SHA256=dd56be11b1e7865b52ec4607432eb5733f2306b4a714312690df801793f22784   # campaign/round2/dnsim.c (v1.5)

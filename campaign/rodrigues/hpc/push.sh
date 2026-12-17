#!/usr/bin/env bash
# push.sh CAMPAIGN...   (workstation)  Copies the simulator source, the runner, these job files and the
# manifests of the named campaigns to ROOT on the cluster.  Nothing is built or submitted.
# /home on the cluster is at its file-count quota, so everything goes to /scratch.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
C="$HERE/.."
ssh "$REMOTE" "mkdir -p '$ROOT/rodrigues/hpc' '$ROOT/strengthen' '$ROOT/logs' '$ROOT/bin'"
rsync -a "$C"/{dnsim.c,make_tasks.py,run_pool.py} "$REMOTE:$ROOT/rodrigues/"
rsync -a "$HERE"/{config.sh,job_body.sh,cpu_job.sbatch,submit.sh} "$REMOTE:$ROOT/rodrigues/hpc/"
rsync -a "$C/../strengthen/pool.py" "$REMOTE:$ROOT/strengthen/"
for c in "$@"; do
    [ -f "$C/$c/manifest.tsv" ] || { echo "no manifest for $c (python3 make_tasks.py $c)"; exit 1; }
    ssh "$REMOTE" "mkdir -p '$ROOT/rodrigues/$c'"
    rsync -a "$C/$c/manifest.tsv" "$REMOTE:$ROOT/rodrigues/$c/"
done
echo "pushed to $REMOTE:$ROOT; next: ssh $REMOTE $ROOT/rodrigues/hpc/submit.sh CPUS TIME CAMPAIGN..."

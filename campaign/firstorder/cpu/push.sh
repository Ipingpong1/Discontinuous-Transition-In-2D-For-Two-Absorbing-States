#!/usr/bin/env bash
# push.sh CAMPAIGN...   (workstation)  Copies the simulator source (dnsim v1.5), the runner, these job files and the
# manifests of the named campaigns to ROOT on the cluster.  Nothing is built or submitted.
# /home on the cluster is at its file-count quota, so everything goes to /scratch.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
C="$HERE/.."
ssh "$REMOTE" "mkdir -p '$ROOT/firstorder/cpu' '$ROOT/strengthen' '$ROOT/logs' '$ROOT/bin'"
[ "$(sha256sum "$C/../round2/dnsim.c" | cut -d' ' -f1)" = "$SOURCE_SHA256" ] || { echo "campaign/round2/dnsim.c is not the recorded v1.5 source"; exit 1; }
rsync -a "$C"/{make_tasks.py,run_pool.py} "$C/../round2/dnsim.c" "$REMOTE:$ROOT/firstorder/"
rsync -a "$HERE"/{config.sh,job_body.sh,cpu_job.sbatch,submit.sh} "$REMOTE:$ROOT/firstorder/cpu/"
rsync -a "$C/../strengthen/pool.py" "$REMOTE:$ROOT/strengthen/"
for c in "$@"; do
    [ -f "$C/$c/manifest.tsv" ] || { echo "no manifest for $c (python3 make_tasks.py $c)"; exit 1; }
    ssh "$REMOTE" "mkdir -p '$ROOT/firstorder/$c'"
    rsync -a "$C/$c/manifest.tsv" "$REMOTE:$ROOT/firstorder/$c/"
done
echo "pushed to $REMOTE:$ROOT; next: ssh $REMOTE $ROOT/firstorder/cpu/submit.sh CPUS TIME CAMPAIGN..."

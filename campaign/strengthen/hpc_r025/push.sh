#!/usr/bin/env bash
# push.sh [--dry-run]   (run on the workstation)  Copies the job set, the CUDA backend sources and the
# simulator source (dnsim v1.5, campaign/round2/dnsim.c) to CODE on the cluster.  Nothing is submitted.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
CAMP="$HERE/../.."
[ "$(sha256sum "$CAMP/round2/dnsim.c" | cut -d' ' -f1)" = "$SOURCE_SHA256" ] || { echo "campaign/round2/dnsim.c is not the recorded v1.5 source"; exit 1; }
python3 "$HERE/make_manifest.py"      # regenerate the manifest (deterministic)
DRY=(); [ "${1:-}" = "--dry-run" ] && DRY=(--dry-run)
G="$CAMP/v2/hpc/gpu"
ssh "$REMOTE" "mkdir -p '$CODE/gpu' '$CODE/src'"
rsync -av ${DRY[@]+"${DRY[@]}"} "$HERE"/{config.sh,make_manifest.py,manifest.tsv,runner.py,reduce_snap.py,rulecheck.sh,gpu_worker.sbatch,submit.sh,preflight.sh,README.md} "$REMOTE:$CODE/"
rsync -av ${DRY[@]+"${DRY[@]}"} "$G"/{backend.cu,build.sh,generate.py,gpu_api.h,host_loop.inc,validate.py} "$REMOTE:$CODE/gpu/"
rsync -av ${DRY[@]+"${DRY[@]}"} "$CAMP/round2/dnsim.c" "$REMOTE:$CODE/src/"
echo "pushed to $REMOTE:$CODE; next on the cluster: cd $CODE && ./preflight.sh"

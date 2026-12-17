#!/usr/bin/env bash
# submit.sh CPUS TIME CAMPAIGN...   (cluster)  One job on one node: CPUS single-threaded simulators at a
# time, time limit TIME (hh:mm:ss), the campaigns in order.  Example: ./submit.sh 32 01:00:00 map0
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
CPUS=$1; TIME=$2; shift 2
for c in "$@"; do [ -f "$ROOT/firstorder/$c/manifest.tsv" ] || { echo "no manifest for $c in $ROOT/firstorder"; exit 1; }; done
export ROOT IMG
sbatch --parsable --account="$ACCOUNT" --partition="$PARTITION" --cpus-per-task="$CPUS" --mem=8G --time="$TIME" \
       --job-name="fo-$1" --output="$ROOT/logs/%x_%j.log" --export=ALL "$HERE/cpu_job.sbatch" "$@"

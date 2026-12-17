#!/usr/bin/env bash
# job_body.sh ROOT JOBS CAMPAIGN...   Runs inside the job (in the apptainer image), or on the workstation
# for a test.  Builds dnsim from ROOT/firstorder/dnsim.c for this machine, runs its self-test, then runs
# the campaigns with JOBS single-threaded simulators at a time.  Finished tasks are skipped
# (status.tsv), so resubmitting a campaign after a time limit continues it; a task that was cut
# off restarts from its beginning with the same seed.
set -euo pipefail
ROOT=$1; JOBS=$2; shift 2
R="$ROOT/firstorder"
ID="${SLURM_JOB_ID:-local$$}"
BIN="$ROOT/bin/dnsim_$ID"
mkdir -p "$ROOT/bin" "$ROOT/logs"
echo "host $(hostname)  $(date -u +%FT%TZ)  job $ID  jobs $JOBS  campaigns $*"
grep -m1 'model name' /proc/cpuinfo || true
gcc -O3 -march=native -fopenmp -Wall -Wextra -std=c11 -o "$BIN" "$R/dnsim.c" -lm
sha256sum "$R/dnsim.c" "$BIN"
OMP_NUM_THREADS=4 "$BIN" --selftest > "$ROOT/logs/selftest_$ID.log" 2>&1 || { tail -20 "$ROOT/logs/selftest_$ID.log"; echo SELFTEST_FAILED; exit 1; }
grep -q 'SELFTEST PASSED' "$ROOT/logs/selftest_$ID.log" || { tail -20 "$ROOT/logs/selftest_$ID.log"; echo SELFTEST_FAILED; exit 1; }
echo "SELFTEST PASSED ($(grep -c . "$ROOT/logs/selftest_$ID.log") lines in logs/selftest_$ID.log)"
export DNSIM="$BIN" OMP_NUM_THREADS=1
cd "$R"
python3 run_pool.py "$@" --jobs "$JOBS" --resume
echo "JOB_BODY_DONE $(date -u +%FT%TZ)"

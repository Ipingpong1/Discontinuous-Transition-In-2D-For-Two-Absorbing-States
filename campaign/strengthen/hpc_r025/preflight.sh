#!/usr/bin/env bash
# preflight.sh   (run on the cluster login node, in this folder; starts no simulation)
# Checks that everything the jobs need is in place and prints the state of the series.
set -uo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
ok=1
chk() { if eval "$2" > /dev/null 2>&1; then echo "ok    $1"; else echo "FAIL  $1"; ok=0; fi; }
chk "this folder is CODE ($CODE)" '[ "$HERE" -ef "$CODE" ]'
chk "apptainer image $IMG" '[ -r "$IMG" ]'
for f in runner.py reduce_snap.py rulecheck.sh gpu_worker.sbatch manifest.tsv gpu/build.sh gpu/generate.py gpu/backend.cu gpu/gpu_api.h gpu/host_loop.inc gpu/validate.py src/dnsim.c; do
  chk "file $f" '[ -s "$HERE/'"$f"'" ]'
done
chk "simulator source is v1.5 (sha256)" '[ "$(sha256sum "$HERE/src/dnsim.c" | cut -d" " -f1)" = "$SOURCE_SHA256" ]'
chk "manifest has 119 tasks" '[ "$(($(wc -l < "$HERE/manifest.tsv") - 1))" = 119 ]'
chk "python3 with numpy in the image" 'apptainer exec "$IMG" python3 -c "import numpy"'
chk "run directory $RUNROOT is writable" 'mkdir -p "$RUNROOT/out" "$RUNROOT/claims" "$RUNROOT/logs" && touch "$RUNROOT/.w" && rm "$RUNROOT/.w"'
chk "partition $PARTITION exists" 'sinfo -h -p "$PARTITION" | grep -q .'
echo "--- account and fairshare"; sshare -U -A "$ACCOUNT" 2>/dev/null | head -5
echo "--- space (final footprint about 1.5 GB; up to 1 GB more per running L = 16384 task until its snapshots are reduced)"
df -h "$RUNROOT" 2>/dev/null | sed 1d; (myquota 2>/dev/null || true) | head -8
echo "--- state of the series"
for fam in $(cut -f1 "$HERE/manifest.tsv" | sed 1d | uniq); do
  n=0; d=0
  while IFS=$'\t' read -r f name _; do
    [ "$f" = "$fam" ] || continue; n=$((n + 1))
    [ -f "$RUNROOT/out/$name.txt" ] && tail -c 400 "$RUNROOT/out/$name.txt" | grep -q '^# done' && d=$((d + 1))
  done < "$HERE/manifest.tsv"
  echo "$fam: $d of $n complete"
done
[ $ok = 1 ] && echo "PREFLIGHT_OK  next: ./submit.sh pilot" || echo "PREFLIGHT_FAILED"

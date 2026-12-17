#!/bin/bash
# Ripple validation at r = 1 (q = 0.0459406), strips of the 8192^2 states of ../firstorder (q = 0.04594, 5e6 steps).
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
BIN=../firstorder/local/build/dnsim_gpu
FT=$(python3 ripple.py ftab 0.0459406 1)
mkdir -p out
run_set () {   # name y0 lam amp T every
  local name=$1 y0=$2 lam=$3 amp=$4 T=$5 ev=$6
  for s in 1 2 3 4 5 6 7 8; do
    local tag=${name}_s$s
    [ -f out/$tag.edges.npz ] && continue
    python3 ripple.py carve ../firstorder/drop/ckpt/scan_L8192_r1_q0.04594_L8192_s$s.ckpt out/$tag.ckpt --y0 $y0 --ly 2048 --band 768 --lam $lam --amp $amp
    $BIN --Lx 8192 --Ly 2048 --rule B3678/S34678 --ftab "$FT" --load out/$tag.ckpt --T $T --seed $((1000*s + y0/1024 + lam)) \
      --snap out/$tag.snap --snap-every $ev --out out/$tag.txt --every $ev > out/$tag.log 2>&1
    python3 ripple.py reduce out/$tag.snap --init out/$tag.ckpt --delete >> out/reduce.log 2>&1 &
  done
}
run_set r1_lam1024_A64 0 1024 64 200000 8000
run_set r1_lam2048_A128 2048 2048 128 720000 24000
run_set r1_lam1024_A32 4096 1024 32 200000 8000
wait
echo "r1 done $(date)"

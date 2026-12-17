#!/bin/bash
# Ripple validation at r = 3/4 (q* = 0.0434938): eight stationary states prepared from random
# initial conditions on 8192 x 2048 (1e6 units of physical time), then ripples at lam = 2048 and 4096.
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
BIN=../firstorder/local/build/dnsim_gpu
FT=$(python3 ripple.py ftab 0.0434938 0.75)
mkdir -p out
for s in 1 2 3 4 5 6 7 8; do
  [ -f out/prep_r075_s$s.ckpt ] && continue
  $BIN --Lx 8192 --Ly 2048 --rule B3678/S34678 --ftab "$FT" --init random:0.5 --T 1333334 --seed $((7700 + s)) \
    --save out/prep_r075_s$s.ckpt --out out/prep_r075_s$s.txt --every 20000 > out/prep_r075_s$s.log 2>&1
done
run_set () {   # name lam amp T every
  local name=$1 lam=$2 amp=$3 T=$4 ev=$5
  for s in 1 2 3 4 5 6 7 8; do
    local tag=${name}_s$s
    [ -f out/$tag.edges.npz ] && continue
    python3 ripple.py carve out/prep_r075_s$s.ckpt out/$tag.ckpt --y0 0 --ly 2048 --band 768 --lam $lam --amp $amp
    $BIN --Lx 8192 --Ly 2048 --rule B3678/S34678 --ftab "$FT" --load out/$tag.ckpt --T $T --seed $((2000*s + lam)) \
      --snap out/$tag.snap --snap-every $ev --out out/$tag.txt --every $ev > out/$tag.log 2>&1
    python3 ripple.py reduce out/$tag.snap --init out/$tag.ckpt --delete >> out/reduce.log 2>&1 &
  done
}
run_set r075_lam2048_A128 2048 128 960000 32000
run_set r075_lam4096_A256 4096 256 2250000 75000
wait
echo "r075 done $(date)"

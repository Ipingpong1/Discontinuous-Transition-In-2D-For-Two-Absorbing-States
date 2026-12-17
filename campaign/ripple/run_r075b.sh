#!/bin/bash
# Ripple validation at r = 3/4, second design: the first design (8192 x 2048, band 768) let the band
# edges wander by up to 300 sites and the band thin below the ripple amplitude.  Here two prepared
# 8192 x 2048 states are stacked into 8192 x 4096 and the band is 1536 wide.
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
BIN=../firstorder/local/build/dnsim_gpu
FT=$(python3 ripple.py ftab 0.0434938 0.75)
run_set () {   # name lam amp T every
  local name=$1 lam=$2 amp=$3 T=$4 ev=$5
  for s in 1 2 3 4 5 6 7 8; do
    local s2=$(( s % 8 + 1 ))
    local tag=${name}_s$s
    [ -f out/$tag.edges.npz ] && continue
    python3 ripple.py carve out/prep_r075_s$s.ckpt+out/prep_r075_s$s2.ckpt out/$tag.ckpt --y0 0 --ly 4096 --band 1536 --lam $lam --amp $amp
    $BIN --Lx 8192 --Ly 4096 --rule B3678/S34678 --ftab "$FT" --load out/$tag.ckpt --T $T --seed $((3000*s + lam)) \
      --snap out/$tag.snap --snap-every $ev --out out/$tag.txt --every $ev > out/$tag.log 2>&1
    python3 ripple.py reduce out/$tag.snap --init out/$tag.ckpt --delete >> out/reduce.log 2>&1 &
  done
}
run_set r075b_lam2048_A128 2048 128 960000 32000
run_set r075b_lam4096_A256 4096 256 2250000 75000
wait
echo "r075b done $(date)"

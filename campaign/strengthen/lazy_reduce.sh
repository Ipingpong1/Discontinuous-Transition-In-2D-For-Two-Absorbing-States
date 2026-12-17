#!/bin/bash
# Reduce the reduced-synchrony series with the same physical windows for every r.
#   fronts: physical time 2e4-5e4 and its two halves; interior reference at physical time 1000;
#           band edge at 0.3 of the interior density (main tables) and at 0.5 and 0.7
#   bulk:   late half of physical time 2e5 (eight runs); half-density reference at physical time 1000
# The pooled tables are written to the last directory of each list.
cd "$(dirname "$0")"
run() {  # r, front campaigns, bulk campaigns, qmin, qmax of the front-zero fit
  r=$1
  w=$(python3 -c "r=$r; print(f'{20000/r:.0f}:{50000/r:.0f},{20000/r:.0f}:{35000/r:.0f},{35000/r:.0f}:{50000/r:.0f}')")
  tref=$(python3 -c "print(int(1000/$r))")
  python3 analyze.py front $2 lazy_front_r${r}_ q --windows $w --tref $tref --qmin $4 --qmax $5 | grep -E "window|zero"
  for thr in 0.5 0.7; do   # band edge at other fractions of the interior density (tables front_..._thr<x>.csv)
    echo "threshold $thr"
    python3 analyze.py front $2 lazy_front_r${r}_ q --windows $w --tref $tref --qmin $4 --qmax $5 --threshold $thr --tag thr$thr | grep -E "zero"
  done
  python3 analyze.py bulk $3 lazy_bulk_r${r}_ q --tref $tref
}
case "$1" in
  1)      run 1      lazy6            lazy6      0.0452 0.0468 ;;
  0.9)    run 0.9    lazy6            lazy6      0.0441 0.0457 ;;
  0.75)   run 0.75   lazy5            lazy5      0.0428 0.0444 ;;
  0.6)    run 0.6    lazy6            lazy6      0.0413 0.0429 ;;
  0.5)    run 0.5    lazy,lazy2,lazy4 lazy4      0.0408 0.0420 ;;
  0.25)   run 0.25   lazy4            lazy4      0.0391 0.0403 ;;
  0.125)  run 0.125  lazy,lazy2,lazy3 lazy3      0.0384 0.0396 ;;
  0.0625) run 0.0625 lazy,lazy2       lazy,lazy2 0.0380 0.0396 ;;
esac

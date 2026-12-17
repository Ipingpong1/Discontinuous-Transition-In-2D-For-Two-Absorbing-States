#!/bin/bash
# Stationarity test at the front-reversal point: one line per (r, q, L).
cd "$(dirname "$0")"
for spec in "0.9 0.04483" "0.9 0.04495" "0.75 0.04345" "0.75 0.04362" "0.6 0.04197" "0.6 0.04218" "0.5 0.04128" "0.5 0.04134"; do
  set -- $spec
  tref=$(python3 -c "print(int(1000/$1))")
  echo "== r=$1 q=$2 (rows: L)"
  python3 analyze.py bulk lazy7 lazy_star_r${1}_q${2}_ L --tref $tref | tail -n +2
done

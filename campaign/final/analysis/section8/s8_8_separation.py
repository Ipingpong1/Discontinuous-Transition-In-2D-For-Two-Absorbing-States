"""Smallest separation of droplets that share a lattice (issue 13 of the plan), from the task lists.

    python3 s8_8_separation.py

Per condition: over all ladder runs with more than one disc, the smallest gap between the seeded edges,
(distance of centres) - 2 R0, on the torus, in sites and in units of the correlation length at the
reversal (XI below; from s8_4_magnetization.log and s8_2_twins.log).
"""
import math
import sys

import s8_common as C

sys.path.insert(0, str(C.OLD))
import carve  # noqa: E402

XI = {"p09": 103, "eta": 110, "r075": 115, "r1": 51.5}
for key, tf in (("p09", "tasks_lad_p09.tsv"), ("eta", "tasks_lad_eta.tsv"), ("r075", "tasks_lad_r075.tsv"), ("r1", "tasks_h2_drop.tsv"), ("r1", "tasks_h2_drop16.tsv")):
    best = None; multi = 0; n = 0
    for line in list(open(C.AN / tf))[1:]:
        name, g, L, src, T, snap, seed, discs = line.rstrip("\n").split("\t")
        dl = carve.parse_discs(discs); L = int(L); n += 1
        if dl[0][0] == "band" or len(dl) < 2:
            continue
        multi += 1
        for i in range(len(dl)):
            for j in range(i):
                dx = abs(dl[i][0] - dl[j][0]); dx = min(dx, L - dx); dy = abs(dl[i][1] - dl[j][1]); dy = min(dy, L - dy)
                gap = math.hypot(dx, dy) - dl[i][2] - dl[j][2]
                if best is None or gap < best[0]:
                    best = (gap, name, dl[i][2], len(dl))
    print(f"{C.COND[key]['label']:22s} {tf:22s} runs {n}, with several discs {multi}"
          + (f"; smallest gap {best[0]:.0f} sites = {best[0] / XI[key]:.0f} xi (run {best[1]}, R0 = {best[2]:.0f}, {best[3]} discs)" if best else "; one disc per lattice"))

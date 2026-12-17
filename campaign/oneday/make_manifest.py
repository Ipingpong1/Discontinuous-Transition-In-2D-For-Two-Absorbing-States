"""Task manifest of the one-day campaign of 2026-12-09 (experiments 1 and 2 of the Claude Doc
"Day & Night: one more cluster day"; pass rules in README.md, written before the runs).

    python3 make_manifest.py            manifest.tsv, inits.tsv, tasks.tsv, families.json, rulecheck_tables.txt
    python3 make_manifest.py --test     the same families on 512^2 sites, files *_test.*, for a dry run

Machinery (Plan, flip tables, seeds, output files) is that of ../final/make_manifest.py, copied here as
base_manifest.py and used unchanged.  Conditions r1 (p = 1/2, r = 1), p09 (p = 0.9), r075 (r = 3/4).
A source "fo:FILE" is a final state of campaign/final (SRC_STATES in config.sh).

Experiment 2, flat fronts on a fine grid (no dependencies; sources are final states of campaign/final on 8192^2):
  fb_C         a band of an absorbing state (width L / 4) cut into each source state, twice per state (rows
               L / 4 with state 0, rows 3 L / 4 with state 1), run at the target value; four unseeded twins
               per value.
               r1:   16 states of q = 0.04594;                 q = 0.04593, 0.04594, 0.04595;            3e6 steps
               p09:  8 states of 0.01202 and 8 of 0.01204;     q = 0.012013, 0.012017, 0.012021, 0.012025; 2e6
               r075: 8 states of 0.04350 and 4 of 0.04351;     q = 0.043485, 0.043490, 0.043495;         4e6 (physical)

Experiment 1, the deep ladders on small lattices
 stage 1
  ss_C_L       stationary states from random initial conditions at the value used for the ladders of
               campaign/final (r1: q = 0.04590, 3e6 steps; p09: 0.01202, 5e6; r075: 0.04350, 4e6 physical):
               32 states on 4096^2 (and on 2048^2 for r1), 16 on 8192^2 (p09, r075)
 stage 2 (sources: stage 1)
  sd_C         one absorbing disc per lattice at the centre, run at the target value; 32 lattices per point on
               4096^2 and 2048^2, 16 on 8192^2; radii of the ladders of campaign/final near the critical radius
  stw_C        unseeded continuations of every source state at every target value and size (32 or 16 each)
 Lattice sizes: analyze_drop.py takes the bulk density from the blocks farther than R + 700 sites from the
 centre, so 2048^2 serves radii up to 350 only and 4096^2 radii up to about 1100.
"""
import sys

import base_manifest as B
from pathlib import Path

FAMILIES = ["tsrc", "fb_r1", "fb_p09", "fb_r075",
            "ss_r1_2048", "ss_r1_4096", "ss_p09_4096", "ss_p09_8192", "ss_r075_4096", "ss_r075_8192",
            "sd_r1", "sd_p09", "sd_r075", "stw_r1", "stw_p09", "stw_r075"]
B.FAMILIES = FAMILIES
B.ENTROPY = {f: 2026120900 + i for i, f in enumerate(FAMILIES)}
B.HERE = Path(__file__).resolve().parent
B.COND = {
    "r1": dict(kind="main", p=0.5, r=1.0, gstar=0.04594),
    "p09": dict(kind="main", p=0.9, r=1.0, gstar=0.012021),
    "eta": dict(kind="eta", r=1.0, gstar=0.01285),          # only for rulecheck_tables.txt
    "r075": dict(kind="main", p=0.5, r=0.75, gstar=0.043494),
}
FO = B.FO

BANDS = {   # sources (8192^2 final states of campaign/final), values, physical time
    "r1": ([f"h2_states_r1_g0.04594_L8192_s{s}" for s in range(1, 17)],
           ("0.04593", "0.04594", "0.04595"), 3.0e6),
    "p09": ([f"a_p09_g{g}_L8192_s{s}" for g in ("0.01202", "0.01204") for s in range(1, 9)],
            ("0.012013", "0.012017", "0.012021", "0.012025"), 2.0e6),
    "r075": ([f"a_r075_g0.04350_L8192_s{s}" for s in range(1, 9)] + [f"a_r075_g0.04351_L8192_s{s}" for s in range(1, 5)],
             ("0.043485", "0.043490", "0.043495"), 4.0e6),
}
STATES = {  # cond: (value, physical time, {L: number of states})
    "r1": ("0.04590", 3.0e6, {2048: 32, 4096: 32}),
    "p09": ("0.01202", 5.0e6, {4096: 32, 8192: 16}),
    "r075": ("0.04350", 4.0e6, {4096: 32, 8192: 16}),
}
LADDERS = {  # cond: [(value, physical time, snapshot interval, {L: radii})]
    "r1": [("0.04588", 1.0e6, 5.0e4, {2048: (200, 250, 300, 350), 4096: (200, 250, 300, 350, 450, 600)}),
           ("0.04590", 2.0e6, 5.0e4, {4096: (300, 375, 450, 525, 650, 900)})],
    "p09": [("0.012003", 2.0e6, 1.0e5, {4096: (410, 510, 660, 920), 8192: (920, 1280)}),
            ("0.012008", 2.0e6, 1.0e5, {4096: (610, 770, 990), 8192: (990, 1380, 1910)})],
    "r075": [("0.043475", 4.0e6, 1.0e5, {4096: (480, 600, 780, 1080), 8192: (1080, 1500)}),
             ("0.043480", 4.0e6, 1.0e5, {4096: (650, 810, 1050), 8192: (1050, 1460, 2020)})],
}


def build(test):
    P = B.Plan(test)
    dist = lambda cond, g: abs(float(g) - B.COND[cond]["gstar"])

    if test:        # stand-ins for the states of campaign/final
        P.family("tsrc", 32, 0)
        for cond, g in (("r1", "0.04594"), ("p09", "0.01202"), ("r075", "0.04350")):
            for s in (1, 2):
                P.add("tsrc", f"tsrc_{cond}_s{s}", cond, g, 8192, 1.0e5)

    # ---- experiment 2: flat fronts ---------------------------------------------------------------------
    for cond, (srcs, gs, rt) in BANDS.items():
        fam = f"fb_{cond}"
        src = [f"tsrc_{cond}_s{s}.ckpt" for s in (1, 2)] if test else [FO + x + ".ckpt" for x in srcs]
        P.family(fam, 32, 2 if test else 1, ["tsrc"] if test else [])
        L = P.L(8192)
        for g in (gs if not test else gs[:2]):
            for s, sfile in enumerate(src, 1):
                for tag, y, state in (("a", L // 4, 0), ("b", 3 * L // 4, 1)):
                    P.add(fam, f"{fam}_g{g}_s{s}{tag}", cond, g, 8192, rt, src=sfile,
                          discs=f"band,{y},{L // 4},{state}", order=(s, dist(cond, g)))
            for s in range(1, min(4, len(src)) + 1):
                P.add(fam, f"{fam}_g{g}_twin_s{s}", cond, g, 8192, rt, src=src[s - 1], order=(s + 100, dist(cond, g)))

    # ---- experiment 1: states, discs, twins ------------------------------------------------------------
    for cond, (g, rt, sizes) in STATES.items():
        for L, n in sizes.items():
            fam = f"ss_{cond}_{L}"
            P.family(fam, 16, 1)
            for s in range(1, (n if not test else 2) + 1):
                P.add(fam, f"{fam}_g{g}_s{s}", cond, g, L, rt, order=(s, 0.0), snap_from_rt=rt / 2)
    for cond, lads in LADDERS.items():
        gsrc, _, sizes = STATES[cond]
        fd, ft = f"sd_{cond}", f"stw_{cond}"
        P.family(fd, 16, 2, [f"ss_{cond}_{L}" for L in sizes])
        P.family(ft, 16, 2, [f"ss_{cond}_{L}" for L in sizes])
        for g, rt, snap, bysize in lads:
            for L, radii in bysize.items():
                n = sizes[L] if not test else 2
                Lr, f = P.L(L), P.scale(L)
                for R in (radii if not test else radii[1:2]):
                    for s in range(1, n + 1):
                        P.add(fd, f"{fd}_g{g}_L{L}_R{R}_s{s}", cond, g, L, rt, src=f"ss_{cond}_{L}_g{gsrc}_s{s}.ckpt",
                              discs=B.disc(Lr, R, s % 2, f), order=(s, dist(cond, g)), snap_rt=snap)
                for s in range(1, n + 1):
                    P.add(ft, f"{ft}_g{g}_L{L}_s{s}", cond, g, L, rt, src=f"ss_{cond}_{L}_g{gsrc}_s{s}.ckpt",
                          order=(s, dist(cond, g)), snap_rt=snap)
    return P


B.build = build

if __name__ == "__main__":
    B.main()

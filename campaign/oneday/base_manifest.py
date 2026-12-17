"""Task manifest of the final experiments before submission (GPU backend, dnsim v1.5).

    python3 make_manifest.py            writes manifest.tsv (family, name, args), inits.tsv (family, name,
                                        source state, discs), tasks.tsv (one row per task with its
                                        parameters, for the analysis), families.json (block size of the
                                        block maps, sources and stage of every family) and
                                        rulecheck_tables.txt (one flip table per condition)
    python3 make_manifest.py --test     the same families on 512^2 sites with short times and radii
                                        scaled to the lattice, files *_test.*, for a dry run

Design: reports and the Claude Doc "Day & Night: final experiments before submission" (2026-12-01).

Conditions (flip probability r w(j); T steps are physical time r T):
  r1    p = 1/2, alpha = 1/2, r = 1    w(j) = (1 - p) alpha R(j) + p j / 8 + q [j = 2]   control q
  p09   p = 0.9, alpha = 1/2, r = 1    the same form                                      control q
  eta   second rule, alpha = 1/2       w(j) = alpha R(j) + eta [j in {1, 2, 4, 5}]        control eta
  r075  p = 1/2, alpha = 1/2, r = 3/4  r w(j)                                             control q
Flip tables are built as in campaign/strengthen/make_tasks.py (w_main, w_eta), digit for digit.

Families, by stage.  A family of a later stage starts from final checkpoints of an earlier one, so it is
submitted after that one is complete (prep_init.py refuses a source that is not complete).

 stage 0
  pilot        one short run per condition and lattice size: throughput, storage and pipeline check
 stage 1 (no dependencies)
  h1_quench    H1: stationary states of q = 0.04596 on 16384^2 (series seeds_L16384 of 2026-11-20)
               continued at nine lower q, 8 to 16 runs each: nucleation rate against q* - q
  h2_states    H2: 16 stationary states per q on 8192^2 from random initial conditions (3e6 steps)
  h2_states16  H2: the same on 16384^2 at q = 0.04593 (16) and 0.04594 (8)
  a_p09, a_eta, a_r075        stage A of G1, G2, S1: bulk scan on 8192^2, nine values of the control,
               8 runs, physical time 5e6 (4e6 at r = 3/4), snapshots for S(k)
  a_p09_16, a_eta_16          8 runs on 16384^2 at the two values nearest the reversal
  h3_life      H3: lifetime of the active phase from random initial conditions below the reversal, on
               the lattices too large for the CPU campaigns lifeD, lifeE of ../firstorder: q = 0.04588,
               L = 768 ... 4096, and q = 0.04586, L = 1536 ... 4096; 32 runs, no snapshots, a run ends
               when it is absorbed or at a cap of several expected lifetimes (run with several slots)
 stage 2 (sources: stage 1)
  h2_drop      H2: one absorbing disc per 8192^2 lattice, 16 lattices per (q, R)
  h2_drop16    H2: the same on 16384^2 at q = 0.04593 (16 lattices), 0.04594 and 0.04596 (8)
  h2_act       H2: one active patch in an absorbing background per lattice, 16 per (q, R)
  h2_twin      H2: unseeded continuations of the same states (controls)
  band_p09, band_eta, band_r075   stage A2: a band of an absorbing state (width L / 4) cut into each
               final state of the scan, twice per state (rows L/4 with state 0, 3L/4 with state 1),
               and unseeded twins of four states per value
 stage 3 (added 2026-12-02 from the scans and the bands; numbers in README.md, "Stage 3")
  st_r075_16   eight stationary states at r = 3/4, q = 0.04350, on 16384^2
  lad_C        C = p09, eta, r075: absorbing discs in stationary states on 16384^2 (four, two or one per
               lattice according to the radius, 8 lattices per point): three values below the reversal
               with seven radii from 0.4 to 2.5 times the predicted critical radius, and three radii at
               the reversal and above it
  ladtw_C      unseeded twins of four of those states at every value
  ladact_C     one active patch per 8192^2 lattice at two values above the reversal, five radii
  qn_C         quenches of states from above the reversal to five values below it, four runs each

Order inside a family: run index first, then distance from the reversal, so that an unfinished family
still holds complete groups.  Seeds: numpy SeedSequence with a fixed entropy per family.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RULE = ["--rule", "B3678/S34678"]
RSET = {3, 6, 7, 8}

COND = {
    "r1": dict(kind="main", p=0.5, r=1.0, gstar=0.04594),
    "p09": dict(kind="main", p=0.9, r=1.0, gstar=0.012024),
    "eta": dict(kind="eta", r=1.0, gstar=0.01285),
    "r075": dict(kind="main", p=0.5, r=0.75, gstar=0.043494),
}
FAMILIES = ["pilot", "h1_quench", "h2_states", "h2_states16", "a_p09", "a_p09_16", "a_eta", "a_eta_16", "a_r075",
            "h2_drop", "h2_drop16", "h2_act", "h2_twin", "band_p09", "band_eta", "band_r075", "h3_life",
            "st_r075_16", "lad_p09", "lad_eta", "lad_r075", "ladtw_p09", "ladtw_eta", "ladtw_r075",
            "ladact_p09", "ladact_eta", "ladact_r075", "qn_p09", "qn_eta", "qn_r075",
            "ladact2_p09", "ladact2_p09_16"]
ENTROPY = {f: 2026120100 + i for i, f in enumerate(FAMILIES)}
FO = "fo:"      # prefix of a source in SRC_STATES (config.sh): the series of 2026-11-20


def seeds(entropy, n):
    s = np.random.SeedSequence(entropy).generate_state(n, dtype=np.uint64)
    return [int(x % (10 ** 12)) + 10 ** 11 for x in s]


def w_main(p, alpha, q, r=1.0):
    return [r * ((1 - p) * alpha * (j in RSET) + p * j / 8 + (q if j == 2 else 0.0)) for j in range(9)]


def w_eta(alpha, eta):
    return [0.0 if j == 0 else (alpha if j in RSET else eta) for j in range(9)]


def table(cond, g):
    c = COND[cond]
    w = w_main(c["p"], 0.5, float(g), c["r"]) if c["kind"] == "main" else [c["r"] * x for x in w_eta(0.5, float(g))]
    assert w[0] == 0.0 and all(0.0 <= x <= 1.0 for x in w)
    row0 = ",".join(f"{x:.9g}" for x in w)
    row1 = ",".join(f"{x:.9g}" for x in reversed(w))
    return f"{row0};{row1}"


class Plan:
    def __init__(self, test):
        self.test = test
        self.rows = []       # dicts: family, name, cond, g, L, T, every, snap_every, snap_from, seed, src, discs, order
        self.meta = {}       # family -> dict(block, stage, sources)
        self._sd = {}

    def L(self, L):
        return 512 if self.test else L

    def scale(self, L):      # radii and positions scale with the lattice in a test
        return 512.0 / L if self.test else 1.0

    def seed(self, fam):
        if fam not in self._sd:
            self._sd[fam] = iter(seeds(ENTROPY[fam] + (7 if self.test else 0), 4096))
        return next(self._sd[fam])

    def family(self, fam, block, stage, sources=()):
        self.meta[fam] = dict(block=8 if self.test else block, stage=stage, sources=list(sources))

    def add(self, fam, name, cond, g, L, rt, src="-", discs="-", order=(0, 0.0), snap_rt=1.0e5, snap_from_rt=None,
            every_rt=3000):
        """rt: physical time of the run; snap_rt: physical time between snapshots (None: no snapshots)."""
        r = COND[cond]["r"]
        Lr = self.L(L)
        if self.test:
            T = 2400
            every, snap_every = 100, (600 if snap_rt is not None else None)
            snap_from = snap_every if snap_from_rt is not None else None
            ckpt_every = 1200
        else:
            T = int(round(rt / r))
            every = int(round(every_rt / r))
            snap_every = int(round(snap_rt / r)) if snap_rt is not None else None
            snap_from = int(round(snap_from_rt / r)) if snap_from_rt is not None else None
            ckpt_every = max(every, int(1.0e14 / (Lr * Lr)) // every * every)
        self.rows.append(dict(family=fam, name=name, cond=cond, g=g, L=Lr, r=r, T=T, every=every, snap_every=snap_every,
                              snap_from=snap_from, ckpt_every=ckpt_every, seed=self.seed(fam), src=src, discs=discs,
                              order=order))

    def args(self, t):
        a = RULE + ["--ftab", table(t["cond"], t["g"]), "--L", str(t["L"]), "--T", str(t["T"]),
                    "--every", str(t["every"]), "--ppd", "20"]
        if t["src"] == "-":
            a += ["--stop-absorbed"]
        a += ["--seed", str(t["seed"]), "--out", f"{t['name']}.txt"]
        if t["snap_every"] is not None:
            a += ["--snap", f"{t['name']}.snap", "--snap-every", str(t["snap_every"])]
        if t["snap_from"] is not None:
            a += ["--snap-from", str(t["snap_from"])]
        if t["src"] != "-":
            a += ["--load", f"{t['name']}.init.ckpt"]
        a += ["--ckpt", f"{t['name']}.ckpt", "--ckpt-every", str(t["ckpt_every"]), "--resume"]
        return a


def disc(L, R, state, f):
    return f"{L // 2},{L // 2},{max(8, int(round(R * f)))},{state}"


def build(test):
    P = Plan(test)
    dist = lambda cond, g: abs(float(g) - COND[cond]["gstar"])

    # ---- stage 0: pilot -------------------------------------------------------------------------------
    P.family("pilot", 32, 0)
    P.add("pilot", "pilot_p09_L8192", "p09", "0.01204", 8192, 1.0e5, snap_rt=2.5e4, snap_from_rt=2.5e4)
    P.add("pilot", "pilot_eta_L8192", "eta", "0.01287", 8192, 1.0e5, snap_rt=2.5e4, snap_from_rt=2.5e4)
    P.add("pilot", "pilot_r075_L8192", "r075", "0.04350", 8192, 1.0e5, snap_rt=2.5e4, snap_from_rt=2.5e4)
    if not test:
        P.add("pilot", "pilot_r1_L16384", "r1", "0.04590", 16384, 1.0e5, snap_rt=2.5e4,
              src=FO + "seeds_L16384_r1_q0.04596_L16384_s1.ckpt")

    # ---- stage 1: H2 states (also the sources of the test versions of H1) ---------------------------------
    P.family("h2_states", 32, 1)
    for g in ("0.04590", "0.04592", "0.04594", "0.04596", "0.04598", "0.04600"):
        for s in range(1, 17 if not test else 3):
            P.add("h2_states", f"h2_states_r1_g{g}_L8192_s{s}", "r1", g, 8192, 3.0e6, order=(s, dist("r1", g)),
                  snap_from_rt=1.5e6)
    P.family("h2_states16", 32, 1)
    for g, n in (("0.04593", 16), ("0.04594", 8)):
        for s in range(1, (n if not test else 2) + 1):
            P.add("h2_states16", f"h2_states16_r1_g{g}_L16384_s{s}", "r1", g, 16384, 3.0e6, order=(s, dist("r1", g)),
                  snap_from_rt=1.5e6)

    def st8(g, s):
        return f"h2_states_r1_g{g}_L8192_s{s}.ckpt"

    def st16(g, s):
        if g == "0.04596":
            return st8(g, (s - 1) % 2 + 1) if test else FO + f"seeds_L16384_r1_q{g}_L16384_s{s}.ckpt"
        return f"h2_states16_r1_g{g}_L16384_s{s}.ckpt"

    # ---- stage 1: H1 quenches ---------------------------------------------------------------------------
    P.family("h1_quench", 32, 1, ["h2_states"] if test else [])
    plan = (("0.04590", 16, 1.0e7), ("0.04589", 12, 1.0e7), ("0.04588", 8, 1.0e7), ("0.04587", 8, 8.0e6),
            ("0.04586", 8, 6.0e6), ("0.04585", 8, 4.5e6), ("0.04584", 8, 3.5e6), ("0.04582", 8, 2.5e6),
            ("0.04580", 8, 2.0e6))
    k = 0
    for g, n, rt in plan:
        for s in range(1, (n if not test else 1) + 1):
            k += 1
            P.add("h1_quench", f"h1_quench_r1_g{g}_L16384_s{s}", "r1", g, 16384, rt, src=st16("0.04596", (k - 1) % 16 + 1),
                  order=(s, dist("r1", g)))

    # ---- stage 1: scans of the new conditions --------------------------------------------------------------
    grids = {"p09": [f"{0.01194 + 2e-5 * i:.5f}" for i in range(9)],
             "eta": [f"{0.01277 + 2e-5 * i:.5f}" for i in range(9)],
             "r075": [f"{0.04345 + 1e-5 * i:.5f}" for i in range(9)]}
    near = {"p09": ("0.01202", "0.01204"), "eta": ("0.01285", "0.01287")}
    rt_scan = {"p09": 5.0e6, "eta": 5.0e6, "r075": 4.0e6}
    nscan = 8 if not test else 2
    for cond, gs in grids.items():
        fam = f"a_{cond}"
        P.family(fam, 32, 1)
        for g in (gs if not test else gs[3:6]):
            for s in range(1, nscan + 1):
                P.add(fam, f"{fam}_g{g}_L8192_s{s}", cond, g, 8192, rt_scan[cond], order=(s, dist(cond, g)),
                      snap_from_rt=1.5e6)
    for cond, gs in near.items():
        fam = f"a_{cond}_16"
        P.family(fam, 32, 1)
        for g in gs:
            for s in range(1, nscan + 1):
                P.add(fam, f"{fam}_g{g}_L16384_s{s}", cond, g, 16384, rt_scan[cond], order=(s, dist(cond, g)),
                      snap_from_rt=1.5e6)

    # ---- stage 2: H2 droplets, active patches, twins -------------------------------------------------------
    nl = 16 if not test else 2
    P.family("h2_drop", 16, 2, ["h2_states"])
    drops = (("0.04588", "0.04590", (200, 250, 300, 350, 450, 600), 1.0e6),
             ("0.04590", "0.04590", (300, 375, 450, 525, 650, 900), 2.0e6),
             ("0.04592", "0.04592", (500, 700, 900, 1100, 1300, 1600), 3.0e6))
    for g, gsrc, radii, rt in drops:
        for R in (radii if not test else radii[2:4]):
            for s in range(1, nl + 1):
                P.add("h2_drop", f"h2_drop_r1_g{g}_R{R}_s{s}", "r1", g, 8192, rt, src=st8(gsrc, s),
                      discs=disc(P.L(8192), R, s % 2, P.scale(8192)), order=(s, dist("r1", g)), snap_rt=5.0e4)
    P.family("h2_drop16", 32, 2, ["h2_states16"])
    for g, n, radii in (("0.04593", 16, (1000, 1400, 1900, 2600, 3600)), ("0.04594", 8, (1000, 2000, 3600)),
                        ("0.04596", 8, (1000, 2000, 3600))):
        for R in (radii if not test else radii[:1]):
            for s in range(1, (n if not test else 1) + 1):
                P.add("h2_drop16", f"h2_drop16_r1_g{g}_R{R}_s{s}", "r1", g, 16384, 5.0e6, src=st16(g, s),
                      discs=disc(P.L(16384), R, s % 2, P.scale(16384)), order=(s, dist("r1", g)))
    P.family("h2_act", 16, 2, ["h2_states"])
    # five radii from 0.6 to 1.9 times the critical radius of the fitted law: 868, 439, 294
    for g, radii in (("0.04596", (520, 700, 870, 1200, 1650)), ("0.04598", (260, 350, 440, 600, 830)),
                     ("0.04600", (175, 235, 295, 410, 560))):
        for R in (radii if not test else radii[3:4]):
            for s in range(1, nl + 1):
                P.add("h2_act", f"h2_act_r1_g{g}_R{R}_s{s}", "r1", g, 8192, 2.0e6, src=st8(g, s),
                      discs=disc(P.L(8192), R, 2 + s % 2, P.scale(8192)), order=(s, dist("r1", g)), snap_rt=5.0e4)
    P.family("h2_twin", 16, 2, ["h2_states", "h2_states16"])
    for g, gsrc, rt in (("0.04588", "0.04590", 1.0e6), ("0.04590", "0.04590", 2.0e6), ("0.04592", "0.04592", 3.0e6)):
        for s in range(1, (4 if not test else 1) + 1):
            P.add("h2_twin", f"h2_twin_r1_g{g}_L8192_s{s}", "r1", g, 8192, rt, src=st8(gsrc, s), order=(s, dist("r1", g)),
                  snap_rt=5.0e4)
    for s in range(1, (4 if not test else 1) + 1):
        P.add("h2_twin", f"h2_twin_r1_g0.04593_L16384_s{s}", "r1", "0.04593", 16384, 5.0e6, src=st16("0.04593", s),
              order=(s, dist("r1", "0.04593")))

    # ---- stage 2: bands and twins in the final states of the scans -----------------------------------------
    rt_band = {"p09": 2.0e6, "eta": 2.0e6, "r075": 4.0e6}
    for cond, gs in grids.items():
        fam = f"band_{cond}"
        P.family(fam, 32, 2, [f"a_{cond}"])
        L = P.L(8192)
        for g in (gs if not test else gs[3:6]):
            for s in range(1, nscan + 1):
                src = f"a_{cond}_g{g}_L8192_s{s}.ckpt"
                for tag, y, state in (("a", L // 4, 0), ("b", 3 * L // 4, 1)):
                    P.add(fam, f"{fam}_g{g}_s{s}{tag}", cond, g, 8192, rt_band[cond], src=src,
                          discs=f"band,{y},{L // 4},{state}", order=(s, dist(cond, g)))
            for s in range(1, min(4, nscan) + 1):
                P.add(fam, f"{fam}_g{g}_twin_s{s}", cond, g, 8192, rt_band[cond], src=f"a_{cond}_g{g}_L8192_s{s}.ckpt",
                      order=(s + 100, dist(cond, g)))

    # ---- stage 1: H3, lifetimes on the larger lattices (the smaller ones: ../firstorder lifeD, lifeE) ------
    P.family("h3_life", 32, 1)
    caps = {"0.04588": ((768, 4.0e8), (1024, 6.0e8), (1536, 4.0e8), (2048, 2.5e8), (4096, 8.0e7)),
            "0.04586": ((1536, 5.0e7), (2048, 3.0e7), (4096, 2.0e7))}
    for g, sizes in caps.items():
        for L, cap in (sizes if not test else sizes[:1]):
            for s in range(1, (32 if not test else 2) + 1):
                P.add("h3_life", f"h3_life_q{g}_L{L}_s{s}", "r1", g, L, cap, order=(s, float(L)), snap_rt=None,
                      every_rt=5000)

    # ---- stage 3: ladders, twins, active patches, quenches of the new conditions ------------------------
    P.family("st_r075_16", 32, 1)
    for s in range(1, (8 if not test else 2) + 1):
        P.add("st_r075_16", f"st_r075_16_g0.04350_L16384_s{s}", "r075", "0.04350", 16384, 3.0e6, order=(s, 0.0),
              snap_from_rt=1.5e6)
    have = {t["name"] for t in P.rows}
    MULT = (0.4, 0.6, 0.8, 1.0, 1.3, 1.8, 2.5)
    spec = {
        # reversal 0.012018(1), front slope 17 per step (bands), K = 0.13 assumed
        "p09": dict(src16=[f"a_p09_16_g0.01202_L16384_s{s}.ckpt" for s in range(1, 9)],
                    below=(("0.012003", 510, 2.0e6), ("0.012008", 765, 2.0e6), ("0.012013", 1530, 4.0e6)),
                    at=(("0.01202", 2.0e6), ("0.01203", 2.0e6)),
                    act=(("0.01203", 640), ("0.01204", 350)), act_rt=2.0e6,
                    src8=[f"a_p09_g{g}_L8192_s{s}.ckpt" for g in ("0.01204", "0.01202") for s in range(1, 9)],
                    qsrc=[f"a_p09_16_g0.01202_L16384_s{s}.ckpt" for s in range(1, 9)],
                    quench=(("0.01200", 4.0e6), ("0.01199", 3.0e6), ("0.01198", 2.0e6), ("0.01197", 1.5e6),
                            ("0.01196", 1.0e6))),
        # reversal 0.012850(1), front slope 11.7 per step, K = 0.13 assumed
        "eta": dict(src16=[f"a_eta_16_g0.01285_L16384_s{s}.ckpt" for s in range(1, 9)],
                    below=(("0.012835", 740, 3.0e6), ("0.012840", 1110, 3.0e6), ("0.012845", 2220, 5.0e6)),
                    at=(("0.01285", 3.0e6), ("0.01286", 3.0e6)),
                    act=(("0.01286", 1110), ("0.01287", 555)), act_rt=3.0e6,
                    src8=[f"a_eta_g{g}_L8192_s{s}.ckpt" for g in ("0.01287", "0.01289") for s in range(1, 9)],
                    qsrc=[f"a_eta_16_g0.01287_L16384_s{s}.ckpt" for s in range(1, 9)],
                    quench=(("0.01283", 4.0e6), ("0.01282", 3.0e6), ("0.01281", 2.0e6), ("0.01280", 1.5e6),
                            ("0.01279", 1.0e6))),
        # reversal 0.043494, front slope 10.4 per unit of physical time, K = 0.118 (campaign of November)
        "r075": dict(src16=[f"st_r075_16_g0.04350_L16384_s{s}.ckpt" for s in range(1, 9)],
                     below=(("0.043475", 600, 4.0e6), ("0.043480", 810, 4.0e6), ("0.043485", 1260, 4.0e6)),
                     at=(("0.043495", 4.0e6), ("0.04351", 4.0e6)),
                     act=(("0.04351", 710), ("0.04352", 440)), act_rt=3.0e6,
                     src8=[f"a_r075_g{g}_L8192_s{s}.ckpt" for g in ("0.04351", "0.04352", "0.04350") for s in range(1, 9)],
                     qsrc=[f"st_r075_16_g0.04350_L16384_s{s}.ckpt" for s in range(1, 9)],
                     quench=(("0.04347", 4.0e6), ("0.04346", 4.0e6), ("0.04345", 3.0e6), ("0.04344", 2.0e6),
                             ("0.04343", 2.0e6))),
    }

    def layout(L, R, f):
        """Discs on a lattice of size L: four (states 0 1 1 0) up to R = 1600, two up to 3300, else one."""
        Rs = max(8, int(round(R * f)))
        c4 = [(L // 4, L // 4, 0), (3 * L // 4, L // 4, 1), (L // 4, 3 * L // 4, 1), (3 * L // 4, 3 * L // 4, 0)]
        c = c4 if R <= 1600 else ([c4[0], c4[3][:2] + (1,)] if R <= 3300 else [(L // 2, L // 2, 0)])
        return ";".join(f"{x},{y},{Rs},{st}" for x, y, st in c)

    for cond, sp in spec.items():
        src16 = [x for x in sp["src16"] if x[:-5] in have]
        src8 = [x for x in sp["src8"] if x[:-5] in have]
        qsrc = [x for x in sp["qsrc"] if x[:-5] in have]
        nlat = len(src16) if not test else min(2, len(src16))
        L16, f16 = P.L(16384), P.scale(16384)
        fam = f"lad_{cond}"
        P.family(fam, 32, 3, [src16[0].split("_g")[0]])
        for g, Rc, rt in sp["below"]:
            radii = [int(round(m * Rc / 10.0)) * 10 for m in MULT]
            for R in (radii if not test else radii[3:4]):
                for s in range(1, nlat + 1):
                    P.add(fam, f"{fam}_g{g}_R{R}_s{s}", cond, g, 16384, rt, src=src16[s - 1], discs=layout(L16, R, f16),
                          order=(s, dist(cond, g)))
        for g, rt in sp["at"]:
            for R in ((800, 1600, 3000) if not test else (800,)):
                for s in range(1, min(4, nlat) + 1):
                    P.add(fam, f"{fam}_g{g}_R{R}_s{s}", cond, g, 16384, rt, src=src16[s - 1], discs=layout(L16, R, f16),
                          order=(s + 50, dist(cond, g)))
        fam = f"ladtw_{cond}"
        P.family(fam, 32, 3, [src16[0].split("_g")[0]])
        for g, rt in [(g, rt) for g, _, rt in sp["below"]] + list(sp["at"]):
            for s in range(1, min(4, nlat) + 1):
                P.add(fam, f"{fam}_g{g}_s{s}", cond, g, 16384, rt, src=src16[s - 1], order=(s, dist(cond, g)))
        fam = f"ladact_{cond}"
        P.family(fam, 16, 3, [src8[0].split("_g")[0]])
        for g, Rc in sp["act"]:
            radii = [min(1600, int(round(m * Rc / 10.0)) * 10) for m in (0.6, 0.8, 1.0, 1.4, 1.9)]
            for R in (radii if not test else radii[2:3]):
                for s in range(1, (min(16, len(src8)) if not test else 2) + 1):
                    P.add(fam, f"{fam}_g{g}_R{R}_s{s}", cond, g, 8192, sp["act_rt"], src=src8[s - 1],
                          discs=disc(P.L(8192), R, 2 + s % 2, P.scale(8192)), order=(s, dist(cond, g)), snap_rt=5.0e4)
        fam = f"qn_{cond}"
        P.family(fam, 32, 3, [qsrc[0].split("_g")[0]])
        k = 0
        for g, rt in (sp["quench"] if not test else sp["quench"][:1]):
            for s in range(1, (4 if not test else 1) + 1):
                k += 1
                P.add(fam, f"{fam}_g{g}_s{s}", cond, g, 16384, rt, src=qsrc[(k - 1) % len(qsrc)], order=(s, dist(cond, g)))

    # ---- extension of 2026-12-05: larger active patches at p = 0.9 (the first set stopped at half growing)
    P.family("ladact2_p09", 16, 3, ["a_p09"])
    src8 = [f"a_p09_g{g}_L8192_s{s}.ckpt" for g in ("0.01204", "0.01202") for s in range(1, 9)]
    src8 = [x for x in src8 if x[:-5] in have]
    for R in ((900, 1250, 1700) if not test else (900,)):
        for s in range(1, (len(src8) if not test else 2) + 1):
            P.add("ladact2_p09", f"ladact2_p09_g0.01204_R{R}_s{s}", "p09", "0.01204", 8192, 2.0e6, src=src8[s - 1],
                  discs=disc(P.L(8192), R, 2 + s % 2, P.scale(8192)), order=(s, 0.0), snap_rt=5.0e4)
    P.family("ladact2_p09_16", 32, 3, ["a_p09_16"])
    src16 = [f"a_p09_16_g{g}_L16384_s{s}.ckpt" for g in ("0.01204", "0.01202") for s in range(1, 9)]
    src16 = [x for x in src16 if x[:-5] in have]
    for R in ((1600, 2100, 2800) if not test else (1600,)):
        for s in range(1, (len(src16) if not test else 2) + 1):
            P.add("ladact2_p09_16", f"ladact2_p09_16_g0.01203_R{R}_s{s}", "p09", "0.01203", 16384, 2.0e6, src=src16[s - 1],
                  discs=disc(P.L(16384), R, 2 + s % 2, P.scale(16384)), order=(s, 0.0))
    return P


def main():
    test = "--test" in sys.argv
    P = build(test)
    order = {f: i for i, f in enumerate(FAMILIES)}
    rows = sorted(P.rows, key=lambda t: (order[t["family"]], t["order"]))
    names = [t["name"] for t in rows]
    assert len(set(names)) == len(names), "duplicate task names"
    for a in names:                      # runner.py and reduce_chain.py find the family by the name's prefix
        fam = max((f for f in FAMILIES if a.startswith(f + "_")), key=len)
        assert fam == next(t["family"] for t in rows if t["name"] == a), a
    sfx = "_test" if test else ""
    with open(HERE / f"manifest{sfx}.tsv", "w") as f:
        f.write("family\tname\targs\n")
        for t in rows:
            f.write(f"{t['family']}\t{t['name']}\t{' '.join(P.args(t))}\n")
    with open(HERE / f"inits{sfx}.tsv", "w") as f:
        f.write("family\tname\tsrc\tdiscs\n")
        for t in rows:
            if t["src"] != "-":
                f.write(f"{t['family']}\t{t['name']}\t{t['src']}\t{t['discs']}\n")
    cols = ("family", "name", "cond", "g", "L", "r", "T", "every", "snap_every", "seed", "src", "discs")
    with open(HERE / f"tasks{sfx}.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for t in rows:
            f.write("\t".join(str(t[c]) for c in cols) + "\n")
    with open(HERE / f"families{sfx}.json", "w") as f:
        json.dump(P.meta, f, indent=1)
    with open(HERE / "rulecheck_tables.txt", "w") as f:
        for cond, g in (("r1", "0.04594"), ("p09", "0.01202"), ("eta", "0.01285"), ("r075", "0.04349")):
            f.write(f"{cond}\t{table(cond, g)}\n")
    # summary: tasks, site updates and GPU hours at 5.6e11 site updates per second (H200, 2026-11-20)
    tot = {}
    for t in rows:
        n, u = tot.get(t["family"], (0, 0.0))
        tot[t["family"]] = (n + 1, u + float(t["L"]) ** 2 * t["T"])
    print(f"manifest{sfx}.tsv: {len(rows)} tasks")
    for fam in FAMILIES:
        if fam in tot:
            n, u = tot[fam]
            print(f"  stage {P.meta[fam]['stage']}  {fam:12s} {n:4d} tasks  {u / 5.6e11 / 3600:7.1f} GPU-h")
    print(f"  total {sum(u for _, u in tot.values()) / 5.6e11 / 3600:.0f} GPU-h")


if __name__ == "__main__":
    main()

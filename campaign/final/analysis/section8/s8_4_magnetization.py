"""Section 8, task 4: magnetization of the active phase, and droplets by absorbing state (issue 9).

    python3 s8_4_magnetization.py         # writes s8_4_magnetization.json

A. Bulk runs from random initial conditions (families h2_states*, a_*, st_r075_16), second half of every
   run, m = 2 n - 1 from the time series (n: fraction of live cells):
     <m> over runs with its standard error, the largest |m| of any run, chi = L^2 <m^2>, the Binder
     cumulant U = 1 - <m^4> / (3 <m^2>^2) from the pooled samples (0 for a disordered phase, 2/3 for an
     ordered one), the Ornstein-Zernike chi and xi of S(k) over the same window, and the largest
     staggered magnetization times L (sublattice order would make it grow with L).
   A group is listed as stationary if no run was absorbed and the bond density of the last third is
   within 2% of that of the middle third.
B. Quenches (h1_quench_r1, qn_*): absorbed regions (32 x 32 blocks without an unlike pair, connected,
   periodic) of radius above RDROP at the snapshot with the most such regions among those with absorbed
   fraction below 0.3; state from the fraction of live cells inside (below 0.1: state 0, above 0.9:
   state 1, else "mixed").  Two-sided binomial test of equal numbers per value of g and per condition.
C. Seeded droplets: fraction counted as grown by seeded state, and D with g* and s held at the pooled
   values, by state.
"""
import collections
import math
import re
import sys

import numpy as np
from scipy import ndimage, stats

import s8_common as C

sys.path.insert(0, str(C.OLD)); sys.path.insert(0, str(C.OLD.parent / "gpu"))
from analyze_oz import oz_fit  # noqa: E402
from analyze_quench import periodic_label  # noqa: E402

RDROP = 300.0
res = dict(bulk={}, quench={}, seeded={})

print("== A. magnetization of bulk runs (second half of each run) ==")
print(f"{'family':12s} {'g':>8} {'L':>6} {'n':>2} {'stat':>4} {'rho':>7} {'<m> (1e-4)':>14} {'max|m| (1e-4)':>13} {'chi=L^2<m^2>':>14} {'U':>7} {'chi OZ':>12} {'xi OZ':>10} {'max stag*L':>10}")
G = collections.defaultdict(list)
for f in sorted(C.OUT.glob("*.corr.npz")):
    m = re.match(r"(h2_states16_r1|h2_states_r1|a_p09_16|a_p09|a_eta_16|a_eta|a_r075|st_r075_16)_g([\d.]+)_L(\d+)_s(\d+)", f.name)
    if m:
        G[(m.group(1), m.group(2), int(m.group(3)))].append(f)
for (fam, g, L), files in sorted(G.items()):
    ms, m2, m4, rho, chis, xis, stag, absd, third = [], [], [], [], [], [], [], 0, []
    for f in files:
        txt = str(f).replace(".corr.npz", ".txt")
        ts = np.loadtxt(txt); T = ts[-1, 0]
        absd += int("absorbed 1" in open(txt).read()[-300:])
        h = ts[ts[:, 0] >= T / 2]
        mm = 2 * h[:, 1] - 1
        ms.append(mm.mean()); m2.append((mm ** 2).mean()); m4.append((mm ** 4).mean()); rho.append(h[:, 2].mean())
        third.append((ts[(ts[:, 0] > T / 3) & (ts[:, 0] <= 2 * T / 3), 2].mean(), ts[ts[:, 0] > 2 * T / 3, 2].mean()))
        d = np.load(f); sel = d["t"] >= T / 2
        k = 2 * np.pi * np.arange(1, d["S"].shape[1] + 1) / L
        c, x, _ = oz_fit(k, d["S"][sel].mean(axis=0)); chis.append(c); xis.append(x)
        stag.append(np.abs(d["stag"][sel]).max() * L)
    ms = np.array(ms); n = len(ms)
    ratio = np.mean([a[1] for a in third]) / np.mean([a[0] for a in third])
    stat = absd == 0 and abs(ratio - 1) < 0.02
    U = 1 - np.mean(m4) / (3 * np.mean(m2) ** 2)
    chi = L * L * np.array(m2)
    se = lambda x: float(np.nanstd(x, ddof=1) / math.sqrt(np.isfinite(x).sum()))
    o = dict(n=n, stationary=bool(stat), absorbed=absd, rho=float(np.mean(rho)), m_mean=float(ms.mean()), m_se=se(ms), m_absmax=float(np.abs(ms).max()),
             chi_series=float(chi.mean()), chi_series_se=se(chi), U=float(U), chi_oz=float(np.nanmean(chis)), chi_oz_se=se(np.array(chis)),
             xi_oz=float(np.nanmean(xis)), xi_oz_se=se(np.array(xis)), stag_L=float(max(stag)), late_over_mid=float(ratio))
    res["bulk"][f"{fam}_g{g}_L{L}"] = o
    print(f"{fam:12s} {g:>8} {L:6d} {n:2d} {'yes' if stat else 'no':>4} {o['rho']:.4f} {ms.mean() * 1e4:+6.2f}({o['m_se'] * 1e4:5.2f}) {o['m_absmax'] * 1e4:13.2f} "
          f"{o['chi_series']:8.0f}({o['chi_series_se']:4.0f}) {U:+7.3f} {o['chi_oz']:7.0f}({o['chi_oz_se']:4.0f}) {o['xi_oz']:6.1f}({o['xi_oz_se']:3.1f}) {o['stag_L']:10.2f}")

print(f"\n== B. nucleated droplets by state after a quench (regions of radius above {RDROP:.0f}) ==")
QF = {"r1": "h1_quench_r1", "p09": "qn_p09", "eta": "qn_eta", "r075": "qn_r075"}
for key, fam in QF.items():
    by = collections.defaultdict(lambda: [0, 0, 0, 0])      # g -> state 0, state 1, mixed, runs
    for f in sorted(C.OUT.glob(fam + "_*.blk.npz")):
        g = re.search(r"_g([\d.]+)", f.name).group(1)
        d = np.load(f); b = int(d["block"]); bond = d["bond"]; ones = d["ones"]; nt, n, _ = bond.shape
        if b == 16:
            bond = bond.reshape(nt, n // 2, 2, n // 2, 2).sum(axis=(2, 4), dtype=np.uint32)
            ones = ones.reshape(nt, n // 2, 2, n // 2, 2).sum(axis=(2, 4), dtype=np.uint32); b = 32
        best = None
        for k in range(1, nt):
            ab = bond[k] == 0
            if ab.mean() > 0.3:
                break
            lab = periodic_label(ab)
            ids, cnt = np.unique(lab[lab > 0], return_counts=True)
            big = ids[np.sqrt(cnt * b * b / math.pi) > RDROP]
            if best is None or len(big) > best[0]:
                frac = ndimage.mean(ones[k] / (b * b), lab, big) if len(big) else np.array([])
                best = (len(big), frac)
        frac = np.atleast_1d(best[1]) if best else np.array([])
        by[g][0] += int((frac < 0.1).sum()); by[g][1] += int((frac > 0.9).sum()); by[g][2] += int(((frac >= 0.1) & (frac <= 0.9)).sum()); by[g][3] += 1
    tot = [0, 0, 0]
    print(f"{C.COND[key]['label']} ({fam})")
    res["quench"][key] = {}
    for g in sorted(by, key=float):
        a, bb, mix, nr = by[g]; tot = [tot[0] + a, tot[1] + bb, tot[2] + mix]
        p = stats.binomtest(a, a + bb, 0.5).pvalue if a + bb else float("nan")
        res["quench"][key][g] = dict(state0=a, state1=bb, mixed=mix, runs=nr, p=p)
        print(f"  g = {g}: {nr:2d} runs, state 0: {a:4d}, state 1: {bb:4d}, mixed: {mix:2d}, binomial p = {p:.2f}")
    p = stats.binomtest(tot[0], tot[0] + tot[1], 0.5).pvalue
    res["quench"][key]["all"] = dict(state0=tot[0], state1=tot[1], mixed=tot[2], p=p)
    print(f"  all: state 0: {tot[0]}, state 1: {tot[1]}, mixed: {tot[2]}, binomial p = {p:.2f}")

print("\n== C. seeded droplets by state ==")
import json
g1 = json.load(open(C.HERE / "s8_1_growth_law.json"))
for key, c in C.COND.items():
    gs, s = g1[key]["absorbing"]["gstar"], g1[key]["absorbing"]["s"]
    allr = C.load_all(c["files"]); dr = C.load(c["files"])
    below = [x for x in allr if float(x["q"]) < gs - 1.5e-6]
    out = {}
    for st in (0, 1):
        sub = [x for x in below if x["state"] == st]
        grew = sum(x["R_end"] > x["R_tmin"] and x["vanished_at"] is None for x in sub)
        dsub = [x for x in dr if x["state"] == st]
        f = C.fit1(dsub, 1.0, gs, s); b = C.boot(lambda d: C.fit1(d, 1.0, gs, s), dsub, n=1000)
        out[st] = dict(seeded_below=len(sub), grew=grew, n_rate=len(dsub), D=f["D"], D_int=b["D"])
    t = stats.fisher_exact([[out[0]["grew"], out[0]["seeded_below"] - out[0]["grew"]], [out[1]["grew"], out[1]["seeded_below"] - out[1]["grew"]]])[1]
    dsig = (out[0]["D"] - out[1]["D"]) / math.hypot((out[0]["D_int"][1] - out[0]["D_int"][0]) / 2, (out[1]["D_int"][1] - out[1]["D_int"][0]) / 2)
    res["seeded"][key] = dict(state0=out[0], state1=out[1], fisher_p=t, D_difference_sigma=dsig)
    print(f"{c['label']:22s} below the reversal, grew/seeded: state 0 {out[0]['grew']}/{out[0]['seeded_below']}, state 1 {out[1]['grew']}/{out[1]['seeded_below']} (Fisher p = {t:.2f});  "
          f"D (g*, s fixed): {C.fmt(out[0]['D'], out[0]['D_int'])} against {C.fmt(out[1]['D'], out[1]['D_int'])} ({dsig:+.1f} sigma)")
C.dump(res, C.HERE / "s8_4_magnetization.json")

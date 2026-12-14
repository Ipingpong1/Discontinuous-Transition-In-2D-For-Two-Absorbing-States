"""Issue 12 of the plan: sensitivity of the droplet results to the growth criterion (2026-12-08).

    python3 s8_9_sensitivity.py [--jobs 12]      # writes s8_9_sensitivity.json, .log and the cache s8_9_series.npz

For the absorbing droplets of the four conditions the radius of every droplet is recomputed from the
block maps with analyze_drop.radii (unchanged), once as stored and once with the blocks merged two by
two (block side doubled).  Variants of the criterion "a droplet has grown":

  base      deficit radius at the end above that at t_min, not vanished (the criterion of the paper)
  tmin2     t_min doubled
  tmin05    t_min halved
  rate      slope of the area for t >= t_min positive (a vanished droplet has not grown)
  seeded    deficit radius at the end above the seeded radius
  short     run cut at three quarters of its length
  comp      radius of the connected set of absorbed blocks that holds the centre, end against t_min
  coarse    deficit radius from blocks of twice the side

For each variant: R_50 per value of g (logistic fit of the counts, as s8_1_growth_law.py), the number
of droplets counted as grown at the reversal and above, and, where the rates change (tmin2, tmin05,
short, coarse), the pooled fit y = s (g* - g) R - D.
"""
import argparse
import collections
import contextlib
import io
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

import s8_common as C

sys.dont_write_bytecode = True
sys.path.insert(0, str(C.OLD))
import analyze_drop  # noqa: E402
import carve  # noqa: E402

TASKS = {"r1": [("tasks_h2_drop.tsv", 1e5), ("tasks_h2_drop16.tsv", 2e5)], "p09": [("tasks_lad_p09.tsv", 3e5)],
         "eta": [("tasks_lad_eta.tsv", 3e5)], "r075": [("tasks_lad_r075.tsv", 4e5)]}
CACHE = C.HERE / "s8_9_series.npz"
VARIANTS = ["base", "tmin2", "tmin05", "rate", "seeded", "short", "comp", "coarse"]
REFIT = ["base", "tmin2", "tmin05", "short", "coarse"]


def one(args):
    """Radius series of one run: deficit and component radius as stored, deficit radius with doubled blocks."""
    name, discs = args
    path = C.OUT / f"{name}.blk.npz"
    t, R, Rc, _ = analyze_drop.radii(path, discs)
    orig = np.load

    def coarse_load(p, *a, **k):
        d = orig(p, *a, **k)
        b = d["bond"]
        n = b.shape[1]
        return dict(t=d["t"], bond=b.reshape(b.shape[0], n // 2, 2, n // 2, 2).sum(axis=(2, 4), dtype=np.uint32),
                    block=2 * int(d["block"]), L=d["L"])
    np.load = coarse_load
    try:
        _, R2, _, _ = analyze_drop.radii(path, discs)
    finally:
        np.load = orig
    return name, t, R, Rc, R2


def series(jobs):
    if CACHE.exists():
        z = np.load(CACHE, allow_pickle=True)
        return z["runs"].item()
    todo, meta = [], {}
    for key, lists in TASKS.items():
        for fn, tmin in lists:
            with open(C.AN / fn) as f:
                next(f)
                for line in f:
                    name, g, L, src, T, snap, seed, discs = line.rstrip("\n").split("\t")
                    if discs == "-" or not (C.OUT / f"{name}.blk.npz").exists():
                        continue
                    dl = carve.parse_discs(discs)
                    if dl[0][0] == "band" or dl[0][3] >= 2:
                        continue
                    todo.append((name, dl))
                    meta[name] = dict(cond=key, g=g, tmin=tmin, R0=[d[2] for d in dl], state=[d[3] for d in dl])
    runs = {}
    with ProcessPoolExecutor(jobs) as ex:
        for k, (name, t, R, Rc, R2) in enumerate(ex.map(one, todo, chunksize=4)):
            runs[name] = dict(meta[name], t=t, R=R, Rc=Rc, R2=R2)
            if k % 100 == 0:
                print(f"  {k} / {len(todo)} runs", flush=True)
    np.savez_compressed(CACHE, runs=np.array(runs, dtype=object))
    return runs


def droplet(t, R, tmin, R0, variant, Rc=None):
    """(grown, mean radius, rate (dA/dt) / 2 pi or None) of one droplet under a variant."""
    if variant == "short":
        m = t <= 0.75 * t[-1] + 1
        t, R = t[m], R[m]
        Rc = None if Rc is None else Rc[m]
    tm = {"tmin2": 2 * tmin, "tmin05": 0.5 * tmin}.get(variant, tmin)
    k0 = int(np.argmax(t >= tm))
    alive = R >= 100
    last = len(t) if alive.all() else int(np.argmin(alive))
    vanished = not alive.all()
    sel = np.zeros(len(t), bool)
    sel[k0:last] = True
    rate = Rm = None
    if sel.sum() >= 4:
        rate = float(np.polyfit(t[sel], math.pi * R[sel] ** 2, 1)[0]) / (2 * math.pi)
        Rm = float(R[sel].mean())
    if variant == "rate":
        grown = (rate is not None) and rate > 0 and not vanished
    elif variant == "seeded":
        grown = R[-1] > R0 and not vanished
    elif variant == "comp":
        grown = Rc[-1] > Rc[k0] and Rc[-1] > 0
    else:
        grown = R[-1] > R[k0] and not vanished
    return bool(grown), Rm, rate


def r50(pts):
    """Radius at which half of the droplets grow: logistic in ln R0, maximum likelihood (as s8_1_growth_law.py)."""
    pts = sorted(pts)
    if len(pts) < 3 or all(k == 0 for _, _, k in pts) or all(k == n for _, n, k in pts):
        return None
    R = np.array([p[0] for p in pts]); n = np.array([p[1] for p in pts]); k = np.array([p[2] for p in pts])

    def nll(par):
        z = par[1] * (np.log(R) - par[0])
        return float(np.sum(n * np.logaddexp(0, z) - k * z))
    best = min((minimize(nll, [math.log(R0), w], method="Nelder-Mead") for R0 in (R[len(R) // 2], R[1], R[-2]) for w in (3.0, 8.0)),
               key=lambda o: o.fun)
    grid = np.linspace(best.x[0] - 1.0, best.x[0] + 1.0, 401)
    prof = np.array([minimize(lambda w: nll([m, w[0]]), [best.x[1]], method="Nelder-Mead").fun for m in grid])
    ok = grid[prof < best.fun + 0.5]
    return dict(R50=float(math.exp(best.x[0])), lo=float(math.exp(ok[0])), hi=float(math.exp(ok[-1])))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=12)
    a = ap.parse_args()
    runs = series(a.jobs)
    ref = json.load(open(C.HERE / "s8_1_growth_law.json"))
    res = {}
    for key in TASKS:
        gstar = ref[key]["absorbing"]["gstar"]
        out = res[key] = {}
        mine = {n: r for n, r in runs.items() if r["cond"] == key}
        glist = sorted({r["g"] for r in mine.values()}, key=float)
        print(f"\n== {C.COND[key]['label']}: {len(mine)} runs, {sum(len(r['R0']) for r in mine.values())} droplets ==")
        for v in VARIANTS:
            cnt = collections.defaultdict(lambda: [0, 0])
            drops = []
            for name, r in mine.items():
                for i, R0 in enumerate(r["R0"]):
                    Rser = r["R2"][:, i] if v == "coarse" else r["R"][:, i]
                    grown, Rm, rate = droplet(r["t"], Rser, r["tmin"], R0, v, r["Rc"][:, i])
                    c = cnt[(r["g"], R0)]
                    c[0] += 1; c[1] += int(grown)
                    if rate is not None and Rm >= C.RMIN:
                        drops.append(dict(name=name, g=float(r["g"]), gs=r["g"], R=Rm, y=rate))
            o = out[v] = dict(R50={}, above={})
            for g in glist:
                pts = [(R0, n, k) for (gg, R0), (n, k) in cnt.items() if gg == g]
                if float(g) < gstar - 1.5e-6:
                    o["R50"][g] = r50(pts)
                else:
                    o["above"][g] = [sum(k for _, _, k in pts), sum(n for _, n, _ in pts)]
            if v in REFIT:
                f = C.fit3(drops)
                o["fit"] = dict(s=f["s"], gstar=f["gstar"], D=f["D"], n=len(drops), D_over_s=f["D"] / f["s"])
            line = f"{v:7s} R50: " + "  ".join(f"{g} {o['R50'][g]['R50']:6.0f}" if o["R50"][g] else f"{g}    -  " for g in o["R50"])
            line += "   at/above: " + "  ".join(f"{g} {k}/{n}" for g, (k, n) in o["above"].items())
            if "fit" in o:
                line += f"   fit: s={o['fit']['s']:.2f} g*={o['fit']['gstar']:.7f} D={o['fit']['D']:.3f} D/s={o['fit']['D_over_s']:.5f} n={o['fit']['n']}"
            print(line)
        # ratios to the base criterion
        print("ratio of R50 to base: ")
        for v in VARIANTS[1:]:
            rat = [out[v]["R50"][g]["R50"] / out["base"]["R50"][g]["R50"] for g in out["base"]["R50"]
                   if out[v]["R50"][g] and out["base"]["R50"][g]]
            out[v]["ratio"] = rat
            print(f"  {v:7s} " + "  ".join(f"{x:.3f}" for x in rat))
        # check against the stored counts
        chk = ref[key]["R50"]
        print("check, base against s8_1: " + "  ".join(
            f"{g} {out['base']['R50'][g]['R50']:.0f}/{chk[g]['R50']:.0f}" for g in out["base"]["R50"] if out["base"]["R50"][g] and chk.get(g)))
    C.dump(res, C.HERE / "s8_9_sensitivity.json")


if __name__ == "__main__":
    main()

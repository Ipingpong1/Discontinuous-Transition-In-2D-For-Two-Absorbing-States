"""Pooled analysis of ripple runs at one r: D from the ripple decays (weighted over sets),
Tg from the early growth of long free modes (independent of D), Tg/D from the saturated spectrum.

    python3 pooled.py --r 1 --xi 51 --s 8.05 SET:LAM [SET:LAM ...]
"""
import argparse, glob, json
import numpy as np
from ripple import modes

ap = argparse.ArgumentParser()
ap.add_argument("--r", type=float, required=True); ap.add_argument("--xi", type=float, required=True)
ap.add_argument("--s", type=float, required=True); ap.add_argument("--json")
ap.add_argument("sets", nargs="+")
a = ap.parse_args()
Dset, early, static = [], [], []
for spec in a.sets:
    name, lam = spec.split(":"); lam = int(lam)
    fit = json.load(open(f"out/fit_{name}.json"))
    lo, hi = fit["D_16_84"]; Dset.append((name, fit["D"], (hi - lo) / 2))
    files = sorted(glob.glob(f"out/{name}_s*.edges.npz"))
    S, t = [], None
    for fn in files:
        d = np.load(fn); b, Lx = int(d["block"]), int(d["Lx"])
        if t is None: t = d["t"].astype(float)
        m = min(len(t), len(d["t"])); t = t[:m]
        S.append(np.mean([(b * b / Lx) * np.abs(modes(d[k][:m], b, Lx)) ** 2 for k in ("top", "bot")], axis=0))
    m = min(len(x) for x in S); S = np.array([x[:m] for x in S]); t = t[:m]; tp = a.r * t
    Sm = S.mean(axis=0); Se = S.std(axis=0, ddof=1) / np.sqrt(len(S))
    km = 2 * np.pi * np.arange(Sm.shape[1]) / Lx; n = Lx // lam
    for mm in range(1, Sm.shape[1]):
        if mm % n == 0: continue
        kx = km[mm] * a.xi
        D0 = 0.15
        # early growth: points with 2 D0 k^2 t < 0.5, S = 2 Tg t (+ offset from t = 0 value)
        sel = (2 * D0 * km[mm] ** 2 * tp < 0.5) & (tp > 0)
        if kx <= 0.2 and sel.sum() >= 4:
            y = Sm[sel, mm] - Sm[0, mm]; x = tp[sel]
            Tg = np.sum(x * y) / np.sum(x * x) / 2
            early.append((name, kx, Tg))
        # static: saturated points 2 D0 k^2 t > 4
        sat = 2 * D0 * km[mm] ** 2 * tp > 4
        if 0.2 <= kx <= 0.6 and sat.sum() >= 3:
            static.append((name, kx, km[mm] ** 2 * Sm[sat, mm].mean()))
D = np.array([x[1] for x in Dset]); De = np.array([x[2] for x in Dset])
w = 1 / De ** 2; Dw = np.sum(w * D) / np.sum(w); Dwe = 1 / np.sqrt(np.sum(w))
Tg_e = np.array([x[2] for x in early]); ratio = np.array([x[2] for x in static])
Tg_early = np.median(Tg_e); Tg_early_err = 1.2533 * Tg_e.std(ddof=1) / np.sqrt(len(Tg_e))
TgD = np.median(ratio); TgD_err = 1.2533 * ratio.std(ddof=1) / np.sqrt(len(ratio))
res = dict(r=a.r, D_sets=Dset, D=Dw, D_err=Dwe, Tg_early=Tg_early, Tg_early_err=Tg_early_err, n_early=len(Tg_e),
           Tg_over_D_static=TgD, Tg_over_D_err=TgD_err, n_static=len(ratio), Tg_static=TgD * Dw, s=a.s)
res["B_pred_early"] = np.pi * Dw ** 2 / (Tg_early * a.s)
res["B_pred_static"] = np.pi * Dw / (TgD * a.s)
# error propagation (independent): B ~ D^2/Tg (early), ~ D/(Tg/D) (static)
res["B_pred_early_rel_err"] = float(np.hypot(2 * Dwe / Dw, Tg_early_err / Tg_early))
res["B_pred_static_rel_err"] = float(np.hypot(Dwe / Dw, TgD_err / TgD))
print(json.dumps(res, indent=1, default=float))
print("early Tg by set/kxi:", ", ".join(f"{n[:14]}:{k:.2f}:{v:.1f}" for n, k, v in early))
print("static Tg/D by kxi:", ", ".join(f"{k:.2f}:{v:.0f}" for n, k, v in static))
if a.json:
    json.dump(res, open(a.json, "w"), indent=1, default=float)

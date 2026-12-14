"""Shared loading and fitting code of the Section 8 analyses (2026-12-08).

Data: summaries of ../../../firstorder/drop/analyze_drop.py.  Every droplet with a fitted rate is one
point, y = (dA/dt) / 2 pi against R = mean radius over the fit window.  Growth law for absorbing droplets
(sign = +1) and active patches (sign = -1):

    y = sign * s * (g* - g) * R - D          (per step; g is the control parameter)

Fits are least squares with equal weights.  Intervals are (16%, 84%) percentiles of a bootstrap over
lattices (run names), so that droplets of one lattice stay together.
"""
import collections
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AN = HERE.parent                                   # campaign/final/analysis
OUT = AN.parent / "out"                            # campaign/final/out
OLD = AN.parent.parent / "firstorder" / "drop"     # series of November (old droplets, 24 cut bands)

# condition -> summaries, update probability r, name of the control parameter
COND = {
    "r1": dict(files=[AN / "h2_drop_summary.json", AN / "h2_drop16_summary.json"], r=1.0, label="p = 1/2, r = 1 (H2)"),
    # lad_p09_summary_full.json: reduced again on 2026-12-08 with the run lad_p09_g0.01203_R1600_s2 (resubmitted as
    # job 25770970 and complete), which ../lad_p09_summary.json lacks
    "p09": dict(files=[HERE / "lad_p09_summary_full.json", AN / "ladact2_p09_summary.json"], r=1.0, label="p = 0.9"),
    "eta": dict(files=[AN / "lad_eta_summary.json"], r=1.0, label="second rule"),
    "r075": dict(files=[HERE / "lad_r075_summary_full.json"], r=0.75, label="r = 3/4"),
}
OLD_FILES = [OLD / "drop_summary.json", OLD / "drop3_summary.json", OLD / "dropbig_summary.json"]
RMIN = 200.0
SIGN = {"absorbing": 1.0, "active": -1.0}


def load(files, kind="absorbing", rmin=RMIN, rmax=1e9, gsel=None):
    """Droplets with a rate: dicts name, g, R, y, R0, state, vanished."""
    out = []
    for f in files:
        d = json.load(open(f))
        for x in d["droplets"]:
            if x.get("kind", "absorbing") != kind or "dAdt" not in x or not (rmin <= x["R_mean"] < rmax):
                continue
            g = float(x["q"])
            if gsel is not None and not gsel(g):
                continue
            out.append(dict(name=x["name"], g=g, gs=x["q"], R=x["R_mean"], y=x["dAdt"] / (2 * math.pi), R0=x["R0"],
                            state=x.get("state"), vanished=x.get("vanished_at") is not None))
    return out


def load_all(files, kind="absorbing"):
    """Every seeded droplet (with or without a rate), for the counts."""
    out = []
    for f in files:
        d = json.load(open(f))
        out += [x for x in d["droplets"] if x.get("kind", "absorbing") == kind]
    return out


def load_bands(files):
    """Flat-front speeds of cut bands: dicts name, g, v (one per band, the mean of its two fronts)."""
    out = []
    for f in files:
        d = json.load(open(f))
        for q, v in d.get("flat", {}).items():
            for i, x in enumerate(v["values"]):
                out.append(dict(name=f"{Path(f).name}_band_{q}_{i}", g=float(q), v=x))
    return out


def _arr(dr):
    return (np.array([x["g"] for x in dr]), np.array([x["R"] for x in dr]), np.array([x["y"] for x in dr]))


def fit3(dr, sign=1.0, bands=()):
    """Free s, g*, D.  With bands: one standard deviation per kind, iterated (as fit_drop.py)."""
    g, R, y = _arr(dr)
    g0 = g.mean()
    Ad = np.stack([sign * R, -sign * (g - g0) * R, -np.ones_like(R)], axis=1)
    if not len(bands):
        c, *_ = np.linalg.lstsq(Ad, y, rcond=None)
        return dict(s=c[1], gstar=g0 + c[0] / c[1], D=c[2], rms=float(np.sqrt(np.mean((y - Ad @ c) ** 2))))
    gb = np.array([b["g"] for b in bands]); vb = np.array([b["v"] for b in bands])
    Ab = np.stack([np.ones_like(gb), -(gb - g0), np.zeros_like(gb)], axis=1)
    sd, sb = 0.065, 0.5e-4
    for _ in range(50):
        c, *_ = np.linalg.lstsq(np.vstack([Ad / sd, Ab / sb]), np.concatenate([y / sd, vb / sb]), rcond=None)
        nsd = math.sqrt(np.mean((y - Ad @ c) ** 2)); nsb = math.sqrt(np.mean((vb - Ab @ c) ** 2))
        if abs(nsd - sd) < 1e-9 and abs(nsb - sb) < 1e-12:
            break
        sd, sb = nsd, nsb
    return dict(s=c[1], gstar=g0 + c[0] / c[1], D=c[2], rms=sd, rms_bands=sb)


def fit2(dr, sign, gstar):
    """g* held fixed: free s and D."""
    g, R, y = _arr(dr)
    M = np.stack([sign * (gstar - g) * R, -np.ones_like(R)], axis=1)
    c, *_ = np.linalg.lstsq(M, y, rcond=None)
    return dict(s=c[0], D=c[1])


def fit1(dr, sign, gstar, s):
    """g* and s held fixed: D is the mean of sign s (g* - g) R - y."""
    g, R, y = _arr(dr)
    return dict(D=float(np.mean(sign * s * (gstar - g) * R - y)))


def boot(func, dr, bands=(), n=2000, seed=20261208):
    """(16%, 84%) intervals of the entries of func(droplets[, bands]) by resampling lattices."""
    by = collections.defaultdict(lambda: ([], []))
    for x in dr:
        by[x["name"]][0].append(x)
    for b in bands:
        by[b["name"]][1].append(b)
    names = sorted(by)
    rng = np.random.default_rng(seed)
    acc = collections.defaultdict(list)
    for _ in range(n):
        pick = rng.choice(len(names), len(names))
        d2 = [x for i in pick for x in by[names[i]][0]]
        b2 = [x for i in pick for x in by[names[i]][1]]
        try:
            r = func(d2, b2) if len(bands) else func(d2)
        except Exception:
            continue
        for k, v in r.items():
            if np.isfinite(v):
                acc[k].append(v)
    return {k: [float(np.percentile(v, 16)), float(np.percentile(v, 84))] for k, v in acc.items()}


def perq(dr):
    """Per value of g: y = a R - D (absorbing droplets), with errors from the residuals."""
    out = {}
    for gs in sorted({x["gs"] for x in dr}, key=float):
        sub = [x for x in dr if x["gs"] == gs]
        R = np.array([x["R"] for x in sub]); y = np.array([x["y"] for x in sub])
        if len(sub) < 6 or np.ptp(R) < 200:
            continue
        A = np.stack([R, -np.ones_like(R)], axis=1)
        c, rss, *_ = np.linalg.lstsq(A, y, rcond=None)
        cov = float(rss[0]) / (len(sub) - 2) * np.linalg.inv(A.T @ A)
        out[gs] = dict(a=float(c[0]), a_err=float(math.sqrt(cov[0, 0])), D=float(c[1]), D_err=float(math.sqrt(cov[1, 1])),
                       n=len(sub), lattices=len({x["name"] for x in sub}),
                       Rc=float(c[1] / c[0]) if c[0] != 0 else float("nan"))
    return out


def fmt(x, lo_hi=None, d=3):
    s = f"{x:.{d}f}"
    return s if lo_hi is None else f"{s} [{lo_hi[0]:.{d}f}, {lo_hi[1]:.{d}f}]"


def dump(obj, path):
    def conv(o):
        if isinstance(o, (np.floating, np.integer)):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, Path):
            return str(o)
        raise TypeError(type(o))
    Path(path).write_text(json.dumps(obj, indent=1, default=conv))

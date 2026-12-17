"""Summary figure of the seeded-droplet test: fate against q and seeded radius, with the critical radius.

    python3 fig_fates.py SUMMARY.json [SUMMARY2.json ...] --fit FIT.json --png fig_drop_fates.png

One marker per (q, seeded radius): colour = fraction of the droplets that are larger at the end of the
run than at t_min (droplets that vanished count as not grown), size = number of droplets.  Circles:
absorbing droplets in the active phase; squares: active droplets in the absorbing phase.  Lines: the
critical radius D / (s |q* - q|) of fit_drop.py (the fit uses the absorbing droplets and the flat
fronts only); dashed: q*.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("summaries", nargs="+", type=Path)
ap.add_argument("--fit", type=Path, required=True)
ap.add_argument("--png", type=Path, required=True)
a = ap.parse_args()
fit = json.loads(a.fit.read_text())
s, qs, D = fit["s"], fit["qstar"], fit["D"]
rows = []
for f in a.summaries:
    rows += json.loads(f.read_text())["groups"]
fig, ax = plt.subplots(figsize=(6.8, 5.4))
allrows = rows
for kind, marker in (("absorbing", "o"), ("active", "s")):
    rows = [r for r in allrows if r.get("kind", "absorbing") == kind]
    if not rows:
        continue
    q = np.array([float(r["q"]) for r in rows]); R = np.array([r["R0"] for r in rows])
    frac = np.array([r["grew"] / r["n"] for r in rows]); n = np.array([r["n"] for r in rows])
    sc = ax.scatter(q, R, c=frac, s=30 + 9 * n, cmap="coolwarm_r", vmin=0, vmax=1, edgecolor="k", linewidth=0.5, zorder=3,
                    marker=marker, label="absorbing droplet in the active phase" if kind == "absorbing"
                    else "active droplet in the absorbing phase")
    for r, x, y in zip(rows, q, R):
        ax.annotate(f"{r['grew']}/{r['n']}", (x, y), textcoords="offset points", xytext=(7, -3), fontsize=6.5)
rows = allrows
q = np.array([float(r["q"]) for r in rows])
if any(r.get("kind") == "active" for r in rows):
    qa = np.linspace(qs + 1.5e-6, q.max() + 1e-5, 400)
    ax.plot(qa, D / (s * (qa - qs)), "k:", lw=1.2, label=r"$D/[s(q-q^*)]$ (active droplets)")
qq = np.linspace(q.min() - 1e-5, qs - 1.5e-6, 400)
ax.plot(qq, D / (s * (qs - qq)), "k-", lw=1.2, label=r"$R_c = D/[s(q^*-q)]$" + f", D = {D:.3f}, s = {s:.1f}")
ax.axvline(qs, color="gray", ls="--", lw=0.9, label=f"q* = {qs:.6f}")
ax.set_yscale("log")
ax.set_ylim(150, 7000)
ax.set_xlim(q.min() - 1.2e-5, q.max() + 1.2e-5)
ax.set_xlabel("q")
ax.set_ylabel("seeded radius of the droplet (sites)")
ax.ticklabel_format(axis="x", style="plain", useOffset=False)
plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
fig.colorbar(sc, label="fraction of droplets that grew")
fig.legend(*ax.get_legend_handles_labels(), fontsize=6.5, loc="lower center", ncol=2, markerscale=0.45, frameon=False)
fig.tight_layout(rect=(0, 0.11, 1, 1))
fig.savefig(a.png, dpi=140)

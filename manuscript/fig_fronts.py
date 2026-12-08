"""Bulk density and reversal of planar fronts next to q* at p = alpha = 1/2, r = 1 (figs/fig_flagship).

    python3 fig_fronts.py            plot from figure_data/fronts
    python3 fig_fronts.py --rebuild  first copy the reduced tables from campaign/v3/results/fronts_review, then plot

Panels (a) to (c) of the earlier four-panel figure (tools/v3_figs/fig_flagship.py), drawn in one row from the
same reduced tables; the earlier panel (d), droplets far from q*, is dropped.
(a) Bulk interface density, averaged over 2.5e6-5e6 steps separately for each run, at L = 8192 and 16384.
(b) Velocity of axial fronts at L = 8192 from runs of 1e7 steps, fitted over 5e6-1e7 steps: profile threshold
and slope of the integrated interface density.
(c) Zeros of the front velocity for the stated time windows and sizes and three band directions.
The gray band is q* = 0.045940(4).
"""
import shutil
import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FormatStrFormatter

from figcommon import BASE, CAMPAIGN, provenance, read_csv, save

DATA = BASE / "figure_data" / "fronts"
SRC = CAMPAIGN / "v3" / "results" / "fronts_review"
TABLES = ("bulk_summary", "bulk_runs", "front_points", "front_runs", "front_crossings")
QSTAR, QERR = 0.045940, 4e-6
TEXT = ("run", "normal", "observable", "kind", "estimator", "eligible")


def rebuild():
    DATA.mkdir(parents=True, exist_ok=True)
    for n in TABLES:
        shutil.copy(SRC / f"{n}.csv", DATA / f"{n}.csv")
    provenance(DATA, "Verbatim copies of reduced tables of campaign/v3/results/fronts_review for fig_fronts.py; no simulation or "
                     "reduction is rerun.", [(SRC / f"{n}.csv", "copied whole") for n in TABLES], [f"{n}.csv" for n in TABLES])
    print("rebuilt", DATA)


def table(name):
    return [{k: v if k in TEXT else float(v) for k, v in r.items()} for r in read_csv(DATA / f"{name}.csv")]


def shade(ax, horizontal=False):
    (ax.axhspan if horizontal else ax.axvspan)(QSTAR - QERR, QSTAR + QERR, color="0.80", lw=0, zorder=-5)


def main():
    if "--rebuild" in sys.argv:
        rebuild()
    bulk, bulk_runs, points, runs, crossings = (table(n) for n in TABLES)
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.0, 2.25), gridspec_kw=dict(wspace=0.44, width_ratios=[1, 1, 1.12]))

    for length, color, marker in ((8192, "C0", "o"), (16384, "C3", "s")):
        rows = sorted((r for r in bulk if r["L"] == length), key=lambda r: r["q"])
        ind = [r for r in bulk_runs if r["L"] == length]
        a.scatter([r["q"] for r in ind], [r["mean"] for r in ind], s=5, color=color, alpha=0.3, linewidths=0)
        a.errorbar([r["q"] for r in rows], [r["mean"] for r in rows], [r["sem"] for r in rows], fmt=marker + "-", lw=0.8, mfc="w",
                   color=color, ms=3, capsize=2, label=f"$L={length}$")
    shade(a)
    a.set(xlabel="$q$", ylabel=r"bulk $\rho$", ylim=(0.277, 0.295))
    a.set_xticks([0.04590, 0.04594, 0.04598])
    a.legend(loc="lower right")

    for observable, color, marker, name in (("envelope", "C0", "o", "profile threshold"), ("bond_activity", "C3", "s", "integrated density")):
        def select(row):
            return (row["L"] == 8192 and row["T"] == 1e7 and row["normal"] == "1-0" and row["start"] == 5e6 and row["end"] == 1e7
                    and row["observable"] == observable)
        rows = sorted((r for r in points if select(r)), key=lambda r: r["q"])
        ind = [r for r in runs if select(r)]
        b.scatter([r["q"] for r in ind], [r["v"] * 1e4 for r in ind], s=6, color=color, alpha=0.3, linewidths=0)
        b.errorbar([r["q"] for r in rows], [r["mean"] * 1e4 for r in rows], [r["sem"] * 1e4 for r in rows], fmt=marker + "-", ms=3, mfc="w",
                   color=color, lw=0.8, capsize=2, label=name)
    b.axhline(0, color="0.55", lw=0.6)
    shade(b)
    b.set(xlabel="$q$", ylabel=r"front velocity $v$ ($10^{-4}$)")
    b.set_xticks([0.04593, 0.04594, 0.04595])
    b.legend(loc="upper left", fontsize=5.8, bbox_to_anchor=(0.0, 0.90))

    choices = ((8192, 2e6, 1e6, 2e6), (16384, 2e6, 1e6, 2e6), (8192, 5e6, 3.5e6, 5e6), (8192, 1e7, 5e6, 1e7))
    for normal, color, offset in (("1-0", "C0", -0.14), ("2-1", "C1", 0), ("1-1", "C2", 0.14)):
        for i, choice in enumerate(choices):
            for row in (r for r in crossings if (r["L"], r["T"], r["start"], r["end"]) == choice and r["normal"] == normal
                        and r["observable"] == "envelope"):
                c.errorbar(i + offset, row["estimate"], [[row["estimate"] - row["low"]], [row["high"] - row["estimate"]]], fmt="o", ms=3,
                           color=color, capsize=2, lw=0.8, label=f"({normal.replace('-', ',')})" if i == 0 else None)
                print(f"(c) L = {choice[0]}, window {choice[2]:.1e}-{choice[3]:.1e}, direction {normal}: {row['estimate']:.7f} "
                      f"[{row['low']:.7f}, {row['high']:.7f}]")
    shade(c, horizontal=True)
    c.set(xticks=range(4), xlabel=r"window ($10^6$ steps); $L$", ylabel=r"front crossing $q$", ylim=(0.045915, 0.045968))
    c.set_xticklabels(["1–2;\n8192", "1–2;\n16384", "3.5–5;\n8192", "5–10;\n8192"])
    c.tick_params(axis="x", labelsize=6.0)
    c.yaxis.set_major_formatter(FormatStrFormatter("%.5f"))
    c.legend(loc="upper center", ncol=3, fontsize=5.8, handlelength=1, columnspacing=0.8, handletextpad=0.3)
    for ax in (a, b):
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.5f"))
        ax.tick_params(axis="x", labelsize=6.3)
    for ax, letter, x, y in ((a, "a", 0.05, 0.96), (b, "b", 0.95, 0.06), (c, "c", 0.96, 0.06)):
        ax.text(x, y, f"({letter})", transform=ax.transAxes, ha="left" if x < 0.5 else "right", va="top" if y > 0.5 else "bottom")
    save(fig, "fig_flagship")


if __name__ == "__main__":
    main()

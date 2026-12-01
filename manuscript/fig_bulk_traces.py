"""Rebuild the main-text bulk traces from the accompanying figure_data CSVs.

Requires Python, NumPy, and Matplotlib. Run this file from any directory:
    python fig_bulk_traces.py

Panel (a) uses the same complete four-run groups, interpolated curve records,
and pointwise bootstrap procedure as Supplemental Fig. S5(a). Panel (b)
reuses three first-seed trajectories displayed in Supplemental Fig. S7(a).
No simulation, survival selection, or new statistical analysis is performed.
"""

from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
DATA = HERE / "figure_data"
OUT = HERE / "figs"

matplotlib.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
    "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 6.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.0,
    "lines.markersize": 3.5, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "pdf.fonttype": 42,
})


def read_rows(name):
    with (DATA / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def grouped_curves(rows):
    """Match fig_gpu_v2.grouped_curves, including seed and resample count."""
    runs = defaultdict(list)
    for row in rows:
        runs[row["run"]].append(row)
    if len(runs) != 4:
        raise ValueError("The active panel requires each complete four-run group")
    times = np.unique(np.concatenate([
        [float(row["time"]) for row in records] for records in runs.values()
    ]))
    values = []
    for records in runs.values():
        records.sort(key=lambda row: float(row["time"]))
        t = np.array([float(row["time"]) for row in records])
        rho = np.array([float(row["rho"]) for row in records])
        if t[-1] != 5_000_000 or np.any(np.diff(t) <= 0):
            raise ValueError("Invalid active trajectory coverage")
        values.append(np.interp(times, t, rho))
    values = np.asarray(values)
    rng = np.random.default_rng(1729)
    bootstrap = values[rng.integers(0, len(values), (1000, len(values)))].mean(1)
    low, high = np.quantile(bootstrap, [.025, .975], axis=0)
    return times, values.mean(0), low, high


def main():
    provenance = json.loads((DATA / "bulk_traces_provenance.json").read_text())
    for item in provenance["local_data"]:
        path = HERE / item["path"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != item["sha256"]:
            raise ValueError(f"Data checksum does not match: {path}")

    active = read_rows("bulk_active_curves.csv")
    decay = read_rows("bulk_decay_traces.csv")
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.3))
    fig.subplots_adjust(left=.085, right=.985, bottom=.205, top=.87, wspace=.31)

    for length, color in [(8192, "C3"), (16384, "C4")]:
        selected = [row for row in active if int(row["L"]) == length]
        if any(float(row["q"]) != .04594 for row in selected):
            raise ValueError("The active panel must use q=0.04594")
        t, mean, low, high = grouped_curves(selected)
        shown = t >= 1000
        axes[0].plot(t[shown] / 1e6, mean[shown], color=color, lw=.95,
                     label=rf"$L={length}$")
        axes[0].fill_between(t[shown] / 1e6, low[shown], high[shown],
                             color=color, alpha=.12, lw=0)
    axes[0].set(xlabel=r"$t$ ($10^6$ steps)", ylabel=r"interface density $\rho$",
                xlim=(0, 5), ylim=(.280, .310), title=r"$q=0.04594$")
    axes[0].set_yticks([.280, .285, .290, .295, .300, .305, .310])
    axes[0].legend(loc="upper right", fontsize=6.5)

    for q, color in [(.043605, "C0"), (.044982, "C1"), (.045441, "C2")]:
        selected = [row for row in decay if float(row["q"]) == q]
        if len({row["run"] for row in selected}) != 1:
            raise ValueError("Each decay curve must be one specified trajectory")
        selected.sort(key=lambda row: float(row["time"]))
        t = np.array([float(row["time"]) for row in selected])
        rho = np.array([float(row["rho"]) for row in selected])
        if t[-1] != 300_000 or np.any(np.diff(t) <= 0):
            raise ValueError("Invalid decay trajectory coverage")
        shown = t >= 10
        axes[1].plot(t[shown], rho[shown], color=color, lw=.8,
                     label=rf"${q:.6f}$")
    axes[1].set(xscale="log", xlabel=r"$t$ (steps)",
                ylabel=r"interface density $\rho$", xlim=(10, 3e5),
                ylim=(0, .42), title=r"$L=2048$: individual decay trajectories")
    axes[1].legend(title=r"$q$", title_fontsize=6.5, loc="lower left", fontsize=6.5)
    for ax, letter, x in zip(axes, "ab", [.035, .91]):
        ax.text(x, .95, f"({letter})", transform=ax.transAxes,
                ha="left", va="top", fontsize=8)

    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / "fig_bulk_traces.pdf")
    fig.savefig(OUT / "fig_bulk_traces.png", dpi=200)
    plt.close(fig)
    print("Wrote figs/fig_bulk_traces.pdf and figs/fig_bulk_traces.png")


if __name__ == "__main__":
    main()

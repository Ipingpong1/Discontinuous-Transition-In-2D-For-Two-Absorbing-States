"""Plot the finite-window survey from the archived local reduced tables.

Run from any directory; the output is figs/fig_phase.pdf. The CSVs in
figure_data/phase are copies of campaign/v3/results/phase from the
existing simulation archive. No simulation or fit is rerun.
"""
import csv
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp/dn-v3-matplotlib')

import matplotlib.pyplot as plt
import numpy as np

from pathlib import Path
BASE = Path(__file__).resolve().parent
COL = 3.4
plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
    "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 6.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.0,
    "lines.markersize": 3.5, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "pdf.fonttype": 42,
})

def label(ax, text, x, y):
    ax.text(x, y, text, transform=ax.transAxes, ha="left", va="top", fontsize=8)


result_dir = BASE / 'figure_data' / 'phase'
with (result_dir/'front_thresholds.csv').open() as stream:
    pts = np.array(sorted((float(r['p']), float(r['qstar'])) for r in csv.DictReader(stream)))
with (result_dir/'summary.csv').open() as stream:
    rp = np.array([(float(r['p']), float(r['mean']), float(r['sem'])) for r in csv.DictReader(stream)])

fig, (a, b) = plt.subplots(2, 1, figsize=(COL, 4.1), sharex=True, gridspec_kw=dict(hspace=0.08, height_ratios=[1.4, 1]))
pp = np.linspace(0.75, 1, 50)
a.plot(pp, 0.25 * 0.5 * (1 - pp), "k--", lw=0.8, label=r"$0.25\,\alpha(1-p)$")
survey = (pts[:, 0] > 0) & (pts[:, 0] < .99)
endpoint = pts[:, 0] >= .99
a.plot(pts[survey, 0], pts[survey, 1], "o-", color="C0", ms=3.5, label="finite-window strip survey")
a.plot(pts[endpoint, 0], pts[endpoint, 1], 'D', color='#a64b00', mfc='w',
       ms=4.5, label=r'short-horizon $p\geq0.99$ estimates')
a.plot(pts[pts[:, 0] == 0, 0], pts[pts[:, 0] == 0, 1], "o", color="C0", mfc="w", ms=3.5, label=r"$p=0$ reference")
a.set(ylabel=r"$q^*$", ylim=(0, 0.056))
a.text(0.02, 0.003, "observed coarsening", fontsize=6.5, color="0.3")
a.text(0.36, 0.051, "observed activity", fontsize=6.5, color="0.3")
a.legend(fontsize=5.6, loc="lower left", bbox_to_anchor=(0.02, 0.07))
label(a, "(a)", x=0.03, y=0.95)
endpoint_bulk = rp[:, 0] >= .99
b.errorbar(rp[~endpoint_bulk, 0], rp[~endpoint_bulk, 1], rp[~endpoint_bulk, 2],
           fmt='s', color='C3', ms=3.5, capsize=1.2)
b.errorbar(rp[endpoint_bulk, 0], rp[endpoint_bulk, 1], rp[endpoint_bulk, 2],
           fmt='D', color='#a64b00', mfc='w', ms=4.5, capsize=1.2)
b.text(.04, .08, 'open diamonds: short-horizon endpoint survey',
       transform=b.transAxes, fontsize=5.7, color='#a64b00')
b.set(xlabel=r"voter fraction $p$", ylabel=r"$\rho$ at $q\gtrsim q^*$", ylim=(0, 0.4), xlim=(-0.02, 1.02))
label(b, "(b)", x=0.03, y=0.92)
for extension in ('pdf', 'png'):
    fig.savefig(BASE / 'figs' / f'fig_phase.{extension}',
                **({'dpi': 200} if extension == 'png' else {}))

"""Shared style and bookkeeping of the figure scripts written for the unified manuscript (2026-12-08).

Every script plots from figure_data/<name>/ and, with --rebuild, first refreshes that folder from the
campaign directories and records the sources with their checksums in provenance.json.
"""
import csv
import hashlib
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/dn-v3-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent
CAMPAIGN = Path.home() / "Desktop" / "dn" / "campaign"
FINAL = CAMPAIGN / "final"
S8 = FINAL / "analysis" / "section8"

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
    "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 6.3,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.0,
    "lines.markersize": 3.5, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "pdf.fonttype": 42,
})

# the four conditions: key of the Section 8 analyses, label, symbol of the control parameter, colour, marker
CONDITIONS = {
    "r1": dict(label=r"rule V, $p=1/2$", short=r"$p=1/2$", g=r"q", color="C0", marker="o", r=1.0),
    "p09": dict(label=r"rule V, $p=0.9$", short=r"$p=0.9$", g=r"q", color="C1", marker="s", r=1.0),
    "eta": dict(label=r"rule U", short=r"rule U", g=r"\eta", color="C2", marker="^", r=1.0),
    "r075": dict(label=r"rule V, $p=1/2$, $r=3/4$", short=r"$r=3/4$", g=r"q", color="C3", marker="D", r=0.75),
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def provenance(data, description, sources, names):
    """sources: list of (path, what was extracted); names: files written to the data folder."""
    (data / "provenance.json").write_text(json.dumps(dict(
        description=description,
        sources=[dict(path=str(p), sha256=sha256(p), extracted=w) for p, w in sources],
        local_data=[dict(path=f"figure_data/{data.name}/{n}", sha256=sha256(data / n)) for n in names]), indent=1) + "\n")


def save(fig, name, images=()):
    (BASE / "figs").mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        for im in images:       # pdf: block maps embedded as they are; png: resampled to the pixel grid
            im.set_interpolation("none" if ext == "pdf" else "antialiased")
        fig.savefig(BASE / "figs" / f"{name}.{ext}", **({"dpi": 220} if ext == "png" else {}))
    print("wrote figs/" + name)

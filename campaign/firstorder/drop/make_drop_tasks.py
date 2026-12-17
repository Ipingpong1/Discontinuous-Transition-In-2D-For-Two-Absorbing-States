"""Task lists of the seeded-droplet test (test 5) and of the workstation quenches (test 4).

    python3 make_drop_tasks.py      writes tasks_drop.tsv, tasks_drop2.tsv, tasks_quench.tsv

Seeded droplets: the initial state is a stationary state of the active phase (final checkpoint,
t = 5e6, of a run of the scan scan_L8192 at the same q; at q = 0.04588, where the scan ends with
spontaneous droplets, and at q = 0.04593, which the scan does not hold, a state of the neighbouring
q) into which discs of radius R of an absorbing state are cut.  Lattice 8192^2.  Up to four discs
per lattice, at (L/4, L/4), (3L/4, L/4), (L/4, 3L/4), (3L/4, 3L/4) with states 0, 1, 1, 0; two on
the diagonal for R = 2100; one in the centre for R = 2800.

Prediction to test (README, "Critical-droplet scale"): planar front speed v(q) = 7.6 (q - 0.045938)
sites per step (campaign/v2) and curvature coefficient D = 0.207 (v2, active droplets far above
the reversal) give a critical radius D / |v| = 470, 710, 1500 sites at q = 0.04588, 0.04590, 0.04592;
at and above the reversal every absorbing droplet should shrink.

Quenches: the same stationary states at q = 0.04596 without discs, run at a lower q.
"""
import hashlib
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
L = 8192
C4 = [(L // 4, L // 4, 0), (3 * L // 4, L // 4, 1), (L // 4, 3 * L // 4, 1), (3 * L // 4, 3 * L // 4, 0)]
C2 = [(L // 4, L // 4, 0), (3 * L // 4, 3 * L // 4, 1)]
C1 = [(L // 2, L // 2, 0)]


def discs(R):
    c = C4 if R <= 1500 else C2 if R <= 2100 else C1
    return ";".join(f"{x},{y},{R},{s}" for x, y, s in c)


FIRST = {}       # seeds of the first list by task name: a task repeated in a later list is the same run


def write(path, rows, entropy, by_name=False):
    """Seeds: by row for the first list (as it was run); from the task name for the later lists, so
    that reordering or extending a list never changes a run."""
    seeds = np.random.SeedSequence(entropy).generate_state(len(rows), dtype=np.uint64)
    with open(path, "w") as f:
        f.write("name\tq\tL\tsrc\tT\tsnap_every\tseed\tdiscs\n")
        for (name, q, src, T, snap, d), s in zip(rows, seeds):
            seed = int(s % 10**12) + 10**11
            if by_name:
                h = int.from_bytes(hashlib.sha256(f"{entropy}:{name}".encode()).digest()[:8], "little")
                seed = FIRST.get(name, h % 10**12 + 10**11)
            else:
                FIRST[name] = seed
            f.write(f"{name}\t{q}\t{L}\t{src}\t{T}\t{snap}\t{seed}\t{d}\n")
    print(path.name, len(rows), "tasks,", sum(r[3] for r in rows) / 1e6, "x 1e6 steps")


def drop_rows(plan, tag=""):
    rows, used = [], {}
    for q, qsrc, T, radii in plan:
        for R in radii:
            k = used.get(qsrc, 0) % 8 + 1
            used[qsrc] = used.get(qsrc, 0) + 1
            rows.append((f"drop{tag}_q{q}_R{R}", q, f"scan_L8192_r1_q{qsrc}_L8192_s{k}.ckpt", T, 50000, discs(R)))
    return rows


# first pass, most informative first
plan1 = [
    ("0.04590", "0.04590", 1500000, [500, 1000, 700, 1400, 350]),
    ("0.04592", "0.04592", 2000000, [1100, 2100, 1500, 700, 2800]),
    ("0.04594", "0.04594", 1500000, [1000, 1400, 700]),
    ("0.04588", "0.04590", 800000, [400, 600, 250, 900]),
    ("0.04596", "0.04596", 1000000, [1000]),
    ("0.04600", "0.04600", 600000, [1000]),
]
write(HERE / "tasks_drop.tsv", drop_rows(plan1), 2026112110)



def grid(n, R):
    """n x n droplets of radius R, states alternating like a chessboard."""
    return ";".join(f"{int((i + 0.5) * L / n)},{int((j + 0.5) * L / n)},{R},{(i + j) % 2}" for j in range(n) for i in range(n))


BANDS = f"band,{L // 4},2000,0;band,{3 * L // 4},2000,1"       # two bands of width 2000: four flat fronts


def src(q, k):
    return f"scan_L8192_r1_q{q}_L8192_s{(k - 1) % 8 + 1}.ckpt"


# Second list, written after the first results at q = 0.04590 (droplets of radius 500 mostly grow and
# change shape strongly, so the critical radius lies below the 710 predicted and many droplets per
# point are needed): flat bands for the front speed in the same setting, smaller radii with 3 x 3
# or 4 x 4 droplets per lattice, and the remaining tasks of the first list (same names, so that
# finished ones are skipped).  Rows: name, q, source, T, snapshot interval, discs.
def second():
    rows = []
    def band(q, qsrc, k, T=1000000):
        rows.append((f"band_q{q}", q, src(qsrc, k), T, 50000, BANDS))
    def drop(q, qsrc, k, R, T, n=None, tag=""):
        d = discs(R) if n is None else grid(n, R)
        rows.append((f"drop{tag}_q{q}_R{R}", q, src(qsrc, k), T, 50000, d))
    return rows, band, drop


rows2, band, drop = second()
# flat fronts first (precise front speed a(q)), then many small and medium droplets per lattice
# (the scatter of (dA/dt) / 2 pi is about 0.09 per droplet whatever the radius, so the curvature
# coefficient D needs numbers), then the larger radii of the first list
band("0.04590", "0.04590", 6)
band("0.04592", "0.04592", 6)
band("0.04594", "0.04594", 6)
drop("0.04590", "0.04590", 7, 250, 1500000, n=4)
drop("0.04590", "0.04590", 8, 350, 1500000, n=4, tag="B")
drop("0.04592", "0.04592", 7, 350, 1500000, n=4)
drop("0.04592", "0.04592", 8, 500, 1500000, n=3)
drop("0.04592", "0.04592", 4, 700, 2000000)           # first list
drop("0.04592", "0.04592", 1, 1100, 2000000)          # first list
drop("0.04594", "0.04594", 7, 500, 1500000, n=3)
drop("0.04594", "0.04594", 3, 700, 1500000)           # first list
drop("0.04594", "0.04594", 1, 1000, 1500000)          # first list
band("0.04588", "0.04590", 5)
band("0.04596", "0.04596", 6)
drop("0.04588", "0.04590", 8, 250, 800000, n=4, tag="B")
drop("0.04588", "0.04590", 6, 400, 800000)            # first list
drop("0.04588", "0.04590", 7, 600, 800000)            # first list
drop("0.04596", "0.04596", 1, 1000, 1000000)          # first list
drop("0.04596", "0.04596", 7, 500, 1000000, n=3)
drop("0.04600", "0.04600", 1, 1000, 600000)           # first list
drop("0.04590", "0.04590", 1, 500, 1500000, n=3, tag="B")
drop("0.04590", "0.04590", 2, 700, 1500000, n=3, tag="B")
drop("0.04592", "0.04592", 3, 1500, 2000000)          # first list
drop("0.04594", "0.04594", 2, 1400, 1500000)          # first list
band("0.04593", "0.04594", 7)
band("0.04598", "0.04598", 6)
band("0.04600", "0.04600", 6)
drop("0.04593", "0.04592", 5, 700, 2000000, n=3)
drop("0.04593", "0.04594", 8, 1500, 2000000)
write(HERE / "tasks_drop2.tsv", rows2, 2026112111, by_name=True)

# Third list (runs after the second, until the time limit): more droplets near the critical radii,
# second bands on other background states, small droplets at and around the reversal.
rows3, band3, drop3 = second()
# mirror test above the reversal: discs of the stationary active state kept, everything else set to
# the absorbing state 0 (state code 2).  With the law of the absorbing droplets an active droplet of
# radius R changes at -a(q) - D / R, so it should grow only above D / |a(q)|: about 280 sites at
# q = 0.04600, 420 at 0.04598, 800 at 0.04596.
def active(q, k, R, T, n):
    d = ";".join(f"{int((i + 0.5) * L / n)},{int((j + 0.5) * L / n)},{R},2" for j in range(n) for i in range(n))
    rows3.append((f"act_q{q}_R{R}", q, src(q, k), T, 50000, d))


active("0.04600", 2, 450, 1000000, 3)
active("0.04600", 3, 200, 600000, 4)
active("0.04598", 2, 650, 1000000, 3)
active("0.04598", 3, 300, 800000, 4)
active("0.04596", 2, 500, 1000000, 3)
drop3("0.04592", "0.04592", 2, 900, 2000000, n=3)
drop3("0.04590", "0.04590", 3, 450, 2000000, n=4)
rows3.append(("bandB_q0.04592", "0.04592", src("0.04592", 5), 1500000, 50000, BANDS))
rows3.append(("bandB_q0.04594", "0.04594", src("0.04594", 4), 1500000, 50000, BANDS))
rows3.append(("bandB_q0.04590", "0.04590", src("0.04590", 4), 1500000, 50000, BANDS))
drop3("0.04592", "0.04592", 6, 700, 2000000, n=3, tag="B")
drop3("0.04592", "0.04592", 1, 1200, 2000000)
drop3("0.04594", "0.04594", 5, 350, 1000000, n=4)
drop3("0.04588", "0.04590", 2, 350, 800000, n=4)
drop3("0.04593", "0.04592", 4, 1100, 2000000)
rows3.append(("bandB_q0.04596", "0.04596", src("0.04596", 3), 1500000, 50000, BANDS))
drop3("0.04596", "0.04596", 5, 350, 600000, n=4)
write(HERE / "tasks_drop3.tsv", rows3, 2026112113, by_name=True)

# Fourth list (last 15 minutes): repeats at q = 0.04592 on other background states, because the four
# droplets of radius 1200 of the third list shrank where the pooled law predicts slow growth.
rows4, band4, drop4 = second()
drop4("0.04592", "0.04592", 5, 1200, 1600000, tag="B")
drop4("0.04592", "0.04592", 2, 1100, 1600000, tag="B")
write(HERE / "tasks_drop4.tsv", rows4, 2026112114, by_name=True)

# Fifth list (last minutes of the window): active patches seeded at the critical radii that the
# pooled law predicts above the reversal (437 sites at q = 0.04598, 292 at q = 0.04600), 4 x 4 each.
rows5 = []
for q, k, R, T in (("0.04598", 4, 450, 1000000), ("0.04600", 4, 300, 800000)):
    d = ";".join(f"{int((i + 0.5) * L / 4)},{int((j + 0.5) * L / 4)},{R},2" for j in range(4) for i in range(4))
    rows5.append((f"act_q{q}_R{R}", q, src(q, k), T, 50000, d))
write(HERE / "tasks_drop5.tsv", rows5, 2026112115, by_name=True)

# quenches from the stationary state at q = 0.04596 (no discs); the cluster batch gpu2 does this on
# 16384^2, so this list is a reserve
rowsq = []
for s in (1, 2):
    for q, T in (("0.04586", 3000000), ("0.04584", 2500000), ("0.04582", 2000000), ("0.04580", 1500000)):
        rowsq.append((f"quench_q{q}_s{s}", q, f"scan_L8192_r1_q0.04596_L8192_s{s}.ckpt", T, 50000, "-"))
write(HERE / "tasks_quench.tsv", rowsq, 2026112112, by_name=True)

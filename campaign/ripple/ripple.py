"""Ripple test: curvature coefficient D and front noise Tg of the active/absorbing front.

A band of an absorbing state is cut into a stationary active state; both of its edges are
displaced by A cos(2 pi x / lam).  The ripple decays as exp(-D k^2 t) (k = 2 pi / lam), which
gives D without needing q* to high precision (a planar drift only moves the band as a whole).
The other Fourier modes of the two edges start flat and grow by noise as
S_m(t) = (Tg / (D k_m^2)) (1 - exp(-2 D k_m^2 t)) (Edwards-Wilkinson), which gives Tg, the noise
strength of the front in c_tot = c - D kappa + sqrt(2 Tg) xi (Lequin, Biroli, Scalliet,
arXiv:2608.05251).  Their 2D barrier is U_c / T = pi D^2 / (Tg c), so with c = s (q* - q) the
nucleation coefficient is B = pi D^2 / (Tg s).

    python3 ripple.py ftab Q R                       flip table for dnsim --ftab (p = alpha = 1/2)
    python3 ripple.py carve SRC.ckpt DST.ckpt --y0 Y0 --ly LY --band W --lam LAM --amp A [--state 0]
    python3 ripple.py reduce RUN.snap --init DST.ckpt [--block 16] [--delete]
    python3 ripple.py fit 'out/NAME_*.edges.npz' --r R --lam LAM [--s S] [--tmin F]

carve: rows [Y0, Y0 + LY) of SRC (all Lx columns; the cut seam between the last and first row is
covered by the band, which is centred on row 0 of the result).  Edges at y = +-W/2 + A cos(k x)
relative to row 0.  Checkpoint layout as in ../final/carve.py; time is reset to 0.
reduce: per snapshot, unlike nearest-neighbour bonds (east, south) per block of b x b sites; per
column of blocks the two edges are where the block activity crosses half of the bulk level, scanned
outward from row 0 and interpolated linearly.  Output RUN.edges.npz: t (steps), top, bot (n, Lx/b)
signed edge rows relative to row 0, block, Lx, Ly.
"""
import argparse
import glob
import json
import os
import sys
from pathlib import Path

import numpy as np

RSET = {3, 6, 7, 8}


def ftab(q, r, p=0.5, alpha=0.5):
    w = [0.0 if j == 0 else r * ((1 - p) * alpha * (j in RSET) + p * j / 8 + q * (j == 2)) for j in range(9)]
    assert all(0.0 <= x <= 1.0 for x in w)
    row0 = ",".join(f"{x:.10g}" for x in w)
    row1 = ",".join(f"{x:.10g}" for x in reversed(w))
    return f"{row0};{row1}"


def read_ckpt(path):
    with open(path, "rb") as f:
        magic = f.read(8)
        Lx, Ly, t = (int(x) for x in np.frombuffer(f.read(24), dtype="<u8"))
        bits = np.unpackbits(np.frombuffer(f.read(Lx * Ly // 8), dtype=np.uint8), bitorder="little")
    return magic, bits.reshape(Ly, Lx).copy(), t


def write_ckpt(path, magic, g, t):
    Ly, Lx = g.shape
    tmp = str(path) + ".tmp"
    with open(tmp, "wb") as f:
        f.write(magic)
        f.write(np.array([Lx, Ly, t], dtype="<u8").tobytes())
        f.write(np.packbits(g.ravel(), bitorder="little").tobytes())
    os.replace(tmp, path)


def carve(a):
    # SRC may be several checkpoints joined by '+': they are stacked vertically (same Lx); the seams
    # are at row 0 (inside the band) and at the joins (inside the active slab, where they heal).
    parts = [read_ckpt(p) for p in a.src.split("+")]
    magic = parts[0][0]
    g = np.vstack([p[1] for p in parts])
    g = g[a.y0:a.y0 + a.ly].copy()
    Ly, Lx = g.shape
    assert Ly == a.ly, "source has too few rows"
    x = np.arange(Lx)
    disp = a.amp * np.cos(2 * np.pi * x / a.lam)
    y = np.arange(Ly)
    ys = np.where(y < Ly // 2, y, y - Ly)          # signed row relative to row 0
    inside = np.abs(ys[:, None] - disp[None, :]) <= a.band / 2.0
    g[inside] = a.state
    write_ckpt(a.dst, magic, g, 0)
    print(f"{a.dst}: {Lx} x {Ly}, band {a.band}, lam {a.lam}, amp {a.amp}, absorbing fraction {inside.mean():.3f}")


def block_activity(g, b):
    Ly, Lx = g.shape
    unlike = (g != np.roll(g, -1, axis=1)).astype(np.uint8) + (g != np.roll(g, -1, axis=0))
    return unlike.reshape(Ly // b, b, Lx // b, b).sum(axis=(1, 3), dtype=np.uint32) / (2.0 * b * b)


def edges(act, b):
    """Signed rows (relative to row 0) of the upper and lower band edges for each column of blocks."""
    ny, nx = act.shape
    act = np.roll(act, ny // 2, axis=0)            # row 0 of the lattice -> block index ny // 2
    bulk = np.median(act[act > 0.05]) if np.any(act > 0.05) else 0.0
    thr = 0.5 * bulk
    c = ny // 2
    top = np.full(nx, np.nan)
    bot = np.full(nx, np.nan)
    yc = (np.arange(ny) - c) * b + (b - 1) / 2.0     # signed row of block centres (block c covers rows 0..b-1)
    for i in range(nx):
        col = act[:, i]
        if col[c] >= thr:                            # band absent at the centre: search the nearest quiet block
            q = np.nonzero(col < thr)[0]
            if q.size == 0:
                continue
            cc = q[np.argmin(np.abs(q - c))]
        else:
            cc = c
        up = np.nonzero(col[cc:] >= thr)[0]
        if up.size:
            j = cc + up[0]
            a0, a1 = col[j - 1], col[j]
            top[i] = yc[j - 1] + (thr - a0) / (a1 - a0) * b
        dn = np.nonzero(col[:cc + 1][::-1] >= thr)[0]
        if dn.size:
            j = cc - dn[0]
            a0, a1 = col[j + 1], col[j]
            bot[i] = yc[j + 1] - (thr - a0) / (a1 - a0) * b
    return top, bot, bulk


def iter_snaps(path, Lx, Ly):
    nbytes = Lx * Ly // 8
    rec = 8 + nbytes
    n = os.path.getsize(path) // rec
    with open(path, "rb") as f:
        for _ in range(n):
            t = int(np.frombuffer(f.read(8), dtype="<u8")[0])
            g = np.unpackbits(np.frombuffer(f.read(nbytes), dtype=np.uint8), bitorder="little").reshape(Ly, Lx)
            yield t, g


def reduce(a):
    _, g0, t0 = read_ckpt(a.init)
    Ly, Lx = g0.shape
    b = a.block
    ts, tops, bots, bulks = [], [], [], []
    for t, g in [(t0, g0)] + list(iter_snaps(a.snap, Lx, Ly)):
        if ts and t <= ts[-1]:
            continue
        top, bot, bulk = edges(block_activity(g, b), b)
        ts.append(t); tops.append(top); bots.append(bot); bulks.append(bulk)
    out = Path(str(a.snap).replace(".snap", ".edges.npz"))
    np.savez_compressed(str(out) + ".tmp.npz", t=np.array(ts, dtype=np.int64), top=np.array(tops),
                        bot=np.array(bots), bulk=np.array(bulks), block=b, Lx=Lx, Ly=Ly)
    os.replace(str(out) + ".tmp.npz", out)
    print(f"{a.snap}: {len(ts)} records -> {out.name}; nan edges {np.isnan(np.array(tops)).mean():.4f}")
    if a.delete:
        os.remove(a.snap)


def modes(h, b, Lx):
    """FFT of edge profiles h (n, N) with NaNs filled by interpolation; returns complex (n, N//2+1)."""
    h = h.copy()
    for row in h:
        bad = np.isnan(row)
        if bad.any() and (~bad).sum() > 2:
            xs = np.arange(row.size)
            row[bad] = np.interp(xs[bad], xs[~bad], row[~bad], period=row.size)
    return np.fft.rfft(h, axis=1)


def fit(a):
    files = sorted(glob.glob(a.pattern))
    if not files:
        sys.exit("no files")
    amps, specs, t = [], [], None
    for fn in files:
        d = np.load(fn)
        b, Lx = int(d["block"]), int(d["Lx"])
        N = Lx // b
        n = Lx // a.lam
        if t is None:
            t = d["t"].astype(float)
        m = min(len(t), len(d["t"]))
        t = t[:m]
        run_a, run_s = [], []
        for key in ("top", "bot"):
            F = modes(d[key][:m], b, Lx)
            run_a.append(2.0 * F[:, n].real / N)                 # cos amplitude of the ripple mode
            run_s.append((b * b / Lx) * np.abs(F) ** 2)          # S(k_m) per mode
        amps.append(np.mean(run_a, axis=0))
        specs.append(np.mean(run_s, axis=0))
    m = min(len(x) for x in amps)
    amps = np.array([x[:m] for x in amps]); specs = np.array([x[:m] for x in specs]); t = t[:m]
    tp = a.r * t                                                  # physical time
    k = 2 * np.pi / a.lam
    A = amps.mean(axis=0)
    Aerr = amps.std(axis=0, ddof=1) / np.sqrt(len(amps))

    def decay_fit(Ar, Ae, sel):
        # weighted least squares on A = A0 exp(-g t) (linearised in log with propagated errors)
        y = np.log(np.clip(Ar[sel], 1e-9, None)); w = (np.clip(Ar[sel], 1e-9, None) / np.clip(Ae[sel], 1e-9, None)) ** 2
        X = np.vstack([np.ones(sel.sum()), -tp[sel]]).T
        W = np.diag(w)
        beta = np.linalg.solve(X.T @ W @ X, X.T @ W @ y)
        return np.exp(beta[0]), beta[1]

    tau = 1.0 / (0.15 * k * k)
    sel = (tp >= a.tmin * tau) & (A > 3 * Aerr) & (tp > 0)
    A0, gam = decay_fit(A, Aerr, sel)
    D = gam / k ** 2
    # bootstrap over runs
    rng = np.random.default_rng(1)
    Ds = []
    for _ in range(400):
        idx = rng.integers(0, len(amps), len(amps))
        Ab = amps[idx].mean(axis=0); Abe = amps[idx].std(axis=0, ddof=1) / np.sqrt(len(idx))
        s2 = (tp >= a.tmin * tau) & (Ab > 3 * Abe) & (tp > 0)
        if s2.sum() >= 3:
            Ds.append(decay_fit(Ab, Abe, s2)[1] / k ** 2)
    Dlo, Dhi = np.percentile(Ds, [16, 84])
    # noise: growth of the free modes, S_m(t) = (Tg / (D k^2)) (1 - exp(-2 D k^2 t)) + S0
    N = specs.shape[2] * 2 - 2
    Lx = N * int(np.load(files[0])["block"])
    km = 2 * np.pi * np.arange(specs.shape[2]) / Lx
    n = Lx // a.lam
    S = specs.mean(axis=0)
    xi = a.xi
    use = [mm for mm in range(1, specs.shape[2]) if km[mm] * xi <= a.kxi_max and mm % n != 0]
    Tgs = []
    for mm in use:
        f = 1 - np.exp(-2 * D * km[mm] ** 2 * tp)
        g = f / (D * km[mm] ** 2)
        X = np.vstack([g, np.ones_like(g)]).T[1:]
        coef = np.linalg.lstsq(X, S[1:, mm], rcond=None)[0]
        Tgs.append((float(km[mm]), float(coef[0])))
    Tg_vals = np.array([v for _, v in Tgs])
    Tg = float(np.median(Tg_vals)) if len(Tg_vals) else float("nan")
    res = dict(pattern=a.pattern, runs=len(files), r=a.r, lam=a.lam, k=k, points=int(sel.sum()),
               A0=float(A0), D=float(D), D_16_84=[float(Dlo), float(Dhi)], Tg=Tg,
               Tg_by_k=Tgs, tmin_over_tau=a.tmin)
    if a.s:
        res["s"] = a.s
        res["B_pred"] = float(np.pi * D * D / (Tg * a.s))
    print(json.dumps({k_: v for k_, v in res.items() if k_ != "Tg_by_k"}, indent=1))
    print("Tg by k (k xi <= %.2f):" % a.kxi_max, ", ".join(f"{kk * xi:.2f}:{v:.1f}" for kk, v in Tgs))
    print("A(t):", ", ".join(f"{x:.0f}:{y:.1f}+-{e:.1f}" for x, y, e in zip(tp, A, Aerr)))
    if a.json:
        with open(a.json, "w") as f:
            json.dump(res, f, indent=1)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("ftab"); p.add_argument("q", type=float); p.add_argument("r", type=float)
    p = sub.add_parser("carve")
    p.add_argument("src"); p.add_argument("dst")
    p.add_argument("--y0", type=int, default=0); p.add_argument("--ly", type=int, required=True)
    p.add_argument("--band", type=float, required=True); p.add_argument("--lam", type=float, required=True)
    p.add_argument("--amp", type=float, required=True); p.add_argument("--state", type=int, default=0)
    p = sub.add_parser("reduce")
    p.add_argument("snap"); p.add_argument("--init", required=True)
    p.add_argument("--block", type=int, default=16); p.add_argument("--delete", action="store_true")
    p = sub.add_parser("fit")
    p.add_argument("pattern"); p.add_argument("--r", type=float, required=True)
    p.add_argument("--lam", type=int, required=True); p.add_argument("--s", type=float)
    p.add_argument("--tmin", type=float, default=0.05, help="fit from this fraction of 1/(0.15 k^2)")
    p.add_argument("--xi", type=float, default=51.0); p.add_argument("--kxi-max", type=float, default=0.6)
    p.add_argument("--json")
    a = ap.parse_args()
    if a.cmd == "ftab":
        print(ftab(a.q, a.r))
    elif a.cmd == "carve":
        carve(a)
    elif a.cmd == "reduce":
        reduce(a)
    else:
        fit(a)


if __name__ == "__main__":
    main()

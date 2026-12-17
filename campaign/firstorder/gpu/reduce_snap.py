#!/usr/bin/env python3
"""Reduce the snapshots of one bulk run (dnsim v1.5 --snap) to a small file of correlations.

    python3 reduce_snap.py PREFIX [--delete]

Reads PREFIX.txt (lattice size) and PREFIX.snap (records: u64 t, then Lx/64 x Ly u64 words; bit b of
word x in row y is cell (64 x + b, y)) and writes PREFIX.corr.npz with, for every snapshot time t and
the magnetization m_i = 2 n_i - 1:
  n        fraction of live cells
  stag     staggered magnetizations <m (-1)^x>, <m (-1)^y>, <m (-1)^(x+y)>  (test for sublattice order)
  C        connected correlation <m_i m_(i+l)> - <m>^2 along x and along y, l = 0 .. lmax - 1
  bsizes, chi_b   block sizes b and b^2 <(m_b - <m>)^2>, the second moment at scale b
  S        structure factor (1/N) |sum_i m_i exp(i k r_i)|^2, binned by |k| L / 2 pi = 1 .. 256, from the
           magnetization of 8 x 8 blocks (valid for |k| << pi / 8)
--delete removes PREFIX.snap after the result has been written.
"""
import os
import sys

import numpy as np

B0 = 8          # base block
NK = 256        # radial bins of S(k)
LMAX = 4096     # largest separation kept in C


def lattice_size(prefix):
    for line in open(prefix + ".txt"):
        if line.startswith("# Lx"):
            w = line.split()
            return int(w[2]), int(w[4])
    raise ValueError("no lattice size in " + prefix + ".txt")


def axis_corr(g, mbar, lmax, chunk=512):
    """Mean over rows of the periodic autocorrelation of m along the row, minus mbar^2."""
    Ly, Lx = g.shape
    acc = np.zeros(lmax)
    for y0 in range(0, Ly, chunk):
        m = 2.0 * g[y0:y0 + chunk].astype(np.float32) - 1.0
        F = np.fft.rfft(m, axis=1)
        P = np.fft.irfft(F.real ** 2 + F.imag ** 2, n=Lx, axis=1)[:, :lmax]
        acc += P.sum(axis=0)
    return acc / (Lx * Ly) - mbar ** 2


def reduce_grid(g):
    Ly, Lx = g.shape
    n = float(g.mean(dtype=np.float64))
    mbar = 2 * n - 1
    ex, ox = g[:, 0::2].mean(dtype=np.float64), g[:, 1::2].mean(dtype=np.float64)
    ey, oy = g[0::2, :].mean(dtype=np.float64), g[1::2, :].mean(dtype=np.float64)
    ee = 0.5 * (g[0::2, 0::2].mean(dtype=np.float64) + g[1::2, 1::2].mean(dtype=np.float64))
    stag = [ex - ox, ey - oy, 2 * (ee - n)]
    lmax = min(LMAX, Lx // 2, Ly // 2)
    C = np.stack([axis_corr(g, mbar, lmax), axis_corr(np.ascontiguousarray(g.T), mbar, lmax)])
    # 8 x 8 block magnetization
    c = g.reshape(Ly // B0, B0, Lx // B0, B0).sum(axis=(1, 3), dtype=np.float64)
    mb = 2 * c / B0 ** 2 - 1
    bs, chi = [], []
    cur, b = mb, B0
    while min(cur.shape) >= 4:
        bs.append(b)
        chi.append(b * b * float(np.mean((cur - mbar) ** 2)))
        if cur.shape[0] % 2 or cur.shape[1] % 2:
            break
        cur = 0.25 * (cur[0::2, 0::2] + cur[1::2, 0::2] + cur[0::2, 1::2] + cur[1::2, 1::2])
        b *= 2
    F = np.fft.rfft2(mb - mbar)
    P = (F.real ** 2 + F.imag ** 2) * B0 ** 4 / (Lx * Ly)
    ky = np.fft.fftfreq(mb.shape[0], 1.0 / mb.shape[0])[:, None]
    kx = np.arange(P.shape[1])[None, :]
    k = np.rint(np.sqrt(kx ** 2 + ky ** 2)).astype(np.int64)
    sel = (k >= 1) & (k <= NK)
    # rfft2 holds half of the plane; the weight of a mode does not matter for a radial mean
    S = np.bincount(k[sel], weights=P[sel], minlength=NK + 1)[1:] / np.maximum(np.bincount(k[sel], minlength=NK + 1)[1:], 1)
    if Lx != Ly:
        S = np.full(NK, np.nan)     # the radial bins assume a square lattice
    return n, stag, C, bs, chi, S


def main():
    prefix = sys.argv[1]
    delete = "--delete" in sys.argv[2:]
    Lx, Ly = lattice_size(prefix)
    W = Lx // 64
    rec = 8 + 8 * W * Ly
    path = prefix + ".snap"
    size = os.path.getsize(path)
    if size == 0 or size % rec:
        sys.exit(f"{path}: size {size} is not a multiple of the record size {rec}")
    out = dict(t=[], n=[], stag=[], C=[], chi_b=[], S=[])
    with open(path, "rb") as f:
        for _ in range(size // rec):
            t = int(np.frombuffer(f.read(8), dtype=np.int64)[0])
            bits = np.unpackbits(np.frombuffer(f.read(8 * W * Ly), dtype=np.uint8), bitorder="little")
            n, stag, C, bs, chi, S = reduce_grid(bits.reshape(Ly, Lx))
            out["t"].append(t); out["n"].append(n); out["stag"].append(stag)
            out["C"].append(C.astype(np.float32)); out["chi_b"].append(chi); out["S"].append(S)
    tmp = prefix + ".corr.tmp.npz"
    np.savez_compressed(tmp, Lx=Lx, Ly=Ly, bsizes=np.array(bs), **{k: np.array(v) for k, v in out.items()})
    os.replace(tmp, prefix + ".corr.npz")
    if delete:
        os.remove(path)
    print(f"{os.path.basename(prefix)}: {len(out['t'])} snapshots reduced" + (", snapshots deleted" if delete else ""))


if __name__ == "__main__":
    main()

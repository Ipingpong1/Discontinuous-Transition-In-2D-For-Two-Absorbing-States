"""Video 3: flat fronts.  A band of an absorbing state, 2000 sites wide, cut into the stationary
active phase at q = 0.04590, 0.04594 and 0.04598 (8192 x 8192 sites, blocks of 16 x 16).

Band width: deficit of unlike pairs relative to the density of the rows farther than 2048 sites
from the band centre, divided by the lattice width.  Dashed: W0 + 2 s (q* - q) t with s = 8.05 and
q* = 0.0459406 (Eq. (7) of the paper; the fronts did not enter that fit).
"""
import numpy as np
from PIL import Image, ImageDraw
import vid

S, QS = 8.05, 0.0459406
QL = ["0.04590", "0.04594", "0.04598"]
L, B = 8192, 16
runs = [dict(np.load(f"out/band_q{q}.blk.npz")) for q in QL]
t = runs[0]["t"]


def width(d):
    bond = d["bond"]
    rows = bond.sum(axis=2, dtype=np.float64)                 # (n, 1024) pairs per row of blocks
    n = rows.shape[1]
    far = np.r_[0:n // 4, 3 * n // 4:n]
    rho_row = rows[:, far].mean(axis=1)                       # pairs per block row in the active phase
    return 8.0 * (n - rows.sum(axis=1) / rho_row)


Ws = [width(d) for d in runs]
slopes = []
for q, Wd in zip(QL, Ws):
    m = t >= 5e5
    sl = np.polyfit(t[m], Wd[m], 1)[0] / 2
    slopes.append(sl)
    print(f"q={q}: width {Wd[0]:.0f} -> {Wd[-1]:.0f}; front speed (t >= 5e5) {sl:.2e}; law {S * (QS - float(q)):.2e}")
np.savez("out/band_width.npz", t=t, **{f"W{q}": Wd for q, Wd in zip(QL, Ws)})

P, M, TOP, PH = 512, 24, 118, 140
W, H = 3 * P + 4 * M, TOP + P + 34 + PH + 78
fT, fL, fS = vid.font(21, True), vid.font(17), vid.font(14)
wr = vid.Writer("mp4/3_flat_fronts.mp4", W, H, fps=30, crf=31)
for k in range(len(t)):
    img = Image.new("RGB", (W, H), vid.BG)
    d = ImageDraw.Draw(img)
    d.text((M, 10), "Flat fronts: a band of an absorbing state, 2000 sites wide, cut into the stationary active phase", font=fT, fill=vid.INK)
    d.text((M, 40), "p = α = 1/2, parallel update, 8192 × 8192 sites (whole lattice shown, periodic);  q* = 0.045940", font=fS, fill=vid.INK)
    d.text((M, 62), f"step {vid.fmt_t(int(t[k]))}", font=fL, fill=vid.INK)
    for i, (run, q) in enumerate(zip(runs, QL)):
        x = M + i * (P + M)
        bo = vid.coarsen(run["bond"][k], 2)
        on = vid.coarsen(run["ones"][k], 2)
        img.paste(Image.fromarray(vid.block_rgb(bo, on, B)), (x, TOP))
        tag = ["absorbing phase advances", "at rest", "active phase advances"][i]
        d.text((x, 92), f"q = {q}", font=fL, fill=vid.INK)
        d.text((x + P, 92), f"width {Ws[i][k]:.0f}", font=fL, fill=vid.INK, anchor="ra")
        pl = vid.Plot(x + 46, TOP + P + 30, P - 50, PH, (0, 2.5e6), (0, 4000), [0, 1e6, 2e6],
                      [0, 2000, 4000], "steps", "band width", fS,
                      xfmt=lambda u: "0" if u == 0 else f"{u / 1e6:.0f}×10⁶", yfmt=lambda v: f"{v:.0f}")
        pl.frame(d)
        pl.line(d, t, 2000 + 2 * S * (QS - float(q)) * t, (200, 80, 40), width=1, dash=4)
        pl.line(d, t[:k + 1], Ws[i][:k + 1], (30, 90, 180), width=2)
    y = H - 30
    xe = vid.legend_states(d, M, y, fS)
    vid.colorbar(d, img, xe + 30, y - 2, 150, 10, vid.font(11))
    d.text((W - M, y + 7), "blue: measured width · dashed: 2000 + 2 s (q* − q) t with the paper's s and q*", font=vid.font(12), fill=vid.INK, anchor="rm")
    wr.add(img, 45 if k == 0 else 1)
wr.add(img, 60)
wr.close()

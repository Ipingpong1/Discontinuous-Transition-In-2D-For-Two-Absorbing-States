"""Videos 1 and 2: a seeded droplet below the critical radius and one above it.

    python3 v_drop.py drop    absorbing disks cut into the active phase, q = 0.04590
    python3 v_drop.py patch   patches of the active phase in an absorbing background, q = 0.04598

Left and right panels: seeded radius 350 and 1000.  Panels show the central 4096 x 4096 sites of
the 8192 x 8192 lattice in blocks of 16 x 16 sites.  Radius: R = sqrt(A / pi); for an absorbing
droplet A is the deficit of unlike pairs in the central 5120 x 5120 sites relative to the density
of the rest of the lattice at the same time, for an active patch A = pi R0^2 N(t) / N(0) with N
the number of unlike pairs.  Dashed curve: dR/dt = s |q - q*| - D / R from the seeded radius, with
s = 8.05, q* = 0.0459406, D = 0.151 (Eq. (7) of the paper), no adjustment.
The droplet counts as healed when R stays below 60 for five frames.
"""
import sys
import numpy as np
from PIL import Image, ImageDraw
import vid

kind = sys.argv[1]
q = {"drop": 0.04590, "patch": 0.04598}[kind]
S, QS, D = 8.05, 0.0459406, 0.151
a = S * abs(q - QS)
RC = D / a
L, B = 8192, 16
runs = [dict(np.load(f"out/{kind}_q{q:.5f}_R{R}.blk.npz")) for R in (350, 1000)]
R0s = (350, 1000)


def radius(d, R0):
    """Radius and window centre (in sites) against time; window of radius 1.5 R + 250 that follows the centroid."""
    bond = d["bond"]
    n = bond.shape[1]
    tot = bond.reshape(len(bond), -1).sum(1, dtype=np.float64)
    if kind == "patch":
        return R0 * np.sqrt(tot / tot[0]), None
    yy, xx = np.mgrid[0:n, 0:n] * 8.0 + 4.0
    cx = cy = L / 2.0
    R, Rs, cs, low = float(R0), [], [], 0
    for k in range(len(bond)):
        if low >= 5:                                   # healed: stop tracking
            Rs.append(0.0); cs.append(None); continue
        rw = 1.5 * R + 250.0
        m = (xx - cx) ** 2 + (yy - cy) ** 2 <= rw * rw
        bk = bond[k].astype(np.float64)
        win, nw = bk[m].sum(), m.sum() * 64.0
        rho2 = (tot[k] - win) / (L * L - nw)           # unlike pairs per site far from the droplet
        defi = np.where(m, 1.0 - bk / (64.0 * rho2), 0.0)
        A = defi.sum() * 64.0
        R = float(np.sqrt(max(A, 0.0) / np.pi))
        w = np.where(defi > 0.9, 1.0, 0.0)             # centroid of the absorbed blocks in the window
        if w.sum() > 0:
            cx += 0.5 * ((w * xx).sum() / w.sum() - cx)
            cy += 0.5 * ((w * yy).sum() / w.sum() - cy)
        low = low + 1 if R < 60 else 0
        Rs.append(R); cs.append((cx, cy, rw))
    return np.array(Rs), cs


def law(R0, ts):
    R, out, t = float(R0), [], 0.0
    for tt in ts:
        while t < tt and R > 1:
            R += 1000.0 * (a - D / R)
            t += 1000.0
        out.append(max(R, 0.0) if R > 1 else 0.0)
    return np.array(out)


t = runs[0]["t"]
tmp = [radius(d, R0) for d, R0 in zip(runs, R0s)]
Rs = [x[0] for x in tmp]
cens = [x[1] for x in tmp]
laws = [law(R0, t) for R0 in R0s]
np.savez(f"out/{kind}_radius.npz", t=t, R350=Rs[0], R1000=Rs[1], law350=laws[0], law1000=laws[1])
print(kind, "R(t) at 0, 1e6, 2e6, 3e6:", [[round(float(R[k])) for k in (0, 200, 400, 600)] for R in Rs],
      "law:", [[round(float(R[k])) for k in (0, 200, 400, 600)] for R in laws])

P, M, TOP, PH = 512, 24, 118, 150
W, H = 2 * P + 3 * M, TOP + P + 34 + PH + 96
fT, fL, fS = vid.font(21, True), vid.font(17), vid.font(14)
title = {"drop": "Below q*: a disk of an absorbing state cut into the stationary active phase",
         "patch": "Above q*: a patch of the stationary active phase left in an absorbing background"}[kind]
sub = (f"q = {q:.5f} (q* = 0.045940),  p = α = 1/2, parallel update, 8192 × 8192 sites;  "
       f"critical radius of the paper's law: {RC:.0f}")
wr = vid.Writer(f"mp4/{'1_absorbing_droplets_below' if kind == 'drop' else '2_active_patches_above'}.mp4", W, H, fps=30, crf=29)
ymax = [800, 2000]
FR = range(len(t)) if len(sys.argv) < 3 else range(0, len(t), int(sys.argv[2]))
if len(sys.argv) > 2:
    wr.close(); wr = vid.Writer('mp4/test.mp4', W, H, fps=30, crf=int(sys.argv[3]))
for k in FR:
    img = Image.new("RGB", (W, H), vid.BG)
    d = ImageDraw.Draw(img)
    d.text((M, 10), title, font=fT, fill=vid.INK)
    d.text((M, 40), sub, font=fS, fill=vid.INK)
    d.text((M, 62), f"step {vid.fmt_t(int(t[k]))}", font=fL, fill=vid.INK)
    for i, (run, R0) in enumerate(zip(runs, R0s)):
        x = M + i * (P + M)
        n = run["bond"].shape[1]
        c0, c1 = n // 2 - 256, n // 2 + 256
        bo = vid.coarsen(run["bond"][k][c0:c1, c0:c1], 2)
        on = vid.coarsen(run["ones"][k][c0:c1, c0:c1], 2)
        rgb = vid.block_rgb(bo, on, B).repeat(2, 0).repeat(2, 1)
        img.paste(Image.fromarray(rgb), (x, TOP))
        d.text((x, 92), f"seeded radius {R0}   ({'below' if R0 < RC else 'above'} the critical radius)", font=fL, fill=vid.INK)
        healed = cens[i] is not None and cens[i][k] is None
        d.text((x + P, 92), "healed" if healed else "gone" if Rs[i][k] < 1 else f"R = {Rs[i][k]:.0f}", font=fL, fill=vid.INK, anchor="ra")
        if cens[i] is not None and not healed:          # measurement window
            ccx, ccy, rw = cens[i][k]
            u, v = x + (ccx - (L / 2 - 2048)) / 8.0, TOP + (ccy - (L / 2 - 2048)) / 8.0
            if 0 < u - rw / 8 and u + rw / 8 < x + P + 0 and v - rw / 8 > TOP and v + rw / 8 < TOP + P:
                d.ellipse([u - rw / 8, v - rw / 8, u + rw / 8, v + rw / 8], outline=(255, 255, 255))
        # scale bar: 1000 sites = 125 px
        d.line([x + 12, TOP + P - 14, x + 12 + 125, TOP + P - 14], fill=(255, 255, 255), width=5)
        d.line([x + 12, TOP + P - 14, x + 12 + 125, TOP + P - 14], fill=(0, 0, 0), width=1)
        pl = vid.Plot(x + 46, TOP + P + 30, P - 50, PH, (0, 3e6), (0, ymax[i]), [0, 1e6, 2e6, 3e6],
                      [0, ymax[i] // 2, ymax[i]], "steps", "radius R", fS,
                      xfmt=lambda u: "0" if u == 0 else f"{u / 1e6:.0f}×10⁶", yfmt=lambda v: f"{v:.0f}")
        pl.frame(d)
        pl.hline(d, RC, (150, 150, 150))
        pl.line(d, t, laws[i], (200, 80, 40), width=1, dash=4)
        pl.line(d, t[:k + 1], Rs[i][:k + 1], (30, 90, 180), width=2)
    y = H - 30
    xe = vid.legend_states(d, M, y, fS)
    vid.colorbar(d, img, xe + 30, y - 2, 150, 10, vid.font(11))
    d.text((M, y - 22), "bar: 1000 sites · " + ("circle: window in which R is measured · " if kind == "drop" else "") + "blue: measured R · dashed: growth law of the paper, no adjustment · gray: its critical radius", font=vid.font(12), fill=vid.INK, anchor="lm")
    wr.add(img, 45 if k == 0 else 1)
wr.add(img, 60)
wr.close()

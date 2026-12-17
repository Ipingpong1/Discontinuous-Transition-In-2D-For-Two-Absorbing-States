"""Video 4: decay by nucleation.  A stationary configuration of q = 0.04596 continued at
q = 0.04584 on 8192 x 8192 sites (blocks of 16 x 16; the paper's quenches are on 16384^2 with
blocks of 32 x 32).

Droplets: connected sets of absorbed blocks (no periodic wrap in the labelling).  Density of the
active phase: blocks farther than 256 sites from every droplet of radius above 200, drawn while
less than 70% of the lattice is absorbed, as in Fig. 4(b) of the paper.
"""
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
import vid

L, B = 8192, 16
d0 = dict(np.load("out/quench_q0.04584.blk.npz"))
t = d0["t"]
n = len(t)
rho_all, rho_act, frac_abs, nd0, nd1, n500 = (np.zeros(n) for _ in range(6))
disk = np.hypot(*np.mgrid[-16:17, -16:17]) <= 16
frames = []
for k in range(n):
    bo = vid.coarsen(d0["bond"][k], 2)
    on = vid.coarsen(d0["ones"][k], 2)
    frames.append((bo.astype(np.uint16), on.astype(np.uint16)))
    ab = bo == 0
    rho_all[k] = bo.sum() / (2.0 * L * L)
    frac_abs[k] = ab.mean()
    lab, m = ndimage.label(ab)
    if m:
        idx = np.arange(1, m + 1)
        area = ndimage.sum(ab, lab, idx) * B * B
        state = ndimage.mean(on, lab, idx) / (B * B)
        big = area >= np.pi * 200 ** 2
        n500[k] = (area >= np.pi * 500 ** 2).sum()
        nd0[k] = (big & (state < 0.5)).sum()
        nd1[k] = (big & (state >= 0.5)).sum()
        mask = np.isin(lab, idx[big])
        mask = ndimage.binary_dilation(np.pad(mask, 16, mode="wrap"), disk)[16:-16, 16:-16]
    else:
        mask = np.zeros_like(ab)
    rho_act[k] = bo[~mask].sum() / (2.0 * B * B * (~mask).sum()) if (~mask).sum() > 0.02 * mask.size and frac_abs[k] < 0.7 else np.nan
np.savez("out/quench_series.npz", t=t, rho_all=rho_all, rho_act=rho_act, frac_abs=frac_abs, nd0=nd0, nd1=nd1, n500=n500)
for k in range(0, n, 100):
    print(f"t={t[k]:8d} rho={rho_all[k]:.4f} rho_act={rho_act[k]:.4f} absorbed={frac_abs[k]:.3f} R>200: dead {nd0[k]:.0f} alive {nd1[k]:.0f}; R>500: {n500[k]:.0f}")

P, M, TOP = 768, 24, 96
PW = 380
W, H = M + P + 70 + PW + M, TOP + P + 50
fT, fL, fS = vid.font(21, True), vid.font(17), vid.font(14)
wr = vid.Writer("mp4/4_nucleation_after_quench.mp4", W, H, fps=30, crf=30)
tm = float(t[-1])
for k in range(n):
    img = Image.new("RGB", (W, H), vid.BG)
    d = ImageDraw.Draw(img)
    d.text((M, 10), "Decay below q* by nucleation", font=fT, fill=vid.INK)
    d.text((M, 40), "stationary active phase of q = 0.04596 continued at q = 0.04584 (q* = 0.045940);  p = α = 1/2, parallel update, 8192 × 8192 sites", font=fS, fill=vid.INK)
    d.text((M, 64), f"step {vid.fmt_t(int(t[k]))} after the quench", font=fL, fill=vid.INK)
    bo, on = frames[k]
    rgb = vid.block_rgb(bo, on, B)
    img.paste(Image.fromarray(rgb).resize((P, P), Image.NEAREST), (M, TOP))
    x = M + P + 70
    p1 = vid.Plot(x, TOP + 10, PW, 210, (0, tm), (0, 0.3), [0, 1e6, 2e6, 3e6, 4e6], [0, 0.1, 0.2, 0.3], "steps",
                  "interface density", fS, xfmt=lambda u: "0" if u == 0 else f"{u / 1e6:.0f}×10⁶", yfmt=lambda v: f"{v:.1f}")
    p1.frame(d)
    p1.line(d, t[:k + 1], rho_all[:k + 1], (30, 90, 180), 2)
    kk = [j for j in range(k + 1) if not np.isnan(rho_act[j])]
    p1.line(d, t[kk], rho_act[kk], (200, 80, 40), 2)
    d.text((x + PW - 6, TOP + 150), "whole lattice", font=fS, fill=(30, 90, 180), anchor="ra")
    d.text((x + PW - 6, TOP + 170), "active phase outside the droplets", font=fS, fill=(200, 80, 40), anchor="ra")
    p2 = vid.Plot(x, TOP + 290, PW, 210, (0, tm), (0, 1), [0, 1e6, 2e6, 3e6, 4e6], [0, 0.5, 1], "steps",
                  "absorbed fraction of the lattice", fS, xfmt=lambda u: "0" if u == 0 else f"{u / 1e6:.0f}×10⁶", yfmt=lambda v: f"{v:g}")
    p2.frame(d)
    p2.line(d, t[:k + 1], frac_abs[:k + 1], (60, 60, 60), 2)
    y = TOP + 570
    d.text((x, y), "absorbed regions of radius above 200:", font=fS, fill=vid.INK)
    d.text((x, y + 22), f"state 0: {nd0[k]:.0f}      state 1: {nd1[k]:.0f}", font=fL, fill=vid.INK)
    vid.legend_states(d, x, y + 70, fS)
    vid.colorbar(d, img, x, y + 100, 150, 10, vid.font(11))
    d.text((x, y + 140), "blocks of 16 × 16 sites; whole lattice (periodic)", font=vid.font(12), fill=vid.INK)
    wr.add(img, 45 if k == 0 else 1)
wr.add(img, 60)
wr.close()

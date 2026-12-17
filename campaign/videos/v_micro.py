"""Video: the rule at the scale of single sites, on 512^2 sites, at three flip probabilities."""
import numpy as np
from PIL import Image, ImageDraw
import vid

QS = ["0.04500", "0.04594", "0.04700"]
L = 512
nb = L * L // 8


def load(path):
    raw = np.fromfile(path, dtype=np.uint8)
    n = raw.size // (8 + nb)
    raw = raw[: n * (8 + nb)].reshape(n, 8 + nb)
    t = raw[:, :8].copy().view("<u8").ravel()
    return t, raw[:, 8:]


def grid(row):
    return np.unpackbits(row, bitorder="little").reshape(L, L)


def rho(g):
    return ((g != np.roll(g, -1, 1)).mean() + (g != np.roll(g, -1, 0)).mean()) / 2


data = {q: [load(f"micro/{s}_{q}.snap") for s in "ab"] for q in QS}
P, M, TOP, BOT = 512, 16, 92, 44
W, H = 3 * P + 4 * M, TOP + P + BOT
fT, fL, fS = vid.font(22, True), vid.font(18), vid.font(15)
wr = vid.Writer("mp4/5_transition_single_sites.mp4", W, H, fps=30, crf=24)
frames = [("a", k, 3) for k in range(0, 200)] + [("b", k, 1) for k in range(0, 401)]
prev = None
for seg, k, rep in frames:
    img = Image.new("RGB", (W, H), vid.BG)
    d = ImageDraw.Draw(img)
    t = int(data[QS[0]][0 if seg == "a" else 1][0][k])
    d.text((M, 10), "Day & Night + voter + minority flip, parallel update, 512 × 512 sites, random start", font=fT, fill=vid.INK)
    d.text((M, 42), f"step {vid.fmt_t(t)}" + ("   every step; window of 128 × 128 sites, state 1 black" if seg == "a" else "   one frame per 300 steps; whole lattice, gray = mean of 4 × 4 sites"), font=fL, fill=vid.INK)
    for i, q in enumerate(QS):
        g = grid(data[q][0 if seg == "a" else 1][1][k])
        x = M + i * (P + M)
        if seg == "a":      # 128 x 128 sites, each drawn as 4 x 4 pixels
            a = ((1 - g[192:320, 192:320]) * 255).astype(np.uint8).repeat(4, 0).repeat(4, 1)
        else:               # whole lattice, mean of 4 x 4 sites per 4 x 4 pixels
            a = (255 - g.reshape(128, 4, 128, 4).sum(axis=(1, 3)) * 255 // 16).astype(np.uint8).repeat(4, 0).repeat(4, 1)
        img.paste(Image.fromarray(a, "L").convert("RGB"), (x, TOP))
        tag = {"0.04500": "2% below q*", "0.04594": "q* = 0.04594", "0.04700": "2% above q*"}[q]
        d.text((x, 68), f"q = {q}  ({tag})", font=fL, fill=vid.INK)
        d.text((x, TOP + P + 8), f"whole lattice: interface density {rho(g):.3f}, fraction in state 1 {g.mean():.3f}", font=fS, fill=vid.INK)
    wr.add(img, rep)
wr.add(img, 45)
wr.close()

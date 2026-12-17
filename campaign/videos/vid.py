"""Common code of the video scripts: frame composition (PIL) and an ffmpeg pipe."""
import subprocess
import numpy as np
from PIL import Image, ImageDraw, ImageFont

FONT = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
FONTB = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
BG = (255, 255, 255)
INK = (20, 20, 20)
DEAD = np.array([225, 225, 225], np.uint8)     # block with all sites in state 0
ALIVE = np.array([0, 0, 0], np.uint8)          # block with all sites in state 1


def font(size, bold=False):
    return ImageFont.truetype(FONTB if bold else FONT, size)


def lut_viridis(n=256):
    import matplotlib
    cm = matplotlib.colormaps["viridis"]
    return (np.array([cm(0.25 + 0.6 * i / (n - 1))[:3] for i in range(n)]) * 255).astype(np.uint8)


LUT = lut_viridis()
RHO_MAX = 0.45


def block_rgb(bond, ones, b):
    """Colour a block map: absorbed blocks by their state, the others by the interface density."""
    h, w = bond.shape                                # density from the mean over 2 x 2 blocks
    rho = (bond.reshape(h // 2, 2, w // 2, 2).mean(axis=(1, 3)) / (2.0 * b * b)).repeat(2, 0).repeat(2, 1)
    idx = np.clip(rho / RHO_MAX * 255, 0, 255).astype(np.uint8)
    rgb = LUT[idx]
    ab = bond == 0
    rgb[ab & (ones == 0)] = DEAD
    rgb[ab & (ones == b * b)] = ALIVE
    return rgb


def coarsen(x, f):
    if f == 1:
        return x
    h, w = x.shape
    return x.reshape(h // f, f, w // f, f).sum(axis=(1, 3), dtype=np.uint32)


class Writer:
    def __init__(self, path, w, h, fps=30, crf=23):
        assert w % 2 == 0 and h % 2 == 0
        self.p = subprocess.Popen(
            ["ffmpeg", "-loglevel", "error", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{w}x{h}",
             "-r", str(fps), "-i", "-", "-c:v", "libx264", "-preset", "slow", "-crf", str(crf),
             "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(path)], stdin=subprocess.PIPE)

    def add(self, img, n=1):
        raw = img.tobytes()
        for _ in range(n):
            self.p.stdin.write(raw)

    def close(self):
        self.p.stdin.close()
        self.p.wait()


def colorbar(draw, img, x, y, w, h, f):
    bar = LUT[np.linspace(0, 255, w).astype(int)][None].repeat(h, 0)
    img.paste(Image.fromarray(bar), (x, y))
    draw.text((x, y + h + 2), "0", font=f, fill=INK, anchor="la")
    draw.text((x + w, y + h + 2), f"{RHO_MAX:g}", font=f, fill=INK, anchor="ra")
    draw.text((x + w // 2, y + h + 2), "interface density", font=f, fill=INK, anchor="ma")


def legend_states(draw, x, y, f, s=14):
    draw.rectangle([x, y, x + s, y + s], fill=tuple(DEAD), outline=(120, 120, 120))
    draw.text((x + s + 6, y + s // 2), "absorbed, state 0", font=f, fill=INK, anchor="lm")
    x2 = x + s + 6 + int(draw.textlength("absorbed, state 0", font=f)) + 18
    draw.rectangle([x2, y, x2 + s, y + s], fill=tuple(ALIVE))
    draw.text((x2 + s + 6, y + s // 2), "absorbed, state 1", font=f, fill=INK, anchor="lm")
    return x2 + s + 6 + int(draw.textlength("absorbed, state 1", font=f))


def fmt_t(t):
    return f"{t:,}".replace(",", " ")


class Plot:
    """A small line plot drawn with PIL (data to pixel mapping, frame, ticks)."""

    def __init__(self, x, y, w, h, xlim, ylim, xticks, yticks, xlabel, ylabel, f, xfmt=str, yfmt=str):
        self.__dict__.update(locals())

    def px(self, u, v):
        return (self.x + (u - self.xlim[0]) / (self.xlim[1] - self.xlim[0]) * self.w,
                self.y + self.h - (v - self.ylim[0]) / (self.ylim[1] - self.ylim[0]) * self.h)

    def frame(self, d):
        d.rectangle([self.x, self.y, self.x + self.w, self.y + self.h], outline=(90, 90, 90))
        for u in self.xticks:
            X, Y = self.px(u, self.ylim[0])
            d.line([X, Y, X, Y + 4], fill=(90, 90, 90))
            d.text((X, Y + 5), self.xfmt(u), font=self.f, fill=INK, anchor="ma")
        for v in self.yticks:
            X, Y = self.px(self.xlim[0], v)
            d.line([X - 4, Y, X, Y], fill=(90, 90, 90))
            d.text((X - 6, Y), self.yfmt(v), font=self.f, fill=INK, anchor="rm")
        d.text((self.x + self.w / 2, self.y + self.h + 20), self.xlabel, font=self.f, fill=INK, anchor="ma")
        d.text((self.x + 6, self.y + 4), self.ylabel, font=self.f, fill=INK, anchor="la")

    def line(self, d, us, vs, fill, width=2, dash=0):
        pts = [self.px(u, min(max(v, self.ylim[0]), self.ylim[1])) for u, v in zip(us, vs)]
        if len(pts) < 2:
            return
        if not dash:
            d.line(pts, fill=fill, width=width, joint="curve")
        else:
            for i in range(0, len(pts) - 1, 2 * dash):
                d.line(pts[i:i + dash + 1], fill=fill, width=width)

    def hline(self, d, v, fill, dash=6):
        X0, Y = self.px(self.xlim[0], v)
        for X in range(int(X0), int(X0 + self.w), 2 * dash):
            d.line([X, Y, min(X + dash, X0 + self.w), Y], fill=fill, width=1)

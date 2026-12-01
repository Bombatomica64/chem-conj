"""Quick PNG contact sheet of benzenoids (for eyeballing), with MF-Hubbard spin density."""
import sys, json
import numpy as np
from PIL import Image, ImageDraw
from ng import Benzenoid, parse_cells, mf_hubbard


def tile(cells, label, W=300):
    b = Benzenoid(parse_cells(cells))
    S = abs(b.nA - b.nB) // 2
    m = mf_hubbard(b, 1.2, nup=b.n // 2 + S, ndn=b.n // 2 - S)["m"]
    P = b.pos.copy(); P[:, 1] *= -1
    lo, hi = P.min(0) - 1.5, P.max(0) + 1.5
    s = (W - 20) / max(hi - lo)
    f = lambda p: (10 + (p[0] - lo[0]) * s, 30 + (p[1] - lo[1]) * s)
    im = Image.new("RGB", (W, W + 30), "white"); d = ImageDraw.Draw(im)
    for ring in b.hex_atoms:
        d.polygon([f(P[i]) for i in ring], fill=(235, 235, 225), outline=(60, 60, 60))
    mm = np.abs(m).max()
    for i in range(b.n):
        r = 9 * np.sqrt(abs(m[i]) / mm) * s / 25
        x, y = f(P[i])
        d.ellipse([x - r, y - r, x + r, y + r], fill=(200, 40, 40) if m[i] > 0 else (40, 80, 200))
    d.text((5, 5), label, fill="black")
    return im


if __name__ == "__main__":
    items = [l.split("|") for l in open(sys.argv[1]).read().strip().splitlines()]
    n = len(items); cols = 4; rows = (n + cols - 1) // cols
    sheet = Image.new("RGB", (cols * 300, rows * 330), "white")
    for k, (lab, c) in enumerate(items):
        sheet.paste(tile(c.strip(), lab.strip()), ((k % cols) * 300, (k // cols) * 330))
    sheet.save(sys.argv[2])

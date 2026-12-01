"""SVG drawing of a benzenoid with per-site spin density (circles: area ~ |m|, colour = sign).
Colours come from CSS variables of the page (--ring, --bond, --up, --dn) so they follow the theme."""
import math
import numpy as np
from ng import Benzenoid


def svg(b: Benzenoid, m=None, size=220, scale_m=None, label=None):
    P = b.pos.copy()
    P[:, 1] *= -1
    lo = P.min(0) - 1.6
    hi = P.max(0) + 1.6
    w, h = hi - lo
    out = [f'<svg viewBox="{lo[0]:.2f} {lo[1]:.2f} {w:.2f} {h:.2f}" width="{size}" '
           f'role="img" aria-label="{label or "benzenoid"}" xmlns="http://www.w3.org/2000/svg">']
    for ring in b.hex_atoms:
        pts = " ".join(f"{P[i,0]:.3f},{P[i,1]:.3f}" for i in ring)
        out.append(f'<polygon points="{pts}" fill="var(--ring)" stroke="var(--bond)" stroke-width="0.12" '
                   f'stroke-linejoin="round"/>')
    if m is not None:
        m = np.asarray(m)
        s = scale_m or max(np.abs(m).max(), 1e-9)
        for i in np.argsort(-np.abs(m)):
            if abs(m[i]) < 0.03 * s:
                continue
            r = 0.62 * math.sqrt(abs(m[i]) / s)
            c = "var(--up)" if m[i] > 0 else "var(--dn)"
            out.append(f'<circle cx="{P[i,0]:.3f}" cy="{P[i,1]:.3f}" r="{r:.3f}" fill="{c}" '
                       f'fill-opacity="0.85"/>')
    out.append("</svg>")
    return "".join(out)

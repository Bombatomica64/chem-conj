"""Compact SVG depictions: RDKit 2D coordinates, bonds drawn as plain lines in currentColor so the
page theme colours them. Ribbons are drawn as a short open oligomer."""
from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import rdDepictor

from .graph import Mol


def _coords(rm):
    rdDepictor.SetPreferCoordGen(False)
    rdDepictor.Compute2DCoords(rm)
    c = rm.GetConformer()
    return [(c.GetAtomPosition(i).x, c.GetAtomPosition(i).y) for i in range(rm.GetNumAtoms())]


def svg(m, w=260, h=200, ncells=3, highlight_atoms=(), legend=""):
    if isinstance(m, Mol):
        mm = m.open_oligomer(ncells) if m.periodic else m
        rm = mm.kekule_rdkit()
    else:
        rm = m
    rm = Chem.Mol(rm)
    try:
        xy = _coords(rm)
    except Exception:
        return ""
    if not xy:
        return ""
    xs, ys = [p[0] for p in xy], [p[1] for p in xy]
    pad = 0.8
    x0, x1, y0, y1 = min(xs) - pad, max(xs) + pad, min(ys) - pad, max(ys) + pad
    sc = min(w / (x1 - x0), h / (y1 - y0))
    W, H = (x1 - x0) * sc, (y1 - y0) * sc

    def P(i):
        x, y = xy[i]
        return ((x - x0) * sc, (y1 - y) * sc)

    out = []
    lw = max(0.8, min(1.6, sc * 0.06))
    for b in rm.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        (ax, ay), (bx, by) = P(i), P(j)
        out.append(f'<line x1="{ax:.1f}" y1="{ay:.1f}" x2="{bx:.1f}" y2="{by:.1f}"/>')
        if b.GetBondType() == Chem.BondType.DOUBLE:
            # inner second line, shortened, offset towards the ring centre if any
            dx, dy = bx - ax, by - ay
            L = (dx * dx + dy * dy) ** 0.5 or 1
            nx_, ny_ = -dy / L, dx / L
            ri = rm.GetRingInfo()
            sgn = 1.0
            rings = [r for r in ri.AtomRings() if i in r and j in r]
            if rings:
                cx = sum(P(k)[0] for k in rings[0]) / len(rings[0])
                cy = sum(P(k)[1] for k in rings[0]) / len(rings[0])
                if (cx - ax) * nx_ + (cy - ay) * ny_ < 0:
                    sgn = -1.0
            off = 0.18 * sc * sgn
            sh = 0.15
            out.append(f'<line x1="{ax + dx * sh + nx_ * off:.1f}" y1="{ay + dy * sh + ny_ * off:.1f}" '
                       f'x2="{bx - dx * sh + nx_ * off:.1f}" y2="{by - dy * sh + ny_ * off:.1f}"/>')
    labels = []
    fs = max(7, min(12, sc * 0.45))
    for a in rm.GetAtoms():
        x, y = P(a.GetIdx())
        if a.GetAtomicNum() == 35:
            labels.append(f'<text x="{x:.1f}" y="{y:.1f}" class="lab hal">Br</text>')
        elif a.GetAtomicNum() == 6 and a.GetNumRadicalElectrons():
            labels.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{max(1.8, sc * 0.09):.1f}" class="rad"/>')
        elif a.GetAtomicNum() == 6 and a.GetTotalNumHs() == 3:
            labels.append(f'<text x="{x:.1f}" y="{y:.1f}" class="lab me">CH₃</text>')
    for k in highlight_atoms:
        x, y = P(k)
        labels.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{sc * 0.25:.1f}" class="hl"/>')
    return (f'<svg viewBox="0 0 {W:.0f} {H:.0f}" class="mol" role="img"><g class="bonds" stroke="currentColor" '
            f'stroke-width="{lw:.2f}" stroke-linecap="round">{"".join(out)}</g>'
            f'<g style="font-size:{fs:.0f}px">{"".join(labels)}</g></svg>')

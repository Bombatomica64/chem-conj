"""Run the protection design on reference molecules (validation) and on the current top candidates.
Writes protect.json and img/protect_sheet.png."""
import os, sys, json
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "4")
import numpy as np
from PIL import Image, ImageDraw
from ng import Benzenoid, parse_cells
from shapes import KNOWN
import protect as P

SCAN = sys.argv[1] if len(sys.argv) > 1 else "scan_out/h15"
R = json.load(open(f"{SCAN}/rank.json"))
SH = {r["tag"]: r for r in R["shortlist"]}
mols = [(k, KNOWN[k]) for k in ["[3]triangulene", "teranthene", "quarteranthene", "peri-tetracene", "Clar's goblet"]]
mols += [(t, parse_cells(SH[t]["cells"])) for t in R["top"]]


def tile(b, u, sites, label, W=320):
    Pp = b.pos.copy(); Pp[:, 1] *= -1
    lo, hi = Pp.min(0) - 1.6, Pp.max(0) + 1.6
    s = (W - 20) / max(hi - lo)
    f = lambda p: (10 + (p[0] - lo[0]) * s, 30 + (p[1] - lo[1]) * s)
    im = Image.new("RGB", (W, W + 30), "white"); d = ImageDraw.Draw(im)
    for ring in b.hex_atoms:
        d.polygon([f(Pp[i]) for i in ring], fill=(235, 235, 225), outline=(60, 60, 60))
    for i in range(b.n):
        r = 11 * np.sqrt(u[i] / max(u.max(), 1e-9)) * s / 25
        x, y = f(Pp[i]); d.ellipse([x - r, y - r, x + r, y + r], fill=(150, 60, 160))
    for i in sites:
        x, y = f(Pp[i]); d.rectangle([x - 7, y - 7, x + 7, y + 7], outline=(200, 140, 0), width=3)
    d.text((5, 5), label, fill="black")
    return im


out = []
tiles = []
for name, cells in mols:
    b = Benzenoid(cells, name)
    S = abs(b.nA - b.nB) // 2
    mol = P.from_benzenoid(b)
    u, _ = P.unpaired_density(mol, S)
    dz = P.design(b, u)
    bare = P.electronic_check(mol, S)
    prot = P.electronic_check(P.attach_aryls(b, dz["sites"]), S) if dz["feasible"] else None
    route = P.carbinol_route(b, dz["sites"]) if dz["feasible"] else None
    rec = dict(name=name, formula=b.formula, S=S, design=dz, bare=bare, protected=prot, u=u.tolist(),
               carbinol_sites=route)
    print("   carbinol route via", None if route is None else len(route), "aryl-bearing sp3 centres")
    out.append(rec)
    print(name, b.formula, "groups", dz.get("n_groups"), "sym", dz.get("symmetric"), "free-opt", dz.get("n_groups_unconstrained"), "need", dz.get("n_need"),
          "u_tot %.2f on-sites %.2f covered %.2f inner %.2f maxexposed %.3f" % (dz["u_total"], dz["u_on_sites"], dz["u_covered"], dz["u_inner"], dz["u_max_exposed_CH"]),
          "| bare", {k: round(v, 3) if isinstance(v, float) else v for k, v in bare.items()},
          "| +aryl", {k: round(v, 3) if isinstance(v, float) else v for k, v in (prot or {}).items()}, flush=True)
    tiles.append(tile(b, u, dz.get("sites", []), f"{name} {b.formula}: {dz.get('n_groups')} groups"))
cols = 4; rows = (len(tiles) + cols - 1) // cols
sheet = Image.new("RGB", (cols * 320, rows * 350), "white")
for k, t in enumerate(tiles):
    sheet.paste(t, ((k % cols) * 320, (k // cols) * 350))
sheet.save("img/protect_sheet.png")
json.dump(out, open("protect.json", "w"), default=float)

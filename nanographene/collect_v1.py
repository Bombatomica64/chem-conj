"""Collect everything the page needs into page_data.json."""
import json
import numpy as np
import pandas as pd
from ng import Benzenoid, parse_cells, mf_hubbard, huckel, T_EV
from precursor import methyl_sites, sym_perms
from draw import svg

GOB_HUB, GOB_PPP, GOB_EXP = 16.915, 69.828, 23.0  # same-run goblet values used for calibration

TOP = ["c-stretch", "t-C3a", "k-stair", "c-B", "t-C2b"]
RUNNERS = ["c-benzoA", "c-benzoC", "k-18", "t-C3b", "t-C3c", "t-C2a"]


def point_group(b):
    import math
    c = b.pos.mean(0); P = b.pos - c
    rot, refl = 0, 0
    for k in range(6):
        for f in (False, True):
            a = math.radians(60 * k)
            R = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
            Q = P @ (np.diag([1, -1]) if f else np.eye(2)).T @ R.T
            D = np.linalg.norm(Q[:, None] - P[None], axis=2)
            if np.all(D.min(1) < 0.05):
                rot += (not f); refl += f
    n = rot
    if refl == 0:
        return {1: "Cs", 2: "C2h", 3: "C3h", 6: "C6h"}[n]
    return {1: "C2v", 2: "D2h", 3: "D3h", 6: "D6h"}[n]


sl = {r["tag"]: r for r in json.load(open("shortlist.json"))}
cands = []
for tag in TOP + RUNNERS:
    r = sl[tag]
    b = Benzenoid(parse_cells(r["cells"]))
    S = abs(b.nA - b.nB) // 2
    mf = mf_hubbard(b, 1.2, nup=b.n // 2 + S, ndn=b.n // 2 - S)
    ms = methyl_sites(b, mf["m"])
    hk = huckel(b)
    pic = svg(b, mf["m"], size=260, label=f"{tag} spin density")
    # mark methyl sites
    P = b.pos.copy(); P[:, 1] *= -1
    marks = "".join(f'<rect x="{P[i,0]-0.32:.2f}" y="{P[i,1]-0.32:.2f}" width="0.64" height="0.64" '
                    f'fill="none" stroke="var(--au)" stroke-width="0.16"/>' for i in ms["best"])
    pic = pic.replace("</svg>", marks + "</svg>")
    c = dict(tag=tag, cells=r["cells"], formula=b.formula, h=b.h, S=S, nullity=hk["nullity"],
             imb=b.nA - b.nB, pg=point_group(b), gap_huckel_eV=hk["gap"] * T_EV, mf_gap_eV=mf["qp_gap"] * T_EV, K=hk["K"],
             hub_gap=r["cas_gap_meV"], ppp_gap=r.get("ppp_cas_gap_meV"), mf_dEST=r.get("mf_dEST_yam_meV"),
             ppp_y0=r.get("ppp_y0"), ppp_cas_y0=r.get("ppp_cas_y0"), hub_y0=r.get("y0_puhf"),
             mmax=float(np.abs(mf["m"]).max()), nfod=r["xtb_nfod"], planarity=r["xtb_planarity_rms"],
             clar=r.get("clar"), novelty=r["novelty"], methyl=ms, svg=pic, cls=r.get("cls"))
    if c["S"] == 0 and c["nullity"] > 0:
        c["J_cal_hub"] = c["hub_gap"] * GOB_EXP / GOB_HUB
        c["J_cal_ppp"] = c["ppp_gap"] * GOB_EXP / GOB_PPP
    cands.append(c)

d = pd.read_csv("screen.tsv", sep="\t")
s2 = pd.read_csv("stage2.tsv", sep="\t")
ev = d[d.imb % 2 == 0]
funnel = [
    ("All benzenoids, 1–12 rings (matches OEIS A018190)", len(d)),
    ("Even electron count (drops S = ½ monoradicals)", len(ev)),
    ("Open-shell graph signal: zero modes, or Hückel gap < 0.2|t| (0.54 eV)", int(((ev.nullity > 0) | (ev.gap_t < 0.2)).sum())),
    ("Flat: no cove or fjord (H···H ≥ 1.7 Å in ideal planar geometry)", len(s2)),
    ("Spin-polarised in mean-field Hubbard (U = 1.2|t|)", int((s2.mmax > 0.05).sum())),
    ("Correlated models (Hubbard CAS + PPP CASCI): top of each class + concealed census", 50 + 47),
    ("Shortlist: GFN2-xTB relaxation, NFOD, PubChem", 12),
    ("Ranked candidates on this page", 5),
]
val = json.load(open("validation.json"))
gob = svg(Benzenoid(parse_cells("0,2;0,3;0,4;1,2;1,3;2,2;3,1;3,2;4,0;4,1;4,2")),
          mf_hubbard(Benzenoid(parse_cells("0,2;0,3;0,4;1,2;1,3;2,2;3,1;3,2;4,0;4,1;4,2")), 1.2)["m"], size=200,
          label="Clar's goblet spin density")
json.dump(dict(cands=cands, funnel=funnel, validation=val, goblet_svg=gob,
               census=dict(concealed_total=106, concealed_flat_or_cove=47, concealed_flat=5,
                           nonconv=int((~s2.conv).sum()))),
          open("page_data.json", "w"), default=float, indent=0)
for c in cands:
    print(c["tag"], c["formula"], c["pg"], "S", c["S"], "hub", round(c["hub_gap"], 1), "ppp", round(c["ppp_gap"], 1),
          "Jcal", round(c.get("J_cal_hub", 0), 1), round(c.get("J_cal_ppp", 0), 1), "y0", c["ppp_y0"], c["ppp_cas_y0"],
          "methyl", c["methyl"]["k"], c["methyl"]["best_symmetry"], "/", c["methyl"]["n_symops"], "mmax", round(c["mmax"], 3))

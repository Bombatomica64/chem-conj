"""JSON records (with SVG pictures) for routes and products."""
from __future__ import annotations

import math

from .draw import svg
from .finalists import steric_check


def product_record(p, pics=True):
    return {
        "smiles": p.mol.smiles() if not p.mol.periodic else None,
        "formula": p.mol.formula(),
        "periodic": p.mol.periodic,
        "n6": p.n6, "n5": p.n5, "nme": p.nme, "paths": p.paths,
        "energy_proxy": round(p.score, 3), "weight": round(p.weight, 4),
        "svg": svg(p.mol, 300, 200) if pics else None,
    }


def route_record(r, T, pics=True, sterics=True):
    fwd = r.fwd or {}
    rec = {
        "monomers": r.monomer_smiles,
        "monomer_formulas": [m.formula() for m in r.monomers],
        "monomer_mw": [round(x, 1) for x in r.extra.get("mw", [])],
        "quotient": r.supercell,
        "n_cdh": r.n_cdh, "n_methyl": r.n_me, "n_ullmann": r.n_ull,
        "n_labelings": r.n_labelings,
        "score": round(r.score, 3),
        "score_exact": r.extra.get("score_exact"),
        "fwd_selectivity": fwd.get("selectivity"),
        "fwd_target_rank": fwd.get("target_rank"),
        "fwd_n_products": fwd.get("n_products"),
        "ullmann_selectivity": round(r.ull_sel, 3), "ullmann_note": r.ull_note,
        "symmetry": round(r.symmetry, 2),
        "volatile": r.volatile,
        "pubchem_term": r.extra.get("pubchem_term"),
        "pubchem": [{h: (d.get(h) or {}).get("cids") for h in ("Br", "I", "H")} for d in r.extra.get("pubchem", [])],
        "flags": r.flags,
        "competitors": [product_record(p, pics) for p in fwd.get("competitors", [])[:3]],
    }
    if pics:
        rec["monomer_svgs"] = [svg(m, 260, 190) for m in r.monomers]
        rec["precursor_svg"] = svg(r.precursor, 320, 220, ncells=2) if (r.n_ull and len(r.monomers) > 1) or T.periodic else None
        rec["target_svg"] = svg(T, 320, 220, ncells=3)
    if sterics:
        rec["sterics"] = [steric_check(m) for m in r.monomers]
    return rec

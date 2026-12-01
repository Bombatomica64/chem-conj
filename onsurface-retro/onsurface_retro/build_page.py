"""Assemble out/page/data.json from out/validation.json and out/candidates.json.
The page shell is page/index.html (static); it fetches data.json."""
from __future__ import annotations

import json
import os
import shutil

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "out")


def slim_route(r):
    keep = ("monomers", "monomer_formulas", "monomer_mw", "supercell", "n_cdh", "n_methyl", "n_ullmann",
            "score", "score_exact", "fwd_selectivity", "fwd_target_rank", "fwd_n_products", "ullmann_selectivity",
            "ullmann_note", "symmetry", "volatile", "pubchem_term", "pubchem", "flags", "competitors",
            "monomer_svgs", "precursor_svg", "sterics", "n_labelings")
    return {k: r.get(k) for k in keep}


def main():
    with open(os.path.join(OUT, "validation.json")) as f:
        val = json.load(f)
    cand = None
    p = os.path.join(OUT, "candidates.json")
    if os.path.exists(p):
        with open(p) as f:
            cand = json.load(f)
    abl = {}
    pa = os.path.join(OUT, "validation.nopubchem.json")
    if os.path.exists(pa):
        with open(pa) as f:
            for row in json.load(f)["inverse"]:
                abl[row["id"]] = [(h.get("rank"), h.get("rank_tie_hi")) if h["found"] else None for h in row["lit"]]
    targets = []
    for row in val["inverse"]:
        tsvg = row["top"][0]["target_svg"] if row["top"] else None
        lit_ranks = []
        for i, h in enumerate(row["lit"]):
            ab = abl.get(row["id"], [None] * 9)
            lit_ranks.append({"monomer": h["monomer"], "found": h["found"], "rank": h.get("rank"),
                              "ablation": ab[i] if i < len(ab) else None,
                              "rank_hi": h.get("rank_tie_hi"), "route": slim_route(h["route"]) if h["found"] else None})
        targets.append({
            "id": row["id"], "group": "validation", "name": row["target_name"], "formula": row["target_formula"],
            "periodic": row["target_periodic"], "note": row["note"], "confidence": row["confidence"],
            "reference": row["reference"], "doi": row.get("doi"), "n_routes": row["n_routes"],
            "seconds": row["seconds"], "target_svg": tsvg, "lit": lit_ranks,
            "routes": [slim_route(r) for r in row["top"]],
            "stats": row["stats"],
        })
    if cand:
        for row in cand["rows"]:
            sc = row["screen"]
            tsvg = row["top"][0]["target_svg"] if row["top"] else None
            targets.append({
                "id": "ng-" + sc["tag"], "group": "candidate", "name": f"{sc['tag']} ({sc['cls']})",
                "formula": sc["formula"], "periodic": False, "screen": sc, "target_smiles": row["target_smiles"],
                "known_cids": row["target_known_cids"], "n_routes": row["n_routes"], "target_svg": tsvg,
                "routes": [slim_route(r) for r in row["top"]], "stats": row["stats"],
            })
    data = {"targets": targets, "forward": val["forward"], "params": val["params"],
            "seconds": val["seconds"], "candidates_seconds": cand["seconds"] if cand else None}
    pd = os.path.join(OUT, "page")
    os.makedirs(pd, exist_ok=True)
    with open(os.path.join(pd, "data.json"), "w") as f:
        json.dump(data, f, separators=(",", ":"))
    shutil.copy(os.path.join(ROOT, "page", "index.html"), os.path.join(pd, "index.html"))
    print("wrote", pd, os.path.getsize(os.path.join(pd, "data.json")) // 1024, "KB data")


if __name__ == "__main__":
    main()

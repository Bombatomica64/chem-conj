"""Run the planner on the sibling screen's open-shell shortlist (read-only input).

Run:  python -m onsurface_retro.candidates [--offline] [--shortlist PATH]
Writes out/candidates.json.
"""
from __future__ import annotations

import argparse
import json
import os
import time

from .graph import from_smiles
from .planner import plan
from .report import route_record

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT = os.path.join(os.path.dirname(ROOT), "nanographene", "shortlist.json")
KEEP = ("tag", "cls", "formula", "h", "n", "sym", "y0_no", "y1_no", "cas_gap_meV", "ppp_cas_gap_meV",
        "ppp_cas_S", "ppp_cas_y0", "xtb_nfod", "xtb_planarity_rms", "nullity", "imb", "S_lieb", "cells")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--offline", action="store_true")
    ap.add_argument("--shortlist", default=DEFAULT)
    a = ap.parse_args(argv)
    log = lambda *x: print(*x, flush=True)
    with open(a.shortlist) as f:
        sl = json.load(f)
    rows = []
    cache = {}
    t0 = time.time()
    for e in sl:
        smi = e["novelty"]["smiles"]
        T = from_smiles(smi)
        ranked, stats = plan(e["tag"], T, pubchem="offline" if a.offline else "online", log=log, fwd_cache=cache,
                             finite_ullmann=2, top_n=15)
        nov = e.get("novelty", {})
        rows.append({
            "screen": {k: e.get(k) for k in KEEP},
            "target_smiles": smi,
            "target_known_cids": nov.get("exact_cids", []),
            "n_routes": len(ranked),
            "stats": stats,
            "top": [route_record(r, T) for r in ranked[:5]],
        })
        best = ranked[0] if ranked else None
        log(f"  -> {e['tag']}: {len(ranked)} routes; best fwd_sel "
            f"{best.fwd.get('selectivity') if best else None} monomers {best.monomer_smiles if best else None}")
    out = os.path.join(ROOT, "out", "candidates.json")
    with open(out, "w") as f:
        json.dump({"source": a.shortlist, "rows": rows, "seconds": round(time.time() - t0, 1)}, f, indent=1)
    log(f"wrote {out} in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()

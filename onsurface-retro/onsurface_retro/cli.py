"""Plan routes to one target.

  python -m onsurface_retro.cli "SMILES"                 # finite nanographene
  python -m onsurface_retro.cli --agnr 7 --kmax 2        # armchair ribbon
  python -m onsurface_retro.cli --zgnr 6 --kmin 2 --kmax 3
  python -m onsurface_retro.cli --forward "Brc1...Br" --gnr   # forward only: what does this precursor give?
"""
from __future__ import annotations

import argparse
import json

from .forward import dimerise, forward_outcome, polymerise
from .graph import agnr, from_smiles, zgnr
from .planner import plan


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles", nargs="?")
    ap.add_argument("--agnr", type=int)
    ap.add_argument("--zgnr", type=int)
    ap.add_argument("--kmin", type=int, default=1)
    ap.add_argument("--kmax", type=int, default=2)
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--max-ullmann", type=int, default=None)
    ap.add_argument("--offline", action="store_true", help="PubChem from cache only")
    ap.add_argument("--no-pubchem", action="store_true")
    ap.add_argument("--forward", help="precursor SMILES: run the forward simulation only")
    ap.add_argument("--gnr", action="store_true", help="with --forward: polymerise a dihalide")
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args(argv)
    if a.forward:
        M = from_smiles(a.forward)
        nx_ = sum(e == "X" for e in M.elem)
        P = polymerise(M).supercell(2) if a.gnr else (dimerise(M) if nx_ == 1 else M)
        out = forward_outcome(P, None)
        for p in out["products"][:10]:
            print(f"{p.weight:6.1%}  E={p.score:8.3f}  hex={p.n6} pent={p.n5} CH3={p.nme}  {p.mol.formula()}  "
                  f"{p.mol.smiles() if not p.mol.periodic else '(ribbon)'}")
        return
    if a.agnr:
        T = agnr(a.agnr)
    elif a.zgnr:
        T = zgnr(a.zgnr)
    else:
        T = from_smiles(a.smiles)
    pc = "off" if a.no_pubchem else ("offline" if a.offline else "online")
    ranked, stats = plan("target", T, kmin=a.kmin, kmax=a.kmax, max_ullmann=a.max_ullmann, pubchem=pc)
    rows = []
    for i, r in enumerate(ranked[: a.top]):
        rows.append({"rank": i + 1, "score": round(r.score, 3), "exact": r.extra.get("score_exact"),
                     "fwd_sel": r.fwd.get("selectivity"), "ull_sel": r.ull_sel, "monomers": r.monomer_smiles,
                     "cdh": r.n_cdh, "methyl": r.n_me, "ullmann": r.n_ull, "flags": r.flags})
    if a.json:
        print(json.dumps(rows, indent=1))
    else:
        for x in rows:
            fs = "-" if x["fwd_sel"] is None else f"{x['fwd_sel']:.2f}"
            print(f"{x['rank']:3d}  S={x['score']:6.2f}  fwd={fs}  ull={x['ull_sel']:.2f}  "
                  f"CDH={x['cdh']} CH3={x['methyl']} U={x['ullmann']}  {' + '.join(x['monomers'])}  {x['flags']}")


if __name__ == "__main__":
    main()

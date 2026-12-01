"""Validation: inverse (target -> is the literature precursor recovered, at what rank) and forward
(literature precursor -> is the observed product the predicted major product).

Run:  python -m onsurface_retro.validate [--offline] [--only id1,id2]
Writes out/validation.json and out/validation.md.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

from . import forward as F
from .forward import dimerise, forward_outcome, polymerise
from .graph import agnr, chiral_ribbons, from_smiles, zgnr
from .planner import plan
from .report import route_record, product_record

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LIT = os.path.join(ROOT, "lit", "literature.json")
OUT = os.path.join(ROOT, "out")


def lit_index():
    with open(LIT) as f:
        return {e["id"]: e for e in json.load(f)}


def chevron_target(lit):
    """No independent chevron structure is available offline: the target is the forward product of
    the published monomer (one-monomer cell). The inverse test is then only a ranking test."""
    M = from_smiles(lit["chevron-tptp"]["precursor_smiles"])
    P = polymerise(M)
    out = forward_outcome(P, None)
    return out["products"][0].mol


GNR_TARGETS = {
    "7agnr-dbba": lambda lit: agnr(7),
    "9agnr-dbtp": lambda lit: agnr(9),
    "5agnr-dbp": lambda lit: agnr(5),
    "ppp-dbtp-3agnr": lambda lit: agnr(3),
    "6zgnr-monomer1a": lambda lit: zgnr(6),
    "chevron-tptp": chevron_target,
}

INVERSE_CASES = [
    # id, kmin, kmax, note
    ("7agnr-dbba", 1, 2, ""),
    ("9agnr-dbtp", 1, 2, ""),
    ("5agnr-dbp", 1, 4, "3,9 and 3,10 isomers both reported"),
    ("ppp-dbtp-3agnr", 1, 3, "PPP is the Ullmann product; lateral fusion to wider ribbons is not modelled"),
    ("6zgnr-monomer1a", 2, 3, "methyl ring closure inside a polymer"),
    ("chevron-tptp", 1, 1, "target = forward product of the published monomer (not independent)"),
    ("rhombene4-ovalene", 1, 1, "methyl-only route"),
    ("rhombene5-pentacene", 1, 1, "methyl + cyclodehydrogenation; C70, complete search over 806k routes"),
    ("triangulene-dimer-direct", 1, 1, "methyl route to a non-Kekule product"),
    ("triangulene-dimer-phenylene", 1, 1, "methyl route to a non-Kekule product"),
    ("hbc-from-hpb", 1, 1, "no positive Au(111) report: solution Scholl benchmark only"),
]

FORWARD_CASES = [
    ("7agnr-dbba", "target", "7-AGNR"),
    ("9agnr-dbtp", "target", "9-AGNR"),
    ("5agnr-dbp", "target", "5-AGNR (3,9 isomer)"),
    ("5agnr-dbp:alt", "target", "5-AGNR (3,10 isomer)"),
    ("ppp-dbtp-3agnr", "target", "poly(para-phenylene)"),
    ("6zgnr-monomer1a", "target", "6-ZGNR"),
    ("6zgnr-monomer1b-pentagon", "pentagon", "6-ZGNR backbone with fluoranthene-type pentagon at the extra phenyl"),
    ("3-1-chgnr-22dbba", "chiral31", "(3,1)-chiral GNR, not 7-AGNR"),
    ("rhombene4-ovalene", "target", "[4]rhombene"),
    ("rhombene5-pentacene", "target", "[5]rhombene"),
    ("triangulene-dimer-direct", "target", "triangulene dimer"),
    ("triangulene-dimer-phenylene", "target", "phenylene-bridged triangulene dimer"),
    ("hbc-from-hpb", "target", "HBC (solution Scholl; no Au(111) report)"),
    ("extended-clar-goblet-au", "failure", "on Au(111): demethylation and pentagons, no target (works on Cu(111))"),
]


def target_of(lit, id_):
    e = lit[id_]
    if e["target_kind"] == "gnr":
        return GNR_TARGETS[id_](lit)
    return from_smiles(e["target_smiles"])


def lit_monomer_keys(e):
    keys = []
    for k in ("precursor_smiles", "precursor_smiles_alt"):
        if e.get(k):
            keys.append(from_smiles(e[k]).key())
    return keys


def lit_smiles(e):
    return [from_smiles(e[k]).smiles() for k in ("precursor_smiles", "precursor_smiles_alt") if e.get(k)]


def competition_rank(ranked, route):
    s = round(route.score, 2)
    lo = 1 + sum(1 for r in ranked if round(r.score, 2) > s)
    hi = sum(1 for r in ranked if round(r.score, 2) >= s)
    return lo, hi


def run_inverse(lit, ids=None, pubchem="online", log=print):
    rows = []
    import gc
    for id_, kmin, kmax, note in INVERSE_CASES:
        fwd_cache = {}  # per target: nothing is shared across targets, and it holds product graphs
        base = id_.split(":")[0]
        if ids and base not in ids:
            continue
        e = lit[base]
        T = target_of(lit, base)
        extra = {"allow_ullmann": False, "max_routes": 1000000} if id_.endswith(":noU") else {}
        keys = lit_monomer_keys(e)
        t0 = time.time()
        ranked, stats = plan(id_, T, kmin=kmin, kmax=kmax, must=set(keys), pubchem=pubchem, log=log,
                             fwd_cache=fwd_cache, **extra)
        hits = []
        for key, disp in zip(keys, lit_smiles(e)):
            pos = next((i for i, r in enumerate(ranked) if key in r.key), None)
            if pos is None:
                hits.append({"monomer": disp, "found": False})
            else:
                r = ranked[pos]
                lo, hi = competition_rank(ranked, r)
                hits.append({"monomer": disp, "found": True, "rank": lo, "rank_tie_hi": hi,
                             "position": pos + 1, "score_exact": r.extra.get("score_exact"),
                             "route": route_record(r, T)})
        rows.append({
            "id": id_, "target_name": e["target_name"], "note": note, "confidence": e["confidence"],
            "reference": e["reference"], "doi": e.get("doi"), "n_routes": len(ranked), "stats": stats,
            "seconds": round(time.time() - t0, 1), "lit": hits,
            "truncated": any(st.get("truncated") for st in stats), "restricted": id_.endswith(":noU"),
            "top": [route_record(r, T) for r in ranked[:5]],
            "target_formula": T.formula(), "target_periodic": T.periodic,
            "budget_hit": any(r.extra.get("budget_hit") for r in ranked[:1]),
            "n_simulated": sum(1 for r in ranked if r.extra.get("score_exact")),
        })
        n_ranked = len(ranked)
        del ranked
        gc.collect()
        best = min((h["rank"] for h in hits if h["found"]), default=None)
        log(f"  -> {id_}: literature precursor rank {best} of {n_ranked}")
    return rows


def forward_one(lit, id_, kind, pics=True):
    base = id_.split(":")[0]
    e = lit[base]
    smi = e["precursor_smiles_alt"] if id_.endswith(":alt") else e["precursor_smiles"]
    M = from_smiles(smi)
    nx_ = sum(x == "X" for x in M.elem)
    # sp3 C-H bridgeheads (dihydro precursors) dehydrogenate on the surface before ring closure
    M = M.copy_with(sp3=[s and M.nH(i) == 3 for i, s in enumerate(M.sp3)])
    if e["target_kind"] == "gnr":
        P = polymerise(M).supercell(2)
    elif nx_ == 1:
        P = dimerise(M)
    else:
        P = M
    T = target_of(lit, base) if kind == "target" else None
    total = None
    if P.periodic and T is not None:
        total = math.lcm(P.n, T.n)
        while total < 3 * P.n:
            total *= 2
    out = forward_outcome(P, T.key(total) if T is not None else None, key_total=total)
    prods = out["products"]
    top = prods[0]
    if kind == "target":
        ok = out["target_rank"] == 1
        detail = f"target rank {out['target_rank']}, selectivity {out['selectivity']:.2f}"
        sel = out["selectivity"]
    elif kind == "pentagon":
        ok = top.n5 > 0
        sel = sum(p.weight for p in prods if p.n5 > 0)
        detail = f"top product has {top.n5} pentagon(s) per {2 if P.periodic else 1} monomer(s); weight of pentagon products {sel:.2f}"
    elif kind == "chiral31":
        matched = None
        for Tv in ((3, 1), (1, 3), (2, 1), (1, 2)):
            for n_at in (top.mol.n // 2, top.mol.n):
                for rib in chiral_ribbons(Tv, n_at):
                    tot = math.lcm(top.mol.n, rib.n)
                    while tot < 3 * top.mol.n:
                        tot *= 2
                    if rib.key(tot) == top.mol.key(tot):
                        matched = Tv
                        break
                if matched:
                    break
            if matched:
                break
        a7 = agnr(7)
        tot = math.lcm(top.mol.n, a7.n)
        while tot < 3 * top.mol.n:
            tot *= 2
        is7 = a7.key(tot) == top.mol.key(tot)
        ok = matched == (3, 1) or matched == (1, 3)
        sel = top.weight
        detail = f"top product: {'7-AGNR' if is7 else ('chiral ' + str(matched) + ' ribbon' if matched else 'unrecognised ribbon')}"
    else:  # failure case: experiment says the target does not form on Au(111)
        ok = None
        sel = None
        detail = (f"rule set predicts {top.mol.formula()} with {top.nme} methyl closures, {top.n6} hexagons, "
                  f"{top.n5} pentagons; demethylation is outside the rule set")
    return {"id": id_, "observed": None, "pass": ok, "detail": detail, "selectivity": sel,
            "n_products": out["n_products"], "products": [product_record(p, pics) for p in prods[:4]],
            "precursor_smiles": smi, "truncated": out["truncated"]}


def run_forward(lit, ids=None, log=print):
    rows = []
    for id_, kind, observed in FORWARD_CASES:
        if ids and id_.split(":")[0] not in ids:
            continue
        t0 = time.time()
        r = forward_one(lit, id_, kind)
        r["observed"] = observed
        r["kind"] = kind
        r["reference"] = lit[id_.split(":")[0]]["reference"]
        r["confidence"] = lit[id_.split(":")[0]]["confidence"]
        # sensitivity to the pentagon strain prior
        sens = {}
        if kind in ("target", "pentagon", "chiral31"):
            for e5 in (0.15, 0.5):
                old = F.E5_STRAIN
                F.E5_STRAIN = e5
                try:
                    sens[str(e5)] = forward_one(lit, id_, kind, pics=False)["pass"]
                finally:
                    F.E5_STRAIN = old
        r["pass_vs_pentagon_prior"] = sens
        r["seconds"] = round(time.time() - t0, 1)
        rows.append(r)
        log(f"  forward {id_}: pass={r['pass']} {r['detail']} ({r['seconds']}s)")
    return rows


def write_md(inv, fwd, path):
    L = ["# Validation", "", "## Inverse: target -> literature precursor rank", "",
         "| case | routes | literature monomer | rank (tie range) | fwd sel | notes |", "|---|---|---|---|---|---|"]
    for row in inv:
        for h in row["lit"]:
            if h["found"]:
                rk = f"{h['rank']}" + (f" ({h['rank']}-{h['rank_tie_hi']})" if h["rank_tie_hi"] > h["rank"] else "")
                fs = f"{h['route']['fwd_selectivity']:.2f}"
            else:
                rk, fs = "not found", "-"
            L.append(f"| {row['id']} | {row['n_routes']} | `{h['monomer']}` | {rk} | {fs} | {row['note']} |")
    L += ["", "## Forward: literature precursor -> observed product", "",
          "| case | observed | pass | detail | pass at E5=0.15 / 0.5 |", "|---|---|---|---|---|"]
    for r in fwd:
        s = r["pass_vs_pentagon_prior"]
        L.append(f"| {r['id']} | {r['observed']} | {r['pass']} | {r['detail']} | {s.get('0.15', '-')} / {s.get('0.5', '-')} |")
    with open(path, "w") as f:
        f.write("\n".join(L) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--offline", action="store_true", help="PubChem from cache only")
    ap.add_argument("--only", default="")
    ap.add_argument("--no-pubchem", action="store_true", help="ablation: drop the PubChem prior")
    ap.add_argument("--inverse-only", action="store_true")
    a = ap.parse_args(argv)
    ids = set(a.only.split(",")) if a.only else None
    lit = lit_index()
    os.makedirs(OUT, exist_ok=True)
    log = lambda *x: print(*x, flush=True)
    t0 = time.time()
    fwd = [] if a.inverse_only else run_forward(lit, ids, log=log)
    pc = "off" if a.no_pubchem else ("offline" if a.offline else "online")
    inv = run_inverse(lit, ids, pubchem=pc, log=log)
    res = {"inverse": inv, "forward": fwd, "seconds": round(time.time() - t0, 1),
           "params": {"E5_STRAIN": F.E5_STRAIN, "TAU": F.TAU, "RIGID_MAX_DIST": F.RIGID_MAX_DIST}}
    suffix = ("" if not ids else ".partial") + (".nopubchem" if a.no_pubchem else "")
    with open(os.path.join(OUT, f"validation{suffix}.json"), "w") as f:
        json.dump(res, f, indent=1)
    write_md(inv, fwd, os.path.join(OUT, f"validation{suffix}.md"))
    log(f"done in {res['seconds']}s")


if __name__ == "__main__":
    main()

"""Deterministic ranking: mean-field data -> correlated models -> shortlist -> xTB/Clar/PubChem -> top 5.

Every choice is a rule in this file. No hand-picked molecules.

Classes (from the exact graph screen):
  concealed  N_A = N_B but eta > 0 (no Kekule structure, Lieb S = 0): singlet polyradicals, Clar's-goblet type
  kekule     eta = 0 but HOMO-LUMO gap < 0.2|t|: singlet diradicaloids
  highspin   N_A != N_B: Lieb S = |N_A - N_B|/2 >= 1

usage: python rank.py SCAN_DIR [NCORR] [NSHORT]
"""
import os
import sys
import json
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
import pandas as pd
from multiprocessing import Pool

from ng import Benzenoid, parse_cells, huckel, clar_ilp, T_EV
from shapes import KNOWN
from benzenoids import syms

SCAN = sys.argv[1]
NCORR = int(sys.argv[2]) if len(sys.argv) > 2 else 15
NSHORT = int(sys.argv[3]) if len(sys.argv) > 3 else 4
QUOTA = {"concealed": 2, "kekule": 1, "highspin": 2}
H_PUBLISHED = 10          # Wahab & Gershoni-Poranne (PCCP 2025) screened every benzenoid up to 10 rings (xTB)
J_WINDOW = (5.0, 300.0)   # meV: measurable by STM inelastic spin-flip spectroscopy


def pendants(cells):
    s = set(cells)
    D = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    return sum(1 for q, r in s if sum((q + a, r + b) in s for a, b in D) == 1)


def classify(row):
    if row.imb != 0:
        return "highspin"
    return "concealed" if row.eta > 0 else "kekule"


def prescore(d):
    """Mean-field pre-score per class (higher is better). Terms: open-shell strength, symmetry (simpler
    precursor), size and pendant rings (synthetic cost, reactivity), spin localisation."""
    sym2 = (d.sym >= 2).astype(float)
    common = 0.3 * sym2 - 0.05 * (d.h - 12) - 0.1 * d.pend
    s = pd.Series(-np.inf, index=d.index)
    singlet = d.cls.isin(["concealed", "kekule"]) & d.mf_dEST_meV.between(*J_WINDOW)
    s[singlet] = (d.y0 + common)[singlet]
    hs = d.cls == "highspin"
    s[hs] = (d.mf_dEST_meV / 200 - 2 * d.mmax + common)[hs]
    return s


# ---------------------------------------------------------------- known-substructure detection
def _variants(cells):
    out = []
    for pts in syms(list(cells)):
        mq = min(p[0] for p in pts); mr = min(p[1] for p in pts)
        out.append([(p[0] - mq, p[1] - mr) for p in pts])
    return out


KNOWN_PARENTS = ["[3]triangulene", "[4]triangulene", "[5]triangulene", "Clar's goblet", "[3]rhombene",
                 "[4]rhombene", "bisanthene", "teranthene", "peri-tetracene", "peri-pentacene"]
_KV = {k: _variants(KNOWN[k]) for k in KNOWN_PARENTS}


def known_substructures(cells):
    s = set(cells)
    hits = []
    for name, vs in _KV.items():
        found = False
        for v in vs:
            for q0, r0 in s:
                dq, dr = q0 - v[0][0], r0 - v[0][1]
                if all((q + dq, r + dr) in s for q, r in v):
                    found = True; break
            if found:
                break
        if found:
            hits.append((name, len(KNOWN[name])))
    hits.sort(key=lambda t: -t[1])
    return [h[0] for h in hits]


# ---------------------------------------------------------------- correlated models (one molecule)
def corr(cells):
    from analyze import analyze
    from validate_full import ppp_block
    b = Benzenoid(parse_cells(cells))
    a = analyze(b, ncas=10)
    a["m_site"] = a["m_site"].tolist(); a.pop("cas_E", None)
    a.update(ppp_block(b))
    a["cells"] = cells
    return a


def main():
    d = pd.read_csv(f"{SCAN}/mf.tsv", sep="\t")
    counts = json.load(open(f"{SCAN}/counts.json"))
    d["pend"] = [pendants(parse_cells(c)) for c in d.cells]
    d["cls"] = d.apply(classify, axis=1)
    d["pre"] = prescore(d)
    funnel = dict(mf_total=len(d), mf_converged=int(d.conv.sum()),
                  mf_by_class=d.cls.value_counts().to_dict(),
                  in_J_window_or_highspin=int(np.isfinite(d.pre).sum()),
                  beyond_published_screen=int((np.isfinite(d.pre) & d.conv & (d.h > H_PUBLISHED)).sum()))
    pick = []
    for cls in QUOTA:
        g = d[(d.cls == cls) & np.isfinite(d.pre) & d.conv & (d.h > H_PUBLISHED)].sort_values("pre", ascending=False)
        pick.append(g.head(NCORR))
    pick = pd.concat(pick)
    with Pool(6) as pool:
        res = pool.map(corr, list(pick.cells))
    R = pd.DataFrame(res).set_index("cells")
    pick = pick.join(R[["cas_Sgs", "cas_gap_meV", "ppp_cas_S", "ppp_cas_gap_meV", "ppp_y0", "ppp_cas_y0",
                        "mf_mmax", "m_site"]], on="cells")
    # correlated consistency: both models give the Lieb ground-state spin
    pick["S_lieb"] = pick.imb.abs() / 2
    pick["spin_ok"] = (pick.cas_Sgs == pick.S_lieb) & (pick.ppp_cas_S == pick.S_lieb)
    sym2 = (pick.sym >= 2).astype(float)
    common = 0.3 * sym2 - 0.05 * (pick.h - 12) - 0.1 * pick.pend
    sing = pick.cls != "highspin"
    jlo, jhi = J_WINDOW
    pick["final"] = np.where(
        sing,
        pick.ppp_y0.fillna(0) + common - 1.0 * ~pick.cas_gap_meV.between(jlo, jhi),
        np.minimum(pick.cas_gap_meV, pick.ppp_cas_gap_meV) / 300 - 2 * pick.mmax + common)
    pick.loc[~pick.spin_ok, "final"] = -np.inf
    funnel["correlated"] = len(pick)
    funnel["correlated_spin_consistent"] = int(pick.spin_ok.sum())
    short = []
    for cls in QUOTA:
        g = pick[(pick.cls == cls) & np.isfinite(pick.final)].sort_values("final", ascending=False)
        short.append(g.head(NSHORT))
    short = pd.concat(short)
    funnel["shortlist"] = len(short)
    # expensive / networked checks on the shortlist only
    import xtb_tools
    from novelty import check
    cache_f = "novelty_cache.json"
    cache = json.load(open(cache_f)) if os.path.exists(cache_f) else {}
    os.makedirs(f"{SCAN}/xyz", exist_ok=True)
    rows = []
    for _, r in short.iterrows():
        b = Benzenoid(parse_cells(r.cells))
        S = abs(b.nA - b.nB) // 2
        at, _, rms = xtb_tools.optimise(b, uhf=2 * S)
        tag = f"h{r.h}_{r.cls}_{len(rows)}"
        at.write(f"{SCAN}/xyz/{tag}.xyz")
        if r.cells not in cache:
            cache[r.cells] = check(b)
            json.dump(cache, open(cache_f, "w"))
        nov = cache[r.cells]
        parents = known_substructures(parse_cells(r.cells))
        identical_to_known = any(len(KNOWN[p]) == r.h for p in parents)  # PubChem misses some made molecules
        novel = (not nov["exact_cids"] and not nov["skeleton_hits"] and nov["exact_cids"] != "ERROR"
                 and not identical_to_known)
        hk = huckel(b)
        row = r.to_dict()
        row.update(tag=tag, formula=b.formula, nfod=xtb_tools.nfod(at), planarity=rms, novelty=nov, novel=novel,
                   clar0=clar_ilp(b, 0) if r.eta == 0 else None, clar2=clar_ilp(b, 2) if b.n % 2 == 0 else None,
                   gap_huckel_eV=hk["gap"] * T_EV, parents=parents, identical_to_known=identical_to_known)
        rows.append(row)
        print(tag, b.formula, r.cls, "final", round(r.final, 3), "novel", novel, row["parents"], flush=True)
    S = pd.DataFrame(rows)
    top = []
    for cls, k in QUOTA.items():
        g = S[(S.cls == cls) & S.novel & (S.h > H_PUBLISHED)].sort_values("final", ascending=False)
        top += list(g.head(k).tag)
    funnel["novel_in_shortlist"] = int(S.novel.sum())
    funnel["top"] = len(top)
    out = dict(counts=counts, funnel=funnel, shortlist=S.to_dict("records"), top=top,
               params=dict(NCORR=NCORR, NSHORT=NSHORT, QUOTA=QUOTA, J_WINDOW=J_WINDOW))
    json.dump(out, open(f"{SCAN}/rank.json", "w"), default=float, indent=0)
    print("top:", top)


if __name__ == "__main__":
    main()

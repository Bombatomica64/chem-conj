"""Stage 3: rank stage-2 survivors, then run correlated models (Hubbard CAS(10,10), PPP-UHF,
PPP-CASCI(10,10)) on the top of each class. Writes stage3.json."""
import os, sys, json
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "4")
import numpy as np
import pandas as pd
from ng import Benzenoid, parse_cells
from analyze import analyze
from validate_full import ppp_block

NTOP = int(sys.argv[1]) if len(sys.argv) > 1 else 30


def load():
    d = pd.read_csv("stage2.tsv", sep="\t")
    funnel = {"stage2_in": len(d)}
    d = d[(d.dCC > 2.0) & (d.dHH >= 1.7)]
    funnel["sterically_ok"] = len(d)
    d = d[d.mmax > 0.05]
    funnel["spin_polarised_MF"] = len(d)
    d = d.copy()
    d["cls"] = np.where(d.imb == 0, "singlet-diradicaloid", "high-spin")
    return d, funnel


def pick(d):
    sel = []
    D = d[d.cls == "singlet-diradicaloid"]
    # singlet class: rank by MF diradical character, keep ST gaps measurable by STM (5-300 meV)
    D = D[(D.mf_dEST_meV > 5) & (D.mf_dEST_meV < 300)]
    sel.append(D.sort_values(["y0", "sym"], ascending=False).head(NTOP))
    T = d[d.cls == "high-spin"]
    # high-spin class: robust triplet (large E(BS singlet)-E(triplet)), delocalised spin (low mmax)
    T = T.assign(score=T.mf_dEST_meV / 1000 - 2 * T.mmax + 0.05 * T.sym)
    sel.append(T.sort_values("score", ascending=False).head(NTOP))
    return pd.concat(sel)


if __name__ == "__main__":
    d, funnel = load()
    funnel["by_class"] = d.cls.value_counts().to_dict()
    funnel["by_class_h"] = {f"{c}|{h}": int(v) for (c, h), v in d.groupby(["cls", "h"]).size().items()}
    top = pick(d)
    rows = []
    for _, r in top.iterrows():
        b = Benzenoid(parse_cells(r.cells))
        a = analyze(b, ncas=10)
        a["m_site"] = a["m_site"].tolist(); a.pop("cas_E", None)
        a.update(ppp_block(b))
        a.update(cells=r.cells, sym=int(r.sym), cls=r.cls, mf_y0_stage2=float(r.y0), dHH=float(r.dHH))
        rows.append(a)
        print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in a.items() if k != "m_site"}), flush=True)
    json.dump(dict(funnel=funnel, rows=rows), open("stage3.json", "w"), default=float)

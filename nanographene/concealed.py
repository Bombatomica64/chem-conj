"""Full census of concealed non-Kekulé benzenoids (N_A = N_B but nullity > 0), h <= 12, flat or cove
(no fjord). Runs Hubbard MF/CAS and PPP on each. Writes concealed.json."""
import os, json
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "3")
import pandas as pd
from ng import Benzenoid, parse_cells
from analyze import analyze
from validate_full import ppp_block
from stage2 import steric

d = pd.read_csv("screen.tsv", sep="\t")
c = d[(d.imb == 0) & (d.nullity > 0) & (d.worst_bay <= 4)]
rows = []
for _, r in c.iterrows():
    b = Benzenoid(parse_cells(r.cells))
    dHH, dCC = steric(b)
    if dCC < 2.0:
        continue
    a = analyze(b, ncas=10)
    a["m_site"] = a["m_site"].tolist(); a.pop("cas_E", None)
    a.update(ppp_block(b))
    a.update(cells=r.cells, sym=int(r.sym), worst_bay=int(r.worst_bay), dHH=dHH, cls="concealed")
    rows.append(a)
    print(r.h, r.cells, r.sym, r.worst_bay, round(a["cas_gap_meV"], 1), round(a.get("ppp_cas_gap_meV", 0), 1),
          round(a.get("ppp_y0") or 0, 2), round(a.get("ppp_cas_y0") or 0, 2), flush=True)
json.dump(rows, open("concealed.json", "w"), default=float)

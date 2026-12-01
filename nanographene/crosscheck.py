"""Independent cross-check of the C screen against the Python implementation (h <= 12):
same benzenoid counts, open-shell counts, flat open-shell set, and identical eta / K / symmetry / |imbalance|
for every surviving molecule. Needs benz12.txt + screen.tsv (python benzenoids.py 12 benz12.txt; python screen.py)
and a C run to h=12 in scan_out/h12."""
import json, sys
import pandas as pd
from benzenoids import canon
from ng import parse_cells, Benzenoid
from stage2 import steric

c = json.load(open("scan_out/h12/counts.json"))
d = pd.read_csv("screen.tsv", sep="\t")
bad = 0
for h in range(1, 13):
    x = d[d.h == h]; ev = x[x.imb % 2 == 0]
    bad += c[str(h)]["benzenoids"] != len(x) or c[str(h)]["even_electron"] != len(ev)
    bad += c[str(h)]["even_nonkekule"] != int((ev.nullity > 0).sum())
cs = pd.read_csv("scan_out/h12/survivors.tsv", sep="\t", header=None, names=["h", "n", "imb", "eta", "sym", "K", "cells"])
py = d[(d.imb % 2 == 0) & ((d.nullity > 0) | (d.gap_t < 0.2))]
py = py[[steric(Benzenoid(parse_cells(s)))[1] > 2.0 and steric(Benzenoid(parse_cells(s)))[0] >= 1.7 for s in py.cells]]
cs["key"] = [canon(list(parse_cells(s))) for s in cs.cells]
py = py.assign(key=[canon(list(parse_cells(s))) for s in py.cells])
m = cs.merge(py, on="key", how="outer", indicator=True, suffixes=("_c", "_p"))
both = m[m._merge == "both"]
only = m[m._merge != "both"]
# molecules only on one side must be gap-threshold cases (python stored gaps rounded to 1e-4)
only_ok = only.gap_t.isna() | (only.gap_t.sub(0.2).abs() < 1e-3)
bad += int((~only_ok).sum())
bad += int((both.eta != both.nullity).sum() + (both.K_c != both.K_p).sum() + (both.sym_c != both.sym_p).sum()
           + (both.imb_c.abs() != both.imb_p.abs()).sum())
print(f"cross-check h<=12: {len(both)} shared survivors, {len(only)} threshold-edge cases, failures: {bad}")
sys.exit(1 if bad else 0)

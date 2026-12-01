"""Stage 4 on the shortlist: GFN2-xTB relaxation (planarity), NFOD at 5000 K, PubChem novelty,
formula, Clar numbers. Merges with stage3/concealed model results. Writes shortlist.json and xyz/."""
import os, json, sys
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "4")
from ng import Benzenoid, parse_cells, clar_numbers
import xtb_tools
from novelty import check

SHORT = [l.split("|") for l in open("img/shortlist.txt").read().strip().splitlines()]
model = {}
s3 = json.load(open("stage3.json"))["rows"]
for r in s3 + json.load(open("concealed.json")):
    model.setdefault(r["cells"], r)
os.makedirs("xyz", exist_ok=True)
out = []
for tag, cells in SHORT:
    tag, cells = tag.strip(), cells.strip()
    b = Benzenoid(parse_cells(cells), tag)
    S = abs(b.nA - b.nB) // 2
    r = dict(model.get(cells, {}))
    r.update(tag=tag, cells=cells, formula=b.formula, n=b.n)
    at, e, rms = xtb_tools.optimise(b, uhf=2 * S)
    at.write(f"xyz/{tag}.xyz")
    r["xtb_planarity_rms"] = rms
    r["xtb_nfod"] = xtb_tools.nfod(at)
    if r.get("nullity", 1) == 0:
        r["clar"] = clar_numbers(b, max_rad=2)
    nov = check(b)
    r["novelty"] = nov
    out.append(r)
    print(tag, b.formula, "plan", round(rms, 3), "nfod", round(r["xtb_nfod"], 2), "clar", r.get("clar"),
          "exact", nov["exact_cids"], "skel", [h["cid"] for h in nov["skeleton_hits"]], nov["formula_hits_searched"], flush=True)
json.dump(out, open("shortlist.json", "w"), default=float)

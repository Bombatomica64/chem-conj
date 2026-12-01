"""Validation of every model layer on known open-shell benzenoids.
Hubbard (U=1.2|t|): MF y0 + CAS(10,10) spin gap. PPP: PUHF y0 + CASCI(10,10) gap and NO-based y0.
GFN2-xTB: NFOD at 5000 K at the relaxed geometry. Output validation.json."""
import os, sys, json
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "4")
import numpy as np
from ng import Benzenoid, y_from_occ, hubbard_cas, T_EV
from shapes import KNOWN
from ppp import best_uhf, casci
from analyze import analyze
import xtb_tools


def ppp_block(b, ncas=10):
    n = b.n; S = abs(b.nA - b.nB) // 2
    lo = best_uhf(b, n // 2 + S, (n + 1) // 2 - S - (n % 2))
    out = {}
    if S == 0 and n % 2 == 0:
        hi = best_uhf(b, n // 2 + 1, n // 2 - 1)
        out["ppp_y0"], out["ppp_y1"] = y_from_occ(lo["occ"])[1], y_from_occ(lo["occ"], 1)[1]
    else:
        out["ppp_y0"] = out["ppp_y1"] = None
    if n % 2 == 0:
        spins = sorted({max(S - 1, 0), S, S + 1})
        r = casci(b, ncas=ncas, spins=spins)
        Sgs = min(r, key=lambda k: r[k][0])
        others = [k for k in r if k != Sgs]
        Sn = min(others, key=lambda k: r[k][0])
        out["ppp_cas_S"] = Sgs
        out["ppp_cas_gap_meV"] = (r[Sn][0] - r[Sgs][0]) * 1000
        out["ppp_cas_Snext"] = Sn
        occ0 = r[0][1] if 0 in r else None
        if S == 0:
            nact = len(occ0); out["ppp_cas_y0"] = float(occ0[nact // 2]); out["ppp_cas_y1"] = float(occ0[nact // 2 + 1])
    return out


if __name__ == "__main__":
    names = sys.argv[1:] or list(KNOWN)
    rows = []
    for name in names:
        b = Benzenoid(KNOWN[name], name)
        r = analyze(b, ncas=10)
        r.pop("m_site"); r.pop("cas_E", None)
        if b.n % 2 == 0:
            r.update(ppp_block(b))
        S = abs(b.nA - b.nB) // 2 if b.n % 2 == 0 else 0
        at, e, rms = xtb_tools.optimise(b, uhf=2 * S if b.n % 2 == 0 else 1)
        r["xtb_nfod"] = xtb_tools.nfod(at)
        r["xtb_planarity_rms"] = rms
        rows.append(r)
        print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}), flush=True)
    json.dump(rows, open("validation.json", "w"), indent=1, default=float)

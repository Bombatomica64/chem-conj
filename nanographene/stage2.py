"""Stage 2: steric check + mean-field Hubbard (U=1.2|t|) on the open-shell, flat survivors of stage 1.
Writes stage2.tsv."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import sys
from multiprocessing import Pool
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from ng import Benzenoid, mf_hubbard, y_from_occ, parse_cells, T_EV

U = 1.2


def steric(b):
    hs = b.h_positions()
    D = squareform(pdist(b.pos)); D[b.A > 0] = 9; np.fill_diagonal(D, 9)
    return float(pdist(hs).min()), float(D.min())


def best_mf(b, nup):
    sols = [mf_hubbard(b, U, nup=nup, ndn=b.n - nup, guess=g, seed=s, maxit=600, tol=1e-7)
            for g, s in (("afm", 0), ("rand", 1))]
    return min(sols, key=lambda r: r["E"])


def work(s):
    b = Benzenoid(parse_cells(s))
    dHH, dCC = steric(b)
    S = abs(b.nA - b.nB) // 2
    n = b.n
    E = {}
    sol = {}
    for Sz in range(max(0, S - 1), S + 2):
        sol[Sz] = best_mf(b, n // 2 + Sz)
        E[Sz] = sol[Sz]["E"]
    gs = min(E, key=E.get)
    lo = sol[S]
    y0_no, y0 = y_from_occ(lo["occ"]) if S == 0 else (np.nan, np.nan)
    y1_no, y1 = y_from_occ(lo["occ"], 1) if S == 0 else (np.nan, np.nan)
    # Yamaguchi-projected singlet-triplet gap for S=0 systems: E_T - E_S (>0: singlet GS)
    if S == 0:
        dS2 = sol[1]["S2"] - sol[0]["S2"]
        dEST = 2 * (E[1] - E[0]) / dS2 * T_EV * 1000 if dS2 > 1e-6 else (E[1] - E[0]) * T_EV * 1000
    else:  # S=1 systems: E(Sz=0 BS) - E(T) (>0: triplet GS), unprojected
        dEST = (E[S - 1] - E[S]) * T_EV * 1000
    m = lo["m"]
    return dict(cells=s, dHH=dHH, dCC=dCC, mf_gsSz=gs, mf_dEST_meV=dEST, y0=y0, y1=y1, y0_no=y0_no,
                mmax=float(np.abs(m).max()), msum=float(np.abs(m).sum()),
                conv=bool(all(v["converged"] for v in sol.values())))


if __name__ == "__main__":
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    d = pd.read_csv("screen.tsv", sep="\t")
    d = d[(d.imb % 2 == 0) & ((d.nullity > 0) | (d.gap_t < 0.2)) & (d.worst_bay <= 3)]
    with Pool(nproc) as pool:
        res = []
        for i, r in enumerate(pool.imap(work, list(d.cells), chunksize=10)):
            res.append(r)
            if i % 500 == 0:
                print(i, flush=True)
    r = pd.DataFrame(res)
    out = d.merge(r, on="cells")
    out.to_csv("stage2.tsv", sep="\t", index=False)
    print(len(out), "done")

"""Batched unrestricted mean-field Hubbard (U = 1.2|t|) over every survivor of the C screen.

Molecules are grouped by atom count n and spin sector, stacked into (B, n, n) arrays and solved together:
batched LAPACK eigh, Anderson-accelerated density mixing, sublattice-AFM initial guess. Two states per
molecule: the Lieb ground-state sector Sz = S and the competing sector (Sz = 1 for S = 0, Sz = S - 1 otherwise).

usage: python mfbatch.py SURVIVORS.tsv OUT.tsv [NPROC]
"""
import os
import sys
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
import pandas as pd
from multiprocessing import Pool

from ng import Benzenoid, parse_cells, T_EV

U = 1.2
TOL = 1e-7
MAXIT = 300
CHUNK = 512


def adjacency(cells):
    b = Benzenoid(parse_cells(cells))
    return b.A.astype(np.float32 if False else np.float64), b.sub, b.nA - b.nB


def solve_batch(A, sub, nup, ndn, guess="afm", seed=0):
    """A: (B,n,n). Converged molecules are removed from the working set each iteration (compaction).
    Returns E, m (B,n), NO occupations (B,n), <S^2>, converged flag, quasiparticle gap."""
    B, n, _ = A.shape
    if guess == "afm":
        s = np.where(sub == 0, 1.0, -1.0)
        x = np.concatenate([0.5 + 0.3 * s, 0.5 - 0.3 * s], axis=1)
    else:
        r = np.random.default_rng(seed).standard_normal((B, n)) * 0.2
        x = np.concatenate([0.5 + r, 0.5 - r], axis=1)
    out_x = x.copy()
    conv = np.zeros(B, bool)
    act = np.arange(B)
    hist_x, hist_f = [], []
    diag = np.arange(n)
    for it in range(MAXIT):
        xa = x
        Aa = A[act]
        Hu = -Aa; Hu[:, diag, diag] += U * xa[:, n:]
        Hd = -Aa; Hd[:, diag, diag] += U * xa[:, :n]
        _, vu = np.linalg.eigh(Hu)
        _, vd = np.linalg.eigh(Hd)
        g = np.concatenate([(vu[:, :, :nup] ** 2).sum(2), (vd[:, :, :ndn] ** 2).sum(2)], axis=1)
        f = g - xa
        done = np.abs(f).max(1) < TOL
        if done.any():
            out_x[act[done]] = g[done]; conv[act[done]] = True
            keep = ~done
            act = act[keep]; xa = xa[keep]; f = f[keep]
            hist_x = [h[keep] for h in hist_x]; hist_f = [h[keep] for h in hist_f]
        if len(act) == 0:
            break
        hist_x.append(xa.copy()); hist_f.append(f.copy())
        if len(hist_x) > 6:
            hist_x.pop(0); hist_f.pop(0)
        if len(hist_f) >= 2:
            dF = np.stack([hist_f[i + 1] - hist_f[i] for i in range(len(hist_f) - 1)], axis=2)
            dX = np.stack([hist_x[i + 1] - hist_x[i] for i in range(len(hist_x) - 1)], axis=2)
            M = np.einsum("bki,bkj->bij", dF, dF) + 1e-12 * np.eye(dF.shape[2])
            gam = np.linalg.solve(M, np.einsum("bki,bk->bi", dF, f)[..., None])[..., 0]
            x = xa + 0.5 * f - np.einsum("bki,bi->bk", dX + 0.5 * dF, gam)
        else:
            x = xa + 0.5 * f
        x = np.clip(x, 0.0, 1.0)
    if len(act):
        out_x[act] = x
    # final consistent quantities from the converged densities
    nu, nd = out_x[:, :n], out_x[:, n:]
    Hu = -A.copy(); Hu[:, diag, diag] += U * nd
    Hd = -A.copy(); Hd[:, diag, diag] += U * nu
    wu, vu = np.linalg.eigh(Hu)
    wd, vd = np.linalg.eigh(Hd)
    Pu = np.einsum("bik,bjk->bij", vu[:, :, :nup], vu[:, :, :nup])
    Pd = np.einsum("bik,bjk->bij", vd[:, :, :ndn], vd[:, :, :ndn])
    nu = np.einsum("bii->bi", Pu); nd = np.einsum("bii->bi", Pd)
    E = wu[:, :nup].sum(1) + wd[:, :ndn].sum(1) - U * (nu * nd).sum(1)
    Sz = 0.5 * (nup - ndn)
    S2 = Sz * (Sz + 1) + ndn - np.einsum("bij,bji->b", Pu, Pd)
    occ = np.sort(np.linalg.eigvalsh(Pu + Pd), axis=1)[:, ::-1]
    homo = np.maximum(wu[:, nup - 1], wd[:, ndn - 1] if ndn > 0 else -np.inf)
    lumo = np.minimum(wu[:, nup], wd[:, ndn])
    return dict(E=E, m=0.5 * (nu - nd), occ=occ, S2=S2, conv=conv, qp=lumo - homo)


def best_of(A, sub, nup, ndn, guesses):
    sols = [solve_batch(A, sub, nup, ndn, g, s) for g, s in guesses]
    E = np.stack([r["E"] for r in sols])
    k = E.argmin(0)
    out = {}
    for key in sols[0]:
        arr = np.stack([r[key] for r in sols])
        out[key] = arr[k, np.arange(arr.shape[1])]
    return out


def yamaguchi(occ, k=0):
    n = occ.shape[1]
    luno = occ[:, n // 2 + k]; hono = occ[:, n // 2 - 1 - k]
    T = (hono - luno) / 2
    return np.clip(1 - 2 * T / (1 + T * T), 0, 1)


def run_group(args):
    cells_list, n, S2x = args   # S2x = |imb| = 2S
    S = S2x // 2
    out = []
    for k in range(0, len(cells_list), CHUNK):
        chunk = cells_list[k:k + CHUNK]
        mats = [adjacency(c) for c in chunk]
        A = np.stack([m[0] for m in mats])
        # orient sublattice so that the majority sublattice is spin up
        sub = np.stack([m[1] if m[2] >= 0 else 1 - m[1] for m in mats])
        G3 = [("afm", 0), ("rand", 1), ("rand", 2)]
        lo = best_of(A, sub, n // 2 + S, n // 2 - S, [("afm", 0)] if S == 0 else G3)
        Sc = 1 if S == 0 else S - 1
        hi = best_of(A, sub, n // 2 + Sc, n // 2 - Sc, G3)
        dE = (hi["E"] - lo["E"]) * T_EV * 1000          # E(competing) - E(Lieb sector)
        if S == 0:
            dS2 = hi["S2"] - lo["S2"]
            dEST = np.where(dS2 > 1e-6, 2 * dE / np.maximum(dS2, 1e-6), dE)
            y0, y1 = yamaguchi(lo["occ"]), yamaguchi(lo["occ"], 1)
        else:
            dEST = dE
            y0 = y1 = np.full(len(chunk), np.nan)
        for i, c in enumerate(chunk):
            out.append((c, float(dEST[i]), float(y0[i]), float(y1[i]), float(np.abs(lo["m"][i]).max()),
                        float(lo["qp"][i] * T_EV), bool(lo["conv"][i] and hi["conv"][i])))
    return out


if __name__ == "__main__":
    src, dst = sys.argv[1], sys.argv[2]
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    d = pd.read_csv(src, sep="\t", header=None, names=["h", "n", "imb", "eta", "sym", "K", "cells"])
    d["S2x"] = d.imb.abs()
    tasks = []
    for (n, s2x), g in d.groupby(["n", "S2x"]):
        cl = list(g.cells)
        step = max(CHUNK, len(cl) // (nproc * 4) + 1)
        for k in range(0, len(cl), step):
            tasks.append((cl[k:k + step], int(n), int(s2x)))
    tasks.sort(key=lambda t: -len(t[0]) * t[1] ** 3)
    rows = []
    with Pool(nproc) as pool:
        for i, r in enumerate(pool.imap_unordered(run_group, tasks)):
            rows.extend(r)
            print(f"{i + 1}/{len(tasks)} groups, {len(rows)} molecules", file=sys.stderr, flush=True)
    r = pd.DataFrame(rows, columns=["cells", "mf_dEST_meV", "y0", "y1", "mmax", "mf_gap_eV", "conv"])
    d.merge(r, on="cells").to_csv(dst, sep="\t", index=False)
    print(len(r), "molecules; converged", int(r.conv.sum()))

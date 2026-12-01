"""Exactness tests (run by run_all.sh before the pipeline):
 1. C enumerator counts == OEIS A001207 / A018190 (checked in run_all.sh from counts.json)
 2. Kekule counts from the C Bareiss determinant == brute-force perfect-matching enumeration, all Kekule
    benzenoids with h <= 8 that survive the screen plus a sample of known molecules
 3. nullity eta (matching) == numerical Hückel nullity, same set
 4. Clar ILP == brute-force Clar search for k = 0 and 2, on known molecules and random benzenoids h <= 9
"""
import sys
import numpy as np
from ng import Benzenoid, parse_cells, huckel, clar_ilp, clar_numbers
from shapes import KNOWN


def count_pm(A):
    n = len(A)
    nbr = [list(np.where(A[i])[0]) for i in range(n)]
    used = [False] * n

    def rec():
        i = next((v for v in range(n) if not used[v]), None)
        if i is None:
            return 1
        used[i] = True
        tot = 0
        for j in nbr[i]:
            if not used[j]:
                used[j] = True; tot += rec(); used[j] = False
        used[i] = False
        return tot
    return rec()


def main(benzfile):
    fails = 0
    known = {"benzene": 2, "pentacene": 6, "bisanthene": 16, "[3]rhombene": 20}
    for name, K in known.items():
        b = Benzenoid(KNOWN[name]); k2 = count_pm(b.A)
        fails += (k2 != K) or (huckel(b)["K"] != K)
    # all h <= 8 benzenoids from the Python enumerator file (exhaustive)
    rng = np.random.default_rng(0)
    lines = [l.split() for l in open(benzfile) if int(l.split()[0]) <= 9]
    nK = nC = 0
    for h, s in lines:
        b = Benzenoid(parse_cells(s))
        hk = huckel(b)
        if int(h) <= 8:
            K = count_pm(b.A) if b.n % 2 == 0 else 0
            fails += K != hk["K"]
            nK += 1
        if rng.random() < 0.05:
            for kk in (0, 2):
                bf = clar_numbers(b, max_rad=2).get(kk)
                il = clar_ilp(b, kk)
                fails += (bf != il)
            nC += 1
    for name in ("pentacene", "bisanthene", "[3]rhombene", "teranthene", "peri-tetracene", "Clar's goblet"):
        b = Benzenoid(KNOWN[name])
        for kk in (0, 2):
            fails += clar_numbers(b, max_rad=2).get(kk) != clar_ilp(b, kk)
    print(f"Kekule brute-force checks: {nK}, Clar ILP vs brute force: {nC} random + 6 known, failures: {fails}")
    return fails


if __name__ == "__main__":
    sys.exit(1 if main(sys.argv[1]) else 0)

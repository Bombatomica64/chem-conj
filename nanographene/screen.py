"""Stage 1: graph-theoretic screen of every benzenoid in benz12.txt.
Writes screen.tsv: h cells nC nH imb nullity K gap_t sym_order worst_bay
Run with OMP/OPENBLAS threads = 1; uses N worker processes."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import sys
from multiprocessing import Pool
import numpy as np
from ng import Benzenoid, huckel, parse_cells
from benzenoids import syms


def sym_order(cells):
    def norm(pts):
        mq = min(p[0] for p in pts); mr = min(p[1] for p in pts)
        return tuple(sorted((p[0] - mq, p[1] - mr) for p in pts))
    ref = norm(cells)
    return sum(1 for pts in syms(cells) if norm(pts) == ref)


def work(line):
    h, s = line.split()
    cells = parse_cells(s)
    b = Benzenoid(cells)
    hk = huckel(b)
    return (f"{h}\t{s}\t{b.n}\t{b.nH}\t{b.nA - b.nB}\t{hk['nullity']}\t{hk['K']}\t{hk['gap']:.4f}\t"
            f"{sym_order(cells)}\t{b.bay_features()}\n")


if __name__ == "__main__":
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    with open("benz12.txt") as f, open("screen.tsv", "w") as out, Pool(nproc) as pool:
        out.write("h\tcells\tnC\tnH\timb\tnullity\tK\tgap_t\tsym\tworst_bay\n")
        for i, row in enumerate(pool.imap(work, f, chunksize=2000)):
            out.write(row)
            if i % 100000 == 0:
                print(i, flush=True, file=sys.stderr)

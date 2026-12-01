#!/usr/bin/env bash
# Regenerate everything (funnel counts, shortlist, page) with one command:
#     ./run_all.sh [HMAX=15] [THREADS=6]
# Needs ../.venv with numpy scipy pandas networkx pyscf rdkit tblite ase, gcc with OpenMP, and network
# access to PubChem for the novelty step (answers are cached in novelty_cache.json).
# Runtime at HMAX=15, 6 threads: ~6 min C screen, ~1 h batched mean-field, ~10 min the rest.
set -euo pipefail
cd "$(dirname "$0")"
H=${1:-15}; T=${2:-6}
PY=../.venv/bin/python
OUT=scan_out/h$(printf %02d "$H")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
gcc -O3 -march=native -fopenmp -o benzscan benzscan.c
mkdir -p "$OUT"
echo "[1/7] exhaustive C screen to h=$H"
OMP_NUM_THREADS=$T ./benzscan "$H" "$OUT" > "$OUT/counts.json"
cat "$OUT"/surv_h*_t*.tsv > "$OUT/survivors.tsv"; rm "$OUT"/surv_h*_t*.tsv
echo "[2/7] OEIS check";               $PY check_oeis.py "$OUT/counts.json"
echo "[3/7] exactness tests";          $PY benzenoids.py 9 benz9.txt 2>/dev/null; $PY tests.py benz9.txt
echo "[4/7] validation on known molecules"; OMP_NUM_THREADS=4 $PY validate_full.py > validation.log
echo "[5/7] batched mean-field Hubbard"; $PY mfbatch.py "$OUT/survivors.tsv" "$OUT/mf.tsv" "$T" 2> "$OUT/mf.log"
echo "[6/7] ranking, correlated models, xTB, Clar ILP, PubChem"; $PY rank.py "$OUT"
echo "[7/7] protection design, S=1 spin-chain screen and page"; OMP_NUM_THREADS=4 $PY protect_run.py "$OUT"; OMP_NUM_THREADS=4 $PY chain.py "$OUT"; $PY build_page.py "$OUT"
echo "done: $OUT/rank.json, page/index.html"

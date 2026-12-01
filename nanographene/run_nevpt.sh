#!/usr/bin/env bash
# NEVPT2/6-31G singlet-triplet check (CASCI on ROHF-triplet orbitals) for the two references and the current
# #1 and #2 from rank.json. About 20 min per molecule per active space on 6 threads; PySCF scratch goes to
# ./pyscf_tmp, never /tmp.  Usage: ./run_nevpt.sh [SCAN_DIR=scan_out/h15] [THREADS=6]
set -euo pipefail
cd "$(dirname "$0")"
SCAN=${1:-scan_out/h15}; T=${2:-6}
PY=../.venv/bin/python
TOP2=$($PY -c "import json;print(' '.join(json.load(open('$SCAN/rank.json'))['top'][:2]))")
for t in $TOP2; do cp "$SCAN/xyz/$t.xyz" "xyz/$t.xyz"; done
for tag in "[3]triangulene" goblet $TOP2; do
  for n in 6 10; do nice $PY nevpt.py "$tag" "$n" 6-31g "$T" casci; done
done

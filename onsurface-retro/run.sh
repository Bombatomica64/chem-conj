#!/usr/bin/env bash
# Reproduce the validation table, the candidate routes and the page data.
#   ./run.sh            (PubChem lookups online, cached in lit/pubchem_cache.json)
#   ./run.sh --offline  (PubChem from the cache only; fully offline)
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p tmp out
export TMPDIR="$PWD/tmp" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH="$PWD"
PY="${PY:-$PWD/../.venv/bin/python}"
"$PY" -u -m onsurface_retro.validate "$@"
"$PY" -u -m onsurface_retro.candidates "$@"
"$PY" -m onsurface_retro.build_page
echo "Validation table: out/validation.md   Candidates: out/candidates.json   Page: out/page/"

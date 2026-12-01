# Open-shell benzenoid nanographene screen

Computed predictions only. None of these molecules has been synthesised.

## One command

```bash
./run_all.sh 15 6        # HMAX=15 rings, 6 threads
```

This regenerates the exhaustive census, the funnel numbers, the shortlist, the top 5 and `page/index.html`.
Runtime at HMAX=15 on 6 threads:

| Step | Time |
|---|---|
| C screen | about 6 min |
| Batched mean-field Hubbard on about 557k survivors | about 1.5 h |
| Everything else | about 10 min |

The novelty step needs network access to PubChem. Answers are cached in `novelty_cache.json`, and only
formulas and InChIKeys are sent.

Steps inside `run_all.sh`:

1. `benzscan.c` is compiled and run. It is an exhaustive C/OpenMP enumeration (Redelmeier) that applies exact
   filters to every benzenoid. Output: `scan_out/hNN/counts.json` and `survivors.tsv`.
2. `check_oeis.py` requires the counts to equal OEIS A001207 (fixed polyhexes) and A018190 (benzenoids) at
   every h.
3. `tests.py` checks the exact methods:
   - Kekulé counts (determinant) against brute-force perfect-matching counts, for all h ≤ 8;
   - Clar ILP against brute-force Clar search.
4. `validate_full.py` runs the pipeline on known molecules: triangulenes, Clar's goblet, rhombenes, anthenes
   and peri-acenes.
5. `mfbatch.py` runs batched unrestricted mean-field Hubbard (U = 1.2|t|) on every survivor.
6. `rank.py` does the deterministic ranking:
   - correlated models (Hubbard CAS, PPP-CASCI) on the top 15 per class;
   - GFN2-xTB, Clar ILP, PubChem and known-parent detection on the shortlist;
   - the top 5 by class quota, keeping only novel candidates with > 10 rings.
7. `protect_run.py` (using `protect.py`) runs the solution-phase design for the top candidates and the
   reference molecules:
   - Head-Gordon unpaired-electron density from PPP natural orbitals;
   - an integer program that places the fewest symmetric bulky aryl groups covering every reactive edge carbon,
     with no ortho, peri or bay clashes;
   - a PPP check with twisted aryl rings attached;
   - a closed-shell carbinol-precursor check.

   It reproduces the protection patterns of isolated mesityl-triangulene (3 groups, one per edge) and of
   peri-tetracene (4 zigzag-edge aryls).

   `chain.py` then runs the S = 1 spin-chain screen. It enumerates C–C linkages, takes the coupling sign from
   Lieb's theorem, computes J from the dimer by Hubbard exact diagonalisation, checks the Landé interval rule,
   applies a twist model, and calibrates to the measured triangulene dimer (14 meV).

   `build_page.py` then renders the page from those files.

Optional:
- `./run_nevpt.sh 6` runs the NEVPT2/6-31G singlet–triplet check (about 1 h).
- `python crosscheck.py` re-checks the C screen against the independent Python implementation, molecule by
  molecule, up to h=12. It needs `python benzenoids.py 12 benz12.txt && python screen.py 6` first.

## Exactness

| Quantity | Method | Check |
|---|---|---|
| enumeration | Redelmeier + 12-fold canonical form, Euler-formula hole test | OEIS A001207 / A018190, h = 1..15 |
| nullity η | η = n − 2ν (maximum matching; identity holds for benzenoids) | equals numerical Hückel nullity for all h ≤ 12 survivors |
| Kekulé count | \|det B\| by integer Bareiss elimination | brute-force matching counts for all 1,881 benzenoids h ≤ 8 |
| gap < 0.2\|t\| | Cholesky of BᵀB − 0.01 I | one threshold-edge case vs Python at h ≤ 12 (Python had rounded its gap) |
| flatness | arc rule on empty neighbour cells | equals the geometric H···H ≥ 1.7 Å, C···C > 2 Å test for all h ≤ 12 open-shell molecules |
| Clar numbers | ILP (scipy HiGHS), exactly k unpaired electrons | brute force on 421 molecules |
| spin states in CAS | lowest root with the target ⟨S²⟩ in each S<sub>z</sub> sector (`spin_resolved_fci`) | replaced PySCF `fix_spin_`, which landed on wrong states for dimers; all ranked results unchanged except triangulene's PPP gap (690 → 645 meV) |

## Files

- `benzscan.c` is the exhaustive C screen.
- `mfbatch.py` is the batched mean-field Hubbard.
- `rank.py` does the ranking.
- `build_page.py` and `page.css` build the page.
- `ng.py` holds the shared code:
  - graph construction;
  - Hückel;
  - Clar ILP and the brute-force reference;
  - mean-field Hubbard;
  - Hubbard CAS.
- `ppp.py` holds PPP UHF and CASCI.
- `xtb_tools.py` runs GFN2-xTB (tblite).
- `novelty.py` does the PubChem checks.
- `precursor.py` holds the methyl-site search.
- `nevpt.py` runs CASCI/NEVPT2 (PySCF).
- `shapes.py` holds the reference molecules.
- Version-1 scripts are kept for history: `benzenoids.py`, `screen.py`, `stage2.py`, `stage3.py`,
  `concealed.py`, `shortlist.py`, `collect_v1.py`, `build_page_v1.py`.

## Known limits

- Model Hamiltonians do the ranking.
- NEVPT2 was run on two candidates plus two references, using CASCI on ROHF orbitals because SA-CASSCF was
  too slow for the shared server.
- y0 is PUHF-type.
- Precursor feasibility is topological only.

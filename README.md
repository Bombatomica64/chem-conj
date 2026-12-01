# chem-conj

Computational chemistry and graph theory of benzenoids, graphene and nanographenes, in one repo.
Everything here is computed or formalised. None of the proposed molecules has been synthesised.

| Folder | What it is | How to run |
|---|---|---|
| `nanographene/` | Exhaustive screen of all benzenoids up to 15 rings for open-shell nanographenes: C enumerator validated against OEIS, exact graph filters, batched Hubbard/PPP models, NEVPT2 check, PubChem novelty, solution-phase protection design, S = 1 spin-chain screen | `nanographene/run_all.sh 15 6` (see `nanographene/README.md`) |
| `onsurface-retro/` | Rule-based planner for on-surface synthesis of nanographenes | `onsurface-retro/run.sh` |
| `lean-chem/` | Lean 4 formalisation of benzenoid chemistry (Kekulé structures, Lieb's theorem bridge) | `lake build` inside `lean-chem/` |
| `lattice-system/` | Submodule: upstream [phasetr/lattice-system](https://github.com/phasetr/lattice-system), the Lean lattice-model library used by `lean-chem` | `git submodule update --init` |
| `graphene-steel/` | (to be moved in when its thread finishes) Techno-economic model of graphene production at steel scale | |
| root files | Mostar index problem 9. `verify_mostar5.py` checks an 11-vertex chemical graph (graph6 `JCOfBaKFAT?`), the smallest chemical example recorded here. Özdemir, Zenodo [10.5281/zenodo.23685991](https://doi.org/10.5281/zenodo.23685991) (27 Oct 2026), already gave two 13-vertex chemical examples | `python3 verify_mostar5.py` |

Not tracked:
- `.venv/` and Lean `.lake/` caches.
- nauty sources: download nauty 2.8.9 into `src/` from https://pallini.di.uniroma1.it/.
- Papers (PDF).
- Large regenerable screen data.

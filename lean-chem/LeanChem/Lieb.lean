import LeanChem.Hex.Lattice

/-!
# Lieb's theorem: statement, and where it is proved for benzenoids

This file contains **no theorem about the Hubbard model**; it records the statement and points to
the proof. Lieb's theorem *is* applied to benzenoids, kernel-checked, in the separate package
`bridge/` (`LeanChemLieb.Bridge`), which needs `phasetr/lattice-system` and therefore
mathlib `v4.29.0`. Nothing here uses `sorry`.

## The statement (E. H. Lieb, *Two theorems on the Hubbard model*, PRL 62 (1989) 1201)

Let `G = (V, E)` be a finite connected bipartite graph with colour classes `A, B`,
`|V| = N` even, hopping amplitudes `t : E → ℝ` with `t_e ≠ 0`, and on-site repulsion
`U > 0`. On the fermionic Fock space `Λ (ℂ^V ⊗ ℂ²)` consider the Hubbard Hamiltonian

  `H = − ∑_{ {x,y} ∈ E} ∑_{σ ∈ {↑,↓}} t_{xy} (c†_{xσ} c_{yσ} + c†_{yσ} c_{xσ})
       + U ∑_{x ∈ V} n_{x↑} n_{x↓}`

restricted to the `N`-particle (half-filled) sector. Then the ground state of `H` is unique up
to the trivial `2S + 1`-fold spin degeneracy and has total spin

  `S = |N_A − N_B| / 2`.

## What this library already supplies

* the bipartite molecular graphs (`LeanChem.Benzenoid.graph`) and their 2-colouring
  (`LeanChem.Benzenoid.coloring`);
* the combinatorial half of the spin rule: every matching leaves at least `|N_A − N_B|`
  vertices unmatched (`SimpleGraph.Subgraph.IsMatching.imbalance_le_unmatched`,
  `LeanChem.Benzenoid.imbalance_le_unmatched`), so `N_A ≠ N_B` forbids Kekulé structures.

## Where Lieb's theorem stands in Lean (checked 2026-12-01)

This repository does **not** prove Lieb's theorem. The bridge imports it.

* **mathlib `v4.36.0`**: no fermionic Fock space / CAR operators, no Hubbard model, no Lieb
  theorem. A search on this date did not find one; that is not a proof of absence.
* **Physlib** (`leanprover-community/physlib`): `CondensedMatter/LatticeModels/Basic.lean`
  mentions "Hubbard-type models" in a module docstring only.
* **`phasetr/lattice-system`** (Lean 4 + mathlib, outside mathlib, toolchain `v4.29.0`),
  commit `01bcb49d49db92c225cfa74b74d409dd0a9c4edc`: builds CAR fermions via Jordan–Wigner
  and *states and proves* Tasaki's Theorem 10.4 (Lieb's theorem, repulsive half-filled
  Hubbard model on a bipartite connected hopping matrix
  `T : Matrix (Fin (N+1)) (Fin (N+1)) ℝ`) as `theorem_10_4_lieb_repulsive_half_filling`
  (`LiebRepulsiveHalfFillingDischarge.lean`). The bridge compiles that file and applies it.
  It does not reprove it.

The transitive module imports of that file, at commit `01bcb49`, are 671 `LatticeSystem`
modules. They include `MielkeTheorems.lean` and `NagaokaConnectivityClassification.lean`
(the path runs through `TJModel`), which *declare* the axioms `mielke_theorem_11_13` and
`nagaoka_theorem_11_8`. No declaration in the closure applies either axiom: outside those
two declarations the names occur only in comments. The bridge theorems therefore do not
depend on them. `#print axioms` on Theorem 10.4 and on the bridge, and
`scripts/AxiomAudit.lean`, check the compiled axiom set.

## The bridge (`bridge/LeanChemLieb/Bridge.lean`, kernel-checked)

Every spin result below is a theorem about the **half-filled Hubbard model** on the carbon
skeleton (one π-orbital per carbon, `N + 1` electrons on `N + 1` sites). It is not a
theorem about the laboratory molecule.

1. Atoms are numbered by their position in `B.atoms` (`site`, `atomEquiv : Fin (N+1) ≃ B.Atom`).
2. Any real symmetric hopping matrix nonzero exactly on the C–C bonds is allowed
   (`IsBondHopping`; `huckel t` is the uniform one). The diagonal is zero: `bondB` is false
   on an atom with itself, so `T i i = 0`. There are no on-site energies. The repulsion `U`
   is the Hubbard interaction, not a one-body term. `HoppingRespectsBipartition` follows from
   the honeycomb colouring, and connectedness of the hopping support from `B.graph.Connected`
   (BFS certificate, `LeanChem.Benzenoid.connected_of_cert`).
3. lattice-system's `sublatticeImbalance` equals `LeanChem.Benzenoid.imbalance`
   (`sublatticeImbalance_sublattice`).
4. Result, for that half-filled model: `lieb_groundState` for every connected benzenoid, and
   the corollaries `triangulene_triplet` (`Ŝ² = 2`, 3-fold), `phenalenyl_doublet`
   (`Ŝ² = 3/4`, 2-fold), `clarGoblet_singlet` and `benzene_singlet` (`Ŝ² = 0`, unique).

Why a separate package: this library uses mathlib `v4.36.0`, lattice-system pins `v4.29.0`.
`LeanChem.Hex.Basic` and `LeanChem.Hex.Molecules` compile on both, so the bridge rebuilds just
those against `v4.29.0`; the matching theory (Kekulé counts) is not needed there.
-/

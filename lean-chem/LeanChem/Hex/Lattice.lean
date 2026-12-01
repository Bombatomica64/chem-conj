import LeanChem.Hex.Basic
import LeanChem.Matching.Count
import LeanChem.Matching.Bipartite
import LeanChem.Matching.Certificate

/-!
# Kekulé structures of benzenoids

The benzenoid model (honeycomb, cells, atoms, bonds, bipartition) is in `LeanChem.Hex.Basic`.
This file connects it to perfect matchings.
-/

namespace LeanChem

namespace Benzenoid

variable (B : Benzenoid)

/-- A **Kekulé structure** of a benzenoid: a perfect matching (set of double bonds covering every
carbon exactly once) of its molecular graph, in mathlib's sense. -/
abbrev KekuleStructure := {M : B.graph.Subgraph // M.IsPerfectMatching}

/-- The Kekulé structure count `K(B)`. -/
noncomputable def kekuleCount : ℕ := Nat.card B.KekuleStructure

/-- **Verified Kekulé count for benzenoids**: `K(B)` equals the output of the kernel-evaluable
counter `kcount`. Use as `by rw [kekuleCount_eq_kcount]; decide`. -/
theorem kekuleCount_eq_kcount :
    B.kekuleCount = kcount (fun a b => B.bondB a.1 b.1) B.atomList.length B.atomList :=
  card_perfectMatching_eq_kcount B.graph B.atomList B.atomList_nodup B.mem_atomList


/-- **Unpaired π-electron bound for benzenoids.** Every set of disjoint double bonds (matching)
leaves at least `|N_A − N_B|` carbon atoms unpaired. -/
theorem imbalance_le_unmatched {M : B.graph.Subgraph} (hM : M.IsMatching)
    [DecidablePred (· ∈ M.verts)] :
    B.imbalance ≤ (Finset.univ.filter fun v => v ∉ M.verts).card := by
  have h := hM.imbalance_le_unmatched B.coloring
  rw [B.card_filter_side, B.card_filter_side, abs_sub_comm] at h
  unfold imbalance
  exact Int.ofNat_le.mp (by rw [Int.natCast_natAbs]; exact h)

/-- **Colour-imbalanced benzenoids are non-Kekuléan.** If `N_A ≠ N_B` the molecular graph has
no perfect matching, i.e. no Kekulé structure (an open-shell / radical π-system). -/
theorem isMatchingFree_of_numColour_ne (h : B.numColour true ≠ B.numColour false) :
    B.graph.IsMatchingFree :=
  SimpleGraph.isMatchingFree_of_card_color_ne B.coloring (by rwa [B.card_filter_side,
    B.card_filter_side])

theorem kekuleCount_eq_zero_of_numColour_ne (h : B.numColour true ≠ B.numColour false) :
    B.kekuleCount = 0 := by
  have := B.isMatchingFree_of_numColour_ne h
  unfold kekuleCount
  rw [Nat.card_eq_zero]
  left
  exact ⟨fun M => this M.1 M.2⟩

end Benzenoid

end LeanChem

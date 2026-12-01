import LeanChem.Matching.Pairing

/-!
# A verified Kekulé-structure counter

`kcount adj fuel l` counts the perfect matchings of the graph induced on the vertex list `l`
by the textbook recursion: match the first vertex `v` with each available neighbour `w`, then
recurse on the remaining vertices. It is written by structural recursion on a fuel argument over
`List`s and `Bool`s, so the Lean *kernel* evaluates it efficiently; counting the Kekulé
structures of a concrete molecule is then `by decide` (no `native_decide`).

Main result: `LeanChem.card_perfectMatching_eq_kcount`, which says that this number equals the
number of mathlib perfect matchings `Nat.card {M : G.Subgraph // M.IsPerfectMatching}`.
-/

namespace LeanChem

open SimpleGraph Finset

variable {V : Type*} [DecidableEq V]

/-- Kekulé counter: number of perfect matchings of the graph induced on the vertex list `l`,
expanding along the first vertex. The `fuel` argument only makes the recursion structural
(so that kernel reduction is cheap); `l.length` fuel is always enough. -/
def kcount (adj : V → V → Bool) : ℕ → List V → ℕ
  | _, [] => 1
  | 0, _ :: _ => 0
  | f + 1, v :: rest => ((rest.filter (adj v)).map fun w => kcount adj f (rest.erase w)).sum

/-- `kcount` computes the number of partner functions (perfect matchings) on `l`. -/
theorem kcount_eq_card_pairingOn (G : SimpleGraph V) [DecidableRel G.Adj] :
    ∀ (f : ℕ) (l : List V), l.Nodup → l.length ≤ f →
      kcount (fun a b => decide (G.Adj a b)) f l = Nat.card (PairingOn G l.toFinset) := by
  intro f
  induction f with
  | zero =>
    intro l _ hl
    rw [List.length_eq_zero_iff.mp (Nat.le_zero.mp hl)]
    simp [kcount, card_pairingOn_empty]
  | succ f ih =>
    rintro (_ | ⟨v, rest⟩) hnd hl
    · simp [kcount, card_pairingOn_empty]
    have hv : v ∉ rest := (List.nodup_cons.mp hnd).1
    have hrest : rest.Nodup := (List.nodup_cons.mp hnd).2
    have hv' : v ∉ rest.toFinset := by simpa using hv
    rw [List.toFinset_cons, card_pairingOn_insert hv']
    simp only [kcount]
    have hmap : ∀ w ∈ rest.filter (fun w => decide (G.Adj v w)),
        kcount (fun a b => decide (G.Adj a b)) f (rest.erase w) =
          Nat.card (PairingOn G (rest.toFinset.erase w)) := by
      intro w _
      have he : (rest.erase w).toFinset = rest.toFinset.erase w := by
        ext x; simp [hrest.mem_erase_iff]
      rw [ih (rest.erase w) (hrest.erase w), he]
      have := List.length_erase_le (a := w) (l := rest)
      simp only [List.length_cons] at hl
      omega
    rw [List.map_congr_left hmap, ← List.sum_toFinset _ (hrest.filter _), List.toFinset_filter]
    simp

/-- **Kekulé counting theorem.** If `l` lists every vertex exactly once, `kcount` returns the
number of perfect matchings (Kekulé structures) of `G`. -/
theorem card_perfectMatching_eq_kcount [Fintype V] (G : SimpleGraph V) [DecidableRel G.Adj]
    (l : List V) (hnd : l.Nodup) (hall : ∀ v, v ∈ l) :
    Nat.card {M : G.Subgraph // M.IsPerfectMatching} =
      kcount (fun a b => decide (G.Adj a b)) l.length l := by
  rw [card_perfectMatching_eq_card_pairingOn_univ, kcount_eq_card_pairingOn G _ l hnd le_rfl]
  congr
  ext v; simp [hall v]

end LeanChem

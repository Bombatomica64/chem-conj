import LeanChem.Hex.Lattice
import LeanChem.Hex.Ladder

/-!
# Linear acenes have `n + 1` Kekulé structures

`acene n` is the benzenoid with cells `(0,0), (1,0), …, (n-1,0)` (benzene, naphthalene,
anthracene, tetracene, …). We identify its molecular graph with the ladder piece
`R (2n+1) (2n+1)` of `LeanChem.Hex.Ladder` via an explicit embedding `ladderVertex` of the
ladder into the honeycomb, and transport the count `n + 1`.

Main theorem: `LeanChem.Benzenoid.acene_kekuleCount : (acene n).kekuleCount = n + 1`
(for every `n`, a statement about mathlib perfect matchings of the cell-defined benzenoid).
-/

-- The case splits below apply one uniform tactic to many generated goals; some combinators are
-- redundant in individual goals, which these linters would flag.
set_option linter.unnecessarySeqFocus false
set_option linter.unusedTactic false

namespace LeanChem

open Finset HexVertex

section Transfer

variable {V W : Type*} [Fintype V] [DecidableEq V] [DecidableEq W]
  {G : SimpleGraph V} {H : SimpleGraph W} {S : Finset W}

/-- Partner functions are transported along a graph isomorphism `V ≃ S` onto an induced
subgraph `H[S]`. -/
def pairingOnEquivOfEquiv (e : V ≃ S)
    (he' : ∀ x y : S, G.Adj (e.symm x) (e.symm y) ↔ H.Adj x y) :
    PairingOn G Finset.univ ≃ PairingOn H S :=
  have he : ∀ u v, G.Adj u v ↔ H.Adj (e u) (e v) := fun u v => by simpa using he' (e u) (e v)
  { toFun := fun p => ⟨fun w => if h : w ∈ S then (e (p.1 (e.symm ⟨w, h⟩))).1 else w,
      fun w => by
        refine ⟨fun hw => ?_, fun hw => by simp [hw]⟩
        have hp := (p.2 (e.symm ⟨w, hw⟩)).1 (Finset.mem_univ _)
        refine ⟨by simp [hw], ?_, ?_⟩
        · simp only [hw, dite_true]
          have := (he _ _).mp hp.2.1
          simpa using this
        · simp [hw, hp.2.2]⟩
    invFun := fun q => ⟨fun v => e.symm ⟨q.1 (e v).1, ((q.2 _).1 (e v).2).1⟩, fun v => by
      refine ⟨fun _ => ⟨Finset.mem_univ _, ?_, ?_⟩, fun h => absurd (Finset.mem_univ v) h⟩
      · rw [he]; simpa using ((q.2 _).1 (e v).2).2.1
      · simp [((q.2 _).1 (e v).2).2.2]⟩
    left_inv := fun p => by
      apply PairingOn.ext; intro v; simp
    right_inv := fun q => by
      apply PairingOn.ext; intro w
      by_cases hw : w ∈ S
      · simp [hw]
      · simp [hw, (q.2 w).2 hw] }

end Transfer

/-- Normalise equalities of explicit honeycomb vertices into linear arithmetic, without pushing
casts into divisions (which would defeat `omega`). -/
macro "hex_simp" : tactic => `(tactic| simp only [HexVertex.mk.injEq, Bool.false_eq_true,
  Bool.true_eq_false, and_false, false_and, and_true, true_and, or_false, false_or,
  List.mem_cons, List.not_mem_nil, Prod.mk.injEq, not_false_eq_true, ne_eq, not_true_eq_false,
  and_self, or_self, eq_self_iff_true, false_iff, iff_false])
macro "hex_simp" " at " h:ident : tactic => `(tactic| simp only [HexVertex.mk.injEq,
  Bool.false_eq_true, Bool.true_eq_false, and_false, false_and, and_true, true_and, or_false,
  false_or] at $h:ident)

/-- The ladder drawn on the honeycomb: top row `A(-1,0), B(-1,0), A(0,0), B(0,0), …`,
bottom row `B(-1,-1), A(0,-1), B(0,-1), A(1,-1), …`. -/
def ladderVertex : ℕ × Bool → HexVertex
  | (i, false) => if i % 2 = 0 then ⟨(i / 2 : ℕ) - 1, 0, false⟩ else ⟨(i / 2 : ℕ) - 1, 0, true⟩
  | (i, true) => if i % 2 = 0 then ⟨(i / 2 : ℕ) - 1, -1, true⟩ else ⟨(i / 2 : ℕ), -1, false⟩

lemma ladderVertex_injective : Function.Injective ladderVertex := by
  rintro ⟨i, s⟩ ⟨j, t⟩ h
  cases s <;> cases t <;> simp only [ladderVertex] at h <;> split_ifs at h <;>
    hex_simp at h <;> simp only [Prod.mk.injEq] <;> (try hex_simp) <;> omega

namespace Benzenoid

/-- The linear acene with `n` rings. -/
def acene (n : ℕ) : Benzenoid := ⟨(List.range n).map fun i : ℕ => ((i : ℤ), (0 : ℤ))⟩

lemma mem_acene_cells {n : ℕ} {c₁ c₂ : ℤ} :
    (c₁, c₂) ∈ (acene n).cells ↔ 0 ≤ c₁ ∧ c₁ < n ∧ c₂ = 0 := by
  simp only [acene, List.mem_map, List.mem_range, Prod.mk.injEq]
  constructor
  · rintro ⟨i, hi, rfl, rfl⟩; exact ⟨by omega, by omega, rfl⟩
  · rintro ⟨h0, h1, rfl⟩; exact ⟨c₁.toNat, by omega, by omega, rfl⟩

lemma ladderVertex_mem_atoms {k : ℕ} (hk : 1 ≤ k) {x : ℕ × Bool}
    (hx : x ∈ R (2 * k + 1) (2 * k + 1)) : ladderVertex x ∈ (acene k).atoms := by
  obtain ⟨j, s⟩ := x
  rw [mem_R] at hx
  rw [mem_atoms]
  obtain ⟨i, hik, hij⟩ : ∃ i : ℕ, i < k ∧ ((j < 2 * k ∧ i = j / 2) ∨ (j = 2 * k ∧ i = k - 1)) := by
    by_cases hj : j = 2 * k
    · exact ⟨k - 1, by omega, Or.inr ⟨hj, rfl⟩⟩
    · exact ⟨j / 2, by omega, Or.inl ⟨by omega, rfl⟩⟩
  refine ⟨((i : ℤ), 0), mem_acene_cells.mpr (by omega), ?_⟩
  cases s <;> simp only [ladderVertex, corners] <;> split_ifs <;> hex_simp <;> omega

lemma exists_ladderVertex {k : ℕ} {v : HexVertex} (hv : v ∈ (acene k).atoms) :
    ∃ x ∈ R (2 * k + 1) (2 * k + 1), ladderVertex x = v := by
  rw [mem_atoms] at hv
  obtain ⟨⟨c₁, c₂⟩, hc, hv⟩ := hv
  rw [mem_acene_cells] at hc
  obtain ⟨m, rfl⟩ := Int.eq_ofNat_of_zero_le hc.1
  obtain ⟨-, hm, rfl⟩ := hc
  have hm' : m < k := by omega
  simp only [corners, List.mem_cons, List.not_mem_nil, or_false] at hv
  rcases hv with rfl | rfl | rfl | rfl | rfl | rfl
  · refine ⟨(2 * m + 2, false), by simp; omega, ?_⟩
    simp only [ladderVertex]; split_ifs <;> (try hex_simp) <;> omega
  · refine ⟨(2 * m + 2, true), by simp; omega, ?_⟩
    simp only [ladderVertex]; split_ifs <;> (try hex_simp) <;> omega
  · refine ⟨(2 * m + 1, true), by simp; omega, ?_⟩
    simp only [ladderVertex]; split_ifs <;> (try hex_simp) <;> omega
  · refine ⟨(2 * m, true), by simp; omega, ?_⟩
    simp only [ladderVertex]; split_ifs <;> (try hex_simp) <;> omega
  · refine ⟨(2 * m, false), by simp; omega, ?_⟩
    simp only [ladderVertex]; split_ifs <;> (try hex_simp) <;> omega
  · refine ⟨(2 * m + 1, false), by simp; omega, ?_⟩
    simp only [ladderVertex]; split_ifs <;> (try hex_simp) <;> omega

/-- Bonds of the acene are exactly the ladder edges. -/
lemma acene_bond_iff {k : ℕ} (hk : 1 ≤ k) {x y : ℕ × Bool} (hx : x ∈ R (2 * k + 1) (2 * k + 1))
    (hy : y ∈ R (2 * k + 1) (2 * k + 1)) :
    (acene k).bondB (ladderVertex x) (ladderVertex y) = true ↔ ladder.Adj x y := by
  obtain ⟨i, s⟩ := x
  obtain ⟨j, t⟩ := y
  rw [mem_R] at hx hy
  rw [ladder_adj]
  cases s <;> cases t <;> simp only [Bool.false_eq_true, Bool.true_eq_false, false_and, true_and,
    or_false, false_or] at hx hy <;> simp only [ladderVertex] <;> split_ifs <;>
    first
    | (rw [bondB_false_true]; simp only [mem_acene_cells]; (try hex_simp) <;> omega)
    | (rw [bondB_comm, bondB_false_true]; simp only [mem_acene_cells]; (try hex_simp) <;> omega)
    | (simp only [bondB_ff, bondB_tt]; (try hex_simp) <;> omega)

/-- The molecular graph of `acene k` (`k ≥ 1`) is the ladder piece `R (2k+1) (2k+1)`. -/
noncomputable def aceneEquiv {k : ℕ} (hk : 1 ≤ k) :
    (acene k).Atom ≃ {x // x ∈ R (2 * k + 1) (2 * k + 1)} :=
  (Equiv.ofBijective (fun x => (⟨ladderVertex x.1, ladderVertex_mem_atoms hk x.2⟩ : (acene k).Atom))
    ⟨fun x y h => Subtype.ext (ladderVertex_injective (congrArg Subtype.val h)),
     fun v => by
      obtain ⟨x, hx, hxv⟩ := exists_ladderVertex v.2
      exact ⟨⟨x, hx⟩, Subtype.ext hxv⟩⟩).symm

/-- **Linear acenes have `n + 1` Kekulé structures**: benzene 2, naphthalene 3, anthracene 4,
tetracene 5, pentacene 6, … — for every `n`. -/
theorem acene_kekuleCount (n : ℕ) : (acene n).kekuleCount = n + 1 := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · rw [kekuleCount_eq_kcount]; decide
  rw [kekuleCount, card_perfectMatching_eq_card_pairingOn_univ,
    Nat.card_congr (pairingOnEquivOfEquiv (aceneEquiv hn) fun x y => ?_), card_pairingOn_acene]
  exact acene_bond_iff hn x.2 y.2

end Benzenoid

end LeanChem

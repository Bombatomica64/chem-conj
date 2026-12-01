import LeanChem.Matching.Pairing

/-!
# The acene ladder and its `n + 1` Kekulé structures

A linear acene with `n` rings is two zig-zag rows of `2n + 1` carbons each
(`t₀ … t₂ₙ` and `b₀ … b₂ₙ`) joined by `n + 1` rungs `tᵢ – bᵢ` at even positions `i`.
We model the infinite strip as `ladder : SimpleGraph (ℕ × Bool)` and the finite pieces as
`R a b` = first `a` top vertices and first `b` bottom vertices.

**Theorem** (`card_pairingOn_acene`). The acene piece `R (2n+1) (2n+1)` has exactly `n + 1`
perfect matchings.

Proof (by the vertex-expansion recursion of `LeanChem.Matching.Pairing`): the last top vertex
`t₂ₙ` is matched either along its rung (and the remainder, two even paths, has a unique perfect
matching) or to `t₂ₙ₋₁`, which forces `b₂ₙ – b₂ₙ₋₁` and leaves the acene with `n − 1` rings.
So `K(n) = K(n − 1) + 1` and `K(0) = 1`.
-/

namespace LeanChem

open Finset

/-- The infinite acene strip: two rows, consecutive vertices in a row adjacent, rungs at even
positions. -/
def ladder : SimpleGraph (ℕ × Bool) where
  Adj x y := (x.2 = y.2 ∧ (y.1 = x.1 + 1 ∨ x.1 = y.1 + 1)) ∨ (x.2 ≠ y.2 ∧ x.1 = y.1 ∧ x.1 % 2 = 0)
  symm := ⟨fun x y h => by
    rcases h with ⟨h1, h2⟩ | ⟨h1, h2, h3⟩
    · exact Or.inl ⟨h1.symm, h2.symm⟩
    · exact Or.inr ⟨Ne.symm h1, h2.symm, h2 ▸ h3⟩⟩
  loopless := ⟨fun x h => by
    rcases h with ⟨-, h⟩ | ⟨h, -⟩
    · omega
    · exact h rfl⟩

instance : DecidableRel ladder.Adj := fun x y => by unfold ladder; infer_instance

lemma ladder_adj {i j : ℕ} {s t : Bool} : ladder.Adj (i, s) (j, t) ↔
    (s = t ∧ (j = i + 1 ∨ i = j + 1)) ∨ (s ≠ t ∧ i = j ∧ i % 2 = 0) := Iff.rfl

/-- `R a b`: the first `a` top vertices and the first `b` bottom vertices. -/
def R (a b : ℕ) : Finset (ℕ × Bool) :=
  (range a).image (fun i => (i, false)) ∪ (range b).image (fun i => (i, true))

@[simp] lemma mem_R {a b i : ℕ} {s : Bool} :
    (i, s) ∈ R a b ↔ (s = false ∧ i < a) ∨ (s = true ∧ i < b) := by
  cases s <;> simp [R]

/-- Tactic-level helper: prove equalities of finsets of ladder vertices pointwise. -/
macro "ladder_ext" : tactic => `(tactic| (ext ⟨i, s⟩; cases s <;> simp [ladder_adj] <;> omega))

private lemma card_R_zero : Nat.card (PairingOn ladder (R 0 0)) = 1 := by
  have : R 0 0 = ∅ := by simp [R]
  rw [this, card_pairingOn_empty]

/-- Two parallel even paths (no rung needed) have a unique perfect matching. -/
theorem card_pairingOn_evenPaths (m : ℕ) :
    Nat.card (PairingOn ladder (R (2 * m) (2 * m))) = 1 := by
  induction m with
  | zero => exact card_R_zero
  | succ m ih =>
    -- remove the last top vertex `t_{2m+1}`: its only neighbour is `t_{2m}`
    have e1 : R (2 * (m + 1)) (2 * (m + 1)) = insert (2 * m + 1, false) (R (2 * m + 1) (2 * m + 2)) := by
      ladder_ext
    have n1 : (2 * m + 1, false) ∉ R (2 * m + 1) (2 * m + 2) := by simp
    have f1 : (R (2 * m + 1) (2 * m + 2)).filter (ladder.Adj (2 * m + 1, false)) = {(2 * m, false)} := by
      ladder_ext
    have r1 : (R (2 * m + 1) (2 * m + 2)).erase (2 * m, false) =
        insert (2 * m + 1, true) (R (2 * m) (2 * m + 1)) := by ladder_ext
    have n2 : (2 * m + 1, true) ∉ R (2 * m) (2 * m + 1) := by simp
    have f2 : (R (2 * m) (2 * m + 1)).filter (ladder.Adj (2 * m + 1, true)) = {(2 * m, true)} := by
      ladder_ext
    have r2 : (R (2 * m) (2 * m + 1)).erase (2 * m, true) = R (2 * m) (2 * m) := by ladder_ext
    rw [e1, card_pairingOn_insert n1, f1, sum_singleton, r1, card_pairingOn_insert n2, f2,
      sum_singleton, r2, ih]

/-- **Linear acenes.** The acene ladder with `n` rings (`2(2n+1)` carbons) has exactly `n + 1`
perfect matchings. -/
theorem card_pairingOn_acene (n : ℕ) :
    Nat.card (PairingOn ladder (R (2 * n + 1) (2 * n + 1))) = n + 1 := by
  induction n with
  | zero =>
    have e : R 1 1 = insert (0, false) (R 0 1) := by ladder_ext
    have n0 : (0, false) ∉ R 0 1 := by simp
    have f : (R 0 1).filter (ladder.Adj (0, false)) = {(0, true)} := by ladder_ext
    have r : (R 0 1).erase (0, true) = R 0 0 := by ladder_ext
    rw [e, card_pairingOn_insert n0, f, sum_singleton, r, card_R_zero]
  | succ n ih =>
    -- remove the last top vertex `t_{2n+2}`: neighbours `t_{2n+1}` and (rung) `b_{2n+2}`
    have e : R (2 * (n + 1) + 1) (2 * (n + 1) + 1) =
        insert (2 * n + 2, false) (R (2 * n + 2) (2 * n + 3)) := by ladder_ext
    have n0 : (2 * n + 2, false) ∉ R (2 * n + 2) (2 * n + 3) := by simp
    have f : (R (2 * n + 2) (2 * n + 3)).filter (ladder.Adj (2 * n + 2, false)) =
        {(2 * n + 1, false), (2 * n + 2, true)} := by ladder_ext
    have hne : (2 * n + 1, false) ∉ ({(2 * n + 2, true)} : Finset (ℕ × Bool)) := by simp
    -- rung case: two even paths remain
    have rRung : (R (2 * n + 2) (2 * n + 3)).erase (2 * n + 2, true) =
        R (2 * (n + 1)) (2 * (n + 1)) := by ladder_ext
    -- row case: `b_{2n+2}` is forced onto `b_{2n+1}`, leaving the acene with `n` rings
    have rRow : (R (2 * n + 2) (2 * n + 3)).erase (2 * n + 1, false) =
        insert (2 * n + 2, true) (R (2 * n + 1) (2 * n + 2)) := by ladder_ext
    have n1 : (2 * n + 2, true) ∉ R (2 * n + 1) (2 * n + 2) := by simp
    have f1 : (R (2 * n + 1) (2 * n + 2)).filter (ladder.Adj (2 * n + 2, true)) =
        {(2 * n + 1, true)} := by ladder_ext
    have r1 : (R (2 * n + 1) (2 * n + 2)).erase (2 * n + 1, true) =
        R (2 * n + 1) (2 * n + 1) := by ladder_ext
    rw [e, card_pairingOn_insert n0, f, sum_insert hne, sum_singleton, rRung,
      card_pairingOn_evenPaths, rRow, card_pairingOn_insert n1, f1, sum_singleton, r1, ih]

end LeanChem

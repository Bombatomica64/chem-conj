import Mathlib

/-!
# Colour imbalance obstructs perfect matchings

Let `G` be a bipartite graph with a proper 2-colouring `c : G.Coloring Bool` (colour classes
`A = c⁻¹(true)`, `B = c⁻¹(false)`). Every edge joins `A` to `B`, so a matching pairs matched
`A`-vertices bijectively with matched `B`-vertices. Hence

  `|N_A − N_B| ≤ #(unmatched vertices)`     for every matching `M`.

For a benzenoid this is the combinatorial half of the Ovchinnikov / Lieb spin rule: at least
`|N_A − N_B|` π-electrons cannot be paired into double bonds. Lieb's theorem (1989), imported
in the bridge and not proved here, says the ground state of the half-filled Hubbard model
on that graph has spin exactly `S = |N_A − N_B| / 2`. That spin statement is about the model,
not about a laboratory spectrum. In particular a benzenoid with `N_A ≠ N_B` (e.g. triangulene)
has no Kekulé structure.
-/

namespace SimpleGraph.Subgraph

open Finset

variable {V : Type*} [Fintype V] {G : SimpleGraph V}

/-- Matched vertices of colour `b` inject (via their partner) into matched vertices of
colour `!b`. -/
theorem IsMatching.card_matched_color_le (c : G.Coloring Bool) {M : G.Subgraph}
    (hM : M.IsMatching) [DecidablePred (· ∈ M.verts)] (b : Bool) :
    (univ.filter fun v => v ∈ M.verts ∧ c v = b).card ≤
      (univ.filter fun v => v ∈ M.verts ∧ c v = !b).card := by
  classical
  let f : V → V := fun v => if h : v ∈ M.verts then (hM h).choose else v
  have hf : ∀ v (h : v ∈ M.verts), M.Adj v (f v) := fun v h => by
    simp only [f, h, dite_true]; exact (hM h).choose_spec.1
  apply Finset.card_le_card_of_injOn f
  · intro v hv
    simp only [coe_filter, mem_univ, true_and, Set.mem_ofPred_eq] at hv ⊢
    have hadj := hf v hv.1
    refine ⟨M.edge_vert hadj.symm, ?_⟩
    have hne : c (f v) ≠ c v := (c.valid (M.adj_sub hadj)).symm
    rw [hv.2] at hne
    cases b <;> simpa using hne
  · intro v₁ hv₁ v₂ hv₂ heq
    simp only [coe_filter, mem_univ, true_and, Set.mem_ofPred_eq] at hv₁ hv₂
    have h₁ := hf v₁ hv₁.1
    have h₂ := hf v₂ hv₂.1
    rw [heq] at h₁
    exact hM.eq_of_adj_right h₁ h₂

/-- In a matching, exactly as many matched vertices have colour `true` as colour `false`. -/
theorem IsMatching.card_matched_color_eq (c : G.Coloring Bool) {M : G.Subgraph}
    (hM : M.IsMatching) [DecidablePred (· ∈ M.verts)] :
    (univ.filter fun v => v ∈ M.verts ∧ c v = true).card =
      (univ.filter fun v => v ∈ M.verts ∧ c v = false).card :=
  le_antisymm (hM.card_matched_color_le c true) (hM.card_matched_color_le c false)

/-- **Unpaired-electron bound.** For any matching `M` of a 2-coloured graph, the size of a colour
class exceeds the other one by at most the number of unmatched vertices. -/
theorem IsMatching.card_color_le_add_unmatched (c : G.Coloring Bool) {M : G.Subgraph}
    (hM : M.IsMatching) [DecidablePred (· ∈ M.verts)] (b : Bool) :
    (univ.filter fun v => c v = b).card ≤
      (univ.filter fun v => c v = !b).card + (univ.filter fun v => v ∉ M.verts).card := by
  classical
  have hsplit : ∀ b' : Bool, (univ.filter fun v => c v = b').card =
      (univ.filter fun v => v ∈ M.verts ∧ c v = b').card +
        (univ.filter fun v => v ∉ M.verts ∧ c v = b').card := by
    intro b'
    rw [← Finset.card_union_of_disjoint]
    · congr 1; ext v; by_cases h : v ∈ M.verts <;> simp [h]
    · rw [Finset.disjoint_filter]; intro v _ h1 h2; exact h2.1 h1.1
  have hle : (univ.filter fun v => v ∉ M.verts ∧ c v = b).card ≤
      (univ.filter fun v => v ∉ M.verts).card :=
    Finset.card_le_card fun v => by simp +contextual
  have := hM.card_matched_color_le c b
  have h2 := hsplit (!b)
  rw [hsplit b]
  omega

/-- **Imbalance bound** `|N_A − N_B| ≤ #unmatched` for every matching. -/
theorem IsMatching.imbalance_le_unmatched (c : G.Coloring Bool) {M : G.Subgraph}
    (hM : M.IsMatching) [DecidablePred (· ∈ M.verts)] :
    |((univ.filter fun v => c v = true).card : ℤ) - (univ.filter fun v => c v = false).card| ≤
      (univ.filter fun v => v ∉ M.verts).card := by
  have h1 := hM.card_color_le_add_unmatched c true
  have h2 := hM.card_color_le_add_unmatched c false
  simp only [Bool.not_true, Bool.not_false] at h1 h2
  rw [abs_le]; constructor <;> omega

/-- A perfect matching of a 2-coloured graph balances the colour classes. -/
theorem IsPerfectMatching.card_color_eq (c : G.Coloring Bool) {M : G.Subgraph}
    (hM : M.IsPerfectMatching) :
    (univ.filter fun v => c v = true).card = (univ.filter fun v => c v = false).card := by
  classical
  have h := hM.1.imbalance_le_unmatched c
  have h0 : (univ.filter fun v => v ∉ M.verts).card = 0 := by
    simp [hM.2.verts_eq_univ]
  rw [h0, Nat.cast_zero, abs_nonpos_iff, sub_eq_zero] at h
  exact_mod_cast h

/-- **No Kekulé structure under colour imbalance.** A bipartite graph whose colour classes have
different sizes has no perfect matching. -/
theorem _root_.SimpleGraph.isMatchingFree_of_card_color_ne (c : G.Coloring Bool)
    (h : (univ.filter fun v => c v = true).card ≠ (univ.filter fun v => c v = false).card) :
    G.IsMatchingFree :=
  fun _ hM => h (hM.card_color_eq c)

end SimpleGraph.Subgraph

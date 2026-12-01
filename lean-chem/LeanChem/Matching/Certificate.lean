import Mathlib

/-!
# Kekulé-structure certificates

A chemist writes a Kekulé structure as a list of double bonds. `kekuleOf G E` turns such a
list `E` into a mathlib subgraph of `G` (only bonds that are edges of `G` are kept), and
`Subgraph.decidableIsPerfectMatching` makes `M.IsPerfectMatching` decidable whenever the
vertex type is finite and `M.Adj` is decidable. Checking a certificate is then literally

    example : (kekuleOf G [(0,1), (2,3), (4,5)]).IsPerfectMatching := by decide

and the proof is checked by the kernel (no `native_decide`, no extra axioms).
-/

namespace SimpleGraph.Subgraph

open Finset

variable {V : Type*} [Fintype V] {G : SimpleGraph V}

/-- `M.IsPerfectMatching` ⟺ every vertex has exactly one `M`-neighbour, counted with a
`Finset.filter`. This is the form used for the `Decidable` instance. -/
theorem isPerfectMatching_iff_card_filter (M : G.Subgraph) [DecidableRel M.Adj] :
    M.IsPerfectMatching ↔ ∀ v, (univ.filter (M.Adj v)).card = 1 := by
  rw [isPerfectMatching_iff]
  exact forall_congr' fun v => Fintype.existsUnique_iff_card_one (M.Adj v)

/-- Perfect matchings with decidable adjacency are decidable: `decide` can check a Kekulé
structure. Cost: `|V|²` adjacency tests. -/
instance decidableIsPerfectMatching (M : G.Subgraph) [DecidableRel M.Adj] :
    Decidable M.IsPerfectMatching :=
  decidable_of_iff _ (isPerfectMatching_iff_card_filter M).symm

end SimpleGraph.Subgraph

namespace LeanChem

open SimpleGraph

variable {V : Type*} (G : SimpleGraph V)

/-- The subgraph of `G` whose edges are the bonds listed in `E` (in either orientation) that
are edges of `G`. Spanning by construction: a Kekulé structure is a spanning set of bonds. -/
def kekuleOf (E : List (V × V)) : G.Subgraph where
  verts := Set.univ
  Adj v w := G.Adj v w ∧ ((v, w) ∈ E ∨ (w, v) ∈ E)
  adj_sub h := h.1
  edge_vert _ := Set.mem_univ _
  symm := ⟨fun _ _ h => ⟨h.1.symm, h.2.symm⟩⟩

instance [DecidableEq V] [DecidableRel G.Adj] (E : List (V × V)) :
    DecidableRel (kekuleOf G E).Adj :=
  fun v w => inferInstanceAs (Decidable (G.Adj v w ∧ ((v, w) ∈ E ∨ (w, v) ∈ E)))

lemma kekuleOf_adj {E : List (V × V)} {v w : V} :
    (kekuleOf G E).Adj v w ↔ G.Adj v w ∧ ((v, w) ∈ E ∨ (w, v) ∈ E) := Iff.rfl

end LeanChem

import Mathlib

/-!
# The Mostar index, distance certificates, and a chemical graph with `Mo(G) = 5`

The **Mostar index** of a connected graph (Došlić et al., 2018) measures how far a graph is
from being distance-balanced:

  `Mo(G) = ∑_{uv ∈ E(G)} |n_u(uv) − n_v(uv)|`,

where `n_u(uv)` is the number of vertices strictly closer to `u` than to `v`.
Distances are mathlib's `SimpleGraph.dist`.

**Distance certificates.** `SimpleGraph.dist` is defined as an infimum over walks and is not
computable. `dist_eq_of_certificate` shows that any table `D` with
1. `D u u = 0`,
2. `D u w ≤ D u v + 1` whenever `v ~ w` (1-Lipschitz along edges), and
3. every `w ≠ u` has a neighbour `v` with `D u v + 1 = D u w` (a BFS parent),
*is* the distance function. All three conditions are decidable, so a concrete table produced by
any untrusted BFS can be checked by the kernel with `decide`.

**The result.** Alizadeh, Bašić, Damnjanović, Došlić, Pisanski, Stevanović and Xu,
*Solving the Mostar index inverse problem*, J. Math. Chem. 62 (2024) 1079–1093
(arXiv:2312.13083), Problem 9 ask whether `5` is the only integer `p ≥ 2` that is not
the Mostar index of a chemical graph (connected, maximum degree `≤ 4`). This file is not
the first negative answer. Kerem Özdemir, *A chemical graph with Mostar index 5*,
27 October 2026, Zenodo, <https://doi.org/10.5281/zenodo.23685991>, gave two chemical
graphs on 13 vertices. The 11-vertex graph `mo5Graph` below (graph6 `JCOfBaKFAT?`) is
connected, has maximum degree 4 and `Mo = 5`. It is the smallest chemical example
recorded here.

The paper's exhaustive search returned ten graphs on 11 vertices with Mostar index 5
and did not list them. It remarks that the examples it found have maximum degree 5
(arXiv p. 10: minimum degree 3 and maximum degree 5; p. 15: "any graph realizing 5 by
its Mostar index has the maximum degree 5"). This repository's search finds ten graphs
on 11 vertices with Mostar index 5, matching that count; nine have maximum degree 5 and
`mo5Graph` has maximum degree 4. That comparison is an inference from the counts, because
the paper does not list its graphs.
-/

namespace SimpleGraph

open Finset

variable {V : Type*} (G : SimpleGraph V)

section Certificate

/-- **Distance certificates are sound.** A table satisfying the three local BFS conditions is
the graph distance. -/
theorem dist_eq_of_certificate (D : V → V → ℕ) (h0 : ∀ u, D u u = 0)
    (hlip : ∀ u v w, G.Adj v w → D u w ≤ D u v + 1)
    (hpar : ∀ u w, u ≠ w → ∃ v, G.Adj v w ∧ D u v + 1 = D u w) (u w : V) :
    G.dist u w = D u w := by
  -- (1) a walk of length `D u w` exists
  have hwalk : ∀ n w, D u w = n → ∃ p : G.Walk u w, p.length = n := by
    intro n
    induction n with
    | zero =>
      intro w hw
      by_cases huw : u = w
      · subst huw; exact ⟨Walk.nil, rfl⟩
      · obtain ⟨v, -, hv⟩ := hpar u w huw; omega
    | succ n ih =>
      intro w hw
      have huw : u ≠ w := by rintro rfl; rw [h0] at hw; omega
      obtain ⟨v, hvw, hv⟩ := hpar u w huw
      obtain ⟨p, hp⟩ := ih v (by omega)
      exact ⟨p.concat hvw, by simp [hp]⟩
  -- (2) every walk is at least `D u w` long
  have hlow : ∀ x w (p : G.Walk x w), D u w ≤ D u x + p.length := by
    intro x w p
    induction p with
    | nil => simp
    | cons h p ih => have := hlip u _ _ h; simp only [Walk.length_cons]; omega
  obtain ⟨p, hp⟩ := hwalk _ w rfl
  have hr : G.Reachable u w := ⟨p⟩
  obtain ⟨q, hq⟩ := hr.exists_walk_length_eq_dist
  have h1 := G.dist_le p
  have h2 := hlow u w q
  rw [h0] at h2
  omega

/-- A distance certificate also certifies connectedness. -/
theorem connected_of_certificate [Nonempty V] (D : V → V → ℕ) (h0 : ∀ u, D u u = 0)
    (hpar : ∀ u w, u ≠ w → ∃ v, G.Adj v w ∧ D u v + 1 = D u w) : G.Connected := by
  refine ⟨fun u w => ?_⟩
  have : ∀ n w, D u w = n → G.Reachable u w := by
    intro n
    induction n with
    | zero =>
      intro w hw
      by_cases huw : u = w
      · subst huw; rfl
      · obtain ⟨v, -, hv⟩ := hpar u w huw; omega
    | succ n ih =>
      intro w hw
      have huw : u ≠ w := by rintro rfl; rw [h0] at hw; omega
      obtain ⟨v, hvw, hv⟩ := hpar u w huw
      exact (ih v (by omega)).trans hvw.reachable
  exact this _ w rfl

end Certificate

section Mostar

variable [Fintype V] [DecidableRel G.Adj]

/-- `n_u(uv)`: the number of vertices strictly closer to `u` than to `v`. -/
noncomputable def closerCount (u v : V) : ℕ := #{w | G.dist u w < G.dist v w}

/-- The contribution `|n_u − n_v|` of an edge, as a function on unordered pairs. -/
noncomputable def mostarTerm : Sym2 V → ℕ :=
  Sym2.lift ⟨fun u v => Nat.dist (G.closerCount u v) (G.closerCount v u),
    fun _ _ => Nat.dist_comm _ _⟩

/-- **Mostar index** `Mo(G) = ∑_{uv ∈ E} |n_u − n_v|`. -/
noncomputable def mostarIndex : ℕ := ∑ e ∈ G.edgeFinset, G.mostarTerm e

/-- Sums over edges as sums over ordered pairs `u < v`. -/
theorem sum_edgeFinset_eq_sum_lt [LinearOrder V] {M : Type*} [AddCommMonoid M]
    (F : Sym2 V → M) :
    ∑ e ∈ G.edgeFinset, F e =
      ∑ p ∈ (univ : Finset (V × V)).filter (fun p => p.1 < p.2 ∧ G.Adj p.1 p.2),
        F s(p.1, p.2) := by
  symm
  refine Finset.sum_bij (fun p _ => s(p.1, p.2)) ?_ ?_ ?_ (fun _ _ => rfl)
  · intro p hp
    simp only [mem_filter, mem_univ, true_and] at hp
    simpa using hp.2
  · rintro ⟨a, b⟩ hab ⟨c, d⟩ hcd h
    simp only [mem_filter, mem_univ, true_and] at hab hcd
    rcases Sym2.eq_iff.mp h with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
    · rfl
    · exact absurd (hab.1.trans hcd.1) (lt_irrefl _)
  · intro e he
    induction e using Sym2.ind with
    | _ a b =>
      have hab : G.Adj a b := by simpa using he
      rcases lt_or_gt_of_ne hab.ne with h | h
      · exact ⟨(a, b), by simp [h, hab], rfl⟩
      · exact ⟨(b, a), by simp [h, hab.symm], Sym2.eq_swap⟩

end Mostar

end SimpleGraph

namespace LeanChem

open SimpleGraph Finset

/-- Edge list of the 11-vertex chemical graph with Mostar index 5 (graph6 `JCOfBaKFAT?`). -/
def mo5Edges : List (ℕ × ℕ) :=
  [(0,3),(0,6),(0,8),(1,4),(1,6),(1,7),(1,10),(2,5),(2,6),(2,7),(3,7),(3,9),(4,8),(4,9),(4,10),
   (5,8),(5,9),(6,10),(8,10)]

/-- Adjacency test (kernel-friendly). -/
def mo5Adj (i j : Fin 11) : Bool :=
  mo5Edges.contains (i.val, j.val) || mo5Edges.contains (j.val, i.val)

/-- The graph `G₅` as a mathlib `SimpleGraph` on `Fin 11`. -/
def mo5Graph : SimpleGraph (Fin 11) where
  Adj i j := mo5Adj i j = true
  symm := ⟨fun i j h => by simpa [mo5Adj, Bool.or_comm] using h⟩
  loopless := ⟨by decide⟩

instance : DecidableRel mo5Graph.Adj := fun i j => inferInstanceAs (Decidable (mo5Adj i j = true))

/-- BFS distance table of `G₅` (untrusted input; verified by `mo5_dist`). -/
def mo5D : Fin 11 → Fin 11 → ℕ :=
  ![![0, 2, 2, 1, 2, 2, 1, 2, 1, 2, 2],
    ![2, 0, 2, 2, 1, 3, 1, 1, 2, 2, 1],
    ![2, 2, 0, 2, 3, 1, 1, 1, 2, 2, 2],
    ![1, 2, 2, 0, 2, 2, 2, 1, 2, 1, 3],
    ![2, 1, 3, 2, 0, 2, 2, 2, 1, 1, 1],
    ![2, 3, 1, 2, 2, 0, 2, 2, 1, 1, 2],
    ![1, 1, 1, 2, 2, 2, 0, 2, 2, 3, 1],
    ![2, 1, 1, 1, 2, 2, 2, 0, 3, 2, 2],
    ![1, 2, 2, 2, 1, 1, 2, 3, 0, 2, 1],
    ![2, 2, 2, 1, 1, 1, 3, 2, 2, 0, 2],
    ![2, 1, 2, 3, 1, 2, 1, 2, 1, 2, 0]]

theorem mo5D_self : ∀ u, mo5D u u = 0 := by decide

theorem mo5D_lip : ∀ u v w, mo5Graph.Adj v w → mo5D u w ≤ mo5D u v + 1 := by decide

theorem mo5D_par : ∀ u w, u ≠ w → ∃ v, mo5Graph.Adj v w ∧ mo5D u v + 1 = mo5D u w := by
  decide

/-- The table `mo5D` is mathlib's graph distance on `G₅`. -/
theorem mo5_dist (u w : Fin 11) : mo5Graph.dist u w = mo5D u w :=
  mo5Graph.dist_eq_of_certificate mo5D mo5D_self mo5D_lip mo5D_par u w

/-- `G₅` is connected. -/
theorem mo5_connected : mo5Graph.Connected :=
  mo5Graph.connected_of_certificate mo5D mo5D_self mo5D_par

/-- `G₅` is a chemical graph: every vertex has degree at most 4. -/
theorem mo5_degree_le (v : Fin 11) : mo5Graph.degree v ≤ 4 := by
  rw [← card_neighborFinset_eq_degree, neighborFinset_eq_filter]
  revert v
  decide

theorem mo5_maxDegree : mo5Graph.maxDegree = 4 := by
  apply le_antisymm (maxDegree_le_of_forall_degree_le _ _ mo5_degree_le)
  have := mo5Graph.degree_le_maxDegree 1
  rw [← card_neighborFinset_eq_degree, neighborFinset_eq_filter] at this
  exact le_trans (by decide) this

/-- `G₅` has 11 vertices and 19 edges. -/
theorem mo5_card_edges : #mo5Graph.edgeFinset = 19 := by
  rw [card_eq_sum_ones, sum_edgeFinset_eq_sum_lt]
  decide

/-- **`Mo(G₅) = 5`.** Together with `mo5_connected` and `mo5_degree_le`, `G₅` is a chemical
graph of Mostar index 5 on 11 vertices (graph6 `JCOfBaKFAT?`), the smallest chemical example
recorded here. Özdemir (Zenodo 10.5281/zenodo.23685991, 27 October 2026) had already given two
chemical examples on 13 vertices, so this is not the first answer to Problem 9 of Alizadeh
et al. (J. Math. Chem. 2024). -/
theorem mo5_mostarIndex : mo5Graph.mostarIndex = 5 := by
  have hc : ∀ u v, mo5Graph.closerCount u v = #{w | mo5D u w < mo5D v w} := by
    intro u v; simp only [closerCount, mo5_dist]
  rw [mostarIndex, sum_edgeFinset_eq_sum_lt]
  simp only [mostarTerm, Sym2.lift_mk, hc]
  decide

end LeanChem

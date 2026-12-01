import Mathlib

/-!
# Perfect matchings as partner functions

A perfect matching of a simple graph `G` (mathlib: `M : G.Subgraph` with
`M.IsPerfectMatching`) is the same thing as a *partner function*: an involution `p : V → V`
with `G.Adj v (p v)` for every `v`. In chemistry this is a Kekulé structure: every carbon is
double-bonded to exactly one neighbour, its partner.

We generalise to partner functions living on a finite set `S` of vertices
(`PairingOn G S`), which is what the counting recursion in `LeanChem.Matching.Count` needs:
these are the perfect matchings of the induced subgraph `G[S]`.

Main results:
* `LeanChem.perfectMatchingEquivPairing` : `{M // M.IsPerfectMatching} ≃ PairingOn G univ`.
* `LeanChem.pairingOnInsertEquiv` : the "match the first vertex" recursion
  `PairingOn G (insert v T) ≃ Σ w ∈ T, G.Adj v w, PairingOn G (T.erase w)`.
-/

namespace LeanChem

open SimpleGraph Finset

variable {V : Type*} (G : SimpleGraph V)

/-- Partner functions supported on `S`: involutions of `S` along edges of `G`, extended by the
identity outside `S`. These are exactly the perfect matchings of the induced graph `G[S]`. -/
abbrev PairingOn (S : Finset V) : Type _ :=
  {p : V → V // ∀ v, (v ∈ S → p v ∈ S ∧ G.Adj v (p v) ∧ p (p v) = v) ∧ (v ∉ S → p v = v)}

variable {G}

namespace PairingOn

@[ext] lemma ext {S : Finset V} {p q : PairingOn G S} (h : ∀ v, p.1 v = q.1 v) : p = q :=
  Subtype.ext (funext h)

instance [Fintype V] [DecidableEq V] [DecidableRel G.Adj] (S : Finset V) :
    Fintype (PairingOn G S) := by
  unfold PairingOn; infer_instance

/-- Partner functions on a finite set form a finite type, even when `V` is infinite: such a
function is determined by its restriction `S → S`. -/
instance (S : Finset V) : Finite (PairingOn G S) := by
  refine Finite.of_injective (fun p : PairingOn G S => fun x : S => (⟨p.1 x, ((p.2 x).1 x.2).1⟩ : S))
    fun p q h => PairingOn.ext fun v => ?_
  by_cases hv : v ∈ S
  · exact congrArg Subtype.val (congrFun h ⟨v, hv⟩)
  · rw [(p.2 v).2 hv, (q.2 v).2 hv]

end PairingOn

section Equiv

variable [Fintype V] [DecidableEq V]

/-- The perfect matching attached to a partner function. -/
def PairingOn.toSubgraph (p : PairingOn G Finset.univ) : G.Subgraph where
  verts := Set.univ
  Adj v w := p.1 v = w
  adj_sub {v _} h := h ▸ ((p.2 v).1 (Finset.mem_univ v)).2.1
  edge_vert _ := Set.mem_univ _
  symm := ⟨fun v _ (h : p.1 v = _) => h ▸ show p.1 (p.1 v) = v from
    ((p.2 v).1 (Finset.mem_univ v)).2.2⟩

omit [DecidableEq V] in
lemma PairingOn.toSubgraph_isPerfectMatching (p : PairingOn G Finset.univ) :
    p.toSubgraph.IsPerfectMatching :=
  Subgraph.isPerfectMatching_iff.mpr fun v => ⟨p.1 v, rfl, fun _ h => Eq.symm h⟩

/-- **Kekulé structures are partner functions.** Perfect matchings of `G` correspond exactly to
involutions `p` of the vertex set with `G.Adj v (p v)` for every `v`. -/
noncomputable def perfectMatchingEquivPairing :
    {M : G.Subgraph // M.IsPerfectMatching} ≃ PairingOn G Finset.univ where
  toFun M := by
    refine ⟨fun v => (Subgraph.isPerfectMatching_iff.mp M.2 v).choose, fun v => ?_⟩
    have h := fun v => (Subgraph.isPerfectMatching_iff.mp M.2 v).choose_spec
    refine ⟨fun _ => ⟨Finset.mem_univ _, M.1.adj_sub (h v).1, ?_⟩, fun hv => absurd
      (Finset.mem_univ v) hv⟩
    exact ((h _).2 v (h v).1.symm).symm
  invFun p := ⟨p.toSubgraph, p.toSubgraph_isPerfectMatching⟩
  left_inv M := by
    apply Subtype.ext
    have h := fun v => (Subgraph.isPerfectMatching_iff.mp M.2 v).choose_spec
    ext v w
    · simpa [PairingOn.toSubgraph] using M.2.2 v
    · simp only [PairingOn.toSubgraph]
      constructor
      · rintro rfl; exact (h v).1
      · intro hvw; exact ((h v).2 w hvw).symm
  right_inv p := by
    apply PairingOn.ext
    intro v
    have h := (Subgraph.isPerfectMatching_iff.mp p.toSubgraph_isPerfectMatching v).choose_spec
    exact Eq.symm h.1

omit [DecidableEq V] in
/-- Number of perfect matchings = number of partner functions on all of `V`. -/
lemma card_perfectMatching_eq_card_pairingOn_univ :
    Nat.card {M : G.Subgraph // M.IsPerfectMatching} = Nat.card (PairingOn G Finset.univ) :=
  Nat.card_congr perfectMatchingEquivPairing

end Equiv

section Recursion

variable [DecidableEq V] [DecidableRel G.Adj]

/-- Removing the pair `{v, p v}` from a partner function on `insert v T`. -/
def PairingOn.restrict {v : V} {T : Finset V} (hv : v ∉ T) (p : PairingOn G (insert v T)) :
    PairingOn G (T.erase (p.1 v)) := by
  refine ⟨fun x => if x = v ∨ x = p.1 v then x else p.1 x, fun x => ⟨fun hx => ?_, fun hx => ?_⟩⟩
  · have hxT : x ∈ T := Finset.mem_of_mem_erase hx
    have hxw : x ≠ p.1 v := Finset.ne_of_mem_erase hx
    have hxv : x ≠ v := fun h => hv (h ▸ hxT)
    have hpx := (p.2 x).1 (Finset.mem_insert_of_mem hxT)
    have hpv := (p.2 v).1 (Finset.mem_insert_self v T)
    have h1 : p.1 x ≠ v := fun h => hxw (hpx.2.2.symm.trans (congrArg p.1 h))
    have h2 : p.1 x ≠ p.1 v := fun h => hxv
      (hpx.2.2.symm.trans ((congrArg p.1 h).trans hpv.2.2))
    have h3 : p.1 x ∈ T := by
      rcases Finset.mem_insert.mp hpx.1 with h | h
      · exact absurd h h1
      · exact h
    simp only [hxv, hxw, or_self, ite_false, h1, h2]
    exact ⟨Finset.mem_erase.mpr ⟨h2, h3⟩, hpx.2.1, hpx.2.2⟩
  · by_cases hx' : x = v ∨ x = p.1 v
    · simp [hx']
    · simp only [hx', ite_false]
      push Not at hx'
      have : x ∉ T := fun h => hx (Finset.mem_erase.mpr ⟨hx'.2, h⟩)
      exact (p.2 x).2 (by simp [hx'.1, this])

/-- Extending a partner function on `T.erase w` by the pair `{v, w}`. -/
def PairingOn.extend {v : V} {T : Finset V} (hv : v ∉ T) (w : V) (hw : w ∈ T) (hvw : G.Adj v w)
    (q : PairingOn G (T.erase w)) : PairingOn G (insert v T) := by
  have hwv : w ≠ v := fun h => hv (h ▸ hw)
  have qv : q.1 v = v := (q.2 v).2 (fun h => hv (Finset.mem_of_mem_erase h))
  have qw : q.1 w = w := (q.2 w).2 (by simp)
  refine ⟨fun x => if x = v then w else if x = w then v else q.1 x, fun x => ⟨fun hx => ?_,
    fun hx => ?_⟩⟩
  · by_cases hxv : x = v
    · subst hxv; simp [hwv, hw, hvw]
    by_cases hxw : x = w
    · subst hxw; simp [hxv, hvw.symm]
    have hxT : x ∈ T := by simpa [hxv] using hx
    have hqx := (q.2 x).1 (Finset.mem_erase.mpr ⟨hxw, hxT⟩)
    have h1 : q.1 x ≠ v := fun h => hv (h ▸ Finset.mem_of_mem_erase hqx.1)
    have h2 : q.1 x ≠ w := Finset.ne_of_mem_erase hqx.1
    simp only [hxv, hxw, ite_false, h1, h2]
    exact ⟨Finset.mem_insert_of_mem (Finset.mem_of_mem_erase hqx.1), hqx.2.1, hqx.2.2⟩
  · have hxv : x ≠ v := fun h => hx (h ▸ Finset.mem_insert_self v T)
    have hxw : x ≠ w := fun h => hx (h ▸ Finset.mem_insert_of_mem hw)
    simp only [hxv, hxw, ite_false]
    exact (q.2 x).2 (fun h => hx (Finset.mem_insert_of_mem (Finset.mem_of_mem_erase h)))

/-- **Expansion along a vertex.** A Kekulé structure of `G[insert v T]` is a choice of a
neighbour `w ∈ T` of `v` (the double bond at `v`) plus a Kekulé structure of `G[T \ {w}]`. -/
def pairingOnInsertEquiv {v : V} {T : Finset V} (hv : v ∉ T) :
    PairingOn G (insert v T) ≃
      Σ w : {w // w ∈ T.filter (G.Adj v)}, PairingOn G (T.erase w.1) where
  toFun p := by
    have hpv := (p.2 v).1 (Finset.mem_insert_self v T)
    have hmem : p.1 v ∈ T := by
      rcases Finset.mem_insert.mp hpv.1 with h | h
      · exact absurd (by rw [h] at hpv; exact hpv.2.1 : G.Adj v v) G.irrefl
      · exact h
    exact ⟨⟨p.1 v, Finset.mem_filter.mpr ⟨hmem, hpv.2.1⟩⟩, p.restrict hv⟩
  invFun wq := PairingOn.extend hv wq.1.1 (Finset.mem_filter.mp wq.1.2).1
    (Finset.mem_filter.mp wq.1.2).2 wq.2
  left_inv p := by
    have hpv := (p.2 v).1 (Finset.mem_insert_self v T)
    apply PairingOn.ext
    intro x
    simp only [PairingOn.extend, PairingOn.restrict]
    by_cases hxv : x = v
    · simp [hxv]
    by_cases hxw : x = p.1 v
    · simp [hxw, hpv.2.2]
    simp [hxv, hxw]
  right_inv wq := by
    obtain ⟨⟨w, hw⟩, q⟩ := wq
    have hwT := (Finset.mem_filter.mp hw).1
    have hwv : w ≠ v := fun h => hv (h ▸ hwT)
    have qv : q.1 v = v := (q.2 v).2 (fun h => hv (Finset.mem_of_mem_erase h))
    have qw : q.1 w = w := (q.2 w).2 (by simp)
    -- the first components agree definitionally after simplification
    have hfst : (PairingOn.extend hv w hwT (Finset.mem_filter.mp hw).2 q).1 v = w := by
      simp [PairingOn.extend]
    refine Sigma.ext (Subtype.ext hfst) ?_
    -- second components: heterogeneous equality over `T.erase w`
    have key : ∀ (w' : V) (hw' : w' = w) (r : PairingOn G (T.erase w')),
        (∀ x, r.1 x = q.1 x) → HEq r q := by
      rintro w' rfl r hr
      exact heq_of_eq (PairingOn.ext hr)
    apply key _ hfst
    intro x
    simp only [PairingOn.restrict, PairingOn.extend]
    by_cases hxv : x = v
    · subst hxv; simp [qv]
    by_cases hxw : x = w
    · subst hxw; simp [qw]
    simp [hxv, hxw]

lemma card_pairingOn_insert {v : V} {T : Finset V} (hv : v ∉ T) :
    Nat.card (PairingOn G (insert v T)) =
      ∑ w ∈ T.filter (G.Adj v), Nat.card (PairingOn G (T.erase w)) := by
  rw [Nat.card_congr (pairingOnInsertEquiv hv), Nat.card_sigma]
  exact Finset.sum_coe_sort (T.filter (G.Adj v)) fun w => Nat.card (PairingOn G (T.erase w))

omit [DecidableEq V] [DecidableRel G.Adj] in
lemma card_pairingOn_empty : Nat.card (PairingOn G (∅ : Finset V)) = 1 := by
  rw [Nat.card_eq_one_iff_unique]
  refine ⟨⟨fun p q => PairingOn.ext fun x => ?_⟩, ⟨⟨id, fun x => ⟨by simp, fun _ => rfl⟩⟩⟩⟩
  rw [(p.2 x).2 (Finset.notMem_empty x), (q.2 x).2 (Finset.notMem_empty x)]

end Recursion

end LeanChem

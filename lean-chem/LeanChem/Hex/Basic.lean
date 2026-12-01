import Mathlib.Combinatorics.SimpleGraph.Bipartite
import Mathlib.Data.List.Dedup

/-!
# The hexagonal (honeycomb) lattice and benzenoid graphs

**Cells.** Hexagons of the honeycomb are indexed by axial coordinates `(q, r) : ℤ × ℤ`; the six
neighbouring cells of `(q, r)` are `(q ± 1, r)`, `(q, r ± 1)`, `(q + 1, r - 1)`, `(q - 1, r + 1)`.
This matches the enumerator `benzenoids.py` (`DIRS`).

**Vertices.** Cell centres form a triangular lattice, and carbon atoms (honeycomb vertices) are
the triangles of that lattice. Every triangle is of one of two kinds:
* `A(q, r)` with corners `(q, r), (q+1, r), (q, r+1)`   (`side = false`),
* `B(q, r)` with corners `(q+1, r), (q, r+1), (q+1, r+1)` (`side = true`).
Two triangles share a side exactly for `A(q,r) ~ B(q,r)`, `A(q,r) ~ B(q-1,r)`,
`A(q,r) ~ B(q,r-1)`. Hence `side` is a proper 2-colouring: the honeycomb is bipartite, and the
two colour classes are the "starred / unstarred" atoms of Coulson–Rushbrooke theory.

**Benzenoids.** A benzenoid (more generally, a polyhex) is given by a list of cells. Its carbon
atoms are the corners of its hexagons and its C–C bonds are the sides of its hexagons; a bond
`A(a) – B(b)` lies on the two hexagons centred at the shared corners of the two triangles.
-/

-- `symm`/`loopless` below are written `first | ⟨…⟩ | …` so this file compiles on mathlib v4.29
-- (plain `∀`) and v4.36 (`Std.Symm`/`Std.Irrefl`); on each version one branch is unreachable.
set_option linter.unusedTactic false
set_option linter.unreachableTactic false

namespace LeanChem

/-- A vertex (carbon atom) of the honeycomb: a triangle `A(q,r)` (`side = false`) or `B(q,r)`
(`side = true`) of the triangular lattice of hexagon centres. -/
structure HexVertex where
  q : ℤ
  r : ℤ
  side : Bool
  deriving DecidableEq, Repr

namespace HexVertex

/-- Adjacency between `A(a)` and `B(b)`. -/
def abAdj (a b : ℤ × ℤ) : Bool :=
  (b.1 == a.1 && b.2 == a.2) || (b.1 == a.1 - 1 && b.2 == a.2) || (b.1 == a.1 && b.2 == a.2 - 1)

/-- Adjacency in the infinite honeycomb, as a `Bool` (kernel-friendly). -/
def adjB (u v : HexVertex) : Bool :=
  match u.side, v.side with
  | false, true => abAdj (u.q, u.r) (v.q, v.r)
  | true, false => abAdj (v.q, v.r) (u.q, u.r)
  | _, _ => false

lemma adjB_comm (u v : HexVertex) : adjB u v = adjB v u := by
  unfold adjB; cases u.side <;> cases v.side <;> rfl

lemma side_ne_of_adjB {u v : HexVertex} (h : adjB u v = true) : u.side ≠ v.side := by
  unfold adjB at h; cases hu : u.side <;> cases hv : v.side <;> simp_all

/-- The six carbon atoms of the hexagon centred at cell `c`, in cyclic order. -/
def corners (c : ℤ × ℤ) : List HexVertex :=
  [⟨c.1, c.2, false⟩, ⟨c.1, c.2 - 1, true⟩, ⟨c.1, c.2 - 1, false⟩,
   ⟨c.1 - 1, c.2 - 1, true⟩, ⟨c.1 - 1, c.2, false⟩, ⟨c.1 - 1, c.2, true⟩]

/-- The two hexagons (cells) containing the bond between `A(a)` and `B(b)`; meaningful when
`abAdj a b`. They are the two corners shared by the triangles `A(a)` and `B(b)`. -/
def bondCells (a b : ℤ × ℤ) : List (ℤ × ℤ) :=
  if b = a then [(a.1 + 1, a.2), (a.1, a.2 + 1)]
  else if b = (a.1 - 1, a.2) then [(a.1, a.2), (a.1, a.2 + 1)]
  else [(a.1, a.2), (a.1 + 1, a.2)]

end HexVertex

open HexVertex

/-- The infinite honeycomb lattice (graphene) as a mathlib `SimpleGraph`. -/
def honeycomb : SimpleGraph HexVertex where
  Adj u v := adjB u v = true
  symm := by first
    | exact ⟨fun u v h => by rwa [adjB_comm]⟩
    | exact fun u v h => by show adjB v u = true; rw [adjB_comm]; exact h
  loopless := by first
    | exact ⟨fun u h => side_ne_of_adjB h rfl⟩
    | exact fun u h => side_ne_of_adjB h rfl

instance : DecidableRel honeycomb.Adj := fun u v => inferInstanceAs (Decidable (adjB u v = true))

/-- **The honeycomb is bipartite**: the triangle orientation `side` is a proper 2-colouring. -/
def honeycomb.coloring : honeycomb.Coloring Bool :=
  SimpleGraph.Coloring.mk HexVertex.side fun h => side_ne_of_adjB h

theorem honeycomb_isBipartite : honeycomb.IsBipartite := by
  simpa using honeycomb.coloring.colorable

/-- A benzenoid (more generally a polyhex) given by its list of hexagonal cells in axial
coordinates. Only membership in `cells` matters for the graph. -/
structure Benzenoid where
  cells : List (ℤ × ℤ)

namespace Benzenoid

variable (B : Benzenoid)

/-- Carbon atoms: all corners of all hexagons, without repetition. -/
def atoms : List HexVertex := (B.cells.flatMap corners).dedup

lemma atoms_nodup : B.atoms.Nodup := List.nodup_dedup _

lemma mem_atoms {v : HexVertex} : v ∈ B.atoms ↔ ∃ c ∈ B.cells, v ∈ corners c := by
  simp [atoms]

/-- Bond test: honeycomb adjacency plus "the bond lies on a hexagon of `B`". -/
def bondB (u v : HexVertex) : Bool :=
  match u.side, v.side with
  | false, true => abAdj (u.q, u.r) (v.q, v.r) &&
      (bondCells (u.q, u.r) (v.q, v.r)).any (fun c => decide (c ∈ B.cells))
  | true, false => abAdj (v.q, v.r) (u.q, u.r) &&
      (bondCells (v.q, v.r) (u.q, u.r)).any (fun c => decide (c ∈ B.cells))
  | _, _ => false

lemma bondB_comm (u v : HexVertex) : B.bondB u v = B.bondB v u := by
  unfold bondB; cases u.side <;> cases v.side <;> rfl

@[simp] lemma bondB_ff (a₁ a₂ b₁ b₂ : ℤ) : B.bondB ⟨a₁, a₂, false⟩ ⟨b₁, b₂, false⟩ = false := rfl
@[simp] lemma bondB_tt (a₁ a₂ b₁ b₂ : ℤ) : B.bondB ⟨a₁, a₂, true⟩ ⟨b₁, b₂, true⟩ = false := rfl

/-- Closed form of the bond test between an `A` and a `B` vertex. -/
lemma bondB_false_true (a₁ a₂ b₁ b₂ : ℤ) :
    B.bondB ⟨a₁, a₂, false⟩ ⟨b₁, b₂, true⟩ = true ↔
      (b₁ = a₁ ∧ b₂ = a₂ ∧ ((a₁ + 1, a₂) ∈ B.cells ∨ (a₁, a₂ + 1) ∈ B.cells)) ∨
      (b₁ = a₁ - 1 ∧ b₂ = a₂ ∧ ((a₁, a₂) ∈ B.cells ∨ (a₁, a₂ + 1) ∈ B.cells)) ∨
      (b₁ = a₁ ∧ b₂ = a₂ - 1 ∧ ((a₁, a₂) ∈ B.cells ∨ (a₁ + 1, a₂) ∈ B.cells)) := by
  simp only [bondB, abAdj, bondCells]
  by_cases h1 : b₁ = a₁ ∧ b₂ = a₂
  · obtain ⟨rfl, rfl⟩ := h1
    have h3 : ¬ (b₁ = b₁ - 1) := by omega
    have h4 : ¬ (b₂ = b₂ - 1) := by omega
    simp [h3, h4]
  by_cases h2 : b₁ = a₁ - 1 ∧ b₂ = a₂
  · obtain ⟨rfl, rfl⟩ := h2
    have : ¬ (a₁ - 1 = a₁) := by omega
    simp [this]
  have e1 : ¬ ((b₁, b₂) = (a₁, a₂)) := by simpa [Prod.ext_iff] using h1
  have e2 : ¬ ((b₁, b₂) = (a₁ - 1, a₂)) := by simpa [Prod.ext_iff] using h2
  simp only [e1, e2, ite_false]
  simp only [Prod.mk.injEq] at e1 e2
  constructor
  · intro h; simp at h; right; right; tauto
  · intro h; simp; tauto

lemma adjB_of_bondB {u v : HexVertex} (h : B.bondB u v = true) : adjB u v = true := by
  unfold bondB at h; unfold adjB
  cases hu : u.side <;> cases hv : v.side <;> simp_all

/-- The carbon atoms of a benzenoid, as a type. -/
abbrev Atom := {v : HexVertex // v ∈ B.atoms}

/-- **The molecular graph of a benzenoid**: carbon atoms, joined by the C–C bonds that are sides
of its hexagons. It is a subgraph of the honeycomb (`graph_le_honeycomb`). -/
def graph : SimpleGraph B.Atom where
  Adj u v := B.bondB u.1 v.1 = true
  symm := by first
    | exact ⟨fun u v h => by rwa [bondB_comm]⟩
    | exact fun u v h => by show B.bondB v.1 u.1 = true; rw [bondB_comm]; exact h
  loopless := by first
    | exact ⟨fun u h => side_ne_of_adjB (B.adjB_of_bondB h) rfl⟩
    | exact fun u h => side_ne_of_adjB (B.adjB_of_bondB h) rfl

instance : DecidableRel B.graph.Adj := fun u v => inferInstanceAs (Decidable (B.bondB u.1 v.1 = true))

/-- Every bond of a benzenoid is a bond of graphene. -/
lemma graph_adj_honeycomb {u v : B.Atom} (h : B.graph.Adj u v) : honeycomb.Adj u.1 v.1 :=
  B.adjB_of_bondB h

/-- The bipartition of a benzenoid inherited from the honeycomb. -/
def coloring : B.graph.Coloring Bool :=
  SimpleGraph.Coloring.mk (fun v => v.1.side) fun h => side_ne_of_adjB (B.adjB_of_bondB h)

@[simp] lemma coloring_apply (v : B.Atom) : B.coloring v = v.1.side := rfl
/-- Number of atoms of each colour (`false` = `A` triangles, `true` = `B` triangles). -/
def numColour (b : Bool) : ℕ := (B.atoms.filter (fun v => v.side == b)).length

/-- The **colour imbalance** `|N_A − N_B|` (Coulson–Rushbrooke / Longuet-Higgins). -/
def imbalance : ℕ := Int.natAbs ((B.numColour false : ℤ) - B.numColour true)

/-- The list of all atoms, as elements of `B.Atom`, in a kernel-friendly form. -/
def atomList : List B.Atom := B.atoms.attach

lemma atomList_nodup : B.atomList.Nodup := B.atoms_nodup.attach

lemma mem_atomList (v : B.Atom) : v ∈ B.atomList := List.mem_attach _ _

lemma card_filter_side (b : Bool) :
    (Finset.univ.filter fun v : B.Atom => B.coloring v = b).card = B.numColour b := by
  rw [numColour, ← List.toFinset_card_of_nodup (B.atoms_nodup.filter _)]
  refine Finset.card_bij (fun v _ => v.1) ?_ ?_ ?_
  · intro v hv
    rw [Finset.mem_filter] at hv
    simpa [v.2] using hv.2
  · intro v _ w _ h; exact Subtype.ext h
  · intro v hv
    simp only [List.mem_toFinset, List.mem_filter, beq_iff_eq] at hv
    exact ⟨⟨v, hv.1⟩, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hv.2⟩, rfl⟩

/-! ## Connectivity certificates -/

/-- Breadth-first search depths from `r`, as an association list. This is *untrusted*: it is only
used to produce a certificate for `connected_of_depth`, which re-checks it. -/
def bfsDepth (r : HexVertex) : List (HexVertex × ℕ) :=
  go B.atoms.length [r] [(r, 0)] 0
where
  /-- One BFS layer per unit of fuel. -/
  go : ℕ → List HexVertex → List (HexVertex × ℕ) → ℕ → List (HexVertex × ℕ)
  | 0, _, acc, _ => acc
  | fuel + 1, frontier, acc, k =>
    let next := B.atoms.filter fun w =>
      !(acc.any fun p => p.1 == w) && frontier.any fun v => B.bondB v w
    if next.isEmpty then acc else go fuel next (acc ++ next.map fun w => (w, k + 1)) (k + 1)

/-- Look up a depth in a table (default `0`). -/
def depthOf (tbl : List (HexVertex × ℕ)) (v : HexVertex) : ℕ :=
  ((tbl.find? fun p => p.1 == v).map Prod.snd).getD 0

/-- **Connectivity from a depth certificate.** If every atom other than `r` has a bonded atom of
smaller depth, the molecular graph is connected. The hypothesis is a `List`-bounded statement,
so it can be checked by `decide`. -/
theorem connected_of_depth (r : HexVertex) (hr : r ∈ B.atoms) (d : HexVertex → ℕ)
    (h : ∀ w ∈ B.atoms, w ≠ r → ∃ v ∈ B.atoms, B.bondB v w = true ∧ d v < d w) :
    B.graph.Connected := by
  have : Nonempty B.Atom := ⟨⟨r, hr⟩⟩
  have key : ∀ n (w : B.Atom), d w.1 = n → B.graph.Reachable ⟨r, hr⟩ w := by
    intro n
    induction n using Nat.strong_induction_on with
    | _ n ih =>
      intro w hw
      by_cases hwr : w.1 = r
      · exact (Subtype.ext hwr.symm : (⟨r, hr⟩ : B.Atom) = w) ▸ SimpleGraph.Reachable.refl _
      obtain ⟨v, hv, hb, hlt⟩ := h w.1 w.2 hwr
      exact (ih (d v) (hw ▸ hlt) ⟨v, hv⟩ rfl).trans (SimpleGraph.Adj.reachable hb)
  exact { preconnected := fun u w => (key _ u rfl).symm.trans (key _ w rfl) }

/-- Connectivity from the BFS certificate rooted at the first atom; use as
`B.connected_of_cert (by decide) (by decide)`. -/
theorem connected_of_cert (h : ∀ r ∈ B.atoms.head?, ∀ w ∈ B.atoms, w ≠ r → ∃ v ∈ B.atoms,
    B.bondB v w = true ∧ depthOf (B.bfsDepth r) v < depthOf (B.bfsDepth r) w)
    (hne : B.atoms ≠ []) : B.graph.Connected := by
  obtain ⟨r, rest, hrl⟩ := List.exists_cons_of_ne_nil hne
  have hr : r ∈ B.atoms.head? := by simp [hrl]
  exact B.connected_of_depth r (by simp [hrl]) _ (h r hr)

end Benzenoid

end LeanChem

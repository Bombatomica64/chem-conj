import LeanChem.Hex.Lattice
import LeanChem.Hex.Molecules

/-!
# Kernel-checked facts about concrete benzenoids

Every statement below is about mathlib objects (`Nat.card` of perfect matchings, i.e. Kekulé
structures, of the molecular graph `B.graph`) and is proved by kernel evaluation
(`decide` / `decide +kernel`) of the verified counter `kcount` or of decidable predicates.
No `native_decide` is used anywhere.

The molecules are defined in `LeanChem.Hex.Molecules`.
-/

namespace LeanChem.Benzenoid

/-! ## Atom counts and the bipartition -/

theorem benzene_atoms : benzene.atoms.length = 6 := by decide
theorem coronene_atoms : coronene.atoms.length = 24 := by decide
theorem triangulene_atoms : triangulene.atoms.length = 22 := by decide

theorem phenalenyl_colours : phenalenyl.numColour false = 7 ∧ phenalenyl.numColour true = 6 := by
  decide
theorem triangulene_colours :
    triangulene.numColour false = 12 ∧ triangulene.numColour true = 10 := by decide
theorem clarGoblet_colours : clarGoblet.numColour false = 19 ∧ clarGoblet.numColour true = 19 := by
  decide +kernel

/-! ## Open-shell benzenoids from the colour imbalance (Theorem (a)) -/

/-- Phenalenyl has `|N_A − N_B| = 1`. -/
theorem phenalenyl_imbalance : phenalenyl.imbalance = 1 := by decide

/-- Triangulene has `|N_A − N_B| = 2`. The half-filled Hubbard spin `S = 1` is the bridge, not this count, and it is about the model. -/
theorem triangulene_imbalance : triangulene.imbalance = 2 := by decide

/-- **Triangulene has no Kekulé structure**, by the colour argument alone (no search). -/
theorem triangulene_isMatchingFree : triangulene.graph.IsMatchingFree :=
  triangulene.isMatchingFree_of_numColour_ne (by decide)

/-- In *every* set of disjoint double bonds in triangulene, at least two carbons are unpaired. -/
theorem triangulene_two_unpaired {M : triangulene.graph.Subgraph} (hM : M.IsMatching)
    [DecidablePred (· ∈ M.verts)] :
    2 ≤ (Finset.univ.filter fun v => v ∉ M.verts).card :=
  triangulene_imbalance ▸ triangulene.imbalance_le_unmatched hM

theorem phenalenyl_isMatchingFree : phenalenyl.graph.IsMatchingFree :=
  phenalenyl.isMatchingFree_of_numColour_ne (by decide)

/-! ## Kekulé structure counts (Theorem (c)), via the verified counter -/

theorem benzene_kekule : benzene.kekuleCount = 2 := by
  rw [kekuleCount_eq_kcount]; decide
theorem naphthalene_kekule : naphthalene.kekuleCount = 3 := by
  rw [kekuleCount_eq_kcount]; decide +kernel
theorem anthracene_kekule : anthracene.kekuleCount = 4 := by
  rw [kekuleCount_eq_kcount]; decide +kernel
theorem phenanthrene_kekule : phenanthrene.kekuleCount = 5 := by
  rw [kekuleCount_eq_kcount]; decide +kernel
theorem tetracene_kekule : tetracene.kekuleCount = 5 := by
  rw [kekuleCount_eq_kcount]; decide +kernel
theorem pyrene_kekule : pyrene.kekuleCount = 6 := by
  rw [kekuleCount_eq_kcount]; decide +kernel
theorem chrysene_kekule : chrysene.kekuleCount = 8 := by
  rw [kekuleCount_eq_kcount]; decide +kernel
theorem triphenylene_kekule : triphenylene.kekuleCount = 9 := by
  rw [kekuleCount_eq_kcount]; decide +kernel
theorem perylene_kekule : perylene.kekuleCount = 9 := by
  rw [kekuleCount_eq_kcount]; decide +kernel
theorem coronene_kekule : coronene.kekuleCount = 20 := by
  rw [kekuleCount_eq_kcount]; decide +kernel

/-- **Clar's goblet is non-Kekuléan although colour-balanced**: the imbalance test of
Theorem (a) is sufficient but not necessary for the absence of Kekulé structures. -/
theorem clarGoblet_kekule : clarGoblet.kekuleCount = 0 := by
  rw [kekuleCount_eq_kcount]; decide +kernel

/-- Triangulene's count also follows from the colour argument, independently of `kcount`. -/
theorem triangulene_kekule : triangulene.kekuleCount = 0 :=
  triangulene.kekuleCount_eq_zero_of_numColour_ne (by decide)

/-! ## Checking a single Kekulé structure (certificate, Theorem (b)) -/

/-- A Kekulé structure given as a list of double bonds between honeycomb vertices. -/
abbrev kekuleOfBonds (B : Benzenoid) (E : List (HexVertex × HexVertex)) : B.graph.Subgraph :=
  kekuleOf B.graph ((E.map fun e => (e.1, e.2)).filterMap fun e =>
    if h : e.1 ∈ B.atoms ∧ e.2 ∈ B.atoms then some (⟨e.1, h.1⟩, ⟨e.2, h.2⟩) else none)

/-- One of the two Kekulé structures of benzene, as three double bonds. -/
def benzeneKekule : List (HexVertex × HexVertex) :=
  [(⟨0, 0, false⟩, ⟨0, -1, true⟩), (⟨0, -1, false⟩, ⟨-1, -1, true⟩),
   (⟨-1, 0, false⟩, ⟨-1, 0, true⟩)]

theorem benzeneKekule_isPerfectMatching :
    (kekuleOfBonds benzene benzeneKekule).IsPerfectMatching := by decide

/-- A Kekulé structure of coronene (12 double bonds), checked by the kernel. -/
def coroneneKekule : List (HexVertex × HexVertex) :=
  [(⟨-2,0,false⟩,⟨-2,-1,true⟩), (⟨-2,1,false⟩,⟨-2,0,true⟩), (⟨-1,1,false⟩,⟨-2,1,true⟩),
   (⟨-1,-1,false⟩,⟨-1,-2,true⟩), (⟨-1,0,false⟩,⟨-1,-1,true⟩), (⟨0,0,false⟩,⟨-1,0,true⟩),
   (⟨0,1,false⟩,⟨-1,1,true⟩), (⟨0,-2,false⟩,⟨0,-2,true⟩), (⟨0,-1,false⟩,⟨0,-1,true⟩),
   (⟨1,0,false⟩,⟨0,0,true⟩), (⟨1,-2,false⟩,⟨1,-2,true⟩), (⟨1,-1,false⟩,⟨1,-1,true⟩)]

theorem coroneneKekule_isPerfectMatching :
    (kekuleOfBonds coronene coroneneKekule).IsPerfectMatching := by decide +kernel

/-- A certificate immediately gives `K(B) ≥ 1`. -/
theorem coronene_kekule_pos : 0 < coronene.kekuleCount :=
  Nat.card_pos_iff.mpr ⟨⟨⟨_, coroneneKekule_isPerfectMatching⟩⟩, inferInstance⟩

end LeanChem.Benzenoid

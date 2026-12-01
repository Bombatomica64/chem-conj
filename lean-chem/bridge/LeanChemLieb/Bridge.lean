import LeanChem.Hex.Molecules
import LatticeSystem.Fermion.JordanWigner.Hubbard.LiebRepulsiveHalfFillingDischarge

/-!
# Lieb's theorem for benzenoids

This file does **not** prove Lieb's theorem. It imports **Tasaki's Theorem 10.4** (Lieb's
theorem for the repulsive Hubbard model at half filling), as proved in `phasetr/lattice-system`
at commit `01bcb49` (`LatticeSystem.Fermion.theorem_10_4_lieb_repulsive_half_filling`), and
discharges its hypotheses for LeanChem's benzenoids.

The import closure of that theorem includes the modules that declare
`nagaoka_theorem_11_8` and `mielke_theorem_11_13`. No declaration in the closure applies
either axiom, so the theorems in this file do not depend on them. See `LeanChem/Lieb.lean`.

Every statement about spin in this file is about the **half-filled Hubbard model** on the
carbon skeleton, not about a laboratory molecule: one π-orbital per carbon and `N + 1`
electrons on `N + 1` sites.

The Hubbard model in lattice-system lives on sites `Fin (N + 1)`. We number the carbon atoms of a
benzenoid `B` by their position in `B.atoms` (`site`), take the sublattice `A` to be the atoms
with `side = false` (`sublattice`), and allow any real symmetric hopping matrix that is nonzero
exactly on the C–C bonds (`IsBondHopping`). The diagonal of `T` is zero (no on-site energies):
`bondB` never holds of an atom with itself. `huckel t` is the uniform hopping, `T x y = -t` on
bonds. We then discharge the hypotheses of Theorem 10.4:

* **bipartite hopping**: every bond joins the two colour classes of the honeycomb;
* **connected support**: transported from `B.graph.Connected` along the atom numbering;
* **ground-state spin**: the theorem's `S₀ = ||A| − |B||/2` is `B.imbalance / 2`.

## Main results

* `LeanChem.Benzenoid.lieb_groundState`: for every connected benzenoid, every bond hopping and
  every repulsive (uniform or site-dependent) `U`, the half-filled ground space is nonzero,
  minimal in energy, consists of states with `Ŝ² = S₀(S₀+1)` for `S₀ = |N_A − N_B|/2`, and has
  dimension `|N_A − N_B| + 1`. This is the model, not the laboratory spectrum.
* `LeanChem.Benzenoid.triangulene_triplet`: the half-filled Hubbard model on triangulene has a
  **triplet** ground space (`Ŝ² = 2`, threefold degenerate).
* `phenalenyl_doublet`, `clarGoblet_singlet`, `benzene_singlet`: the same model has `S = 1/2`
  (twofold), or `S = 0` with a unique ground state.
-/

namespace LeanChem.Benzenoid

open LatticeSystem.Fermion LatticeSystem.Quantum

variable (B : Benzenoid) {N : ℕ} (hN : B.atoms.length = N + 1)

/-! ## Numbering the atoms -/

/-- Site `i` of the Hubbard lattice `Fin (N + 1)` is the `i`-th atom of `B`. -/
def site (i : Fin (N + 1)) : HexVertex := B.atoms.get (Fin.cast hN.symm i)

lemma site_mem (i : Fin (N + 1)) : B.site hN i ∈ B.atoms := List.get_mem _ _

lemma site_injective : Function.Injective (B.site hN) := fun _ _ h =>
  Fin.cast_injective _ (B.atoms_nodup.get_inj_iff.mp h)

/-- The atom numbering as an equivalence between Hubbard sites and atoms. -/
noncomputable def atomEquiv : Fin (N + 1) ≃ B.Atom :=
  Equiv.ofBijective (fun i => ⟨B.site hN i, B.site_mem hN i⟩)
    ⟨fun i j h => B.site_injective hN (congrArg Subtype.val h), fun v => by
      obtain ⟨n, hn⟩ := List.mem_iff_get.mp v.2
      exact ⟨Fin.cast hN n, Subtype.ext (by simpa [site] using hn)⟩⟩

@[simp] lemma atomEquiv_apply (i : Fin (N + 1)) : (B.atomEquiv hN i).1 = B.site hN i := rfl

@[simp] lemma site_atomEquiv_symm (v : B.Atom) : B.site hN ((B.atomEquiv hN).symm v) = v.1 := by
  rw [← atomEquiv_apply, Equiv.apply_symm_apply]

/-! ## The sublattice and the imbalance -/

/-- The sublattice `A` of Theorem 10.4: the sites whose atom is an `A` triangle (`side = false`). -/
def sublattice : Finset (Fin (N + 1)) := Finset.univ.filter fun i => (B.site hN i).side = false

lemma card_filter_site (b : Bool) :
    (Finset.univ.filter fun i : Fin (N + 1) => (B.site hN i).side = b).card = B.numColour b := by
  rw [← B.card_filter_side b]
  exact Finset.card_equiv (B.atomEquiv hN) (by simp)

lemma bipartitionComplement_sublattice :
    bipartitionComplement (B.sublattice hN) =
      Finset.univ.filter fun i : Fin (N + 1) => (B.site hN i).side = true := by
  ext i; simp [bipartitionComplement, sublattice]

/-- Lattice-system's `||A| − |B||` is LeanChem's colour imbalance `|N_A − N_B|`. -/
theorem sublatticeImbalance_sublattice :
    sublatticeImbalance (B.sublattice hN) = B.imbalance := by
  rw [sublatticeImbalance, bipartitionComplement_sublattice, sublattice, card_filter_site,
    card_filter_site, imbalance]

/-! ## Hopping matrices supported on the bonds -/

/-- A real symmetric hopping matrix whose nonzero entries are exactly the C–C bonds of `B`
(bond-dependent amplitudes allowed, e.g. bond-length alternation).

The diagonal is zero: `bondB v v = false`, so `support` forces `T i i = 0`. There are no
on-site energies. The Hubbard `U` is the interaction, not a diagonal one-body term. -/
structure IsBondHopping (T : Matrix (Fin (N + 1)) (Fin (N + 1)) ℝ) : Prop where
  symm : ∀ i j, T i j = T j i
  support : ∀ i j, T i j ≠ 0 ↔ B.bondB (B.site hN i) (B.site hN j) = true

/-- Uniform nearest-neighbour hopping `-t` on every bond (the Hückel / tight-binding matrix). -/
noncomputable def huckel (t : ℝ) : Matrix (Fin (N + 1)) (Fin (N + 1)) ℝ :=
  Matrix.of fun i j => if B.bondB (B.site hN i) (B.site hN j) = true then -t else 0

theorem isBondHopping_huckel {t : ℝ} (ht : t ≠ 0) : B.IsBondHopping hN (B.huckel hN t) where
  symm i j := by simp only [huckel, Matrix.of_apply, B.bondB_comm (B.site hN i)]
  support i j := by by_cases h : B.bondB (B.site hN i) (B.site hN j) = true <;> simp [huckel, h, ht]

variable {B hN}

lemma IsBondHopping.respectsBipartition {T : Matrix (Fin (N + 1)) (Fin (N + 1)) ℝ}
    (hT : B.IsBondHopping hN T) : HoppingRespectsBipartition (B.sublattice hN) T := by
  intro x y hxy
  have hs := HexVertex.side_ne_of_adjB (B.adjB_of_bondB ((hT.support x y).mp hxy))
  simp only [sublattice, Finset.mem_filter, Finset.mem_univ, true_and]
  cases h1 : (B.site hN x).side <;> cases h2 : (B.site hN y).side <;> simp_all

lemma IsBondHopping.preconnected {T : Matrix (Fin (N + 1)) (Fin (N + 1)) ℝ}
    (hT : B.IsBondHopping hN T) (hconn : B.graph.Connected) :
    (hoppingSupportGraph T).Preconnected := by
  let f : B.graph →g hoppingSupportGraph T :=
    { toFun := (B.atomEquiv hN).symm
      map_rel' := fun {u v} huv => by
        rw [hoppingSupportGraph, SimpleGraph.fromRel_adj]
        refine ⟨fun h => huv.ne ((B.atomEquiv hN).symm.injective h), Or.inl ?_⟩
        rw [hT.support, site_atomEquiv_symm, site_atomEquiv_symm]; exact huv }
  intro x y
  simpa [f] using (hconn.preconnected (B.atomEquiv hN x) (B.atomEquiv hN y)).map f

/-! ## Lieb's theorem for benzenoids -/

/-- **Lieb's theorem for benzenoids**, applied to the half-filled Hubbard model, not to a
laboratory molecule. Theorem 10.4 is imported from `phasetr/lattice-system` at `01bcb49`;
this declaration only discharges its hypotheses. For a connected benzenoid `B` with `N + 1`
carbon atoms, any real symmetric hopping supported on its C–C bonds (zero diagonal: no on-site
energies), and any repulsive Hubbard interaction (uniform `U > 0`, or site-dependent `U_x > 0`
in symmetric form), the half-filled (`N + 1` electrons) ground space is nonzero, has the lowest
energy, consists of states of total spin `S₀ = |N_A − N_B| / 2` (`Ŝ² = S₀(S₀ + 1)`), and has
dimension `2S₀ + 1 = |N_A − N_B| + 1`. -/
theorem lieb_groundState (hconn : B.graph.Connected) {T : Matrix (Fin (N + 1)) (Fin (N + 1)) ℝ}
    (hT : B.IsBondHopping hN T) {H : ManyBodyOp (Fin (2 * N + 2))}
    (hH : IsLiebRepulsiveHamiltonian T H) :
    ∃ E₀ : ℂ,
      hubbardGroundSubmoduleAtElectronNumber H E₀ (N + 1) ≠ ⊥ ∧
      (∀ E : ℂ, hubbardGroundSubmoduleAtElectronNumber H E (N + 1) ≠ ⊥ → E₀.re ≤ E.re) ∧
      (∀ v ∈ hubbardGroundSubmoduleAtElectronNumber H E₀ (N + 1),
        (fermionTotalSpinSquared N).mulVec v =
          (((B.imbalance : ℂ) / 2) * ((B.imbalance : ℂ) / 2 + 1)) • v) ∧
      Module.finrank ℂ (hubbardGroundSubmoduleAtElectronNumber H E₀ (N + 1)) =
        B.imbalance + 1 := by
  have h := theorem_10_4_lieb_repulsive_half_filling (B.sublattice hN) T H
    ⟨hT.symm, hT.respectsBipartition, hT.preconnected hconn, hH⟩
  simpa only [liebRepulsiveSpinCasimir, liebRepulsiveGroundMultiplicity,
    sublatticeImbalance_sublattice] using h

/-- The uniform-`U` special case. -/
theorem lieb_groundState_uniform (hconn : B.graph.Connected)
    {T : Matrix (Fin (N + 1)) (Fin (N + 1)) ℝ} (hT : B.IsBondHopping hN T) {U : ℝ} (hU : 0 < U) :
    ∃ E₀ : ℂ,
      hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian N T U) E₀ (N + 1) ≠ ⊥ ∧
      (∀ E : ℂ, hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian N T U) E
        (N + 1) ≠ ⊥ → E₀.re ≤ E.re) ∧
      (∀ v ∈ hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian N T U) E₀ (N + 1),
        (fermionTotalSpinSquared N).mulVec v =
          (((B.imbalance : ℂ) / 2) * ((B.imbalance : ℂ) / 2 + 1)) • v) ∧
      Module.finrank ℂ (hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian N T U)
        E₀ (N + 1)) = B.imbalance + 1 :=
  lieb_groundState hconn hT (Or.inl ⟨U, hU, rfl⟩)

/-! ## Molecules -/

lemma triangulene_length : triangulene.atoms.length = 21 + 1 := by decide
lemma phenalenyl_length : phenalenyl.atoms.length = 12 + 1 := by decide
lemma benzene_length : benzene.atoms.length = 5 + 1 := by decide
lemma clarGoblet_length : clarGoblet.atoms.length = 37 + 1 := by decide +kernel

/-- **The half-filled Hubbard model on triangulene has a triplet ground space.** This is not a
claim about the laboratory molecule. For 22 π-electrons on 22 carbons, with any repulsion
`U > 0` and any real symmetric hopping on the C–C bonds (no on-site energies), the ground space
consists of `S = 1` states (`Ŝ² = S(S+1) = 2`) and is threefold degenerate (`S_z = -1, 0, 1`). -/
theorem triangulene_triplet {T : Matrix (Fin 22) (Fin 22) ℝ}
    (hT : triangulene.IsBondHopping triangulene_length T) {U : ℝ} (hU : 0 < U) :
    ∃ E₀ : ℂ,
      hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian 21 T U) E₀ 22 ≠ ⊥ ∧
      (∀ E : ℂ, hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian 21 T U) E 22
        ≠ ⊥ → E₀.re ≤ E.re) ∧
      (∀ v ∈ hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian 21 T U) E₀ 22,
        (fermionTotalSpinSquared 21).mulVec v = (2 : ℂ) • v) ∧
      Module.finrank ℂ
        (hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian 21 T U) E₀ 22) = 3 := by
  have himb : triangulene.imbalance = 2 := by decide
  obtain ⟨E₀, h1, h2, h3, h4⟩ := lieb_groundState_uniform triangulene_connected hT hU
  refine ⟨E₀, h1, h2, fun v hv => ?_, by rw [h4, himb]⟩
  rw [h3 v hv, himb]; norm_num

/-- The same for the uniform Hückel hopping `-t` (`t ≠ 0`) on every bond. -/
theorem triangulene_triplet_huckel {t U : ℝ} (ht : t ≠ 0) (hU : 0 < U) :
    ∃ E₀ : ℂ,
      (∀ v ∈ hubbardGroundSubmoduleAtElectronNumber
          (repulsiveHubbardHamiltonian 21 (triangulene.huckel triangulene_length t) U) E₀ 22,
        (fermionTotalSpinSquared 21).mulVec v = (2 : ℂ) • v) ∧
      Module.finrank ℂ (hubbardGroundSubmoduleAtElectronNumber
          (repulsiveHubbardHamiltonian 21 (triangulene.huckel triangulene_length t) U) E₀ 22) = 3 :=
  let ⟨E₀, _, _, h3, h4⟩ := triangulene_triplet (triangulene.isBondHopping_huckel _ ht) hU
  ⟨E₀, h3, h4⟩

/-- **The half-filled Hubbard model on phenalenyl is a doublet**: `S = 1/2` (`Ŝ² = 3/4`),
twofold degenerate. Not a claim about the laboratory molecule. -/
theorem phenalenyl_doublet {T : Matrix (Fin 13) (Fin 13) ℝ}
    (hT : phenalenyl.IsBondHopping phenalenyl_length T) {U : ℝ} (hU : 0 < U) :
    ∃ E₀ : ℂ,
      (∀ v ∈ hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian 12 T U) E₀ 13,
        (fermionTotalSpinSquared 12).mulVec v = (3 / 4 : ℂ) • v) ∧
      Module.finrank ℂ
        (hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian 12 T U) E₀ 13) = 2 := by
  have himb : phenalenyl.imbalance = 1 := by decide
  obtain ⟨E₀, -, -, h3, h4⟩ := lieb_groundState_uniform phenalenyl_connected hT hU
  refine ⟨E₀, fun v hv => ?_, by rw [h4, himb]⟩
  rw [h3 v hv, himb]; norm_num

/-- **The half-filled Hubbard model on Clar's goblet has a unique singlet ground state**
(`S = 0`), although the graph has no Kekulé structure: in the model the two unpaired
electrons couple antiferromagnetically. Not a claim about the laboratory molecule. -/
theorem clarGoblet_singlet {T : Matrix (Fin 38) (Fin 38) ℝ}
    (hT : clarGoblet.IsBondHopping clarGoblet_length T) {U : ℝ} (hU : 0 < U) :
    ∃ E₀ : ℂ,
      (∀ v ∈ hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian 37 T U) E₀ 38,
        (fermionTotalSpinSquared 37).mulVec v = 0) ∧
      Module.finrank ℂ
        (hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian 37 T U) E₀ 38) = 1 := by
  have himb : clarGoblet.imbalance = 0 := by decide +kernel
  obtain ⟨E₀, -, -, h3, h4⟩ := lieb_groundState_uniform clarGoblet_connected hT hU
  refine ⟨E₀, fun v hv => ?_, by rw [h4, himb]⟩
  rw [h3 v hv, himb]; simp

/-- **The half-filled Hubbard model on benzene has a unique singlet ground state.**
Not a claim about the laboratory molecule. -/
theorem benzene_singlet {T : Matrix (Fin 6) (Fin 6) ℝ}
    (hT : benzene.IsBondHopping benzene_length T) {U : ℝ} (hU : 0 < U) :
    ∃ E₀ : ℂ,
      (∀ v ∈ hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian 5 T U) E₀ 6,
        (fermionTotalSpinSquared 5).mulVec v = 0) ∧
      Module.finrank ℂ
        (hubbardGroundSubmoduleAtElectronNumber (repulsiveHubbardHamiltonian 5 T U) E₀ 6) = 1 := by
  have himb : benzene.imbalance = 0 := by decide
  obtain ⟨E₀, -, -, h3, h4⟩ := lieb_groundState_uniform benzene_connected hT hU
  refine ⟨E₀, fun v hv => ?_, by rw [h4, himb]⟩
  rw [h3 v hv, himb]; simp

end LeanChem.Benzenoid

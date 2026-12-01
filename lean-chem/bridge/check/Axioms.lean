import LeanChemLieb
open LeanChem.Benzenoid

/-!
Human-readable `#print axioms` for the bridge. The check that fails the build is
`scripts/AxiomAudit.lean` (run from `bridge/` against `LeanChemLieb`).
-/
#print axioms LatticeSystem.Fermion.theorem_10_4_lieb_repulsive_half_filling
#print axioms lieb_groundState
#print axioms triangulene_triplet
#print axioms triangulene_triplet_huckel
#print axioms phenalenyl_doublet
#print axioms clarGoblet_singlet
#print axioms benzene_singlet

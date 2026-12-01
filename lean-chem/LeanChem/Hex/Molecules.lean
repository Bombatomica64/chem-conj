import LeanChem.Hex.Basic

/-!
# Named benzenoids

Cells are axial coordinates of hexagons (see `LeanChem.Hex.Basic`). This file needs only the
benzenoid model, not the matching theory, so it also builds in the Lieb bridge (mathlib v4.29).
-/

namespace LeanChem.Benzenoid

/-- Benzene, C₆H₆. -/
def benzene : Benzenoid := ⟨[(0,0)]⟩
/-- Naphthalene, C₁₀H₈. -/
def naphthalene : Benzenoid := ⟨[(0,0),(1,0)]⟩
/-- Anthracene, C₁₄H₁₀ (linear). -/
def anthracene : Benzenoid := ⟨[(0,0),(1,0),(2,0)]⟩
/-- Phenanthrene, C₁₄H₁₀ (angular). -/
def phenanthrene : Benzenoid := ⟨[(0,0),(1,0),(1,1)]⟩
/-- Tetracene, C₁₈H₁₂. -/
def tetracene : Benzenoid := ⟨[(0,0),(1,0),(2,0),(3,0)]⟩
/-- Pyrene, C₁₆H₁₀. -/
def pyrene : Benzenoid := ⟨[(0,0),(1,0),(0,1),(1,1)]⟩
/-- Chrysene, C₁₈H₁₂. -/
def chrysene : Benzenoid := ⟨[(0,0),(1,0),(1,1),(2,1)]⟩
/-- Triphenylene, C₁₈H₁₂. -/
def triphenylene : Benzenoid := ⟨[(0,0),(1,0),(0,-1),(-1,1)]⟩
/-- Perylene, C₂₀H₁₂. -/
def perylene : Benzenoid := ⟨[(0,0),(1,0),(0,1),(0,2),(-1,2)]⟩
/-- Coronene, C₂₄H₁₂. -/
def coronene : Benzenoid := ⟨[(0,0),(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)]⟩
/-- Phenalenyl, C₁₃H₉ (a radical). -/
def phenalenyl : Benzenoid := ⟨[(0,0),(1,0),(0,1)]⟩
/-- Triangulene ([3]triangulene, Clar's hydrocarbon), C₂₂H₁₂ (a diradical). -/
def triangulene : Benzenoid := ⟨[(0,0),(1,0),(2,0),(0,1),(1,1),(0,2)]⟩
/-- Clar's goblet, C₃₈H₁₈: colour-balanced (`N_A = N_B = 19`) but still non-Kekuléan
("concealed non-Kekuléan"). -/
def clarGoblet : Benzenoid :=
  ⟨[(0,2),(0,3),(0,4),(1,2),(1,3),(2,2),(3,1),(3,2),(4,0),(4,1),(4,2)]⟩

/-! ## Connectivity (kernel-checked BFS certificates) -/

theorem benzene_connected : benzene.graph.Connected := benzene.connected_of_cert (by decide +kernel) (by decide +kernel)
theorem phenalenyl_connected : phenalenyl.graph.Connected :=
  phenalenyl.connected_of_cert (by decide +kernel) (by decide +kernel)
theorem triangulene_connected : triangulene.graph.Connected :=
  triangulene.connected_of_cert (by decide +kernel) (by decide +kernel)
theorem clarGoblet_connected : clarGoblet.graph.Connected :=
  clarGoblet.connected_of_cert (by decide +kernel) (by decide +kernel)

end LeanChem.Benzenoid

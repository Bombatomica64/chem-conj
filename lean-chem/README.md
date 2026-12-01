# LeanChem: benzenoids, Kekulé structures and chemical-graph certificates in Lean 4

A Lean 4 / mathlib formalization of mathematical chemistry on hexagonal systems, plus a
bridge that applies an imported proof of **Lieb's theorem** to the half-filled Hubbard model
on benzenoids (on triangulene that model has a triplet ground space). The spin theorems are
about that model, not about a laboratory molecule.

A search of mathlib, Physlib, the Isabelle AFP and Coq Mathematical Components on 2026-12-01
did not find a formalization of benzenoids, Kekulé structures or the Mostar index. That is a
record of what turned up, not a proof that no other formalization exists.

Everything listed under **Kernel-checked** is proved without `sorry`, `admit`, `native_decide`
or extra axioms (`#print axioms` gives only `propext`, `Classical.choice`, `Quot.sound`).
Computations use `decide` / `decide +kernel`, so the Lean kernel checks them.
`scripts/AxiomAudit.lean` checks the whole library, and CI runs it.

The repository holds two Lake packages:

| Package | Directory | Lean / mathlib | Contents |
|---|---|---|---|
| `LeanChem` | `.` | `v4.36.0` | benzenoids, Kekulé structures, acenes, Mostar index |
| `LeanChemLieb` | `bridge/` | `v4.29.0` | Lieb's theorem for benzenoids, via [`phasetr/lattice-system`](https://github.com/phasetr/lattice-system) |

The bridge is separate because lattice-system pins mathlib `v4.29.0`. `LeanChem.Hex.Basic` and
`LeanChem.Hex.Molecules` compile on both versions, and the bridge rebuilds just those two files.

## Building

- `LeanChem`: `lake exe cache get && lake build`. A clean build of this library takes about 25 s
  and 7.5 GB RSS, mostly from importing Mathlib. mathlib comes from the prebuilt cache.
- `LeanChemLieb`: `cd bridge && lake exe cache get && lake build`. This compiles the 671
  lattice-system modules that Theorem 10.4 imports (no cache exists for them). That took about
  8 minutes on 8 cores here (`systemd-run -p CPUQuota=800% -p MemoryMax=24G`), then a few
  seconds for the bridge itself. `bridge/check/Axioms.lean` prints the axioms of every bridge theorem.
- Axiom audit, after the build: `lake env lean --run scripts/AxiomAudit.lean LeanChem` and,
  from `bridge/`, `lake env lean --run ../scripts/AxiomAudit.lean LeanChemLieb`. The script
  fails if any declaration in the `LeanChem` or `LeanChemLieb` modules uses an axiom outside
  `{propext, Classical.choice, Quot.sound}`, which also rejects `sorry` (`sorryAx`).
- Kernel replay: `lake env leanchecker <Module>`, one module per process. Passing several
  modules to one process, or the import-only root `LeanChem`, crashes `leanchecker` here
  (exit 139). The modules are listed in `.github/workflows/lean-chem.yml`. `leanchecker`
  is the lean4checker binary shipped with Lean since v4.28.0. Both toolchains have it.
  The archived `leanprover/lean4checker` repository tracks `v4.29.0-rc8` and matches
  neither toolchain, so CI uses the bundled binary.
- GitHub Actions (`.github/workflows/lean-chem.yml`) builds both packages with the Mathlib
  cache, runs `leanchecker`, and runs the axiom audit.
- About 1,700 lines of Lean in 13 files.

## Definitions

| Object | Lean | File |
|---|---|---|
| Carbon atom of graphene: triangle `A(q,r)` / `B(q,r)` of the lattice of hexagon centres | `HexVertex` | LeanChem/Hex/Basic.lean:33 |
| Graphene (honeycomb) as a `SimpleGraph` | `honeycomb` | LeanChem/Hex/Basic.lean:75 |
| Benzenoid / polyhex from a list of hexagons in axial coordinates (same convention as `benzenoids.py`) | `Benzenoid`, `.atoms`, `.bondB`, `.graph` | LeanChem/Hex/Basic.lean:95, :103, :111, :158 |
| Bipartition (starred / unstarred atoms) and imbalance `\|N_A − N_B\|` | `Benzenoid.coloring`, `.numColour`, `.imbalance` | LeanChem/Hex/Basic.lean:174, :179, :182 |
| Kekulé structure = perfect matching (mathlib's `Subgraph.IsPerfectMatching`) | `Benzenoid.KekuleStructure`, `Benzenoid.kekuleCount := Nat.card …` | LeanChem/Hex/Lattice.lean:21, :24 |
| Partner-function view of perfect matchings | `PairingOn G S` | LeanChem/Matching/Pairing.lean |
| Kernel-evaluable Kekulé counter | `kcount` | LeanChem/Matching/Count.lean:25 |
| Kekulé structure from a list of double bonds | `kekuleOf`, `Benzenoid.kekuleOfBonds` | LeanChem/Matching/Certificate.lean:45, LeanChem/Hex/Examples.lean:86 |
| Mostar index `Mo(G) = Σ_{uv∈E} \|n_u − n_v\|`, with mathlib's `SimpleGraph.dist` | `SimpleGraph.closerCount`, `.mostarIndex` | LeanChem/Mostar.lean:110, :118 |
| Linear acene with `n` rings | `Benzenoid.acene` | LeanChem/Hex/Acene.lean:83 |
| Named molecules (benzene … coronene, phenalenyl, triangulene, Clar's goblet) | `Benzenoid.benzene`, … | LeanChem/Hex/Molecules.lean:13–38 |
| Atom numbering `Fin (N+1) ≃ B.Atom`, sublattice `A` | `site`, `atomEquiv`, `sublattice` | bridge/LeanChemLieb/Bridge.lean:52, :60, :74 |
| Hopping on the C–C bonds only, zero diagonal (no on-site energies); uniform Hückel hopping `-t` | `IsBondHopping`, `huckel` | bridge/LeanChemLieb/Bridge.lean:99, :104 |

## Kernel-checked theorems

### General results (any graph or any benzenoid)

| Theorem | Plain words | Location |
|---|---|---|
| `perfectMatchingEquivPairing` | Perfect matchings of `G` correspond exactly to involutions `p` with `v ~ p v` | LeanChem/Matching/Pairing.lean:74 |
| `pairingOnInsertEquiv`, `card_pairingOn_insert` | Expansion along a vertex: `K(G[v ∪ T]) = Σ_{w ∈ T, v~w} K(G[T \ w])` | LeanChem/Matching/Pairing.lean:160, :206 |
| `card_perfectMatching_eq_kcount` | **The counter is correct**: `kcount` returns the number of perfect matchings | LeanChem/Matching/Count.lean:63 |
| `Subgraph.IsMatching.card_matched_color_eq` | In any matching of a 2-coloured graph, matched vertices of the two colours are equinumerous | LeanChem/Matching/Bipartite.lean:52 |
| `Subgraph.IsMatching.imbalance_le_unmatched` | For every matching, `\|N_A − N_B\| ≤ #unmatched vertices`: at least `\|N_A − N_B\|` π-electrons are unpaired | LeanChem/Matching/Bipartite.lean:81 |
| `isMatchingFree_of_card_color_ne` | A bipartite graph with colour classes of different sizes has no perfect matching | LeanChem/Matching/Bipartite.lean:103 |
| `Subgraph.decidableIsPerfectMatching` | `M.IsPerfectMatching` is decidable when `M.Adj` is, so `decide` checks Kekulé certificates | LeanChem/Matching/Certificate.lean:31 |
| `honeycomb_isBipartite` | Graphene is bipartite | LeanChem/Hex/Basic.lean:90 |
| `Benzenoid.connected_of_depth`, `connected_of_cert` | A depth table in which every atom but the root has a bonded atom of smaller depth proves the molecule connected. A BFS supplies the table, and `decide` checks it | LeanChem/Hex/Basic.lean:225, :242 |
| `Benzenoid.kekuleCount_eq_kcount` | `K(B)` equals the kernel-evaluable count, for every benzenoid `B` | LeanChem/Hex/Lattice.lean:28 |
| `Benzenoid.imbalance_le_unmatched`, `isMatchingFree_of_numColour_ne` | Colour-imbalanced benzenoids are non-Kekuléan and have at least `\|N_A − N_B\|` unpaired electrons | LeanChem/Hex/Lattice.lean:35, :45 |
| `card_pairingOn_acene` | Acene ladder `R(2n+1, 2n+1)` has `n + 1` perfect matchings | LeanChem/Hex/Ladder.lean:80 |
| `Benzenoid.acene_kekuleCount` | **Linear acenes have exactly `n + 1` Kekulé structures, for every `n`** | LeanChem/Hex/Acene.lean:153 |
| `SimpleGraph.dist_eq_of_certificate` | Any table `D` with `D u u = 0`, 1-Lipschitz along edges, and a BFS parent for each `w ≠ u` equals `SimpleGraph.dist` | LeanChem/Mostar.lean:51 |
| `SimpleGraph.connected_of_certificate` | Such a certificate also proves connectedness | LeanChem/Mostar.lean:85 |
| `SimpleGraph.sum_edgeFinset_eq_sum_lt` | A sum over edges equals a sum over ordered pairs `u < v` | LeanChem/Mostar.lean:121 |

### Concrete molecules (LeanChem/Hex/Examples.lean, LeanChem/Hex/Molecules.lean)

| Molecule | Statement | Line |
|---|---|---|
| benzene, naphthalene, anthracene, phenanthrene | `K = 2, 3, 4, 5` | Examples 53–60 |
| tetracene, pyrene, chrysene, triphenylene, perylene, coronene | `K = 5, 6, 8, 9, 9, 20` | Examples 61–72 |
| triangulene (C₂₂H₁₂) | `N_A = 12, N_B = 10`, imbalance 2, no Kekulé structure; every matching leaves at least 2 carbons unpaired | Examples 25, 36, 39, 43, 80 |
| phenalenyl (C₁₃H₉) | imbalance 1, no Kekulé structure | Examples 23, 33, 48 |
| Clar's goblet (C₃₈H₁₈) | `N_A = N_B = 19`, yet `K = 0`: the imbalance test is sufficient but not necessary | Examples 27, 76 |
| benzene, coronene | an explicit Kekulé structure (list of double bonds) is a perfect matching, checked by `decide` | Examples 95, 105, 109 |
| benzene, phenalenyl, triangulene, Clar's goblet | the molecular graph is connected (BFS certificate) | Molecules 43–49 |

Each count takes about 0.1–2 s of kernel time.

### Mostar index 5 (LeanChem/Mostar.lean)

The graph `G₅` has 11 vertices, 19 edges, maximum degree 4 and graph6 `JCOfBaKFAT?`. It is the smallest chemical example recorded here. It is not the first answer to the problem: Kerem Özdemir, *A chemical graph with Mostar index 5*, 27 October 2026, [Zenodo 10.5281/zenodo.23685991](https://doi.org/10.5281/zenodo.23685991), gave two chemical graphs on 13 vertices (graph6 `L?Oc]?PMAHAKk@` and `LEHA?oBi@Gdc_a`).

| Theorem | Line |
|---|---|
| `mo5_dist`: the BFS table is mathlib's `SimpleGraph.dist` | 191 |
| `mo5_connected` | 195 |
| `mo5_degree_le`, `mo5_maxDegree`: max degree 4, so a chemical graph | 199, 204 |
| `mo5_card_edges`: 19 edges | 211 |
| **`mo5_mostarIndex`: `Mo(G₅) = 5`** | 220 |

Together with the paper's constructions for every other value, this is a negative answer to Problem 9 of Alizadeh et al., J. Math. Chem. 62 (2024) 1079–1093 (arXiv:2312.13083): 5 *is* the Mostar index of a chemical graph. Özdemir's record is the earlier published answer; the kernel check here is of the 11-vertex graph.

The paper's exhaustive search returned ten graphs on 11 vertices with Mostar index 5 and did not list them (arXiv p. 7). It remarks that those examples have maximum degree 5 (p. 10, and p. 15: "any graph realizing 5 by its Mostar index has the maximum degree 5"). This repository's search finds ten graphs on 11 vertices with Mostar index 5, matching that count. Nine have maximum degree 5 and `G₅` has maximum degree 4. Because the paper does not list its graphs, the contradiction with that remark is an inference from the matching count, not a comparison of two published lists.

### Lieb's theorem for benzenoids (bridge/LeanChemLieb/Bridge.lean)

Lieb's theorem is **not proved here**. These rest on `theorem_10_4_lieb_repulsive_half_filling`
(Tasaki, *Physics and Mathematics of Quantum Many-Body Systems*, Thm 10.4), imported from
[`phasetr/lattice-system`](https://github.com/phasetr/lattice-system) at commit `01bcb49` and
compiled in the bridge. Its `#print axioms` shows only `propext`, `Classical.choice` and
`Quot.sound`.

At that commit the transitive imports are 671 `LatticeSystem` modules, including
`MielkeTheorems.lean` and `NagaokaConnectivityClassification.lean` (via `TJModel`). Those
modules declare the axioms `mielke_theorem_11_13` and `nagaoka_theorem_11_8`. No declaration
in the closure applies either axiom: apart from the declarations themselves, the names occur
only in comments. The bridge theorems do not depend on them. The axiom audit checks the
compiled constants.

The model is the half-filled Hubbard model on the carbon atoms, not the laboratory molecule.
It has one π-orbital per carbon and `N + 1` electrons on `N + 1` sites. The hopping `T` is any
real symmetric matrix that is nonzero exactly on the C–C bonds. `IsBondHopping` forces a zero
diagonal (`T i i = 0`): there are no on-site energies. The repulsion is `U > 0` (or
site-dependent `U_x > 0`).

| Theorem | Plain words | Line |
|---|---|---|
| `sublatticeImbalance_sublattice` | lattice-system's `\|\|A\| − \|B\|\|` is LeanChem's `\|N_A − N_B\|` | 87 |
| `IsBondHopping.respectsBipartition`, `.preconnected` | Bond hopping only connects the two colour classes, and its support graph is connected when the skeleton is | 113, 120 |
| **`lieb_groundState`** | **For every connected benzenoid**, the half-filled ground space is nonzero, has the lowest energy, consists of total-spin `S = \|N_A − N_B\|/2` states (`Ŝ² = S(S+1)`), and has dimension `2S + 1` | 142 |
| `lieb_groundState_uniform` | The same for uniform `U` | 159 |
| **`triangulene_triplet`**, `triangulene_triplet_huckel` | **The half-filled model on triangulene has a triplet ground space**: `Ŝ² = 2` (`S = 1`), threefold degenerate | 183, 199 |
| `phenalenyl_doublet` | The half-filled model on phenalenyl: `S = 1/2` (`Ŝ² = 3/4`), twofold degenerate | 211 |
| `clarGoblet_singlet` | The half-filled model on Clar's goblet has a unique `S = 0` ground state, although the graph has no Kekulé structure | 226 |
| `benzene_singlet` | The half-filled model on benzene has a unique `S = 0` ground state | 240 |

## Documentation only

- `LeanChem/Lieb.lean` holds no theorem. It contains the statement of Lieb's theorem, where it
  stands in Lean, and a description of the bridge above.

## Validation

- `validation/CrossCheck.lean` compares atom count, `|N_A − N_B|` and Kekulé count against an
  independent Python screen. It is not part of `lake build`. From `lean-chem/`:
  `lake env lean --run validation/CrossCheck.lean [screen.tsv] [hmax]`. The default path is
  `../nanographene/screen.tsv` and the default `hmax` is 9. Against that screen, all
  **8,386 benzenoids with h ≤ 9 agree** (`ok=8386 bad=0`). This tests that the Lean model and its
  definitions match the chemistry.
- Negative controls: the kernel *rejects* `K(naphthalene) = 4`, `K(coronene) = 19` and `Mo(G₅) = 6`.

## Design notes

- **Proof by reflection.** `kcount` uses structural recursion with fuel over `List`/`Bool`, and `HexVertex` adjacency is a `Bool` function. The kernel evaluates them directly. Soundness is a separate theorem, `card_perfectMatching_eq_kcount`, so `decide` never has to enumerate subgraphs.
- **Certificates.** Distances and connectivity come from an untrusted BFS table plus a decidable local check (`dist_eq_of_certificate`, `connected_of_depth`), never from evaluating `SimpleGraph.dist`.
- **Two mathlib versions.** `SimpleGraph.symm`/`loopless` are a plain `∀` in mathlib v4.29 and `Std.Symm`/`Std.Irrefl` in v4.36. `LeanChem/Hex/Basic.lean` proves them with `first | ⟨…⟩ | …`, so it compiles on both.
- **Pitfall found during the work:** `(List.range n).map fun i => ((i : ℤ), 0)` elaborates `i : ℤ` through a monadic list coercion. Annotate `i : ℕ`.

## Prior art (checked 2026-12-01)

- **mathlib**:
  - Present: matchings (`Subgraph.IsMatching`, `IsPerfectMatching`, `IsAlternating`, symmetric differences of perfect matchings), Hall (`Combinatorics/SimpleGraph/Hall.lean`), Tutte (`SimpleGraph.tutte`), bipartiteness (`IsBipartiteWith`), `SimpleGraph.dist`.
  - Absent: anything on benzenoids, Kekulé structures, topological indices or the Hubbard model.
- **Physlib**: crystal-symmetry and lattice-model placeholders only. "Hubbard" appears in one docstring.
- **Bobbin et al. 2024** (Digital Discovery): Langmuir/BET adsorption, kinematics and thermodynamics, with no graphs.
- **Isabelle AFP / Coq**: Hall's theorem, Edmonds' blossom algorithm and Menger/Kőnig in Mathematical Components. The same search found nothing on benzenoids or topological indices. That is not a proof of absence.
- **`phasetr/lattice-system`** (Lean 4, outside mathlib), commit `01bcb49`: CAR fermions via Jordan–Wigner, and a proof of Lieb's theorem (Tasaki Thm 10.4). The bridge imports that proof; it does not reprove it. The import closure declares `nagaoka_theorem_11_8` and `mielke_theorem_11_13` and does not use them. lattice-system has no molecules or benzenoids.
- **`karlesmarin/godsil-gutman-lean`**: matching polynomials and Heilmann–Lieb, with no benzenoids.

## Upstreaming

- **mathlib** (Combinatorics/SimpleGraph):
  - `perfectMatchingEquivPairing`;
  - `IsMatching.imbalance_le_unmatched`;
  - `isMatchingFree_of_card_color_ne`, which could restate the existing `IsBipartiteWith` API;
  - `decidableIsPerfectMatching`;
  - `dist_eq_of_certificate` / `connected_of_certificate`;
  - `sum_edgeFinset_eq_sum_lt`;
  - the `PairingOn` expansion recursion.
  These would need the `module` system header, mathlib naming review, `Fintype` vs `Finite` cleanup, and a reviewer for `Combinatorics.SimpleGraph`.
- **lattice-system**: the bridge could become an example there ("Lieb's theorem for benzenoids").
- **Physlib or a chemistry library**: the honeycomb, `Benzenoid`, `kcount`, the acene theorem and the Mostar index.
- Nothing has been submitted anywhere.

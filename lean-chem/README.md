# LeanChem: benzenoids, Kekulé structures and chemical-graph certificates in Lean 4

A first Lean 4 / mathlib formalization of mathematical chemistry on hexagonal systems, plus a
bridge that applies a Lean proof of **Lieb's theorem** to benzenoids (triangulene is a
ground-state triplet).

Everything listed under **Kernel-checked** is proved without `sorry`, `admit`, `native_decide`
or extra axioms (`#print axioms` gives only `propext`, `Classical.choice`, `Quot.sound`).
Computations use `decide` / `decide +kernel`, so the Lean kernel checks them.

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
| Mostar index `Mo(G) = Σ_{uv∈E} \|n_u − n_v\|`, with mathlib's `SimpleGraph.dist` | `SimpleGraph.closerCount`, `.mostarIndex` | LeanChem/Mostar.lean:98, :106 |
| Linear acene with `n` rings | `Benzenoid.acene` | LeanChem/Hex/Acene.lean:83 |
| Named molecules (benzene … coronene, phenalenyl, triangulene, Clar's goblet) | `Benzenoid.benzene`, … | LeanChem/Hex/Molecules.lean:13–38 |
| Atom numbering `Fin (N+1) ≃ B.Atom`, sublattice `A` | `site`, `atomEquiv`, `sublattice` | bridge/LeanChemLieb/Bridge.lean:43, :51, :65 |
| Hopping matrices supported on the C–C bonds; uniform Hückel hopping `-t` | `IsBondHopping`, `huckel` | bridge/LeanChemLieb/Bridge.lean:87, :92 |

## Kernel-checked theorems

### General results (any graph or any benzenoid)

| Theorem | Plain words | Location |
|---|---|---|
| `perfectMatchingEquivPairing` | Perfect matchings of `G` correspond exactly to involutions `p` with `v ~ p v` | LeanChem/Matching/Pairing.lean:74 |
| `pairingOnInsertEquiv`, `card_pairingOn_insert` | Expansion along a vertex: `K(G[v ∪ T]) = Σ_{w ∈ T, v~w} K(G[T \ w])` | LeanChem/Matching/Pairing.lean:160, :206 |
| `card_perfectMatching_eq_kcount` | **The counter is correct**: `kcount` returns the number of perfect matchings | LeanChem/Matching/Count.lean:63 |
| `Subgraph.IsMatching.card_matched_color_eq` | In any matching of a 2-coloured graph, matched vertices of the two colours are equinumerous | LeanChem/Matching/Bipartite.lean:50 |
| `Subgraph.IsMatching.imbalance_le_unmatched` | For every matching, `\|N_A − N_B\| ≤ #unmatched vertices`: at least `\|N_A − N_B\|` π-electrons are unpaired | LeanChem/Matching/Bipartite.lean:79 |
| `isMatchingFree_of_card_color_ne` | A bipartite graph with colour classes of different sizes has no perfect matching | LeanChem/Matching/Bipartite.lean:101 |
| `Subgraph.decidableIsPerfectMatching` | `M.IsPerfectMatching` is decidable when `M.Adj` is, so `decide` checks Kekulé certificates | LeanChem/Matching/Certificate.lean:31 |
| `honeycomb_isBipartite` | Graphene is bipartite | LeanChem/Hex/Basic.lean:90 |
| `Benzenoid.connected_of_depth`, `connected_of_cert` | A depth table in which every atom but the root has a bonded atom of smaller depth proves the molecule connected. A BFS supplies the table, and `decide` checks it | LeanChem/Hex/Basic.lean:225, :242 |
| `Benzenoid.kekuleCount_eq_kcount` | `K(B)` equals the kernel-evaluable count, for every benzenoid `B` | LeanChem/Hex/Lattice.lean:28 |
| `Benzenoid.imbalance_le_unmatched`, `isMatchingFree_of_numColour_ne` | Colour-imbalanced benzenoids are non-Kekuléan and have at least `\|N_A − N_B\|` unpaired electrons | LeanChem/Hex/Lattice.lean:35, :45 |
| `card_pairingOn_acene` | Acene ladder `R(2n+1, 2n+1)` has `n + 1` perfect matchings | LeanChem/Hex/Ladder.lean:80 |
| `Benzenoid.acene_kekuleCount` | **Linear acenes have exactly `n + 1` Kekulé structures, for every `n`** | LeanChem/Hex/Acene.lean:153 |
| `SimpleGraph.dist_eq_of_certificate` | Any table `D` with `D u u = 0`, 1-Lipschitz along edges, and a BFS parent for each `w ≠ u` equals `SimpleGraph.dist` | LeanChem/Mostar.lean:39 |
| `SimpleGraph.connected_of_certificate` | Such a certificate also proves connectedness | LeanChem/Mostar.lean:73 |
| `SimpleGraph.sum_edgeFinset_eq_sum_lt` | A sum over edges equals a sum over ordered pairs `u < v` | LeanChem/Mostar.lean:109 |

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

The graph `G₅` has 11 vertices, 19 edges and graph6 `JCOfBaKFAT?`.

| Theorem | Line |
|---|---|
| `mo5_dist`: the BFS table is mathlib's `SimpleGraph.dist` | 179 |
| `mo5_connected` | 183 |
| `mo5_degree_le`, `mo5_maxDegree`: max degree 4, so a chemical graph | 187, 192 |
| `mo5_card_edges`: 19 edges | 199 |
| **`mo5_mostarIndex`: `Mo(G₅) = 5`** | 206 |

This answers Problem 9 of Alizadeh et al., J. Math. Chem. 62 (2024) 1079–1093, in the negative: 5 *is* the Mostar index of a chemical graph. The graph was found in an earlier thread, and here the kernel checks the claim.

### Lieb's theorem for benzenoids (bridge/LeanChemLieb/Bridge.lean)

These rest on `theorem_10_4_lieb_repulsive_half_filling` (Tasaki, *Physics and Mathematics of
Quantum Many-Body Systems*, Thm 10.4) from lattice-system at commit `01bcb49`. Its `#print axioms`
shows only `propext`, `Classical.choice` and `Quot.sound`. lattice-system declares `axiom`s for
Nagaoka 11.8 and Mielke 11.13 in modules that Theorem 10.4 imports, but Theorem 10.4 does not
use them.

The model is the half-filled Hubbard model on the carbon atoms. It has one π-orbital per carbon
and `N + 1` electrons on `N + 1` sites. The hopping `T` is any real symmetric matrix that is
nonzero exactly on the C–C bonds, and the repulsion is `U > 0` (or site-dependent `U_x > 0`).

| Theorem | Plain words | Line |
|---|---|---|
| `sublatticeImbalance_sublattice` | lattice-system's `\|\|A\| − \|B\|\|` is LeanChem's `\|N_A − N_B\|` | 78 |
| `IsBondHopping.respectsBipartition`, `.preconnected` | Bond hopping only connects the two colour classes, and its support graph is connected when the molecule is | 101, 108 |
| **`lieb_groundState`** | **For every connected benzenoid**, the half-filled ground space is nonzero, has the lowest energy, consists of total-spin `S = \|N_A − N_B\|/2` states (`Ŝ² = S(S+1)`), and has dimension `2S + 1` | 127 |
| `lieb_groundState_uniform` | The same for uniform `U` | 144 |
| **`triangulene_triplet`**, `triangulene_triplet_huckel` | **Triangulene's ground state is a spin triplet**: `Ŝ² = 2` (`S = 1`), threefold degenerate | 168, 184 |
| `phenalenyl_doublet` | Phenalenyl: `S = 1/2` (`Ŝ² = 3/4`), twofold degenerate | 195 |
| `clarGoblet_singlet` | Clar's goblet has a unique `S = 0` ground state, although it has no Kekulé structure | 209 |
| `benzene_singlet` | Benzene has a unique `S = 0` ground state | 222 |

## Documentation only

- `LeanChem/Lieb.lean` holds no theorem. It contains the statement of Lieb's theorem, where it
  stands in Lean, and a description of the bridge above.

## Validation

- `validation/CrossCheck.lean` compares atom count, `|N_A − N_B|` and Kekulé count against an
  independent Python screen (`../nanographene/screen.tsv`, not part of this repository). All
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
- **Isabelle AFP / Coq**: Hall's theorem, Edmonds' blossom algorithm and Menger/Kőnig in Mathematical Components. Nothing on chemistry.
- **`phasetr/lattice-system`** (Lean 4, outside mathlib): CAR fermions via Jordan–Wigner, and a proof of Lieb's theorem (Tasaki Thm 10.4), used by the bridge. It has no molecules or benzenoids.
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

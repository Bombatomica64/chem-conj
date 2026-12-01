# onsurface-retro: rule-based on-surface retrosynthesis for nanographenes and GNRs

Given a target benzenoid (SMILES) or graphene nanoribbon (built on the honeycomb lattice), the planner
enumerates **every** precursor that can form it on Au(111) with three reactions and ranks the
precursors by a forward simulation of what each one would actually give.

Everything is exact graph search with no learned model. Only finalists get a PubChem lookup (by
InChIKey, cached) and an RDKit/MMFF steric check.

## One command

```bash
./run.sh            # validation table + candidate routes + page data (~10 min, single core)
./run.sh --offline  # same, PubChem answered from lit/pubchem_cache.json only
```

Outputs:
- `out/validation.md` and `out/validation.json`: the inverse table (literature precursor rank) and the forward table (observed product predicted?).
- `out/candidates.json`: routes for the sibling open-shell shortlist (`../nanographene/shortlist.json`, read-only).
- `out/page/`: the results page (`index.html` + `data.json`).

Plan any target:

```bash
PYTHONPATH=. ../.venv/bin/python -m onsurface_retro.cli "c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61"  # coronene
PYTHONPATH=. ../.venv/bin/python -m onsurface_retro.cli --agnr 7 --kmax 2
PYTHONPATH=. ../.venv/bin/python -m onsurface_retro.cli --forward "Brc1ccc(Br)c(-c2ccccc2)c1-c1ccccc1" --gnr
```

## Rules (forward and inverse)

| reaction | forward rule on the graph | inverse |
|---|---|---|
| cyclodehydrogenation | new bond between two aryl C–H closing a 6-ring; a 5-ring is allowed but flagged (pentagon) | delete a ring bond whose ring is re-formed |
| Ullmann coupling | C–X + C–X → C–C; mono-X → dimer, di-X → linear polymer | cut a bridge (finite) or one link per supercell (ribbon) |
| methyl ring closure | CH₃ on an aryl closes a 6-ring onto an aryl C–H; the CH₃ carbon becomes an sp² CH | an edge CH in exactly one hexagon becomes a CH₃ |

**Inverse formalism** (`inverse.py`). A precursor keeps a set of target rings intact, and every atom
must stay on an intact ring, except carbons that become methyl groups. Each bond on no intact ring is
labelled kept, C (cyclodehydrogenation), M (methyl) or U (Ullmann). Constraints:
- every broken ring contains a C or M bond;
- the C and M bonds can be formed in an order where each one completes a target ring (checked greedily, which is exact);
- every fused fragment of the precursor has a Kekulé structure (closed shell);
- the precursor is connected;
- for ribbons, one Ullmann link per monomer joins finite monomers into a chain that winds once around the period.

Monomers related by a glide, rotation or inversion are found through supercells that hold several
identical monomers, and through glide quotients (mirror plus shift). o-Terphenyl in 9-AGNR and the
U-shaped 6-ZGNR monomer need these.

Search:
- backtracking over broken-ring sets with coverage pruning, enumerated only up to the target's
  symmetry (nauty automorphisms acting on rings);
- include/exclude enumeration of bond labels with connectivity pruning;
- bitmask ring-completion checks.

Routes stream into a deduplicating store keyed by nauty certificates of the monomers. Cheap terms
come from nauty orbits, and Mol objects are rebuilt only for finalists. [5]-Rhombene (C70, 25 rings):
909k labelings, 806k unique routes, 10 min and 1.4 GB on one core.

Limits: no cap on methyl count (the [5]-rhombene precursor has 8), at most 12 broken rings per cell,
2M routes, and 30 min of inverse search per target; hitting a limit is reported as truncation. Targets
over 50 atoms keep only Ullmann cuts that give two identical halves (homo-dimers). A hetero cut scores
at most ln 0.5 on Ullmann selectivity, and the number skipped is reported.

**Forward simulation** (`forward.py`). Closures are found by DFS over lifted (atom, cell) paths. A
closure counts only if the new ring is face-compatible: it has no chord and shares at most one bond
with any existing ring. When the closure path runs entirely through fused rings, an ideal-polygon
embedding must also place the two carbons within 2.6 Å; this rejects graph paths around a rigid planar
system. A [5]helicene fjord passes at 1.40 Å and a [4]helicene cove at 2.42 Å. Terminal products are
all maximal compatible closure sets (Bron–Kerbosch), re-expanded when new closures appear. Products
are identified with nauty canonical certificates. Ribbons use a belt lift, so the comparison is
end-free and exact.

Products are ranked by Hückel π energy (Bloch sums for ribbons) minus 0.3 |β| per pentagon. A softmax
at τ = 0.1 |β| over pathway-weighted products gives the selectivity.

**Score** (`planner.py`):

`S = ln(fwd selectivity) + ln(Ullmann selectivity) + 0.25 ln(monomer symmetry) − 0.7·[MW < 250] + PubChem term (0.3 if the halogenated monomer is in PubChem, 0.1 if only its parent hydrocarbon is)`

Branch and bound: the cheap terms bound the score from above. Forward simulation runs in bound order
until the top 25 are exact, then PubChem runs for the top 10. Ranks below the top 25 are pessimistic
(upper bounds of unsimulated routes are used), and ties are reported as ranges.

## Files

- `onsurface_retro/graph.py`: periodic-capable skeleton graph, SMILES and honeycomb builders (AGNR, ZGNR, chiral bands), rings, nauty keys, Hückel.
- `onsurface_retro/inverse.py`: the exact inverse enumeration.
- `onsurface_retro/forward.py`: closures, geometry check, product enumeration, Ullmann polymerisation and dimerisation.
- `onsurface_retro/planner.py`: route dedup, scoring, branch and bound.
- `onsurface_retro/finalists.py`: RDKit ETKDG/MMFF steric check and PubChem (InChIKey only, cached).
- `onsurface_retro/validate.py`, `candidates.py`, `build_page.py`, `cli.py`.
- `lit/literature.json`, `lit/NOTES.md`: 15 literature cases with sources and confidence levels.

## Known limits

- No barriers, surface registry or substrate dependence: Cu(111) chemistry, such as DBBA giving the chiral GNR there, is invisible.
- Not modelled: demethylation, migrations, skeletal rearrangements, intermolecular C–H/C–H coupling and lateral fusion of chains.
- Ribbon forward runs use a two-monomer supercell. Only homopolymers with one Ullmann link per monomer are enumerated.
- The symmetry, volatility, pentagon-strain and PubChem weights are hand-set priors. `E5_STRAIN` changed from 0.5 bond-equivalents to a 0.3 |β| π-energy penalty after the 5-AGNR forward case tied at the earlier setting; validation reports results at 0.15 and 0.5 as well.
- Heteroatoms are not supported (carbon/halogen skeletons only).

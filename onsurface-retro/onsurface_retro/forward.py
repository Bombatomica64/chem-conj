"""Forward simulation of on-surface reactions on a carbon skeleton.

Ring closures (cyclodehydrogenation and methyl oxidative ring closure) are found exactly from the
graph: a closure is a new bond between two C-H carbons (or a CH3 carbon and an aryl C-H) that closes
a 6-ring (or, for aryl-aryl only, a 5-ring: flagged as a competing pentagon) and whose new ring is
face-compatible, i.e. shares at most one bond with every existing ring and has no chord. Those two
conditions are what separates a real bay/cove/fjord closure from a graph path that runs across
the inside of a planar ring system.

Terminal products are all maximal compatible closure sets (Bron-Kerbosch on the compatibility graph),
re-expanded when new closures become possible after a round of bonds. Products are ranked by an
energy proxy: +1 per six-ring formed (CDH or methyl), +0.5 per five-ring, then Hueckel pi energy.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import networkx as nx

from .graph import Mol, _chordless, norm_edges, overlap

# Energy proxy for a terminal product, in units of |beta|: Hueckel pi energy minus a strain
# penalty per five-membered ring formed. E5_STRAIN is a prior (fluoranthene-type ring strain of
# roughly 0.5-1 eV with |beta| ~ 2.7 eV); validation reports the sensitivity to it.
E5_STRAIN = 0.3
TAU = 0.1   # softmax temperature (|beta|) that turns proxy energies into a selectivity


@dataclass(eq=False)
class Closure:
    u: int
    v: int
    off: int
    kind: str          # 'cdh6' | 'cdh5' | 'me6'
    ring: dict         # ring edges {translation-free edge: shift}, including the new bond
    ring_atoms: tuple  # lifted atoms of that ring


RIGID_MAX_DIST = 2.6  # A; max separation of the two carbons when the closure path is all fused rings


def ring_embedding(m: Mol, seed_atom):
    """Ideal-polygon embedding (bond 1.4 A) of the fused ring system containing seed_atom (cell 0).
    Returns {(atom, cell): (x, y)}; ribbons are expanded to cells -3..3."""
    import math
    rings = m.small_rings
    by_edge = {}
    for ri, r in enumerate(rings):
        for (a, b, d), sh in r["nedges"].items():
            by_edge.setdefault((a, b, d), []).append((ri, sh))
    start = None
    for ri, r in enumerate(rings):
        for a, c in r["atoms"]:
            if a == seed_atom:
                start = (ri, -c)
                break
        if start:
            break
    if start is None:
        return {}
    pos = {}

    def lifted_atoms(ri, t):
        return [(a, c + t) for a, c in rings[ri]["atoms"]]

    ri, t = start
    atoms = lifted_atoms(ri, t)
    n = len(atoms)
    R = 1.4 / (2 * math.sin(math.pi / n))
    for k, at in enumerate(atoms):
        pos[at] = (R * math.cos(2 * math.pi * k / n), R * math.sin(2 * math.pi * k / n))
    placed = {(ri, t)}
    queue = [(ri, t)]
    while queue:
        ri, t = queue.pop()
        atoms = lifted_atoms(ri, t)
        cx = sum(pos[a][0] for a in atoms) / len(atoms)
        cy = sum(pos[a][1] for a in atoms) / len(atoms)
        for (a, b, d), sh in rings[ri]["nedges"].items():
            for rj, sh2 in by_edge[(a, b, d)]:
                t2 = sh + t - sh2
                if (rj, t2) in placed or abs(t2) > 3:
                    continue
                placed.add((rj, t2))
                atoms2 = lifted_atoms(rj, t2)
                pa, pb = (a, sh + t), (b, sh + t + d)
                i_a = atoms2.index(pa)
                n2 = len(atoms2)
                if atoms2[(i_a + 1) % n2] != pb:
                    atoms2 = atoms2[::-1]
                    i_a = atoms2.index(pa)
                order = atoms2[i_a:] + atoms2[:i_a]          # pa, pb, ...
                A, B = pos[pa], pos[pb]
                mx, my = (A[0] + B[0]) / 2, (A[1] + B[1]) / 2
                ex, ey = B[0] - A[0], B[1] - A[1]
                L = math.hypot(ex, ey) or 1.0
                nxv, nyv = -ey / L, ex / L
                if (cx - mx) * nxv + (cy - my) * nyv > 0:
                    nxv, nyv = -nxv, -nyv
                ap = L / (2 * math.tan(math.pi / n2))
                ccx, ccy = mx + nxv * ap, my + nyv * ap
                ang0 = math.atan2(A[1] - ccy, A[0] - ccx)
                angB = math.atan2(B[1] - ccy, B[0] - ccx)
                step = 2 * math.pi / n2
                sgn = 1 if math.sin(angB - ang0) > 0 else -1
                Rr = math.hypot(A[0] - ccx, A[1] - ccy)
                for k, at in enumerate(order):
                    if at not in pos:
                        ang = ang0 + sgn * step * k
                        pos[at] = (ccx + Rr * math.cos(ang), ccy + Rr * math.sin(ang))
                queue.append((rj, t2))
    return pos


def _rigid_ok(m: Mol, path):
    """True unless the whole path runs through fused-ring bonds and the ideal planar embedding
    puts its two ends too far apart to bond (a graph path around a rigid planar system)."""
    ring_edges = m.__dict__.setdefault("_ring_edge_keys", {k for r in m.small_rings for k in r["nedges"]})
    for i in range(len(path) - 1):
        (a, ca), (b, cb) = path[i], path[i + 1]
        k = (a, b, cb - ca) if (a < b or (a == b and cb >= ca)) else (b, a, ca - cb)
        if k not in ring_edges:
            return True   # a rotatable single bond on the path: conformational freedom
    cache = m.__dict__.setdefault("_emb", {})
    u = path[0][0]
    if u not in cache:
        cache[u] = ring_embedding(m, u)
    pos = cache[u]
    pu, pv = pos.get(path[0]), pos.get(path[-1])
    if pu is None or pv is None:
        return True
    import math
    return math.hypot(pu[0] - pv[0], pu[1] - pv[1]) <= RIGID_MAX_DIST


def find_closures(m: Mol, allow5=True):
    rings = [r["nedges"] for r in m.small_rings]
    sites = [i for i in range(m.n) if m.is_aryl_CH(i) or m.is_methyl(i)]
    siteset = set(sites)
    found = {}
    for u in sites:
        u_me = m.is_methyl(u)
        # DFS over lifted atoms, path length up to 5 bonds
        stack = [((u, 0), [(u, 0)])]
        while stack:
            (a, ca), path = stack.pop()
            L = len(path) - 1
            if L >= 4:
                (v, cv) = path[-1]
                ring_size = L + 1
                if v in siteset and m.is_aryl_CH(v) and (v, cv) != (u, 0):
                    ok_kind = None
                    if u_me and ring_size == 6:
                        ok_kind = "me6"
                    elif not u_me and ring_size == 6:
                        ok_kind = "cdh6"
                    elif not u_me and ring_size == 5 and allow5:
                        ok_kind = "cdh5"
                    if ok_kind:
                        _try_add(m, found, rings, u, path, ok_kind)
                if L == 5:
                    continue
            for b, o, _ in m.adj[a]:
                cb = ca + o
                if (b, cb) in path:
                    continue
                if m.elem[b] != "C":
                    continue
                # interior ring atoms must be sp2 carbons; the end may be the site
                if m.sp3[b]:
                    continue
                stack.append(((b, cb), path + [(b, cb)]))
    return list(found.values())


def _try_add(m, found, rings, u, path, kind):
    (v, cv) = path[-1]
    # canonical orientation of the bond
    if kind == "me6":
        key = (u, v, cv)
    else:
        key = (u, v, cv) if (u < v or (u == v and cv > 0)) else (v, u, -cv)
    if key in found and found[key].kind != "cdh5":
        return
    # already bonded?
    for b, o, _ in m.adj[u]:
        if b == v and o == cv:
            return
    if not _chordless(m, path):
        return
    if not _rigid_ok(m, path):
        return
    lifted = norm_edges(path)
    for r in rings:
        if overlap(lifted, r) > 1:
            return
    if key in found and kind == "cdh5":
        return
    found[key] = Closure(key[0], key[1], key[2], kind, lifted, tuple(path))


def compatible(c1: Closure, c2: Closure, periodic: bool):
    if {c1.u, c1.v} & {c2.u, c2.v}:
        return False
    if overlap(c1.ring, c2.ring) > 1:
        return False
    # the new bond of one must not be a chord of the other's ring
    for a, b in ((c1, c2), (c2, c1)):
        atoms = set(b.ring_atoms)
        for t in (range(-3, 4) if periodic else (0,)):
            if (a.u, t) in atoms and (a.v, t + a.off) in atoms:
                return False
    return True


def apply_closures(m: Mol, closures):
    edges = list(m.edges)
    sp3 = list(m.sp3)
    for c in closures:
        edges.append((c.u, c.v, c.off))
        if c.kind == "me6":
            sp3[c.u] = False
    return Mol(m.elem, sp3, edges, m.periodic)


@dataclass
class Product:
    mol: Mol
    key: str
    n6: int = 0
    n5: int = 0
    nme: int = 0
    paths: int = 0
    energy: float = 0.0
    weight: float = 0.0

    @property
    def score(self):
        return self.energy - E5_STRAIN * self.n5


MAX_LEAVES = 4000   # closure sets expanded per forward run; beyond this the run is marked truncated


def enumerate_products(P: Mol, key_total=None, max_sets=20000, allow5=True, _depth=0, _acc=None,
                       _counts=(0, 0, 0), _budget=None):
    """All terminal products of ring closure from precursor P. Returns dict key -> Product and a
    truncation flag. key_total: belt size used for ribbon identity keys."""
    acc = {} if _acc is None else _acc
    budget = [MAX_LEAVES] if _budget is None else _budget
    truncated = False
    cl = find_closures(P, allow5=allow5)
    if not cl or _depth > 6:
        k = P.key(key_total)
        pr = acc.get(k)
        if pr is None:
            pr = acc[k] = Product(P, k, *_counts)
            pr.energy = P.huckel_energy()
        pr.paths += 1
        return acc, truncated
    G = nx.Graph()
    G.add_nodes_from(range(len(cl)))
    for i in range(len(cl)):
        for j in range(i + 1, len(cl)):
            if compatible(cl[i], cl[j], P.periodic):
                G.add_edge(i, j)
    nsets = 0
    for clique in nx.find_cliques(G):
        nsets += 1
        budget[0] -= 1
        if nsets > max_sets or budget[0] < 0:
            truncated = True
            break
        chosen = [cl[i] for i in clique]
        n6 = _counts[0] + sum(c.kind == "cdh6" for c in chosen)
        n5 = _counts[1] + sum(c.kind == "cdh5" for c in chosen)
        nme = _counts[2] + sum(c.kind == "me6" for c in chosen)
        Q = apply_closures(P, chosen)
        _, t = enumerate_products(Q, key_total, max_sets, allow5, _depth + 1, acc, (n6, n5, nme), budget)
        truncated |= t
    return acc, truncated


def rank_products(prods: dict):
    return sorted(prods.values(), key=lambda p: (-round(p.score, 6), p.key))


def forward_outcome(P: Mol, target_key: str | None, key_total=None, allow5=True, tau=None):
    """Run the closure enumeration on precursor P and summarise how well it reaches target_key.

    selectivity = paths_t exp(E_t/tau) / sum_p paths_p exp(E_p/tau): closure pathways weighted by a
    softmax over the product energy proxy (Hueckel pi energy minus pentagon strain)."""
    tau = TAU if tau is None else tau
    prods, trunc = enumerate_products(P, key_total, allow5=allow5)
    ranked = rank_products(prods)
    best = ranked[0].score
    w = {p.key: p.paths * math.exp((p.score - best) / tau) for p in ranked}
    tot = sum(w.values())
    for p in ranked:
        p.weight = w[p.key] / tot
    sel = w.get(target_key, 0.0) / tot
    rank = next((i + 1 for i, p in enumerate(ranked) if p.key == target_key), None)
    return {
        "products": ranked,
        "selectivity": sel,
        "target_rank": rank,
        "n_products": len(ranked),
        "pentagon_risk": any(p.n5 > 0 and p.weight > 0.01 for p in ranked),
        "truncated": trunc,
    }


# ---------------------------------------------------------------- Ullmann (forward)

def strip_halogens(M: Mol):
    """Return (carbon-only Mol, list of carbon indices that carried X, index map)."""
    keep = [i for i in range(M.n) if M.elem[i] == "C"]
    idx = {a: i for i, a in enumerate(keep)}
    sites = []
    edges = []
    for u, v, o in M.edges:
        if u in idx and v in idx:
            edges.append((idx[u], idx[v], o))
        else:
            c = u if u in idx else v
            sites.append(idx[c])
    # carbons that lose X keep their valence: they will gain a bond; meanwhile they are CH
    m = Mol(["C"] * len(keep), [M.sp3[a] for a in keep], edges, False)
    return m, sites


def polymerise(M: Mol, orientation="HT"):
    """Linear Ullmann polymer of a ditopic monomer as a ribbon quotient graph.
    HT: site0 of cell i bonds site1 of cell i+1. 'HH': alternating head-to-head/tail-to-tail
    (2-monomer cell)."""
    m, sites = strip_halogens(M)
    assert len(sites) == 2, "polymerise needs exactly two halogens"
    a, b = sites
    if orientation == "HT":
        return Mol(m.elem, m.sp3, m.edges + [(a, b, 1)], True)
    n = m.n
    edges = [(u, v, 0) for u, v, _ in m.edges] + [(u + n, v + n, 0) for u, v, _ in m.edges]
    edges += [(a, a + n, 0), (b + n, b, 1)]
    return Mol(m.elem * 2, m.sp3 * 2, edges, True)


def dimerise(M: Mol, N: Mol | None = None):
    """Ullmann coupling of two mono-halogenated monomers (homo if N is None)."""
    N = N or M
    m1, s1 = strip_halogens(M)
    m2, s2 = strip_halogens(N)
    assert len(s1) == 1 and len(s2) == 1
    n = m1.n
    edges = list(m1.edges) + [(u + n, v + n, 0) for u, v, _ in m2.edges] + [(s1[0], s2[0] + n, 0)]
    return Mol(m1.elem + m2.elem, m1.sp3 + m2.sp3, edges, False)

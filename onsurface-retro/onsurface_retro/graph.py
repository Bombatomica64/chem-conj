"""Carbon-skeleton graphs for PAHs, oligophenylenes and 1D-periodic ribbons.

A `Mol` is a graph over heavy atoms only. Hydrogens are implicit and follow from valence:
an sp2 carbon carries 3 - degree H, an sp3 carbon (methyl) 4 - degree H. Halogens are a
single generic element 'X' (rendered as Br). An edge is (u, v, off): v sits `off` cells to
the right of u. A finite molecule has every off == 0; a ribbon is the quotient graph of one
supercell with off in {-1, 0, 1}.
"""
from __future__ import annotations

import math
from collections import deque
from functools import cached_property

import numpy as np
from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")


class Mol:
    __slots__ = ("elem", "sp3", "edges", "periodic", "adj", "__dict__")

    def __init__(self, elem, sp3, edges, periodic=False):
        self.elem = list(elem)
        self.sp3 = [bool(s) for s in sp3]
        self.edges = [tuple(e) for e in edges]
        self.periodic = bool(periodic)
        n = len(self.elem)
        self.adj = [[] for _ in range(n)]
        for i, (u, v, o) in enumerate(self.edges):
            self.adj[u].append((v, o, i))
            self.adj[v].append((u, -o, i))

    # ---- basic properties -------------------------------------------------
    @property
    def n(self):
        return len(self.elem)

    def deg(self, i):
        return len(self.adj[i])

    def nH(self, i):
        if self.elem[i] != "C":
            return 0
        return (4 if self.sp3[i] else 3) - len(self.adj[i])

    def is_aryl_CH(self, i):
        return self.elem[i] == "C" and not self.sp3[i] and self.nH(i) >= 1

    def is_methyl(self, i):
        return self.elem[i] == "C" and self.sp3[i] and self.nH(i) == 3

    def n_carbon(self):
        return sum(1 for e in self.elem if e == "C")

    def formula(self):
        c = self.n_carbon()
        h = sum(self.nH(i) for i in range(self.n))
        x = self.n - c
        return f"C{c}H{h}" + (f"Br{x}" if x else "")

    def copy_with(self, edges=None, sp3=None, elem=None):
        return Mol(self.elem if elem is None else elem, self.sp3 if sp3 is None else sp3,
                   self.edges if edges is None else edges, self.periodic)

    # ---- periodic helpers ----------------------------------------------------
    def supercell(self, m):
        """Quotient graph of m consecutive cells."""
        if not self.periodic or m == 1:
            return self
        n = self.n
        elem = self.elem * m
        sp3 = self.sp3 * m
        edges = []
        for c in range(m):
            for u, v, o in self.edges:
                t = c + o
                edges.append((c * n + u, (t % m) * n + v, t // m))
        return Mol(elem, sp3, edges, True)

    def belt(self, ncopies):
        """Finite cyclic lift (a 'belt') of a periodic graph: removes the ends from identity tests."""
        assert self.periodic
        sc = self.supercell(ncopies)
        return Mol(sc.elem, sc.sp3, [(u, v, 0) for u, v, o in sc.edges], False)

    # ---- identity -------------------------------------------------------------
    def skeleton_smiles(self):
        """Canonical SMILES of the hydrogen-annotated skeleton with all bonds single.
        Independent of Kekule structure, so it also works for open-shell graphs."""
        assert not self.periodic
        return Chem.MolToSmiles(self.to_rdkit_skeleton(), canonical=True)

    def to_rdkit_skeleton(self):
        rw = Chem.RWMol()
        for i in range(self.n):
            a = Chem.Atom(6 if self.elem[i] == "C" else 35)
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(max(self.nH(i), 0))
            rw.AddAtom(a)
        for u, v, o in self.edges:
            assert o == 0
            rw.AddBond(u, v, Chem.BondType.SINGLE)
        m = rw.GetMol()
        m.UpdatePropertyCache(strict=False)
        return m

    def key(self, total_atoms=None):
        """Exact identity key: nauty canonical certificate of the H-annotated skeleton.
        Ribbons are keyed as a belt holding `total_atoms` atoms (callers comparing two ribbons
        must pass the same total)."""
        if not self.periodic:
            return "mol:" + nauty_key(self)
        if total_atoms is None:
            total_atoms = self.n * 4
        assert total_atoms % self.n == 0, (total_atoms, self.n)
        return "belt:" + nauty_key(self.belt(total_atoms // self.n))

    # ---- display ----------------------------------------------------------------
    def kekule_rdkit(self):
        """RDKit molecule with a Kekule structure if one exists (unpaired carbons become radicals).
        Ribbons are shown as a 3-supercell oligomer with H-capped ends."""
        m = self
        if self.periodic:
            m = self.open_oligomer(3)
        match = _max_matching(m)
        dbl = {frozenset(e) for e in match}
        matched = {a for e in match for a in e}
        rw = Chem.RWMol()
        for i in range(m.n):
            a = Chem.Atom(6 if m.elem[i] == "C" else 35)
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(max(m.nH(i), 0))
            if m.elem[i] == "C" and not m.sp3[i] and i not in matched:
                a.SetNumRadicalElectrons(1)
            rw.AddAtom(a)
        for u, v, _ in m.edges:
            rw.AddBond(u, v, Chem.BondType.DOUBLE if frozenset((u, v)) in dbl else Chem.BondType.SINGLE)
        mol = rw.GetMol()
        try:
            Chem.SanitizeMol(mol)
        except Exception:
            mol.UpdatePropertyCache(strict=False)
        return mol

    def smiles(self):
        return Chem.MolToSmiles(self.kekule_rdkit())

    def open_oligomer(self, ncopies):
        """Finite open lift of a ribbon, ends capped with H (for pictures only)."""
        n = self.n
        elem = self.elem * ncopies
        sp3 = self.sp3 * ncopies
        edges = []
        for c in range(ncopies):
            for u, v, o in self.edges:
                t = c + o
                if 0 <= t < ncopies:
                    edges.append((c * n + u, t * n + v, 0))
        return Mol(elem, sp3, edges, False)

    # ---- graph algorithms -----------------------------------------------------------
    def components(self, edge_mask=None):
        """Connected components of the quotient graph using only edges with edge_mask[i] True."""
        n = self.n
        comp = [-1] * n
        k = 0
        for s in range(n):
            if comp[s] >= 0:
                continue
            comp[s] = k
            dq = [s]
            while dq:
                u = dq.pop()
                for v, o, ei in self.adj[u]:
                    if edge_mask is not None and not edge_mask[ei]:
                        continue
                    if comp[v] < 0:
                        comp[v] = k
                        dq.append(v)
            k += 1
        return comp, k

    def potentials(self, edge_mask=None):
        """Cell potentials p so that every kept edge (u,v,o) has p[v] = p[u] + o.
        Returns (p, ok, windings) where ok is False if a kept cycle winds around the ribbon."""
        n = self.n
        p = [None] * n
        ok = True
        for s in range(n):
            if p[s] is not None:
                continue
            p[s] = 0
            dq = [s]
            while dq:
                u = dq.pop()
                for v, o, ei in self.adj[u]:
                    if edge_mask is not None and not edge_mask[ei]:
                        continue
                    if p[v] is None:
                        p[v] = p[u] + o
                        dq.append(v)
                    elif p[v] != p[u] + o:
                        ok = False
        return p, ok

    @cached_property
    def small_rings(self):
        return find_small_rings(self)

    def huckel_energy(self, nk=6):
        """Total pi energy in |beta| (sum of |eigenvalues| of the sp2 adjacency). Ribbons: per
        quotient cell, from nk Bloch k-points (identical to a belt of nk cells divided by nk)."""
        idx = [i for i in range(self.n) if self.elem[i] == "C" and not self.sp3[i]]
        pos = {a: j for j, a in enumerate(idx)}
        ks = [2 * math.pi * j / nk for j in range(nk)] if self.periodic else [0.0]
        e = 0.0
        for k in ks:
            H = np.zeros((len(idx), len(idx)), dtype=complex if self.periodic else float)
            for u, v, o in self.edges:
                if u in pos and v in pos:
                    ph = np.exp(1j * k * o) if self.periodic else 1.0
                    H[pos[u], pos[v]] += ph
                    H[pos[v], pos[u]] += np.conj(ph)
            e += float(np.abs(np.linalg.eigvalsh(H)).sum())
        return e / len(ks)


# ---- rings --------------------------------------------------------------------------

def find_small_rings(m: Mol, sizes=(5, 6, 7)):
    """All chordless cycles of the given sizes with zero winding. Each ring is a dict with
    'atoms' [(atom, cell)], 'eids' frozenset of quotient edge ids and 'lifted' frozenset of
    lifted edges ((a,ca),(b,cb)) anchored at the ring's smallest atom in cell 0."""
    maxL = max(sizes)
    seen = set()
    rings = []
    for s in range(m.n):
        if m.elem[s] != "C":
            continue
        # DFS over lifted atoms; only atoms with index > s besides the start
        stack = [((s, 0), [(s, 0)], [], frozenset((s,)))]
        while stack:
            (u, cu), path, eids, onpath = stack.pop()
            for v, o, ei in m.adj[u]:
                cv = cu + o
                if v == s and cv == 0 and len(path) >= 3 and ei != (eids[-1] if eids else None):
                    if len(path) in sizes:
                        key = frozenset(eids + [ei])
                        if key not in seen and len(key) == len(path):
                            seen.add(key)
                            if _chordless(m, path):
                                rings.append(_ring_record(path, eids + [ei]))
                    continue
                if v <= s or m.elem[v] != "C" or len(path) >= maxL:
                    continue
                if v in onpath:
                    continue
                stack.append(((v, cv), path + [(v, cv)], eids + [ei], onpath | {v}))
    return rings


def _max_matching(m):
    """Maximum matching on the sp2 carbons (a Kekule structure when perfect). Hopcroft-Karp when
    the pi graph is bipartite (all benzenoids), blossom otherwise."""
    import networkx as nx
    G = nx.Graph()
    sp2 = [i for i in range(m.n) if m.elem[i] == "C" and not m.sp3[i]]
    G.add_nodes_from(sp2)
    for u, v, _ in m.edges:
        if u in G and v in G and u != v:
            G.add_edge(u, v)
    if nx.is_bipartite(G):
        match = set()
        for comp in nx.connected_components(G):
            H = G.subgraph(comp)
            top = nx.bipartite.sets(H)[0] if H.number_of_edges() else set(comp)
            mm = nx.bipartite.hopcroft_karp_matching(H, top_nodes=top)
            match |= {tuple(sorted((a, b))) for a, b in mm.items()}
        return match
    if G.number_of_nodes() <= 120:
        return nx.max_weight_matching(G, maxcardinality=True)
    # display-only fallback for large non-bipartite graphs (pentagon-containing ribbons)
    return nx.maximal_matching(G)


def _chordless(m, path):
    pos = {a: i for i, a in enumerate(path)}
    L = len(path)
    for i, (a, ca) in enumerate(path):
        for v, o, _ in m.adj[a]:
            j = pos.get((v, ca + o))
            if j is not None and (j - i) % L not in (1, L - 1):
                return False
    return True


def _ring_record(path, eids):
    lifted = frozenset(_lift_edge(path[i], path[(i + 1) % len(path)]) for i in range(len(path)))
    return {"atoms": list(path), "eids": frozenset(eids), "lifted": lifted, "size": len(path),
            "nedges": norm_edges(path)}


def norm_edges(path, closed=True):
    """Ring edges as {translation-free edge: cell shift}, for fast overlap counting."""
    d = {}
    L = len(path)
    for i in range(L if closed else L - 1):
        (a, ca), (b, cb) = path[i], path[(i + 1) % L]
        if a < b or (a == b and cb >= ca):
            d[(a, b, cb - ca)] = ca
        else:
            d[(b, a, ca - cb)] = cb
    return d


def overlap(d1, d2):
    """Max number of edges two rings share over relative translations."""
    if len(d1) > len(d2):
        d1, d2 = d2, d1
    cnt = {}
    best = 0
    for k, s1 in d1.items():
        s2 = d2.get(k)
        if s2 is not None:
            t = s1 - s2
            c = cnt.get(t, 0) + 1
            cnt[t] = c
            if c > best:
                best = c
    return best


def nauty_info(m):
    """(canonical key, orbit id per atom) from one pynauty graph; cached on the Mol.
    Vertex colours are (element, H count, sp3), so orbits are exact symmetry classes of the
    H-annotated skeleton."""
    c = m.__dict__.get("_nauty")
    if c is not None:
        return c
    import hashlib
    import pynauty
    labels = [(m.elem[i], m.nH(i), m.sp3[i]) for i in range(m.n)]
    order = sorted(set(labels))
    adj = {i: [] for i in range(m.n)}
    for u, v, _ in m.edges:
        adj[u].append(v)
        adj[v].append(u)
    g = pynauty.Graph(m.n, directed=False, adjacency_dict=adj,
                      vertex_coloring=[{i for i in range(m.n) if labels[i] == lab} for lab in order])
    cert = pynauty.certificate(g)
    gens, _, _, orbits, _ = pynauty.autgrp(g)
    sig = ",".join(f"{e}{h}{int(s)}x{labels.count((e, h, s))}" for e, h, s in order)
    c = (sig + ":" + hashlib.sha1(cert).hexdigest(), list(orbits), [list(x) for x in gens])
    m.__dict__["_nauty"] = c
    return c


def nauty_key(m):
    return nauty_info(m)[0]


def automorphisms(m, limit=5000):
    """All atom automorphisms of a finite Mol (group closure of nauty generators), up to `limit`."""
    _, _, gens = nauty_info(m)
    ident = tuple(range(m.n))
    group = {ident}
    frontier = [ident]
    while frontier and len(group) < limit:
        nxt = []
        for p in frontier:
            for g in gens:
                q = tuple(g[i] for i in p)
                if q not in group:
                    group.add(q)
                    nxt.append(q)
        frontier = nxt
    return list(group)


def _lift_edge(a, b):
    return (a, b) if a <= b else (b, a)


def shift_edges(edges, t):
    return frozenset((((a, ca + t), (b, cb + t))) for (a, ca), (b, cb) in edges)


def shared_edges(r1, r2, periodic):
    """Max number of shared lifted edges between two rings over relative translations."""
    if not periodic:
        return len(r1 & r2)
    best = 0
    for t in range(-3, 4):
        best = max(best, len(r1 & shift_edges(r2, t)))
    return best


# ---- builders -----------------------------------------------------------------------

def from_smiles(smiles: str) -> Mol:
    rm = Chem.MolFromSmiles(smiles)
    if rm is None:
        raise ValueError(f"bad SMILES {smiles}")
    elem, sp3 = [], []
    idx = {}
    for a in rm.GetAtoms():
        z = a.GetAtomicNum()
        if z == 6:
            elem.append("C")
            unsat = any(b.GetBondType() != Chem.BondType.SINGLE for b in a.GetBonds())
            sp3.append(not unsat and a.GetNumRadicalElectrons() == 0)
        elif z in (9, 17, 35, 53):
            elem.append("X")
            sp3.append(False)
        else:
            raise ValueError(f"element {a.GetSymbol()} not supported (carbon/halogen skeletons only)")
        idx[a.GetIdx()] = len(elem) - 1
    edges = [(idx[b.GetBeginAtomIdx()], idx[b.GetEndAtomIdx()], 0) for b in rm.GetBonds()]
    m = Mol(elem, sp3, edges, False)
    # sanity: implicit H from valence must match RDKit's H count
    for a in rm.GetAtoms():
        if a.GetAtomicNum() == 6 and m.nH(idx[a.GetIdx()]) != a.GetTotalNumHs():
            raise ValueError(f"H count mismatch at atom {a.GetIdx()} in {smiles}")
    return m


# pointy-top honeycomb; hex centre (q, r) in basis a1=(1,0), a2=(1/2, sqrt3/2); vertex fine
# coordinates are 3*centre + one of VERT (in units of a/3).
VERT = [(1, 1), (-1, 2), (-2, 1), (-1, -1), (1, -2), (2, -1)]
_NB_A = [(-2, 1), (1, -2), (1, 1)]          # vertices congruent to (1,1) mod 3
_NB_B = [(2, -1), (-1, 2), (-1, -1)]        # vertices congruent to (2,2) mod 3


def _real(p):
    a, b = p
    return (a + b / 2.0, b * math.sqrt(3) / 2.0)


def from_hex_cells(cells, T=None, fill=False):
    """Benzenoid from hexagon centres. With T=(tq,tr) the cells are one period of a ribbon
    translated by T. fill=True also bonds lattice-adjacent vertices that share no hexagon
    (needed for poly(para-phenylene)-like single bonds)."""
    verts = set()
    hex_edges = set()
    for q, r in cells:
        vs = [(3 * q + dx, 3 * r + dy) for dx, dy in VERT]
        verts.update(vs)
        for i in range(6):
            hex_edges.add(frozenset((vs[i], vs[(i + 1) % 6])))
    if T is None:
        order = sorted(verts)
        idx = {p: i for i, p in enumerate(order)}
        edges = {tuple(sorted((idx[a], idx[b]))) for a, b in map(tuple, hex_edges)}
        if fill:
            for p in order:
                for d in (_NB_A if (p[0] - 1) % 3 == 0 and (p[1] - 1) % 3 == 0 else _NB_B):
                    qv = (p[0] + d[0], p[1] + d[1])
                    if qv in idx:
                        edges.add(tuple(sorted((idx[p], idx[qv]))))
        return Mol(["C"] * len(order), [False] * len(order), [(u, v, 0) for u, v in sorted(edges)], False)

    Tf = (3 * T[0], 3 * T[1])
    TR = _real(Tf)
    T2 = TR[0] ** 2 + TR[1] ** 2

    def reduce(p):
        x, y = _real(p)
        c = math.floor((x * TR[0] + y * TR[1]) / T2 + 1e-9)
        return (p[0] - c * Tf[0], p[1] - c * Tf[1]), c

    reps = {}
    for p in verts:
        rp, _ = reduce(p)
        reps.setdefault(rp, None)
    order = sorted(reps)
    idx = {p: i for i, p in enumerate(order)}
    edges = set()

    def add(p, qv):
        rp, cp = reduce(p)
        rq, cq = reduce(qv)
        if rp not in idx or rq not in idx:
            return
        u, v, o = idx[rp], idx[rq], cq - cp
        if u > v or (u == v and o < 0):
            u, v, o = v, u, -o
        edges.add((u, v, o))

    for e in hex_edges:
        a, b = tuple(e)
        add(a, b)
    if fill:
        for p in order:
            for d in (_NB_A if (p[0] - 1) % 3 == 0 and (p[1] - 1) % 3 == 0 else _NB_B):
                add(p, (p[0] + d[0], p[1] + d[1]))
    return Mol(["C"] * len(order), [False] * len(order), sorted(edges), True)


def _fine_from_real(x, y):
    b = y * 2.0 / math.sqrt(3)
    a = x - b / 2.0
    ra, rb = round(a), round(b)
    if abs(a - ra) > 1e-6 or abs(b - rb) > 1e-6:
        return None
    return (ra, rb)


def glide_quotient(cells, T, j):
    """Quotient of the ribbon (cells, T) by the glide sigma = (mirror across the ribbon's centre line)
    followed by a shift of j/2 periods. Returns None when sigma is not a symmetry. Integer cell offsets
    of the result count sigma steps, so every periodic algorithm applies unchanged, and sigma^2 is a
    translation (so a 2-step supercell compares directly with translation quotients)."""
    Tf = (3 * T[0], 3 * T[1])
    TR = _real(Tf)
    L = math.hypot(*TR)
    u = (TR[0] / L, TR[1] / L)
    verts, edges = set(), set()
    for t in range(-8, 9):
        for q, r in cells:
            vs = [(3 * (q + t * T[0]) + dx, 3 * (r + t * T[1]) + dy) for dx, dy in VERT]
            verts.update(vs)
            for i in range(6):
                edges.add(frozenset((vs[i], vs[(i + 1) % 6])))
    def along(p):
        x, y = _real(p)
        return x * u[0] + y * u[1]
    def perp(p):
        x, y = _real(p)
        return -x * u[1] + y * u[0]
    c = sum(perp(p) for p in verts) / len(verts)
    shift = j * L / 2.0

    def sig_n(p, n):
        """sigma^n(p)."""
        a, d = along(p), perp(p)
        if n % 2:
            d = 2 * c - d
        a += n * shift
        return _fine_from_real(a * u[0] - d * u[1], a * u[1] + d * u[0])

    mid = [p for p in verts if abs(along(p)) < 3 * L]
    for p in mid:
        qv = sig_n(p, 1)
        if qv is None or qv not in verts:
            return None

    def reduce(p):
        n = math.floor(along(p) / shift + 1e-9)
        return sig_n(p, -n), n

    reps = sorted({reduce(p)[0] for p in verts if abs(along(p)) < 2 * L})
    idx = {p: i for i, p in enumerate(reps)}
    E = set()
    for e in edges:
        a, b = tuple(e)
        if abs(along(a)) > 2 * L:
            continue
        (ra, na), (rb, nb) = reduce(a), reduce(b)
        if ra not in idx or rb not in idx:
            continue
        uu, vv, o = idx[ra], idx[rb], nb - na
        if uu > vv or (uu == vv and o < 0):
            uu, vv, o = vv, uu, -o
        E.add((uu, vv, o))
    m = Mol(["C"] * len(reps), [False] * len(reps), sorted(E), True)
    m.__dict__["hexdef"] = (cells, T, ("glide", j))
    return m


def agnr(N):
    """N-armchair GNR, one period. Rows of hexagons perpendicular to the ribbon axis T=(-1,2)."""
    if N % 2:
        a = (N - 1) // 2
        rowA = [(q, 0) for q in range(a)]
        rowB = [(q, 1) for q in range(a - 1)]
    else:
        a = N // 2 - 1
        rowA = [(q, 0) for q in range(a)]
        rowB = [(q, 1) for q in range(a)]
    cells = rowA + rowB
    m = from_hex_cells(cells, T=(-1, 2), fill=(N == 3))
    m.__dict__["hexdef"] = (cells, (-1, 2), None) if N != 3 else None
    return m


def zgnr(N):
    """N-zigzag GNR (N zigzag chains = N-1 hexagon rows), one period T=(1,0). A one-period
    quotient wraps each hexagon onto itself, so callers must use supercell(k >= 2) before ring work."""
    cells = [(-(r // 2), r) for r in range(N - 1)]
    m = from_hex_cells(cells, T=(1, 0))
    m.__dict__["hexdef"] = (cells, (1, 0), None)
    return m


def rings_complete(m: Mol):
    """Euler check for a 1D-periodic planar ribbon: faces per cell = E - V. False when the cell is
    too small for the ring finder (a ring that visits one quotient atom twice)."""
    if not m.periodic:
        return True
    return len(m.small_rings) == len(m.edges) - m.n


def chiral_ribbons(T, n_atoms, max_width=6.0):
    """All ribbons with translation T (hex coords) cut as a straight band of hexagons, with
    n_atoms carbons per period. Used to recognise e.g. a (3,1)-chiral GNR among forward products."""
    TR = _real(T)
    L = math.hypot(*TR)
    u = (TR[0] / L, TR[1] / L)
    cells = []
    R = 12
    for q in range(-R, R + 1):
        for r in range(-R, R + 1):
            x, y = q + r / 2.0, r * math.sqrt(3) / 2.0
            along = x * u[0] + y * u[1]
            perp = -x * u[1] + y * u[0]
            if 0 <= along < L - 1e-9:
                cells.append(((q, r), perp))
    perps = sorted({round(p, 6) for _, p in cells})
    out = []
    for i, p0 in enumerate(perps):
        for p1 in perps[i:]:
            if p1 - p0 > max_width:
                break
            sel = [c for c, p in cells if p0 - 1e-6 <= p <= p1 + 1e-6]
            try:
                m = from_hex_cells(sel, T=T)
            except Exception:
                continue
            if m.n == n_atoms:
                out.append(m)
    return out

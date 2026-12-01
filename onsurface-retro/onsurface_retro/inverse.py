"""Exact inverse search: target skeleton -> all precursors under the on-surface rule set.

Formalism. A precursor keeps a set A of the target's rings intact ("surviving"); the rest, D, are
re-formed on the surface. Every target atom must lie on a surviving ring, except carbons that become
methyl groups. Bonds not on any surviving ring are *free*. Each free bond is labelled:
  K  kept: an aryl-aryl single bond already present in the precursor (or the aryl-CH3 bond)
  C  formed by cyclodehydrogenation (both ends aryl C-H in the precursor)
  M  formed by methyl oxidative ring closure (one end is a CH3 carbon)
  U  formed by Ullmann coupling (both ends carry a halogen in the monomer)
Constraints: each ring in D contains at least one C/M bond; the C/M bonds can be formed in some order
where each one completes a target ring (checked greedily, which is exact because adding bonds
never removes a completion); every fragment of fused surviving rings has a Kekule structure
(closed-shell precursor); the post-Ullmann precursor is connected; finite targets: U bonds are
bridges, monomers are the components; ribbons: one U bond per supercell, the monomer is finite
(no winding cycle) and the link winds once.
The search enumerates D by backtracking with coverage pruning, then C/M sets per D, then U sets.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field

import networkx as nx

from .graph import Mol


@dataclass
class RawRoute:
    D: frozenset
    cdh: tuple        # edge ids formed by cyclodehydrogenation
    me: tuple         # edge ids formed by methyl ring closure
    ull: tuple        # edge ids formed by Ullmann coupling
    methyl_atoms: tuple


@dataclass
class Route:
    target_name: str
    supercell: int
    precursor: Mol            # post-Ullmann oligomer/polymer with H and CH3 (quotient for ribbons)
    monomers: list            # finite Mols with X atoms
    raw: RawRoute
    n_raw: int = 1            # how many raw labelings collapse onto this route
    info: dict = field(default_factory=dict)


class InverseSearch:
    def __init__(self, T: Mol, max_cdh=12, max_methyl=6, max_ullmann=2, max_D=12,
                 allow_ullmann=True, require_ullmann=False, max_routes=200000, time_budget_s=None,
                 symmetry_reduce=True, ullmann_equal_halves=False):
        self.T = T
        self.max_cdh, self.max_methyl, self.max_ullmann, self.max_D = max_cdh, max_methyl, max_ullmann, max_D
        self.allow_ullmann = allow_ullmann
        self.require_ullmann = require_ullmann or T.periodic
        self.max_routes = max_routes
        self.ullmann_equal_halves = ullmann_equal_halves
        # target symmetry acting on rings: enumerate broken-ring sets only up to it (finite targets)
        self.ring_perms = []
        if symmetry_reduce and not T.periodic:
            from .graph import automorphisms
            ring_index = {ra: i for i, ra in enumerate(frozenset(a for a, _ in r["atoms"]) for r in T.small_rings)}
            for p in automorphisms(T):
                if p == tuple(range(T.n)):
                    continue
                perm = [ring_index.get(frozenset(p[a] for a, _ in r["atoms"])) for r in T.small_rings]
                if None not in perm:
                    self.ring_perms.append(perm)
        self.time_budget_s = time_budget_s
        self.rings = T.small_rings
        self.R = len(self.rings)
        self.E = len(T.edges)
        self.ring_atoms = [frozenset(a for a, _ in r["atoms"]) for r in self.rings]
        self.ring_eids = [r["eids"] for r in self.rings]
        self.ring_mask = [sum(1 << e for e in r["eids"]) for r in self.rings]
        self.atom_rings = [[] for _ in range(T.n)]
        for i, ra in enumerate(self.ring_atoms):
            for a in ra:
                self.atom_rings[a].append(i)
        self.edge_rings = [[] for _ in range(self.E)]
        for i, es in enumerate(self.ring_eids):
            for e in es:
                self.edge_rings[e].append(i)
        self.methyl_ok = [T.elem[a] == "C" and T.deg(a) == 2 and len(self.atom_rings[a]) == 1
                          for a in range(T.n)]
        self.stats = {"D_sets": 0, "D_kekule_ok": 0, "labelings": 0, "order_ok": 0, "routes_raw": 0}
        self.truncated = False

    # ---------------------------------------------------------------- D enumeration
    def _enum_D(self):
        T = self.T
        cover = [len(self.atom_rings[a]) for a in range(T.n)]
        killable = []
        for i in range(self.R):
            ok = all(cover[a] >= 2 or self.methyl_ok[a] for a in self.ring_atoms[i])
            if ok:
                killable.append(i)
        out = []
        D = []

        perms = self.ring_perms

        def canonical(Dt):
            for p in perms:
                if tuple(sorted(p[r] for r in Dt)) < Dt:
                    return False
            return True

        def rec(k):
            if k == len(killable):
                Dt = tuple(sorted(D))
                if not perms or canonical(Dt):
                    out.append(frozenset(D))
                return
            # keep ring
            rec(k + 1)
            if len(D) >= self.max_D:
                return
            r = killable[k]
            bad = False
            for a in self.ring_atoms[r]:
                cover[a] -= 1
                if cover[a] == 0 and not self.methyl_ok[a]:
                    bad = True
            if not bad:
                D.append(r)
                rec(k + 1)
                D.pop()
            for a in self.ring_atoms[r]:
                cover[a] += 1

        rec(0)
        return out

    def _fragments_ok(self, D):
        """Surviving-ring fragments: Kekule, and finite (no winding) for ribbons."""
        T = self.T
        surv_edges = set()
        for i in range(self.R):
            if i not in D:
                surv_edges |= self.ring_eids[i]
        mask = [e in surv_edges for e in range(self.E)]
        p, ok = T.potentials(mask)
        if T.periodic and not ok:
            return False
        comp, k = T.components(mask)
        G = nx.Graph()
        for e in surv_edges:
            u, v, _ = T.edges[e]
            G.add_edge(u, v)
        for cc in nx.connected_components(G):
            H = G.subgraph(cc)
            if len(cc) % 2:
                return False
            if len(nx.max_weight_matching(H, maxcardinality=True)) * 2 != len(cc):
                return False
        return True

    # ---------------------------------------------------------------- main loop
    def iter_raw(self):
        """Stream raw labelings without storing them (memory stays flat for huge targets).
        Honours max_routes and time_budget_s by setting self.truncated."""
        import time
        Ds = self._enum_D()
        self.stats["D_sets"] = len(Ds)
        t0 = time.time()
        n = 0
        for D in Ds:
            if n >= self.max_routes or (self.time_budget_s and time.time() - t0 > self.time_budget_s):
                self.truncated = True
                break
            if not self._fragments_ok(D):
                continue
            self.stats["D_kekule_ok"] += 1
            for rr in self._labelings(D):
                n += 1
                yield rr
        self.stats["routes_raw"] = n

    def run(self):
        return list(self.iter_raw())

    def _labelings(self, D):
        T = self.T
        alive = [i for i in range(self.R) if i not in D]
        covered = [False] * T.n
        for i in alive:
            for a in self.ring_atoms[i]:
                covered[a] = True
        methyls = [a for a in range(T.n) if not covered[a]]
        if self.max_methyl is not None and len(methyls) > self.max_methyl:
            return []
        for a in methyls:
            if not self.methyl_ok[a]:
                return []
            for b, _, _ in T.adj[a]:
                if not covered[b]:
                    return []  # adjacent methyls / uncovered neighbour
        free = [e for e in range(self.E) if all(r in D for r in self.edge_rings[e])]
        methyl_edges = {e for e in free for a in T.edges[e][:2] if a in methyls}
        aryl_free = [e for e in free if e not in methyl_edges]
        Dl = sorted(D)
        out = []
        # methyl orientation: which of its two bonds is formed
        me_choices = []
        for a in methyls:
            es = [ei for _, _, ei in T.adj[a]]
            me_choices.append([(es[0], es[1]), (es[1], es[0])])  # (formed, kept)
        for combo in itertools.product(*me_choices) if methyls else [()]:
            me_formed = tuple(sorted(f for f, _ in combo))
            hit0 = set()
            for e in me_formed:
                hit0.update(self.edge_rings[e])
            for S in self._hitting_sets(Dl, aryl_free, hit0, me_formed):
                self.stats["labelings"] += 1
                formed = set(S) | set(me_formed)
                if not self._order_ok(formed):
                    continue
                self.stats["order_ok"] += 1
                for U in self._ullmann_sets(formed, aryl_free, set(S)):
                    out.append(RawRoute(tuple(Dl), tuple(sorted(S)), me_formed, U, tuple(methyls)))
        return out

    def _hitting_sets(self, Dl, cand, hit0, me_formed):
        """All subsets S of cand (|S| <= max_cdh) hitting every ring of D not already hit,
        keeping the precursor connected (finite) / quotient-connected (ribbon)."""
        T = self.T
        need = set(Dl) - hit0
        cand = list(cand)
        removed = set(me_formed)
        res = []
        S = []

        def connected():
            mask = [e not in removed for e in range(self.E)]
            _, k = T.components(mask)
            return k == 1

        # rings each candidate hits
        hits = [set(r for r in self.edge_rings[e] if r in need) for e in cand]
        # suffix union for pruning
        suf = [set() for _ in range(len(cand) + 1)]
        for i in range(len(cand) - 1, -1, -1):
            suf[i] = suf[i + 1] | hits[i]

        def rec(i, hit):
            if len(res) > 50000:
                self.truncated = True
                return
            if not (need - hit) <= suf[i]:
                return
            if i == len(cand):
                if need <= hit:
                    res.append(tuple(S))
                return
            # exclude
            rec(i + 1, hit)
            if len(S) >= self.max_cdh:
                return
            e = cand[i]
            removed.add(e)
            if connected():
                S.append(e)
                rec(i + 1, hit | hits[i])
                S.pop()
            removed.discard(e)

        if not connected():
            return []
        rec(0, frozenset())
        return res

    def _order_ok(self, formed):
        present = ((1 << self.E) - 1)
        for e in formed:
            present &= ~(1 << e)
        todo = set(formed)
        progress = True
        while todo and progress:
            progress = False
            for e in list(todo):
                for r in self.edge_rings[e]:
                    m = self.ring_mask[r] & ~(1 << e)
                    if present & m == m:
                        present |= 1 << e
                        todo.discard(e)
                        progress = True
                        break
        return not todo

    def _ullmann_sets(self, formed, aryl_free, S):
        T = self.T
        mask = [e not in formed for e in range(self.E)]
        cand = [e for e in aryl_free if e not in S]
        if not self.allow_ullmann:
            return [()]
        out = []
        if T.periodic:
            for m in range(1, self.max_ullmann + 1):
                for U in itertools.combinations(cand, m):
                    if self._linear_chain(mask, U):
                        out.append(U)
            return out
        # finite: bridges of the post-Ullmann precursor
        G = nx.MultiGraph()
        G.add_nodes_from(range(T.n))
        for i, (u, v, _) in enumerate(T.edges):
            if mask[i]:
                G.add_edge(u, v, key=i)
        bridges = set()
        for u, v in nx.bridges(nx.Graph(G)):
            for i in cand:
                a, b, _ = T.edges[i]
                if {a, b} == {u, v}:
                    bridges.add(i)
        bridges = sorted(bridges)
        if self.ullmann_equal_halves:
            # large targets: keep cuts into two equal-sized halves (homo-coupling candidates only)
            keep = []
            for i in bridges:
                m2 = list(mask)
                m2[i] = False
                comp, k = T.components(m2)
                if k == 2 and comp.count(0) * 2 == T.n:
                    keep.append(i)
            bridges = keep
        if not self.require_ullmann:
            out.append(())
        for k in range(1, self.max_ullmann + 1):
            out.extend(itertools.combinations(bridges, k))
        return out

    def _linear_chain(self, mask, U):
        """Ribbon: removing U leaves |U| finite components (monomers), each with exactly two
        Ullmann ends, chained into one cycle of the quotient that winds once (a linear polymer)."""
        T = self.T
        m2 = list(mask)
        for e in U:
            m2[e] = False
        comp, k = T.components(m2)
        if k != len(U):
            return False
        p, ok = T.potentials(m2)
        if not ok:
            return False
        ends = [[] for _ in range(k)]
        for e in U:
            u, v, o = T.edges[e]
            ends[comp[u]].append((e, u, v, p[u] + o - p[v]))
            ends[comp[v]].append((e, v, u, -(p[u] + o - p[v])))
        if any(len(x) != 2 for x in ends):
            return False
        # walk the cycle
        c0 = comp[T.edges[U[0]][0]]
        c, e_in, W, steps = c0, None, 0, 0
        while True:
            nxt = [x for x in ends[c] if x[0] != e_in] if e_in is not None else ends[c][:1]
            if not nxt:
                return False
            e, a, b, w = nxt[0]
            W += w
            steps += 1
            c, e_in = comp[b], e
            if c == c0:
                break
            if steps > k:
                return False
        return steps == k and abs(W) == 1

    # ---------------------------------------------------------------- materialise
    def materialise(self, rr: RawRoute):
        T = self.T
        formed = set(rr.cdh) | set(rr.me)
        sp3 = [a in rr.methyl_atoms for a in range(T.n)]
        P_edges = [e for i, e in enumerate(T.edges) if i not in formed]
        P = Mol(T.elem, sp3, P_edges, T.periodic)
        monomers, pairs = self._monomers(rr, formed, sp3)
        self.last_pairs = pairs
        return P, monomers

    def _monomers(self, rr, formed, sp3):
        T = self.T
        ull = set(rr.ull)
        mask = [i not in formed and i not in ull for i in range(self.E)]
        comp, k = T.components(mask)
        p, ok = T.potentials(mask)
        xs = {}
        for e in ull:
            u, v, _ = T.edges[e]
            xs.setdefault(u, 0)
            xs[u] += 1
            xs.setdefault(v, 0)
            xs[v] += 1
        mons = []
        for c in range(k):
            atoms = [a for a in range(T.n) if comp[a] == c]
            idx = {a: i for i, a in enumerate(atoms)}
            elem = ["C"] * len(atoms)
            s3 = [sp3[a] for a in atoms]
            edges = []
            for i, (u, v, o) in enumerate(T.edges):
                if mask[i] and u in idx:
                    edges.append((idx[u], idx[v], 0))
            for a in atoms:
                for _ in range(xs.get(a, 0)):
                    elem.append("X")
                    s3.append(False)
                    edges.append((idx[a], len(elem) - 1, 0))
            mons.append(Mol(elem, s3, edges, False))
        pairs = [(comp[T.edges[e][0]], comp[T.edges[e][1]]) for e in rr.ull]
        return mons, pairs

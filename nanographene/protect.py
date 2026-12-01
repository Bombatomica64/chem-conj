"""Kinetic-protection design for solution-phase ("bottle-able") versions of open-shell nanographenes.

Open-shell PAHs decay through their radical carbons (dimerisation, O2 addition, H abstraction). Isolable
examples (mesityl-protected triangulene, anthenes, zethrenes) put bulky aryl groups on the carbons with the
most unpaired electron density. This module turns that rule into an optimisation:

 1. unpaired-electron density u_i per carbon (Head-Gordon index, u_i = sum_k min(n_k, 2 - n_k) |C_ik|^2,
    from PPP-UHF natural orbitals);
 2. integer program: choose the fewest substituted CH sites so that every CH site with u_i >= TAU is substituted
    or shielded by a substituent on a neighbouring CH (H...H < D_SHIELD: ortho and peri neighbours, covered by the
    ortho-methyls of a mesityl group), with no two substituents on sterically clashing sites (H...H < D_CLASH:
    ortho, peri, bay). Radical density on inner (CC3) carbons is reported separately: no group can go there;
 3. electronic check: attach a twisted aryl ring (phenyl as a stand-in for mesityl; inter-ring hopping
    t cos(theta), theta = 70 deg) at each chosen site and redo PPP-UHF and PPP-CASCI to confirm the ground-state spin,
    y0 and the singlet-triplet gap survive.
"""
import math

import numpy as np
import networkx as nx
from scipy.spatial.distance import pdist, squareform

from ng import Benzenoid, y_from_occ
import ppp

TAU = 0.08          # unpaired electrons per carbon that must be protected
D_SHIELD = 2.6      # Angstrom, H...H distance within which a neighbouring substituent shields a site
D_CLASH = 3.0       # Angstrom, H...H distance below which two bulky aryls cannot both sit
THETA = 70.0        # degrees, aryl twist out of the nanographene plane


class PiMol:
    """General pi system: weighted hopping matrix A (units of |t|), 3D positions, bipartite labels."""

    def __init__(self, A, pos, sub):
        self.A = A; self.pos = pos; self.sub = sub
        self.n = len(A)
        self.nA = int((sub == 0).sum()); self.nB = int((sub == 1).sum())


def from_benzenoid(b):
    pos3 = np.c_[b.pos, np.zeros(b.n)]
    return PiMol(b.A.astype(float), pos3, b.sub.copy())


def unpaired_density(mol, S):
    n = mol.n
    r = ppp.best_uhf(mol, n // 2 + S, n // 2 - S)
    w, C = np.linalg.eigh(r["P"])
    u = (np.minimum(w, 2 - w)[None, :] * C ** 2).sum(1)
    return u, r


def ch_geometry(b):
    ch = [i for i in range(b.n) if b.deg[i] == 2]
    H = []
    for i in ch:
        nb = np.where(b.A[i] > 0)[0]
        v = 2 * b.pos[i] - b.pos[nb].sum(0); v /= np.linalg.norm(v)
        H.append(b.pos[i] + 1.09 * v)
    return ch, np.array(H)


def design(b: Benzenoid, u, tau=TAU, d_shield=D_SHIELD, d_clash=D_CLASH, symmetric=True):
    """symmetric=True adds s_i = s_p(i) for every lattice symmetry p of the molecule (symmetric precursors are far
    easier to make); falls back to the unconstrained optimum if no symmetric placement exists."""
    if symmetric:
        r = _design(b, u, tau, d_shield, d_clash, True)
        free = _design(b, u, tau, d_shield, d_clash, False)
        if r["feasible"]:
            r["n_groups_unconstrained"] = free.get("n_groups")
            return r
        free["symmetric"] = False
        return free
    return _design(b, u, tau, d_shield, d_clash, False)


def _design(b, u, tau, d_shield, d_clash, symmetric):
    from scipy.optimize import milp, LinearConstraint, Bounds
    from precursor import sym_perms
    ch, H = ch_geometry(b)
    m = len(ch)
    D = squareform(pdist(H))
    need = [k for k in range(m) if u[ch[k]] >= tau]
    rows, lo, hi = [], [], []
    for k in need:                      # covered: s_k + sum_{shield neighbours} s_j >= 1
        row = np.zeros(m); row[k] = 1
        row[(D[k] < d_shield) & (np.arange(m) != k)] = 1
        rows.append(row); lo.append(1); hi.append(np.inf)
    for i in range(m):                  # no two substituents on clashing sites
        for j in range(i + 1, m):
            if D[i, j] < d_clash:
                row = np.zeros(m); row[i] = row[j] = 1
                rows.append(row); lo.append(0); hi.append(1)
    if symmetric:
        pos_of = {a: k for k, a in enumerate(ch)}
        for p in sym_perms(b):
            for k, a in enumerate(ch):
                kk = pos_of[int(p[a])]
                if kk != k:
                    row = np.zeros(m); row[k] = 1; row[kk] = -1
                    rows.append(row); lo.append(0); hi.append(0)
    # minimise #groups; tie-break: prefer substituting high-u sites directly
    c = np.ones(m) - 0.01 * np.array([u[i] for i in ch])
    cons = [LinearConstraint(np.array(rows), lo, hi)] if rows else []
    res = milp(c, constraints=cons, integrality=np.ones(m), bounds=Bounds(0, 1))
    if res.status != 0:
        return dict(feasible=False, n_need=len(need), symmetric=symmetric)
    s = np.round(res.x).astype(int)
    sites = [ch[k] for k in range(m) if s[k]]
    covered = set(sites)
    for k in range(m):
        if s[k]:
            covered |= {ch[j] for j in range(m) if D[k, j] < d_shield}
    inner = [i for i in range(b.n) if b.deg[i] == 3]
    u_tot = float(u.sum())
    return dict(feasible=True, symmetric=symmetric, sites=sites, n_groups=len(sites), n_need=len(need),
                u_total=u_tot, u_on_sites=float(u[sites].sum()),
                u_covered=float(sum(u[i] for i in covered)),
                u_inner=float(u[inner].sum()),
                u_max_exposed_CH=float(max([u[i] for i in ch if i not in covered], default=0.0)))


def attach_aryls(b: Benzenoid, sites, theta=THETA):
    """Return a PiMol with a phenyl ring bonded at each site (C-C 1.48 A, twisted by theta)."""
    base = from_benzenoid(b)
    pos = [p for p in base.pos]
    sub = list(base.sub)
    n0 = b.n
    extra = []
    tw = math.cos(math.radians(theta))
    edges = []
    for s in sites:
        nb = np.where(b.A[s] > 0)[0]
        v = 2 * b.pos[s] - b.pos[nb].sum(0); v /= np.linalg.norm(v)
        v3 = np.r_[v, 0.0]
        ipso = np.r_[b.pos[s], 0.0] + 1.48 * v3
        # ring plane spanned by v3 and w (perpendicular in-plane direction rotated out of plane by theta)
        perp = np.array([-v[1], v[0], 0.0])
        w = math.cos(math.radians(theta)) * perp + math.sin(math.radians(theta)) * np.array([0, 0, 1.0])
        centre = ipso + 1.40 * v3
        ring = [centre + 1.40 * (math.cos(a) * (-v3) + math.sin(a) * w) for a in np.radians(np.arange(0, 360, 60))]
        idx0 = len(pos)
        for k, p in enumerate(ring):
            pos.append(p)
            sub.append((1 - base.sub[s]) if k % 2 == 0 else base.sub[s])
        for k in range(6):
            edges.append((idx0 + k, idx0 + (k + 1) % 6, 1.0))
        edges.append((s, idx0, tw))
    n = len(pos)
    A = np.zeros((n, n)); A[:n0, :n0] = base.A
    for i, j, t in edges:
        A[i, j] = A[j, i] = t
    return PiMol(A, np.array(pos), np.array(sub))


def electronic_check(mol: PiMol, S, ncas=10):
    """PPP-UHF y0 (S = 0) and PPP-CASCI ground spin + gap for the (possibly substituted) system."""
    n = mol.n
    out = {}
    lo = ppp.best_uhf(mol, n // 2 + S, n // 2 - S)
    if S == 0:
        out["y0"] = y_from_occ(lo["occ"])[1]
    spins = sorted({max(S - 1, 0), S, S + 1})
    r = ppp.casci(mol, ncas=ncas, spins=spins)
    gs = min(r, key=lambda k: r[k][0])
    nxt = min((k for k in r if k != gs), key=lambda k: r[k][0])
    out.update(S_gs=gs, gap_meV=(r[nxt][0] - r[gs][0]) * 1000, S_next=nxt)
    return out


def carbinol_route(b: Benzenoid, aryl_sites, kmax=4):
    """Solution route check (trityl-type chemistry used for isolable triangulenes and anthenes): the radical carbons
    are carried through the synthesis as sp3 Ar-C(OH) / Ar-C(H) centres, i.e. removed from the pi system, and the
    radical is generated at the end (reductive dehydroxylation, then oxidation with p-chloranil or DDQ). This
    needs a subset of the aryl-bearing sites whose removal leaves a closed-shell Kekule pi system (a perfect
    matching). Returns the smallest such subset or None."""
    import itertools
    G = nx.from_numpy_array(b.A)
    for k in range(1, min(kmax, len(aryl_sites)) + 1):
        for M in itertools.combinations(aryl_sites, k):
            H = G.copy(); H.remove_nodes_from(M)
            if H.number_of_nodes() % 2 == 0 and \
                    2 * len(nx.max_weight_matching(H, maxcardinality=True)) == H.number_of_nodes():
                return list(map(int, M))
    return None

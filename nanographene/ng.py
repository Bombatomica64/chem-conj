"""Core library: benzenoid cells -> carbon graph, Hückel, Kekulé, Lieb, mean-field Hubbard, Hubbard CAS-CI.

Cells are axial hex coordinates (q, r). Hexagons are pointy-top with C-C = 1.42 Å.
Energies of model Hamiltonians are in units of |t| unless stated; T_EV converts to eV.
"""
import math
from functools import lru_cache

import numpy as np

CC = 1.42
CH = 1.09
T_EV = 2.7  # |t| in eV, standard for graphene-like pi systems
SQ3 = math.sqrt(3.0)


def parse_cells(s):
    return tuple(tuple(int(x) for x in c.split(",")) for c in s.split(";"))


def hex_center(q, r):
    return np.array([CC * SQ3 * (q + r / 2.0), CC * 1.5 * r])


class Benzenoid:
    def __init__(self, cells, name=None):
        self.cells = tuple(sorted(cells))
        self.name = name
        self.h = len(self.cells)
        key2idx = {}
        pos, sub = [], []
        hex_atoms = []
        for q, r in self.cells:
            c = hex_center(q, r)
            ring = []
            for k in range(6):
                ang = math.radians(30 + 60 * k)
                p = c + CC * np.array([math.cos(ang), math.sin(ang)])
                key = (round(p[0] * 100), round(p[1] * 100))
                if key not in key2idx:
                    key2idx[key] = len(pos)
                    pos.append(p)
                    sub.append(k % 2)
                ring.append(key2idx[key])
            hex_atoms.append(ring)
        self.pos = np.array(pos)
        self.sub = np.array(sub)
        self.n = len(pos)
        self.hex_atoms = hex_atoms
        A = np.zeros((self.n, self.n))
        for ring in hex_atoms:
            for k in range(6):
                a, b = ring[k], ring[(k + 1) % 6]
                A[a, b] = A[b, a] = 1
        self.A = A
        self.deg = A.sum(1).astype(int)
        self.nA = int((self.sub == 0).sum())
        self.nB = int((self.sub == 1).sum())
        self.nH = int((self.deg == 2).sum())

    @property
    def formula(self):
        return f"C{self.n}H{self.nH}"

    def h_positions(self):
        out = []
        for i in np.where(self.deg == 2)[0]:
            nb = np.where(self.A[i] > 0)[0]
            v = 2 * self.pos[i] - self.pos[nb].sum(0)
            v /= np.linalg.norm(v)
            out.append(self.pos[i] + CH * v)
        return np.array(out)

    def xyz(self):
        hs = self.h_positions()
        lines = [f"C {p[0]:.5f} {p[1]:.5f} 0.0" for p in self.pos]
        lines += [f"H {p[0]:.5f} {p[1]:.5f} 0.0" for p in hs]
        return lines

    def bay_features(self):
        """Count fjords/coves via boundary hexagon geometry: an empty cell adjacent to >=3
        occupied hexagons in a row marks a bay (2), cove (3) or fjord (4). Returns max occupied
        neighbours of any empty cell (3=bay-ish, 4=cove, 5=fjord: steric H-H clash)."""
        s = set(self.cells)
        DIRS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
        worst = 0
        empties = {(q + dq, r + dr) for q, r in s for dq, dr in DIRS} - s
        for e in empties:
            occ = [((e[0] + dq, e[1] + dr) in s) for dq, dr in DIRS]
            worst = max(worst, sum(occ))
        return worst


# ---------------------------------------------------------------- Hückel / graph
def huckel(b: Benzenoid, tol=1e-6):
    w, v = np.linalg.eigh(-b.A)  # E = -t*A with t=1 (alpha=0, beta=-1)
    nzero = int((np.abs(w) < tol).sum())
    ne = b.n
    homo = w[ne // 2 - 1]
    lumo = w[ne // 2]
    if ne % 2 == 1:  # odd: SOMO
        gap = 0.0
    else:
        gap = float(lumo - homo)
    # Kekulé count: det(A) = (-1)^(n/2) K^2 for benzenoids
    if nzero > 0 or ne % 2:
        K = 0
    else:
        K = int(round(math.sqrt(abs(np.prod(w)))))
    return dict(w=w, v=v, nullity=nzero, gap=gap, K=K)


def max_matching_deficiency(b: Benzenoid):
    import networkx as nx
    G = nx.from_numpy_array(b.A)
    m = nx.max_weight_matching(G, maxcardinality=True)
    return b.n - 2 * len(m)


# ------------------------------------------------------------- Clar / sextet counts
def _matching_number(A, keep):
    import networkx as nx
    idx = np.where(keep)[0]
    G = nx.from_numpy_array(A[np.ix_(idx, idx)])
    return len(nx.max_weight_matching(G, maxcardinality=True)), len(idx)


def clar_numbers(b: Benzenoid, max_rad=2):
    """Return dict r -> max number of Clar sextets in a structure with r unpaired electrons
    (r = 0 closed-shell Kekulé, r = 2 diradical form). Brute force over disjoint hexagon sets."""
    rings = [frozenset(x) for x in b.hex_atoms]
    hcount = len(rings)
    best = {}
    # enumerate independent sets of hexagons (vertex-disjoint)
    order = list(range(hcount))

    def rec(i, chosen, used):
        yield chosen
        for j in range(i, hcount):
            if not (rings[order[j]] & used):
                yield from rec(j + 1, chosen + [order[j]], used | rings[order[j]])

    min_def = None
    sets = list(rec(0, [], frozenset()))
    sets.sort(key=len, reverse=True)
    for S in sets:
        used = set().union(*[rings[j] for j in S]) if S else set()
        keep = np.ones(b.n, bool)
        keep[list(used)] = False
        m, nn = _matching_number(b.A, keep)
        deficiency = nn - 2 * m
        for r in range(0, max_rad + 1, 1):
            # exactly r unpaired: need a matching leaving r unmatched -> drop (r - deficiency)/2 edges
            if deficiency <= r and (deficiency - r) % 2 == 0 and m >= (r - deficiency) // 2:
                if r not in best or len(S) > best[r]:
                    best[r] = len(S)
    return best


# ------------------------------------------------------------- mean-field Hubbard
def mf_hubbard(b: Benzenoid, U=1.2, nup=None, ndn=None, maxit=3000, tol=1e-9, mix=0.5,
               guess="afm", seed=0):
    """Unrestricted mean-field Hubbard, half filling. Returns energy (units t), spin
    densities, natural-orbital occupations of the total density matrix, etc."""
    n = b.n
    if nup is None:
        nup = (n + 1) // 2 if b.nA >= b.nB else n // 2
        nup = max(nup, n - nup)
    if ndn is None:
        ndn = n - nup
    H0 = -b.A
    rng = np.random.default_rng(seed)
    if guess == "afm":
        s = np.where(b.sub == 0, 1.0, -1.0)
        if b.nB > b.nA:
            s = -s
        nu = 0.5 + 0.3 * s
        nd = 0.5 - 0.3 * s
    else:
        nu = 0.5 + 0.1 * rng.standard_normal(n)
        nd = 0.5 + 0.1 * rng.standard_normal(n)
    for it in range(maxit):
        wu, vu = np.linalg.eigh(H0 + U * np.diag(nd))
        wd, vd = np.linalg.eigh(H0 + U * np.diag(nu))
        Pu = vu[:, :nup] @ vu[:, :nup].T
        Pd = vd[:, :ndn] @ vd[:, :ndn].T
        nu_new, nd_new = np.diag(Pu).copy(), np.diag(Pd).copy()
        d = max(np.abs(nu_new - nu).max(), np.abs(nd_new - nd).max())
        nu = mix * nu + (1 - mix) * nu_new
        nd = mix * nd + (1 - mix) * nd_new
        if d < tol:
            break
    E = wu[:nup].sum() + wd[:ndn].sum() - U * (nu * nd).sum()
    m = 0.5 * (nu - nd)
    occ = np.sort(np.linalg.eigvalsh(Pu + Pd))[::-1]
    # Spin contamination <S^2>
    Sz = 0.5 * (nup - ndn)
    S2 = Sz * (Sz + 1) + ndn - np.trace(Pu @ Pd)
    homo = max(wu[nup - 1], wd[ndn - 1] if ndn > 0 else -np.inf)
    lumo = min(wu[nup], wd[ndn])
    return dict(E=E, m=m, occ=occ, S2=S2, Pu=Pu, Pd=Pd, converged=d < 1e-6, it=it, nup=nup,
                ndn=ndn, qp_gap=float(lumo - homo))


def y_from_occ(occ, k=0):
    """Diradical characters from natural orbital occupations (sorted descending).
    y_k = occupation of LUNO+k (simple NO definition) and Yamaguchi PUHF formula."""
    n = len(occ)
    nocc = n // 2
    luno = occ[nocc + k]
    hono = occ[nocc - 1 - k]
    T = (hono - luno) / 2.0
    y_pu = 1 - 2 * T / (1 + T * T)
    return float(luno), float(max(0.0, y_pu))


# -------------------------------------------------------------- Hubbard CAS-CI
def hubbard_cas(b: Benzenoid, U=1.2, ncas=10, nroots=6, orbs=None):
    """Exact diagonalisation of the Hubbard model in an active space of `ncas` Hückel orbitals
    around the Fermi level (core doubly occupied, mean-field embedded). Returns lowest energy per
    total spin S found among nroots and S quantum numbers."""
    from pyscf import fci

    w, v = np.linalg.eigh(-b.A) if orbs is None else orbs
    n = b.n
    ne = n  # half filling
    ncas = min(ncas, n)
    nmid = n // 2
    lo = max(0, nmid - ncas // 2)
    if n % 2 == 1:
        lo = max(0, (n - ncas) // 2)
    hi = lo + ncas
    core = v[:, :lo]
    act = v[:, lo:hi]
    ncore = lo
    nel_act = ne - 2 * ncore
    rho_core = (core ** 2).sum(1)  # per spin
    # core energy
    h0 = -b.A
    Ecore = 2 * np.einsum("ic,ij,jc->", core, h0, core) + U * (rho_core ** 2).sum()
    h1 = act.T @ (h0 + U * np.diag(rho_core)) @ act
    eri = U * np.einsum("ip,iq,ir,is->pqrs", act, act, act, act, optimize=True)
    Slist = sorted({(nel_act % 2) * 0.5 + k for k in range(4)})
    sol = spin_resolved_fci(h1, eri, ncas, nel_act, Slist)
    res = {S: (e + Ecore, S * (S + 1)) for S, (e, c, ne_) in sol.items()}
    return res


def spin_resolved_fci(h1, eri, ncas, nel, S_list, nroots_max=12):
    """Lowest eigenstate of each total spin S, without spin-penalty tricks (PySCF's fix_spin_ was found to land
    on wrong states here). In the sector Sz = S, eigenstates have S' >= S; we compute increasing numbers of roots,
    measure <S^2> of each, and keep the lowest root whose S' == S. Returns {S: (E, civec, nelec)}."""
    from pyscf import fci
    out = {}
    for S in S_list:
        twoS = int(round(2 * S))
        na, nb = (nel + twoS) // 2, (nel - twoS) // 2
        if nb < 0 or na > ncas or (nel + twoS) % 2:
            continue
        found = None
        nroots = 3
        while found is None and nroots <= nroots_max:
            solver = fci.direct_spin0.FCI() if twoS == 0 else fci.direct_spin1.FCI()
            solver.conv_tol = 1e-10
            solver.max_cycle = 300
            e, c = solver.kernel(h1, eri, ncas, (na, nb), nroots=nroots)
            e = np.atleast_1d(e); c = c if isinstance(c, list) else [c]
            for ek, ck in sorted(zip(e, c), key=lambda t: t[0]):
                ss = fci.spin_op.spin_square0(ck, ncas, (na, nb))[0]
                if abs(ss - S * (S + 1)) < 0.05:
                    found = (float(ek), ck, (na, nb))
                    break
            nroots += 3
        if found is not None:
            out[S] = found
    return out


def ground_spin_cas(res):
    S = min(res, key=lambda k: res[k][0])
    return S


# ------------------------------------------------------------- exact Clar numbers by ILP
def clar_ilp(b: Benzenoid, k=0):
    """Maximum number of Clar sextets over structures with exactly k unpaired pi electrons (k = 0: Kekule /
    Clar number; k = 2: diradical form). Exact integer program (scipy HiGHS):
      max sum r_f  s.t. for every carbon v: sum_{e∋v} x_e + sum_{f∋v} r_f + u_v = 1,  sum u_v = k,
      x, r, u binary. Returns None if infeasible."""
    from scipy.optimize import milp, LinearConstraint, Bounds
    n = b.n
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if b.A[i, j]]
    ne, nf = len(edges), len(b.hex_atoms)
    nvar = ne + nf + n
    Aeq = np.zeros((n + 1, nvar))
    for e, (i, j) in enumerate(edges):
        Aeq[i, e] = Aeq[j, e] = 1
    for f, ring in enumerate(b.hex_atoms):
        for v in ring:
            Aeq[v, ne + f] = 1
    for v in range(n):
        Aeq[v, ne + nf + v] = 1
        Aeq[n, ne + nf + v] = 1
    rhs = np.ones(n + 1); rhs[n] = k
    c = np.zeros(nvar); c[ne:ne + nf] = -1
    res = milp(c, constraints=LinearConstraint(Aeq, rhs, rhs), integrality=np.ones(nvar),
               bounds=Bounds(0, 1))
    if res.status != 0:
        return None
    return int(round(-res.fun))

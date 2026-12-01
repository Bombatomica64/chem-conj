"""Methyl-route precursor sketch. On Au(111), an ortho-methyl group on an aryl ring closes onto a
neighbouring aryl C-H to form a new six-membered ring; after dehydrogenation the former methyl carbon is a
zigzag-edge CH of the product (Clar's goblet, rhombenes and pi-extended triangulene were made this way).
So a closed-shell precursor exists if removing the would-be methyl carbons M (edge CH sites, degree 2)
leaves a pi system with a perfect matching (a Kekulé structure). We search for the smallest such M,
preferring sets that are symmetric and sit on high spin-density sites."""
import itertools
import math
import networkx as nx
import numpy as np
from ng import Benzenoid


def sym_perms(b):
    """Atom permutations for the lattice symmetries that map the molecule onto itself."""
    c = b.pos.mean(0)
    P = b.pos - c
    perms = []
    for k in range(6):
        for refl in (False, True):
            a = math.radians(60 * k)
            R = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
            Q = P @ (np.diag([1, -1]) if refl else np.eye(2)).T @ R.T
            D = np.linalg.norm(Q[:, None, :] - P[None, :, :], axis=2)
            j = D.argmin(1)
            if np.all(D[np.arange(b.n), j] < 0.05):
                perms.append(j)
    return perms


def has_pm(G, removed):
    H = G.copy(); H.remove_nodes_from(removed)
    if H.number_of_nodes() % 2:
        return False
    return len(nx.max_weight_matching(H, maxcardinality=True)) * 2 == H.number_of_nodes()


def methyl_sites(b: Benzenoid, m=None, kmax=4):
    G = nx.from_numpy_array(b.A)
    edge = [i for i in range(b.n) if b.deg[i] == 2]
    perms = sym_perms(b)
    w = np.abs(m) if m is not None else np.zeros(b.n)
    for k in range(1, kmax + 1):
        sols = []
        for M in itertools.combinations(edge, k):
            if not has_pm(G, M):
                continue
            Ms = set(M)
            symm = sum(1 for p in perms if set(p[list(M)]) == Ms)
            # each methyl carbon keeps one bond (to its aryl) and forms the other by ring closure;
            # require both neighbours to be ring carbons of degree 3 or 2 (always true for edge CH)
            sols.append((symm, float(w[list(M)].sum()), M))
        if sols:
            sols.sort(key=lambda t: (-t[0], -t[1]))
            return dict(k=k, n_solutions=len(sols), best=list(map(int, sols[0][2])),
                        best_symmetry=sols[0][0], n_symops=len(perms))
    return None

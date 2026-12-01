"""Check that a chemical graph (connected, every vertex degree <= 4) has Mostar index 5.

Problem 9 of Alizadeh, Bašić, Damnjanović, Došlić, Pisanski, Stevanović, Xu,
"Solving the Mostar index inverse problem" (arXiv:2312.13083; J. Math. Chem. 62 (2024) 1079-1093):
"Is p = 5 the only nonnegative integer greater than one not realizable by chemical graphs?"
They showed every other p >= 2 is realized by a chemical graph.

This 11-vertex graph (graph6 JCOfBaKFAT?) realizes 5, so the answer is no. It is the smallest
chemical example recorded in this repository. It is not the first answer: Kerem Özdemir,
"A chemical graph with Mostar index 5", 27 October 2026, Zenodo 10.5281/zenodo.23685991,
gave two chemical graphs on 13 vertices.

The paper's search returned ten graphs on 11 vertices with Mostar index 5 and did not list
them. It remarks that the examples it found have maximum degree 5. This repository's search
finds ten such graphs, matching that count; nine have maximum degree 5 and this one has
maximum degree 4. That contradicts the remark only as an inference from the counts.

Mo(G) = sum over edges uv of |n_u - n_v|, where n_u = #vertices strictly closer to u than to v.
Pure Python, no dependencies: python3 verify_mostar5.py
"""
from collections import deque

# 11 vertices, 19 edges (graph6: JCOfBaKFAT?)
EDGES = [(0, 3), (0, 6), (0, 8), (1, 4), (1, 6), (1, 7), (1, 10), (2, 5), (2, 6), (2, 7),
         (3, 7), (3, 9), (4, 8), (4, 9), (4, 10), (5, 8), (5, 9), (6, 10), (8, 10)]

n = 1 + max(max(e) for e in EDGES)
adj = {v: set() for v in range(n)}
for u, v in EDGES:
    assert u != v and v not in adj[u], "simple graph"
    adj[u].add(v); adj[v].add(u)


def bfs(s):
    d = {s: 0}; q = deque([s])
    while q:
        x = q.popleft()
        for y in adj[x]:
            if y not in d:
                d[y] = d[x] + 1; q.append(y)
    return d


dist = {v: bfs(v) for v in range(n)}
assert all(len(dist[v]) == n for v in range(n)), "connected"
deg = {v: len(adj[v]) for v in range(n)}
assert max(deg.values()) <= 4, "chemical: max degree <= 4"

mo = 0
for u, v in EDGES:
    nu = sum(1 for w in range(n) if dist[u][w] < dist[v][w])
    nv = sum(1 for w in range(n) if dist[v][w] < dist[u][w])
    mo += abs(nu - nv)
    if nu != nv:
        print(f"edge {u}-{v}: n_u={nu} n_v={nv} contributes {abs(nu - nv)}")
print(f"n={n} vertices, m={len(EDGES)} edges, degrees={sorted(deg.values())}")
print(f"Mostar index = {mo}")
assert mo == 5
print("Verified: a chemical graph with Mostar index 5 exists.")

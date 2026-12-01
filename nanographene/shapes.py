"""Known benzenoids used for validation, built row by row.
rows(spec): spec is a list of (x_start, count) from bottom row upward; x in units of the
hex width; row r cells sit at x = q + r/2."""
from fractions import Fraction


def rows(spec):
    cells = []
    for r, (x0, cnt) in enumerate(spec):
        for k in range(cnt):
            x = Fraction(x0) + k
            q = x - Fraction(r, 2)
            assert q.denominator == 1, (r, x0)
            cells.append((int(q), r))
    return tuple(cells)


def triangulene(n):
    return tuple((q, r) for r in range(n) for q in range(n - r))


def rhombene(n):
    return tuple((q, r) for q in range(n) for r in range(n))


def anthene(k):  # k anthracene units peri-fused: rows 3,2,3,2,3...
    spec = []
    for i in range(2 * k - 1):
        spec.append((0, 3) if i % 2 == 0 else (Fraction(1, 2), 2))
    return rows(spec)


def peri_acene(n):  # two n-acenes peri-fused: rows n, n-1, n
    return rows([(0, n), (Fraction(1, 2), n - 1), (0, n)])


def acene(n):
    return rows([(0, n)])


def clars_goblet():
    # bowtie: upright and inverted [3]triangulene sharing the apex hexagon, C38H18
    return rows([(0, 3), (Fraction(1, 2), 2), (1, 1), (Fraction(1, 2), 2), (0, 3)])


KNOWN = {
    "benzene": rows([(0, 1)]),
    "phenalenyl": triangulene(2),
    "pentacene": acene(5),
    "[3]triangulene": triangulene(3),
    "[4]triangulene": triangulene(4),
    "[5]triangulene": triangulene(5),
    "Clar's goblet": clars_goblet(),
    "bisanthene": anthene(2),
    "teranthene": anthene(3),
    "quarteranthene": anthene(4),
    "peri-tetracene": peri_acene(4),
    "peri-pentacene": peri_acene(5),
    "[3]rhombene": rhombene(3),
    "[4]rhombene": rhombene(4),
    "[5]rhombene": rhombene(5),
}

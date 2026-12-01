"""Enumerate benzenoids (simply connected polyhexes) with h hexagons, up to symmetry.

Cells use axial coordinates (q, r) on the hexagonal lattice. A benzenoid is stored as a
canonical sorted tuple of cells. Output: one line per benzenoid, cells as "q,r;q,r;...".
"""
import sys

DIRS = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]


def syms(cells):
    # 12 symmetries of the hexagonal lattice in cube coords (x=q, z=r, y=-q-r)
    out = []
    for q, r in cells:
        pass
    res = []
    for rot in range(6):
        for refl in (False, True):
            pts = []
            for q, r in cells:
                x, z = q, r
                y = -x - z
                if refl:
                    x, z = z, x
                    y = -x - z
                for _ in range(rot):
                    x, y, z = -z, -x, -y
                pts.append((x, z))
            res.append(pts)
    return res


def canon(cells):
    best = None
    for pts in syms(cells):
        mq = min(p[0] for p in pts)
        mr = min(p[1] for p in pts)
        t = tuple(sorted((p[0] - mq, p[1] - mr) for p in pts))
        if best is None or t < best:
            best = t
    return best


def has_hole(cells):
    s = set(cells)
    qs = [c[0] for c in cells]
    rs = [c[1] for c in cells]
    q0, q1, r0, r1 = min(qs) - 1, max(qs) + 1, min(rs) - 1, max(rs) + 1
    start = (q0, r0)
    seen = {start}
    stack = [start]
    while stack:
        q, r = stack.pop()
        for dq, dr in DIRS:
            n = (q + dq, r + dr)
            if n in seen or n in s:
                continue
            if not (q0 <= n[0] <= q1 and r0 <= n[1] <= r1):
                continue
            seen.add(n)
            stack.append(n)
    empty = (q1 - q0 + 1) * (r1 - r0 + 1) - len(s)
    return len(seen) != empty


def grow(prev):
    nxt = set()
    for b in prev:
        s = set(b)
        cand = set()
        for q, r in b:
            for dq, dr in DIRS:
                n = (q + dq, r + dr)
                if n not in s:
                    cand.add(n)
        for n in cand:
            nxt.add(canon(list(b) + [n]))
    return nxt


def enumerate_all(hmax):
    """Return dict h -> list of hole-free benzenoids. Growth keeps holed polyhexes too,
    so that every hole-free polyhex is reached."""
    level = {((0, 0),)}
    out = {1: sorted(level)}
    for h in range(2, hmax + 1):
        level = grow(level)
        out[h] = sorted(b for b in level if not has_hole(b))
        print(f"h={h}: polyhexes={len(level)} benzenoids={len(out[h])}", file=sys.stderr)
    return out


if __name__ == "__main__":
    hmax = int(sys.argv[1])
    res = enumerate_all(hmax)
    with open(sys.argv[2], "w") as f:
        for h in range(1, hmax + 1):
            for b in res[h]:
                f.write(f"{h} " + ";".join(f"{q},{r}" for q, r in b) + "\n")

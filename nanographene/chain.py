"""S = 1 spin-chain screen: which ways of linking an S = 1 nanographene into a 1D chain give a robust
antiferromagnetic Haldane chain?

For a unit with CH sites a, b, a chain ... -[unit]-b—a-[unit]-b—a- ... is joined by single C-C bonds (as in
the triangulene chains of Mishra et al., Nature 2021, made by Ullmann-type coupling on Au(111)).
 1. Lieb's theorem fixes the sign: if a and b are on the same sublattice type (both majority or both
    minority), each link flips the next unit's sublattice and the coupling is antiferromagnetic (chain S_tot = 0,
    Haldane phase). Otherwise it is ferromagnetic.
 2. The exchange J of the b—a link comes from the dimer: Hubbard exact diagonalisation (U = 1.2|t|) in a
    CAS(10,10) gives E(S=0), E(S=1), E(S=2); for two S = 1 spins E1 - E0 = J and E2 - E1 = 2J
    (Lande interval rule, reported as a check that the units behave as S = 1 spins).
 3. Geometry: the next unit is placed so the b—a bond is 1.48 A along both C-H directions (rotation or flip),
    the transformation is repeated to build 6 units, and chains with overlapping units or H...H < 1.7 A between
    units are flagged (a twist would then reduce J roughly as cos^2 of the twist angle).
 4. Haldane gap ~ 0.41 J (S = 1 Heisenberg chain).
Validation: [3]triangulene dimer linked through minority-sublattice carbons, measured E(T) - E(S) = 14 meV
(Mishra et al., Angew. Chem. 2020).

usage: python chain.py [SCAN_DIR]
"""
import os
import sys
import json
import itertools
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "4")
import numpy as np
from scipy.spatial.distance import cdist

from ng import Benzenoid, parse_cells, hubbard_cas, T_EV
from shapes import KNOWN
from precursor import sym_perms

U = 1.2
BOND = 1.48
HALDANE = 0.4105
J_EXP_TRI = 14.0     # meV, triangulene dimer linked through minority carbons (Mishra et al., Angew. Chem. 2020)
CAL = 1.0            # set in main from the triangulene validation


class Mol:
    def __init__(self, A, pos, sub):
        self.A, self.pos, self.sub, self.n = A, pos, sub, len(A)


def ch_dir(b, i):
    nb = np.where(b.A[i] > 0)[0]
    v = 2 * b.pos[i] - b.pos[nb].sum(0)
    return v / np.linalg.norm(v)


def h_pos(b, skip):
    return np.array([b.pos[i] + 1.09 * ch_dir(b, i) for i in range(b.n) if b.deg[i] == 2 and i not in skip])


def transform(b, x, y, flip):
    """Return (R, t) so that unit2 = R @ p + t has site y bonded to site x of unit1 (unit1 in its own frame)."""
    dx = ch_dir(b, x)
    dy = ch_dir(b, y)
    F = np.diag([1.0, -1.0]) if flip else np.eye(2)
    dyF = F @ dy
    target = -dx                         # unit2's C-H at y must point back to unit1
    ang = np.arctan2(target[1], target[0]) - np.arctan2(dyF[1], dyF[0])
    Rr = np.array([[np.cos(ang), -np.sin(ang)], [np.sin(ang), np.cos(ang)]])
    R = Rr @ F
    t = b.pos[x] + BOND * dx - R @ b.pos[y]
    return R, t


def dimer(b, x, y, flip):
    R, t = transform(b, x, y, flip)
    n = b.n
    A = np.zeros((2 * n, 2 * n)); A[:n, :n] = b.A; A[n:, n:] = b.A
    A[x, n + y] = A[n + y, x] = 1.0
    pos = np.vstack([b.pos, b.pos @ R.T + t])
    return Mol(A, pos, None), R, t


def geometry_ok(b, a, bb, flip, nunits=12):
    """Build a chain where unit k+1 attaches its site a to site bb of unit k. Check overlap and H clashes."""
    R, t = transform(b, bb, a, flip)
    units = [b.pos.copy()]
    Hs = [h_pos(b, {a, bb})]
    M_R, M_t = np.eye(2), np.zeros(2)
    for k in range(1, nunits):
        M_R, M_t = M_R @ R, M_R @ t + M_t
        units.append(b.pos @ M_R.T + M_t)
        Hs.append(h_pos(b, {a, bb}) @ M_R.T + M_t)
    minCC, minHH = 9.0, 9.0
    for i, j in itertools.combinations(range(nunits), 2):
        D = cdist(units[i], units[j])
        if j == i + 1:
            D = D.copy(); D[D < BOND + 0.01] = 9  # the link bond itself
        minCC = min(minCC, D.min())
        minHH = min(minHH, cdist(Hs[i], Hs[j]).min())
    ends = units[-1].mean(0) - units[0].mean(0)
    straightness = np.linalg.norm(ends) / sum(np.linalg.norm(units[k + 1].mean(0) - units[k].mean(0)) for k in range(nunits - 1))
    return dict(minCC=float(minCC), minHH=float(minHH), straight=float(straightness),
                overlap=bool(minCC < 2.3), clash=bool(minHH < 1.7))


def twist_needed(b, a, bb, flip, dmin=2.0):
    """Smallest twist (deg) of the next unit about the link bond that keeps every inter-unit H...H >= dmin
    (3D). Superexchange through the link scales as cos^2(twist)."""
    R, t = transform(b, bb, a, flip)
    H1 = h_pos(b, {a, bb}); H1 = np.c_[H1, np.zeros(len(H1))]
    H2 = h_pos(b, {a, bb}) @ R.T + t; H2 = np.c_[H2, np.zeros(len(H2))]
    p0 = np.r_[b.pos[bb], 0.0]
    axis = np.r_[ch_dir(b, bb), 0.0]
    for th in range(0, 91, 5):
        c, s_ = np.cos(np.radians(th)), np.sin(np.radians(th))
        K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
        Rot = np.eye(3) + s_ * K + (1 - c) * K @ K
        H2r = (H2 - p0) @ Rot.T + p0
        if cdist(H1, H2r).min() >= dmin:
            return th
    return 90


def exchange(b, x, y, flip, ncas=10):
    m, _, _ = dimer(b, x, y, flip)
    r = hubbard_cas(m, U, ncas=ncas)
    E = {S: v[0] for S, v in r.items()}
    J1 = (E[1.0] - E[0.0]) * T_EV * 1000
    J2 = (E[2.0] - E[1.0]) * T_EV * 1000 / 2 if 2.0 in E else float("nan")
    gs = min(E, key=E.get)
    return dict(J_meV=J1, J_from_quintet_meV=J2, S_gs=gs)


def site_classes(b):
    """Group CH sites into symmetry orbits; return one representative per orbit."""
    perms = sym_perms(b)
    ch = [i for i in range(b.n) if b.deg[i] == 2]
    seen, reps = set(), []
    for i in ch:
        if i in seen:
            continue
        orb = {int(p[i]) for p in perms}
        seen |= orb
        reps.append((i, sorted(orb)))
    return reps


def screen_unit(name, cells, ncas=10):
    b = Benzenoid(cells, name)
    maj = 0 if b.nA > b.nB else 1
    ch = [i for i in range(b.n) if b.deg[i] == 2]
    reps = site_classes(b)
    rows = []
    # every chain = (a, bb, flip): unit k+1 attaches its site a to site bb of unit k.
    # Up to symmetry we can fix bb to orbit representatives; a runs over all CH sites != bb.
    for bb, _ in reps:
        for a in ch:
            if a == bb:
                continue
            for flip in (False, True):
                same = b.sub[a] == b.sub[bb]
                g = geometry_ok(b, a, bb, flip)
                if g["overlap"]:
                    continue
                rows.append(dict(a=a, b=bb, flip=flip, afm=bool(same),
                                 a_major=bool(b.sub[a] == maj), b_major=bool(b.sub[bb] == maj), **g))
    # exchange only depends on the bond (bb of unit k, a of unit k+1, orientation): compute once per bond
    cache = {}
    for r in rows:
        r["twist_deg"] = twist_needed(b, r["a"], r["b"], r["flip"])
        if not (r["afm"] and r["straight"] > 0.3 and r["twist_deg"] <= 60):
            r.update(J_meV=None, J_from_quintet_meV=None, S_gs=None, haldane_gap_meV=None)
            continue
        key = (r["b"], r["a"], r["flip"])
        if key not in cache:
            cache[key] = exchange(b, r["b"], r["a"], r["flip"], ncas)
        r.update(cache[key])
        r["lande_ratio"] = r["J_from_quintet_meV"] / r["J_meV"] if r["J_meV"] else None
        r["heisenberg_S1"] = bool(r["lande_ratio"] is not None and abs(r["lande_ratio"] - 1) < 0.3)
        r["J_eff_meV"] = r["J_meV"] * np.cos(np.radians(r["twist_deg"])) ** 2
        r["J_cal_meV"] = r["J_eff_meV"] * CAL
        r["haldane_gap_meV"] = HALDANE * r["J_cal_meV"] if (r["afm"] and r["heisenberg_S1"] and r["J_meV"] > 0) else None
    return b, rows


def validate_triangulene():
    b = Benzenoid(KNOWN["[3]triangulene"], "[3]triangulene")
    maj = 0 if b.nA > b.nB else 1
    ch = [i for i in range(b.n) if b.deg[i] == 2]
    out = []
    for x, _ in site_classes(b):
        for y in ch:
            for flip in (False, True):
                if b.sub[x] != b.sub[y]:
                    continue
                m, R, t = dimer(b, x, y, flip)
                D = cdist(b.pos, b.pos @ R.T + t); D[x, y] = 9
                if D.min() < 2.3:
                    continue
                e = exchange(b, x, y, flip)
                out.append(dict(x=x, y=y, flip=flip, minority=bool(b.sub[x] != maj), **e))
    return out


if __name__ == "__main__":
    SCAN = sys.argv[1] if len(sys.argv) > 1 else "scan_out/h15"
    val = validate_triangulene()
    mino = [v for v in val if v["minority"]]
    best = max(mino, key=lambda v: v["J_meV"])
    btri = Benzenoid(KNOWN["[3]triangulene"])
    tw = twist_needed(btri, best["y"], best["x"], best["flip"])
    J_model = best["J_meV"] * np.cos(np.radians(tw)) ** 2      # same twist model as the chains
    CAL = J_EXP_TRI / J_model
    globals()["CAL"] = CAL
    print(f"calibration: minority-linked triangulene dimer, model J = {best['J_meV']:.2f} meV, twist {tw} deg -> "
          f"{J_model:.2f} meV; experiment 14 meV -> scale x{CAL:.2f}")
    print("triangulene dimers (same-sublattice links):", len(val))
    for v in sorted(val, key=lambda v: -v["J_meV"])[:8]:
        print("  ", v)
    R = json.load(open(f"{SCAN}/rank.json"))
    SH = {r["tag"]: r for r in R["shortlist"]}
    units = [(t, parse_cells(SH[t]["cells"])) for t in R["top"] if SH[t]["cls"] == "highspin"]
    units.append(("[3]triangulene", KNOWN["[3]triangulene"]))
    res = {"validation": val, "units": {}}
    for name, cells in units:
        b, rows = screen_unit(name, cells)
        afm = [r for r in rows if r["afm"]]
        ok = [r for r in afm if r.get("haldane_gap_meV") and r["S_gs"] == 0.0]
        print(f"{name}: {len(rows)} non-overlapping chain linkages, {len(afm)} antiferromagnetic, "
              f"{len(ok)} Heisenberg S=1 AFM chains with twist <= 60 deg")
        for r in sorted(ok, key=lambda r: -r["haldane_gap_meV"])[:5]:
            print("   ", {k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items()})
        res["units"][name] = dict(formula=b.formula, rows=rows, cells=";".join(f"{q},{r}" for q, r in cells))
    json.dump(res, open("chain.json", "w"), default=float)

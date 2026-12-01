"""Planner: inverse search -> unique routes -> forward scoring -> ranking.

Score (natural-log scale, higher is better):
    S = ln(fwd_sel) + ln(ull_sel) + 0.25 ln(mean orbit size of the monomers) - 0.7 [volatile monomer]
        + 0.3 [every monomer is in PubChem as Br or I] or + 0.1 [only its parent hydrocarbon is]
fwd_sel   forward-simulated share of the target among ring-closure products of the precursor
ull_sel   statistical Ullmann selectivity: hetero-coupling and head/tail (regio) randomness
symmetry  mean size of atom symmetry classes of the monomer(s); rewards symmetric monomers
volatile  a monomer under 250 g/mol tends to desorb from Au(111) before it couples
Every term is reported separately so a chemist can re-rank by hand.
"""
from __future__ import annotations

import math
import time
from collections import Counter
from dataclasses import dataclass, field

from rdkit import Chem
from rdkit.Chem import Descriptors

from .forward import forward_outcome
from .graph import Mol, glide_quotient, nauty_info, rings_complete
from .inverse import InverseSearch

VOLATILE_MW = 250.0
PUBCHEM_BONUS = 0.3


@dataclass
class PlanRoute:
    """One route. Mol objects are rebuilt on demand from the inverse labeling (search, raw) and can be
    dropped again, so hundreds of thousands of routes fit in memory."""
    target: str
    supercell: str
    search: object
    raw: object
    mkeys: tuple             # sorted nauty keys of the monomers
    n_cdh: int
    n_me: int
    n_ull: int
    n_labelings: int = 1
    fwd: dict = field(default_factory=dict)
    ull_sel: float = 1.0
    ull_note: str = ""
    symmetry: float = 1.0
    volatile: bool = False
    score: float = 0.0
    bound: float = 0.0
    flags: list = field(default_factory=list)
    extra: dict = field(default_factory=dict)
    _cache: dict = field(default_factory=dict, repr=False)

    def _build(self):
        if "mons" not in self._cache:
            P, mons = self.search.materialise(self.raw)
            self._cache.update(P=P, mons=mons, pairs=list(self.search.last_pairs))
        return self._cache

    @property
    def monomers(self):
        return self._build()["mons"]

    @property
    def precursor(self):
        return self._build()["P"]

    @property
    def u_pairs(self):
        return self._build()["pairs"]

    @property
    def monomer_smiles(self):
        if "smiles" not in self.extra:
            self.extra["smiles"] = [m.smiles() for m in self.monomers]
        return self.extra["smiles"]

    def drop(self):
        self._cache.clear()

    @property
    def key(self):
        return self.mkeys


def mean_orbit(m: Mol):
    """Mean size of the exact (nauty) symmetry classes of the H-annotated skeleton."""
    orbits = nauty_info(m)[1]
    return m.n / len(set(orbits))


def x_sites_equivalent(m: Mol):
    orbits = nauty_info(m)[1]
    return len({orbits[i] for i in range(m.n) if m.elem[i] == "X"}) <= 1


def mol_weight(m: Mol):
    c = m.n_carbon()
    h = sum(m.nH(i) for i in range(m.n))
    return 12.011 * c + 1.008 * h + 79.904 * (m.n - c)


def ullmann_selectivity(monomers, periodic, pairs=()):
    """Statistical Ullmann selectivity, assuming every C-X end is equally reactive and monomers are
    mixed in the target's stoichiometry. Finite targets: product over Ullmann bonds of the
    probability that a random pairing of ends joins the right two monomer types
    (2 e_a e_b / E^2 for a hetero bond, e_a^2 / E^2 for a homo bond), times 0.2 if any monomer carries
    two or more halogens (it oligomerises). Ribbons: 1 for symmetry-equivalent ends, 0.25 otherwise."""
    if not monomers:
        return 1.0, ""
    keys = [m.key() for m in monomers]
    nx_ = [sum(1 for e in m.elem if e == "X") for m in monomers]
    if periodic:
        m = monomers[0]
        if len(set(keys)) > 1:
            return 0.1, "copolymer (sequence not controlled)"
        if x_sites_equivalent(m):
            return 1.0, "ditopic, symmetry-equivalent C-X ends"
        return 0.25, "ditopic, inequivalent C-X ends: head/tail regio-random"
    if all(k == 0 for k in nx_):
        return 1.0, "no Ullmann step"
    ends = Counter()
    for k, x in zip(keys, nx_):
        ends[k] += x
    E = sum(ends.values())
    p = 1.0
    for i, j in pairs:
        a, b = keys[i], keys[j]
        p *= (2 * ends[a] * ends[b] if a != b else ends[a] ** 2) / E ** 2
    notes = ["homo-coupling" if len(ends) == 1 else f"hetero-coupling of {len(ends)} monomer types (statistical mixture)"]
    if any(x >= 2 for x in nx_):
        p *= 0.2
        notes.append("multi-halogen monomer in a finite target: competing oligomers")
    return min(p, 1.0), "; ".join(notes)


def x_sites_equivalent_all(monomers):
    return all(x_sites_equivalent(m) for m in monomers if sum(e == "X" for e in m.elem) >= 2)


def target_key(T: Mol, total=None):
    return T.key(total) if T.periodic else T.key()


def plan(name, T: Mol, kmax=2, max_cdh=12, max_methyl=None, max_ullmann=None, max_D=12,
         allow_ullmann=True, fwd_cache=None, log=print, finite_ullmann=2, top_n=25, must=(),
         pubchem="online", kmin=1, glides=True, inverse_budget_s=1800.0, max_routes=2000000):
    """All routes to target T, scored and ranked."""
    t0 = time.time()
    fwd_cache = {} if fwd_cache is None else fwd_cache
    routes = {}
    stats = []
    # quotients to search: translation supercells k, plus glide quotients (mirror + j/2 periods)
    quotients = []
    if T.periodic:
        for k in range(kmin, kmax + 1):
            quotients.append((k, f"T{k}", T.supercell(k)))
        hd = T.__dict__.get("hexdef")
        if hd and glides:
            for j in range(1, 2 * kmax + 1):
                g = glide_quotient(hd[0], hd[1], j)
                if g is not None:
                    quotients.append(((j + 1) // 2, f"G{j}", g))
    else:
        quotients.append((1, "finite", T))
    for k, qname, Tk in quotients:
        if not rings_complete(Tk):
            stats.append({"k": k, "quotient": qname, "skipped": "cell too small for ring perception"})
            continue
        mu = (max_ullmann or k) if T.periodic else (max_ullmann if max_ullmann is not None else finite_ullmann)
        if qname.startswith("G"):
            mu = 1
        big = not T.periodic and T.n > 50 and max_ullmann is None
        if big:
            mu = 1   # large finite targets: one Ullmann cut, homo-dimers only (see README)
        s = InverseSearch(Tk, max_cdh=max_cdh * (k if T.periodic else 1), max_methyl=None if max_methyl is None else max_methyl * k,
                          max_ullmann=mu, max_D=max_D * k, allow_ullmann=allow_ullmann,
                          time_budget_s=inverse_budget_s, max_routes=max_routes,
                          ullmann_equal_halves=big)
        n_hetero_skipped = 0
        for rr in s.iter_raw():
            if not T.periodic and not (rr.cdh or rr.me or rr.ull):
                continue  # the target itself: no reaction
            P, mons = s.materialise(rr)
            mkeys = [m.key() for m in mons]
            if T.periodic and len(set(mkeys)) > 1:
                continue  # homopolymers only
            if big and rr.ull and len(set(mkeys)) > 1:
                n_hetero_skipped += 1
                continue
            # ribbons: translation- and glide-related arrangements of one monomer are one route
            key = tuple(sorted(set(mkeys))) if T.periodic else tuple(sorted(mkeys))
            if key in routes:
                routes[key].n_labelings += 1
                continue
            r = PlanRoute(name, qname, s, rr, key, len(rr.cdh), len(rr.me), len(rr.ull))
            r._cache.update(P=P, mons=mons, pairs=list(s.last_pairs))
            cheap_terms(r, T)
            r.drop()
            routes[key] = r
        stats.append({"k": k, "quotient": qname, **s.stats, "truncated": s.truncated,
                      "symmetry_ops": len(s.ring_perms) + 1, "hetero_ullmann_skipped": n_hetero_skipped})
    log(f"[{name}] inverse: {len(routes)} unique routes in {time.time() - t0:.1f}s  {stats}")
    t1 = time.time()
    ranked, n_fwd = best_first(list(routes.values()), T, fwd_cache, top_n, must, pubchem)
    log(f"[{name}] forward scoring: {n_fwd}/{len(routes)} routes simulated in {time.time() - t1:.1f}s")
    return ranked, stats


FWD_BUDGET_S = 300.0   # wall-clock budget per target for forward scoring (must-routes always run)


def best_first(routes, T, fwd_cache, top_n, must=(), pubchem="online", top_pc=10):
    """Branch and bound in two stages.
    1. Every route gets its cheap terms; since fwd_sel <= 1 the cheap score is an upper bound.
       Routes are forward-simulated in decreasing bound order until the top_n exact scores all beat
       the best remaining bound. Unsimulated routes keep their bound (score_exact False), so ranks
       below top_n are pessimistic. Literature monomers in `must` are always simulated.
    2. The PubChem term (0..PUBCHEM_BONUS) is added in decreasing score order until the top_pc
       final scores beat every remaining score + PUBCHEM_BONUS. Only those finalists are looked up."""
    for r in routes:
        r.score = r.bound
        r.extra["score_exact"] = False
        r.extra["pubchem_term"] = None
    order = sorted(routes, key=lambda r: -r.bound)
    exact = []
    n = 0
    t0 = time.time()
    for r in order:
        if time.time() - t0 > FWD_BUDGET_S:
            for x in routes:
                x.extra["budget_hit"] = True
            break
        if len(exact) >= top_n:
            kth = sorted((x.score for x in exact), reverse=True)[top_n - 1]
            if r.bound < kth - 1e-9:
                break
        score_route(r, T, fwd_cache)
        r.extra["score_exact"] = True
        exact.append(r)
        n += 1
    for r in routes:
        if not r.extra["score_exact"] and any(m in must for m in r.key):
            score_route(r, T, fwd_cache)
            r.extra["score_exact"] = True
            n += 1
    if pubchem != "off":
        _PUBCHEM["mode"] = pubchem
        order = sorted([r for r in routes if r.extra["score_exact"]], key=lambda r: -r.score)
        done = []
        for r in order:
            if len(done) >= top_pc:
                kth = sorted((x.score for x in done), reverse=True)[top_pc - 1]
                if r.score + PUBCHEM_BONUS < kth - 1e-9 and not any(m in must for m in r.key):
                    continue
            pc = pubchem_term(r)
            r.extra["pubchem_term"] = pc
            r.score += pc
            if pc < PUBCHEM_BONUS:
                r.flags.append("monomer not found in PubChem" if pc == 0 else "only the parent hydrocarbon is in PubChem")
            done.append(r)
        # routes not looked up are compared at score + 0 (pessimistic for them, stated in the report)
    ranked = sorted(routes, key=lambda r: (-r.score, len(r.mkeys), r.mkeys))
    for r in ranked[top_n:]:
        r.drop()
    return ranked, n


def cheap_terms(r, T):
    r.ull_sel, r.ull_note = ullmann_selectivity(r.monomers if r.n_ull else [], T.periodic, r.u_pairs)
    r.symmetry = sum(mean_orbit(m) for m in r.monomers) / len(r.monomers)
    mws = [mol_weight(m) for m in r.monomers]
    r.extra["mw"] = mws
    r.volatile = min(mws) < VOLATILE_MW
    r.bound = math.log(max(r.ull_sel, 1e-3)) + 0.25 * math.log(r.symmetry) - 0.7 * r.volatile


def forward_setup(P: Mol, T: Mol, n_mon: int):
    """Precursor graph for the forward run and the matching target key."""
    if not T.periodic:
        return P, None, T.key()
    Pf = P.supercell(2) if n_mon == 1 else P
    total = math.lcm(Pf.n, T.n)
    while total < 3 * Pf.n:
        total *= 2
    return Pf, total, T.key(total)


_PUBCHEM = {"mode": "online"}


def pubchem_on():
    return _PUBCHEM["mode"] != "off"


def pubchem_term(r):
    from .finalists import pubchem_monomer
    info = [pubchem_monomer(m, offline=_PUBCHEM["mode"] == "offline") for m in r.monomers]
    r.extra["pubchem"] = info

    def known(d, hals):
        return any(d.get(h, {}).get("cids") for h in hals)
    if all(known(d, ("Br", "I")) for d in info):
        return PUBCHEM_BONUS
    if all(known(d, ("Br", "I", "H")) for d in info):
        return 0.1
    return 0.0


def score_route(r: PlanRoute, T: Mol, fwd_cache):
    Pf, total, tkey = forward_setup(r.precursor, T, max(1, r.n_ull))
    ck = (Pf.key(total), total)
    if ck not in fwd_cache:
        fwd_cache[ck] = forward_outcome(Pf, None, key_total=total)
    out = fwd_cache[ck]
    prods = out["products"]
    sel = next((p.weight for p in prods if p.key == tkey), 0.0)
    rank = next((i + 1 for i, p in enumerate(prods) if p.key == tkey), None)
    r.fwd = {
        "selectivity": sel,
        "target_rank": rank,
        "n_products": len(prods),
        "pentagon_risk": out["pentagon_risk"],
        "truncated": out["truncated"],
        "competitors": [p for p in prods if p.key != tkey][:4],
        "top": prods[0],
    }
    r.flags = []
    if out["pentagon_risk"]:
        r.flags.append("pentagon side products")
    if r.volatile:
        r.flags.append("volatile monomer")
    if r.ull_sel < 1:
        r.flags.append(r.ull_note)
    if r.n_me:
        r.flags.append("methyl closure: CH2 intermediates may need tip dehydrogenation")
    if sel < 0.5:
        r.flags.append("target is not the major forward product")
    r.score = math.log(max(sel, 1e-3)) + r.bound

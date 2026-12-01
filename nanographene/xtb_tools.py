"""GFN2-xTB (tblite) helpers: geometry optimisation with ASE and NFOD (Grimme's fractional
occupation number weighted density) at T_el = 5000 K, the protocol of Wahab & Gershoni-Poranne (2025)."""
import numpy as np
from ase import Atoms
from ase.optimize import BFGS
from tblite.ase import TBLite
from tblite.interface import Calculator

BOHR = 0.52917721067
KB_HA = 3.166808578545117e-06


def atoms_from(b, zjitter=0.02, seed=0):
    lines = b.xyz()
    sym = [l.split()[0] for l in lines]
    X = np.array([[float(x) for x in l.split()[1:]] for l in lines])
    X[:, 2] += np.random.default_rng(seed).normal(0, zjitter, len(X))  # let it buckle if it wants
    return Atoms(sym, positions=X)


def optimise(b, uhf=0, fmax=0.03, steps=300):
    at = atoms_from(b)
    at.calc = TBLite(method="GFN2-xTB", multiplicity=uhf + 1, verbosity=0)
    opt = BFGS(at, logfile=None)
    opt.run(fmax=fmax, steps=steps)
    z = at.positions[:, 2]
    zc = z[: b.n]
    # planarity: RMS deviation of carbons from best plane
    P = at.positions[: b.n] - at.positions[: b.n].mean(0)
    sv = np.linalg.svd(P, compute_uv=False)
    rms = sv[-1] / np.sqrt(b.n)
    return at, float(at.get_potential_energy()), float(rms)


def nfod(at, T=5000.0):
    Z = at.get_atomic_numbers()
    X = at.positions / BOHR
    calc = Calculator("GFN2-xTB", Z, X)
    calc.set("verbosity", 0)
    calc.set("temperature", T * KB_HA)
    res = calc.singlepoint()
    occ = np.asarray(res.get("orbital-occupations")).ravel()
    f = occ / 2.0
    return float(2 * np.sum(np.minimum(f, 1 - f)))


def energy(at, uhf=0):
    Z = at.get_atomic_numbers()
    calc = Calculator("GFN2-xTB", Z, at.positions / BOHR, uhf=uhf)
    calc.set("verbosity", 0)
    return float(calc.singlepoint().get("energy"))

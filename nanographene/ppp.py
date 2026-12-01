"""Pariser-Parr-Pople (PPP) pi-electron model: UHF (broken symmetry) and CASCI via PySCF.

Standard hydrocarbon parameters: t = -2.4 eV, U = 11.26 eV, Ohno interpolation for gamma_ij.
Unlike Hubbard, PPP has long-range Coulomb, which matters for diradical character.
All energies in eV.
"""
import numpy as np
from scipy.spatial.distance import squareform, pdist

T_PPP = -2.4
U_PPP = 11.26
E2 = 14.397  # e^2/(4 pi eps0) in eV*Angstrom


def gamma(b):
    R = squareform(pdist(b.pos))
    g = U_PPP / np.sqrt(1.0 + (U_PPP * R / E2) ** 2)
    return g


def hcore(b, g):
    h = T_PPP * b.A.copy()
    gg = g.copy(); np.fill_diagonal(gg, 0)
    h -= np.diag(gg.sum(1))  # attraction to the other +1 cores
    enuc = gg.sum() / 2
    return h, enuc


def uhf(b, nup, ndn, guess="afm", maxit=500, tol=1e-9, seed=0):
    g = gamma(b)
    h, enuc = hcore(b, g)
    n = b.n
    w, v = np.linalg.eigh(-b.A)
    Pu = v[:, :nup] @ v[:, :nup].T
    Pd = v[:, :ndn] @ v[:, :ndn].T
    if guess == "afm":
        s = np.where(b.sub == 0, 1.0, -1.0)
        if b.nB > b.nA:
            s = -s
        Pu = Pu + 0.2 * np.diag(s)
        Pd = Pd - 0.2 * np.diag(s)
    else:
        r = np.random.default_rng(seed).standard_normal(n) * 0.2
        Pu = Pu + np.diag(r); Pd = Pd - np.diag(r)
    Eold = 0
    # simple DIIS-free damping SCF
    for it in range(maxit):
        ntot = np.diag(Pu + Pd)
        J = np.diag(g @ ntot)
        Fu = h + J - g * Pu
        Fd = h + J - g * Pd
        wu, vu = np.linalg.eigh(Fu)
        wd, vd = np.linalg.eigh(Fd)
        Pu_n = vu[:, :nup] @ vu[:, :nup].T
        Pd_n = vd[:, :ndn] @ vd[:, :ndn].T
        E = 0.5 * (np.sum(Pu * (h + Fu)) + np.sum(Pd * (h + Fd))) + enuc
        d = max(np.abs(Pu_n - Pu).max(), np.abs(Pd_n - Pd).max())
        Pu = 0.5 * Pu + 0.5 * Pu_n
        Pd = 0.5 * Pd + 0.5 * Pd_n
        if d < tol and abs(E - Eold) < 1e-10:
            break
        Eold = E
    Sz = 0.5 * (nup - ndn)
    S2 = Sz * (Sz + 1) + ndn - np.trace(Pu @ Pd)
    occ = np.sort(np.linalg.eigvalsh(Pu + Pd))[::-1]
    return dict(E=E, S2=S2, occ=occ, m=0.5 * np.diag(Pu - Pd), converged=d < 1e-6, P=Pu + Pd)


def best_uhf(b, nup, ndn):
    sols = [uhf(b, nup, ndn, "afm")] + [uhf(b, nup, ndn, "rand", seed=s) for s in (1, 2)]
    return min(sols, key=lambda r: r["E"])


def casci(b, ncas=10, spins=(0, 1, 2), nroots=1):
    """PPP-CASCI on RHF orbitals. Returns {S: (E_eV, natural occupations of active space)}."""
    from pyscf import gto, scf, mcscf, ao2mo, fci
    g = gamma(b)
    h, enuc = hcore(b, g)
    n = b.n
    mol = gto.M(verbose=0)
    mol.nelectron = n
    mol.nao_nr = lambda *a, **k: n
    mol.incore_anyway = True
    mf = scf.RHF(mol)
    mf.get_hcore = lambda *a: h
    mf.get_ovlp = lambda *a: np.eye(n)
    mf.energy_nuc = lambda *a: enuc
    eri = np.zeros((n, n, n, n))
    idx = np.arange(n)
    eri[idx[:, None], idx[:, None], idx[None, :], idx[None, :]] = g
    mf._eri = ao2mo.restore(8, eri, n)
    del eri
    w, v = np.linalg.eigh(-b.A)
    dm0 = 2 * v[:, : n // 2] @ v[:, : n // 2].T
    mf.level_shift = 0.2
    mf.max_cycle = 200
    mf.kernel(dm0=dm0)
    out = {}
    ncas = min(ncas, n)
    nel = ncas if n % 2 == 0 else ncas - 1
    for S in spins:
        if 2 * S > nel:
            continue
        mc = mcscf.CASCI(mf, ncas, (nel // 2 + S, nel // 2 - S))
        mc.fcisolver = fci.direct_spin1.FCI()
        mc.fix_spin_(ss=S * (S + 1), shift=0.5)
        mc.fcisolver.conv_tol = 1e-10
        e = mc.kernel()[0]
        dm1 = mc.fcisolver.make_rdm1(mc.ci, ncas, mc.nelecas)
        occ = np.sort(np.linalg.eigvalsh(dm1))[::-1]
        out[S] = (float(e), occ)
    return out

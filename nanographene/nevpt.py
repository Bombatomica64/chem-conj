"""Ab initio singlet-triplet check: SA-CASSCF(n,n)/basis on pi orbitals, then strongly contracted NEVPT2
for the lowest singlet and triplet (state-specific CASCI on the state-averaged orbitals).

usage: python nevpt.py TAG NCAS [BASIS] [THREADS]
TAG is a file in xyz/ (GFN2-xTB geometry) or one of the KNOWN names (built and relaxed with xTB first).
Delta E_ST is reported as E(T) - E(S) in meV (positive = singlet ground state).
"""
import os
import sys
import json
import time

tag = sys.argv[1]
ncas = int(sys.argv[2])
basis = sys.argv[3] if len(sys.argv) > 3 else "6-31g"
nth = sys.argv[4] if len(sys.argv) > 4 else "6"
mode = sys.argv[5] if len(sys.argv) > 5 else "sa-casscf"  # or "casci": ROHF-triplet orbitals, no orbital optimisation
os.environ["OMP_NUM_THREADS"] = nth
_here = os.path.dirname(os.path.abspath(__file__))
os.environ["PYSCF_TMPDIR"] = os.path.join(_here, "pyscf_tmp")  # /tmp is a small shared tmpfs
os.environ["TMPDIR"] = os.environ["PYSCF_TMPDIR"]
os.environ["OPENBLAS_NUM_THREADS"] = nth

import numpy as np
from pyscf import gto, scf, mcscf, fci, lib
from pyscf.mrpt import nevpt2

lib.num_threads(int(nth))
HA2MEV = 27211.386


def load_xyz(tag):
    path = f"xyz/{tag}.xyz"
    if not os.path.exists(path):
        from ng import Benzenoid
        from shapes import KNOWN
        import xtb_tools
        b = Benzenoid(KNOWN[tag], tag)
        S = abs(b.nA - b.nB) // 2
        at, _, _ = xtb_tools.optimise(b, uhf=2 * S)
        os.makedirs("xyz", exist_ok=True)
        at.write(path)
    lines = open(path).read().splitlines()[2:]
    sym = [l.split()[0] for l in lines if l.strip()]
    X = np.array([[float(v) for v in l.split()[1:4]] for l in lines if l.strip()])
    # rotate into the xy plane so pi orbitals are the pz combinations
    X = X - X.mean(0)
    _, _, Vt = np.linalg.svd(X)
    X = X @ Vt.T
    return sym, X


sym, X = load_xyz(tag)
nC = sym.count("C")
mol = gto.M(atom=[(s, tuple(x)) for s, x in zip(sym, X)], basis=basis, spin=2, verbose=4,
            max_memory=16000, output=f"nevpt_logs/{tag}_{ncas}_{basis}_{mode}.log")
t0 = time.time()
mf = scf.ROHF(mol).density_fit()
mf.max_cycle = 200
mf.kernel()
t_scf = time.time() - t0

# pick pi orbitals by pz weight (Mulliken-like)
S = mol.intor("int1e_ovlp")
pz = np.array(["pz" in l for l in mol.ao_labels()])
C = mf.mo_coeff
w = np.einsum("pi,pq,qi->i", C[pz], S[pz], C)  # pz population of each MO
is_pi = w > 0.5
nel = mol.nelectron
occ = mf.mo_occ
e = mf.mo_energy
docc = [i for i in np.argsort(e) if occ[i] > 1.5]
somo = [i for i in range(len(occ)) if 0.5 < occ[i] < 1.5]
virt = [i for i in np.argsort(e) if occ[i] < 0.5]
nbelow = (ncas - 2) // 2
nabove = ncas - 2 - nbelow
below = [i for i in docc[::-1] if is_pi[i]][:nbelow]
above = [i for i in virt if is_pi[i]][:nabove]
act = sorted(below + somo + above)
assert len(somo) == 2 and all(is_pi[i] for i in somo), "SOMOs are not pi orbitals"
nelecas = 2 * nbelow + 2

mc = mcscf.CASSCF(mf, ncas, nelecas).density_fit()
mo = mc.sort_mo(act, base=0)
if mode == "casci":
    mc.kernel = lambda *a, **k: None
    mc.mo_coeff = mo
# spin-pure solvers: direct_spin0 (alpha<->beta symmetric CI, lowest root is a singlet) and an
# Sz = 1 direct_spin1 solver (lowest root has S >= 1). The fix_spin_ penalty proved unreliable here.
s0 = fci.direct_spin0.FCI(mol); s0.spin = 0
s1 = fci.direct_spin1.FCI(mol); s1.spin = 2
mcscf.state_average_mix_(mc, [s0, s1], [0.5, 0.5])
mc.max_cycle_macro = 80
if mode != "casci":
    mc.kernel(mo)
t_cas = time.time() - t0 - t_scf
mo_sa = mo if mode == "casci" else mc.mo_coeff

res = {}
for S2, nelab in ((0, (nelecas // 2, nelecas // 2)), (1, (nelecas // 2 + 1, nelecas // 2 - 1))):
    ci = mcscf.CASCI(mf, ncas, nelab)
    ci.fcisolver = fci.direct_spin0.FCI(mol) if S2 == 0 else fci.direct_spin1.FCI(mol)
    ci.fcisolver.conv_tol = 1e-10
    e_cas = ci.kernel(mo_sa)[0]
    ss = ci.fcisolver.spin_square(ci.ci, ncas, ci.nelecas)[0]
    assert abs(ss - S2 * (S2 + 1)) < 0.05, ("spin contamination", S2, ss)
    dm1 = ci.fcisolver.make_rdm1(ci.ci, ncas, ci.nelecas)
    no = np.sort(np.linalg.eigvalsh(dm1))[::-1]
    e2 = nevpt2.NEVPT(ci).kernel()
    res[S2] = dict(e_cas=float(e_cas), e_pt2=float(e2), e_tot=float(e_cas + e2), no=no.round(4).tolist())
t_all = time.time() - t0

out = dict(tag=tag, ncas=ncas, basis=basis, mode=mode, nao=mol.nao, natoms=mol.natm,
           dEST_casscf_meV=(res[1]["e_cas"] - res[0]["e_cas"]) * HA2MEV,
           dEST_nevpt2_meV=(res[1]["e_tot"] - res[0]["e_tot"]) * HA2MEV,
           y0_cas=res[0]["no"][nelecas // 2], states=res,
           timing_s=dict(scf=t_scf, casscf=t_cas, total=t_all))
os.makedirs("nevpt_results", exist_ok=True)
json.dump(out, open(f"nevpt_results/{tag}_{ncas}_{basis}_{mode}.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "states"}))

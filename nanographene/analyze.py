"""Model-Hamiltonian analysis of one benzenoid: Hückel, Lieb, MF-Hubbard (BS singlet vs high spin),
Hubbard CAS-CI. Energies reported in meV with |t| = 2.7 eV."""
import numpy as np
from ng import Benzenoid, huckel, mf_hubbard, y_from_occ, hubbard_cas, T_EV

U_DEFAULT = 1.2


def analyze(b: Benzenoid, U=U_DEFAULT, ncas=10, do_cas=True):
    hk = huckel(b)
    S_lieb = abs(b.nA - b.nB) / 2
    out = dict(name=b.name, h=b.h, formula=b.formula, imb=b.nA - b.nB, S_lieb=S_lieb,
               nullity=hk["nullity"], K=hk["K"], gap_huckel_eV=hk["gap"] * T_EV)
    n = b.n
    # lowest Sz consistent with Lieb (BS solution) and the next spin up
    nup0 = (n + 2 * int(round(S_lieb * 2)) // 2) // 2
    nup0 = (n + abs(b.nA - b.nB)) // 2
    lo = mf_hubbard(b, U, nup=nup0, ndn=n - nup0)
    hi = mf_hubbard(b, U, nup=nup0 + 1, ndn=n - nup0 - 1)
    out["mf_conv"] = bool(lo["converged"] and hi["converged"])
    out["mf_mmax"] = float(np.abs(lo["m"]).max())
    out["mf_sum_abs_m"] = float(np.abs(lo["m"]).sum())
    dE = (hi["E"] - lo["E"]) * T_EV * 1000
    dS2 = hi["S2"] - lo["S2"]
    out["mf_dE_meV"] = dE
    out["mf_S2_lo"] = float(lo["S2"])
    # Yamaguchi spin-projected gap (meaningful for the BS-singlet case)
    out["mf_dEST_yam_meV"] = float(2 * dE / dS2) if (S_lieb == 0 and dS2 > 1e-6) else float(dE)
    y_no, y_pu = y_from_occ(lo["occ"])
    y1_no, y1_pu = y_from_occ(lo["occ"], 1)
    out.update(y0_no=y_no, y0_puhf=y_pu, y1_no=y1_no, y1_puhf=y1_pu)
    out["m_site"] = lo["m"]
    if do_cas:
        res = hubbard_cas(b, U, ncas=ncas)
        Sgs = min(res, key=lambda k: res[k][0])
        Es = sorted((v[0], k) for k, v in res.items())
        out["cas_Sgs"] = Sgs
        # gap from GS to the next spin multiplet (S+1 if GS is lowest spin, else nearest)
        nxt = [k for k in res if k != Sgs]
        Snext = min(nxt, key=lambda k: res[k][0])  # lowest competing spin state
        out["cas_gap_meV"] = (res[Snext][0] - res[Sgs][0]) * T_EV * 1000
        out["cas_Snext"] = Snext
        out["cas_E"] = {k: v[0] for k, v in res.items()}
    return out

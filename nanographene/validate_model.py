import json, sys
from ng import Benzenoid
from shapes import KNOWN
from analyze import analyze

rows = []
for name, cells in KNOWN.items():
    b = Benzenoid(cells, name)
    r = analyze(b, ncas=int(sys.argv[1]) if len(sys.argv) > 1 else 10)
    r.pop("m_site")
    rows.append(r)
    print(f"{name:16s} {r['formula']:8s} null={r['nullity']} K={r['K']:4d} gapH={r['gap_huckel_eV']:.2f}eV "
          f"S_Lieb={r['S_lieb']} mmax={r['mf_mmax']:.3f} y0={r['y0_puhf']:.2f} y1={r['y1_puhf']:.2f} "
          f"dEmf={r['mf_dEST_yam_meV']:.0f} CAS: S={r['cas_Sgs']} gap->S={r['cas_Snext']}: {r['cas_gap_meV']:.0f} meV",
          flush=True)
json.dump(rows, open("validation_model.json", "w"), indent=1, default=float)

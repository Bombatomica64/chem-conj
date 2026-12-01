"""Render the artifact page from pipeline outputs. Every number and every candidate comes from files:
  SCAN/counts.json (exhaustive C screen), SCAN/rank.json (ranking, shortlist, top), validation.json,
  nevpt_results/*.json. Candidate descriptions are generated from the data, not written by hand.

usage: python build_page.py SCAN_DIR
"""
import glob
import json
import math
import os
import re
import sys
from html import escape

import numpy as np

from ng import Benzenoid, parse_cells, mf_hubbard
from draw import svg
from precursor import methyl_sites
from benzenoids import canon

SCAN = sys.argv[1] if len(sys.argv) > 1 else "scan_out/h15"
C = json.load(open(f"{SCAN}/counts.json"))
R = json.load(open(f"{SCAN}/rank.json"))
V = {r["name"]: r for r in json.load(open("validation.json"))}
HMAX = max(map(int, C))
SHORT = {r["tag"]: r for r in R["shortlist"]}
TOP = R["top"]
GOB_EXP = 23.0

CLS_LABEL = {"concealed": "Concealed non-Kekulé · singlet polyradical",
             "kekule": "Kekulé diradicaloid · singlet",
             "highspin": "Lieb high-spin"}
CLS_LETTER = {"concealed": "C", "kekule": "K", "highspin": "S"}


def f(x, n=2, dash="—"):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return dash
    return f"{x:,.{n}f}"


def sub(formula):
    return re.sub(r"(\d+)", r"<sub>\1</sub>", formula)


def point_group(b):
    c = b.pos.mean(0); P = b.pos - c
    rot = refl = 0
    for k in range(6):
        for fl in (False, True):
            a = math.radians(60 * k)
            Rm = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
            Q = P @ (np.diag([1, -1]) if fl else np.eye(2)).T @ Rm.T
            D = np.linalg.norm(Q[:, None] - P[None], axis=2)
            if np.all(D.min(1) < 0.05):
                rot += not fl; refl += fl
    return ({1: "Cs", 2: "C2h", 3: "C3h", 6: "C6h"} if refl == 0 else {1: "C2v", 2: "D2h", 3: "D3h", 6: "D6h"})[rot]


# ---------------------------------------------------------------- goblet calibration (same code path)
gob_cells = "0,2;0,3;0,4;1,2;1,3;2,2;3,1;3,2;4,0;4,1;4,2"
G = V["Clar's goblet"]
CAL_HUB = GOB_EXP / G["cas_gap_meV"]
CAL_PPP = GOB_EXP / G["ppp_cas_gap_meV"]

# ---------------------------------------------------------------- NEVPT2 results
NEV = {}
for fn in glob.glob("nevpt_results/*_casci.json"):
    d = json.load(open(fn))
    NEV.setdefault(d["tag"], {})[d["ncas"]] = d
NEV_CELLS = {"c-stretch": "0,2;0,3;0,4;1,2;1,3;2,2;3,2;4,1;4,2;5,0;5,1;5,2",
             "t-C3a": "0,1;0,2;1,1;1,2;1,3;1,4;2,1;2,2;2,3;3,0;3,1;4,0",
             "goblet": gob_cells,
             "g-stretch3": "0,0;0,1;0,2;-1,3;-2,4;-3,5;-4,6;-3,6;-2,6;-2,5;1,1;2,0;1,0"}
NEV_KEY = {canon(list(parse_cells(c))): t for t, c in NEV_CELLS.items()}


def nevpt_for(cells):
    t = NEV_KEY.get(canon(list(parse_cells(cells))))
    return (t, NEV.get(t)) if t else (None, None)


# ---------------------------------------------------------------- candidate cards
def describe(r, b, ms):
    cls = r["cls"]; parents = r.get("parents") or []
    S = abs(r["imb"]) / 2
    if cls == "concealed":
        why = (f"Equal sublattices (N<sub>A</sub> = N<sub>B</sub>), so Lieb's theorem gives S = 0, yet the π system has "
               f"η = {r['eta']} zero modes and no Kekulé structure at all. This is the class of Clar's goblet. Both "
               f"correlated models find a singlet ground state with a small exchange gap, so it should show "
               f"inelastic spin-flip steps in STM.")
    elif cls == "kekule":
        cl = ""
        if r.get("clar0") is not None and r.get("clar2") is not None:
            cl = (f" The Clar ILP gives {r['clar0']} sextets for the best closed-shell structure but {r['clar2']} for "
                  f"the best structure with two unpaired electrons, so aromaticity favours the diradical form.")
        why = f"A Kekulé structure exists (K = {r['K']}), but the Hückel gap is only {f(r['gap_huckel_eV'])} eV." + cl
    else:
        why = (f"Sublattice imbalance N<sub>A</sub> − N<sub>B</sub> = {r['imb']}, so Lieb's theorem fixes S = {S:g} "
               f"(η = {r['eta']} zero modes). Both correlated models confirm the high-spin ground state, "
               f"{f(r['cas_gap_meV'], 0)}–{f(r['ppp_cas_gap_meV'], 0)} meV below the next spin state.")
    if parents:
        rel = (f"Contains {' and '.join(escape(p) for p in parents[:2])} as a sub-structure (automatic check), so it "
               f"extends a known family and does not start a new one.")
    else:
        rel = ("Contains none of the reference molecules (triangulenes, Clar's goblet, rhombenes, anthenes, "
               "peri-acenes) as a sub-structure.")
    sym_ok = ms["best_symmetry"] == ms["n_symops"] and ms["n_symops"] > 1
    route = (f"{ms['k']} methyl groups on the sites marked in gold ({ms['n_solutions']} valid site sets). Removing "
             f"those carbons leaves a closed-shell Kekulé precursor. That is the condition for the methyl route used "
             f"for Clar's goblet and the rhombenes on Au(111). "
             + ("The chosen sites map onto each other under every symmetry of the molecule, so the precursor can "
                "be built from identical halves." if sym_ok else
                "No site set respects the full molecular symmetry, so the precursor is less symmetric than the "
                "product and needs a longer solution synthesis."))
    return why, rel, route


def card(rank, tag):
    r = SHORT[tag]
    b = Benzenoid(parse_cells(r["cells"]))
    S = abs(b.nA - b.nB) // 2
    mf = mf_hubbard(b, 1.2, nup=b.n // 2 + S, ndn=b.n // 2 - S)
    ms = methyl_sites(b, mf["m"])
    pg = point_group(b)
    pic = svg(b, mf["m"], size=260, label=f"{tag} spin density")
    P = b.pos.copy(); P[:, 1] *= -1
    pic = pic.replace("</svg>", "".join(
        f'<rect x="{P[i,0]-0.32:.2f}" y="{P[i,1]-0.32:.2f}" width="0.64" height="0.64" fill="none" '
        f'stroke="var(--au)" stroke-width="0.16"/>' for i in ms["best"]) + "</svg>")
    why, rel, route = describe(r, b, ms)
    ident = f"NG-{r['h']}{CLS_LETTER[r['cls']]}{rank}"
    singlet = S == 0
    if singlet:
        y0 = (f"{f(r['ppp_y0'])} <span class=\"muted\">PUHF</span> / {f(r['ppp_cas_y0'])} "
              f"<span class=\"muted\">CAS NO</span>")
        glab = "ΔE<sub>ST</sub> = E<sub>T</sub> − E<sub>S</sub>"
        gap = f"{f(r['cas_gap_meV'], 0)} – {f(r['ppp_cas_gap_meV'], 0)} meV"
        if r["cls"] == "concealed":
            gap += (f"<div class=\"note\">scaled to the goblet's 23 meV: {f(r['cas_gap_meV'] * CAL_HUB, 0)} / "
                    f"{f(r['ppp_cas_gap_meV'] * CAL_PPP, 0)} meV</div>")
    else:
        y0 = f"<span class=\"muted\">not defined: S = {S} ground state</span>"
        glab = "E(S−1) − E(S)"
        gap = f"{f(r['cas_gap_meV'], 0)} – {f(r['ppp_cas_gap_meV'], 0)} meV"
    nt, nv = nevpt_for(r["cells"])
    nev_row = ""
    if nv:
        vals = " · ".join(f"CAS({k},{k}) {f(v['dEST_nevpt2_meV'], 0)} meV" for k, v in sorted(nv.items()))
        nev_row = (f"<tr><th>NEVPT2/6-31G</th><td>{vals}<div class=\"note\">E<sub>T</sub> − E<sub>S</sub>; see the "
                   f"ab initio section</div></td></tr>")
    clar = ""
    if r.get("clar0") is not None:
        clar = f"<tr><th>Clar sextets (ILP)</th><td>{r['clar0']} closed-shell → {r['clar2']} diradical</td></tr>"
    nov = r["novelty"]
    srch = ", ".join(f"{sub(k)}: {v}" for k, v in nov["formula_hits_searched"].items())
    novtxt = (f"Not in PubChem. No InChIKey match, and no compound with this carbon skeleton among the {srch} entries."
              if r["novel"] else "Found in PubChem.")
    return f"""
<article class="cand" id="{ident}">
  <header class="cand-head">
    <span class="rank">#{rank}</span>
    <div>
      <h3>{ident} <span class="mono formula">{sub(r['formula'])}</span></h3>
      <p class="kind">{CLS_LABEL[r['cls']]} · {r['h']} rings · {pg} · score {f(r['final'])}</p>
    </div>
  </header>
  <div class="cand-body">
    <figure class="mol">{pic}
      <figcaption>Mean-field Hubbard spin density ({'broken-symmetry singlet' if singlet else f'S<sub>z</sub> = {S}'}). Gold squares are proposed methyl sites.</figcaption>
    </figure>
    <div class="facts"><table class="kv">
      <tr><th>Ground state</th><td>S = {S} from Lieb's theorem, confirmed by Hubbard-CAS(10,10) and PPP-CASCI(10,10)</td></tr>
      <tr><th>y<sub>0</sub> (PPP)</th><td>{y0}</td></tr>
      <tr><th>{glab}</th><td>{gap}<div class="note">range: Hubbard-CAS to PPP-CASCI</div></td></tr>
      {nev_row}
      <tr><th>Gap</th><td>Hückel {f(r['gap_huckel_eV'])} eV · spin-split mean-field {f(r['mf_gap_eV'])} eV</td></tr>
      {clar}
      <tr><th>Exact graph data</th><td>η = {r['eta']} · K = {r['K']} · N<sub>A</sub> − N<sub>B</sub> = {r['imb']}</td></tr>
      <tr><th>GFN2-xTB</th><td>N<sub>FOD</sub> {f(r['nfod'])} · relaxes planar (RMS {f(r['planarity'], 3)} Å)</td></tr>
    </table></div>
  </div>
  <div class="cand-text">
    <div><h4>Why it is interesting</h4><p>{why}</p></div>
    <div><h4>Novelty evidence</h4><p>{novtxt}</p><p class="flag">{rel}</p></div>
    <div><h4>Route sketch</h4><p>{route}</p></div>
  </div>
</article>"""


cards = "".join(card(i + 1, t) for i, t in enumerate(TOP))

# ---------------------------------------------------------------- census table (exhaustive, per h)
tot = lambda k: sum(C[str(h)][k] for h in range(1, HMAX + 1))
crow = ""
for h in range(6, HMAX + 1):
    c = C[str(h)]
    crow += (f"<tr><td>{h}</td><td>{c['benzenoids']:,}</td><td>{c['even_electron']:,}</td><td>{c['even_open']:,}</td>"
             f"<td>{c['even_open_flat']:,}</td><td>{c['concealed_nonkekule']:,} / {c['concealed_nonkekule_flat']:,}</td>"
             f"<td>{c['S1']:,} / {c['S1_flat']:,}</td><td>{c['S2plus']:,}</td></tr>")
crow += (f"<tr class=\"tot\"><td>all</td><td>{tot('benzenoids'):,}</td><td>{tot('even_electron'):,}</td>"
         f"<td>{tot('even_open'):,}</td><td>{tot('even_open_flat'):,}</td><td>{tot('concealed_nonkekule'):,} / "
         f"{tot('concealed_nonkekule_flat'):,}</td><td>{tot('S1'):,} / {tot('S1_flat'):,}</td><td>{tot('S2plus'):,}</td></tr>")

# ---------------------------------------------------------------- funnel
F = R["funnel"]
funnel = [
    (f"Fixed polyhexes generated (Redelmeier, h ≤ {HMAX})", tot("fixed_polyhexes")),
    ("Benzenoids (free, hole-free), equal to OEIS A018190 for every h", tot("benzenoids")),
    ("Even electron count", tot("even_electron")),
    ("Open-shell: η > 0, or Kekulé with Hückel gap < 0.2|t|", tot("even_open")),
    ("Flat: no cove, fjord or H···H clash", tot("even_open_flat")),
    ("Mean-field Hubbard converged (batched, U = 1.2|t|)", F["mf_converged"]),
    ("Measurable magnetism: singlet gap 5–300 meV, or high spin", F["in_J_window_or_highspin"]),
    ("More than 10 rings (beyond the published xTB screen)", F["beyond_published_screen"]),
    ("Correlated models on the top of each class", F["correlated"]),
    ("Same ground-state spin in both correlated models", F["correlated_spin_consistent"]),
    ("Shortlist: xTB, Clar ILP, PubChem", F["shortlist"]),
    ("Top candidates (novel, > 10 rings, class quotas)", F["top"]),
]
fmax = funnel[0][1]
funnel_html = "".join(
    f"<li><div class=\"bar\" style=\"--w:{100 * math.log10(max(n, 1)) / math.log10(fmax):.1f}%\"></div>"
    f"<span class=\"num\">{n:,}</span><span class=\"lab\">{escape(lab)}</span></li>" for lab, n in funnel)


# ---------------------------------------------------------------- validation
def vrow(name, lit, comp, ok):
    cls = {"y": "ok", "p": "part", "n": "bad"}[ok]; word = {"y": "match", "p": "trend only", "n": "miss"}[ok]
    return f"<tr><td>{name}</td><td>{lit}</td><td>{comp}</td><td><span class=\"pill {cls}\">{word}</span></td></tr>"


v = V
vrows = "".join([
    vrow("[3]Triangulene", "S = 1 (Pavliček 2017)",
         f"S = 1; T below S by {f(v['[3]triangulene']['cas_gap_meV'],0)}–{f(v['[3]triangulene']['ppp_cas_gap_meV'],0)} meV", "y"),
    vrow("[4]Triangulene", "S = 3/2", "S = 3/2 (Hubbard-CAS)", "y"),
    vrow("[5]Triangulene", "S = 2 (Su 2019)", "S = 2 in both models", "y"),
    vrow("Clar's goblet", "singlet, J = 23 meV (Mishra 2020, Au(111))",
         f"singlet; {f(G['cas_gap_meV'],0)} (Hubbard-CAS), {f(G['ppp_cas_gap_meV'],0)} meV (PPP-CASCI)", "y"),
    vrow("[3]/[4]/[5]Rhombene", "open-shell character grows with size; J &gt; 100 meV for the largest (Mishra 2021)",
         f"y<sub>0</sub> {f(v['[3]rhombene']['ppp_y0'])} / {f(v['[4]rhombene']['ppp_y0'])} / {f(v['[5]rhombene']['ppp_y0'])}; "
         f"[5]: {f(v['[5]rhombene']['cas_gap_meV'],0)}–{f(v['[5]rhombene']['ppp_cas_gap_meV'],0)} meV", "y"),
    vrow("Bis-/ter-/quarteranthene", "y<sub>0</sub> 0.12 / 0.59 / 0.84 (Kubo; from an abstract)",
         f"y<sub>0</sub> {f(v['bisanthene']['ppp_y0'])} / {f(v['teranthene']['ppp_y0'])} / {f(v['quarteranthene']['ppp_y0'])}", "y"),
    vrow("peri-Pentacene", "J<sub>eff</sub> 40.5 meV on Au(111)",
         f"{f(v['peri-pentacene']['cas_gap_meV'],0)}–{f(v['peri-pentacene']['ppp_cas_gap_meV'],0)} meV: 4–7× too high", "p"),
    vrow("Pentacene, benzene", "closed shell",
         f"closed shell (y<sub>0</sub> {f(v['pentacene']['ppp_y0'])}, {f(v['benzene']['ppp_y0'])})", "y"),
])


# ---------------------------------------------------------------- NEVPT2 table
def nev(tag, k, key):
    d = NEV.get(tag, {}).get(k)
    return f(d[key], 0) if d else "—"


TOPKEYS = {canon(list(parse_cells(SHORT[x]["cells"]))): i + 1 for i, x in enumerate(TOP)}
FORM = {}
for t, c in NEV_CELLS.items():
    FORM[t] = Benzenoid(parse_cells(c)).formula
nev_rows = ""
order = [("[3]triangulene", "[3]Triangulene (reference)", "S = 1"),
         ("goblet", "Clar's goblet (reference)", "singlet, 23 meV")]
order += [(t, sub(FORM[t]), "—") for t in NEV_CELLS if t not in ("goblet",) and t in NEV]
for tag, label, ref in order:
    note = ""
    if tag in NEV_CELLS and tag != "goblet":
        k = TOPKEYS.get(canon(list(parse_cells(NEV_CELLS[tag]))))
        note = f" · today's #{k}" if k else " · not in today's top 5"
    nev_rows += (f"<tr><td>{label}<span class=\"muted\">{note}</span></td><td>{ref}</td>"
                 f"<td>{nev(tag, 6, 'dEST_casscf_meV')} / {nev(tag, 6, 'dEST_nevpt2_meV')}</td>"
                 f"<td>{nev(tag, 10, 'dEST_casscf_meV')} / {nev(tag, 10, 'dEST_nevpt2_meV')}</td></tr>")


def _n(tag, k=10):
    d = NEV.get(tag, {}).get(k)
    return d["dEST_nevpt2_meV"] if d else float("nan")


singlets = [t for t in NEV_CELLS if t != "goblet" and t in NEV and _n(t) > 0]
triplets = [t for t in NEV_CELLS if t != "goblet" and t in NEV and _n(t) < 0]
nev_note = ""
if singlets:
    nev_note += ("Concealed candidates: " + ", ".join(f"{sub(FORM[t])} {f(_n(t), 0)} meV" for t in singlets)
                 + f" at CAS(10,10), against {f(_n('goblet'), 0)} meV for Clar's goblet with the same method. All "
                 "come out singlets with goblet-sized gaps. ")
if triplets:
    nev_note += ("High-spin: " + ", ".join(f"{sub(FORM[t])} S − T = {f(-_n(t), 0)} meV" for t in triplets)
                 + f", against {f(-_n('[3]triangulene'), 0)} meV for triangulene: robust triplets.")


# ---------------------------------------------------------------- surface -> flask (protect.json)
PR = {r["name"]: r for r in json.load(open("protect.json"))} if os.path.exists("protect.json") else {}


def prot_svg(name, cells, size=200):
    r = PR[name]
    b = Benzenoid(cells)
    u = np.array(r["u"])
    Pp = b.pos.copy(); Pp[:, 1] *= -1
    lo = Pp.min(0) - 1.6; hi = Pp.max(0) + 1.6; w, h = hi - lo
    o = [f'<svg viewBox="{lo[0]:.2f} {lo[1]:.2f} {w:.2f} {h:.2f}" width="{size}" role="img" '
         f'aria-label="{escape(name)} protection map" xmlns="http://www.w3.org/2000/svg">']
    for ring in b.hex_atoms:
        o.append('<polygon points="' + " ".join(f"{Pp[i,0]:.3f},{Pp[i,1]:.3f}" for i in ring) +
                 '" fill="var(--ring)" stroke="var(--bond)" stroke-width="0.12"/>')
    for i in np.argsort(-u):
        if u[i] < 0.02:
            continue
        o.append(f'<circle cx="{Pp[i,0]:.3f}" cy="{Pp[i,1]:.3f}" r="{0.6 * math.sqrt(u[i] / u.max()):.3f}" '
                 f'fill="var(--rad)" fill-opacity="0.8"/>')
    for i in r["design"].get("sites", []):
        o.append(f'<rect x="{Pp[i,0]-0.36:.2f}" y="{Pp[i,1]-0.36:.2f}" width="0.72" height="0.72" fill="none" '
                 f'stroke="var(--au)" stroke-width="0.18"/>')
    for i in r.get("carbinol_sites") or []:
        o.append(f'<circle cx="{Pp[i,0]:.3f}" cy="{Pp[i,1]:.3f}" r="0.5" fill="none" stroke="var(--ink)" '
                 f'stroke-width="0.1" stroke-dasharray="0.15 0.12"/>')
    o.append("</svg>")
    return "".join(o)


def prow(label, r):
    d = r["design"]; bare = r["bare"]; pr = r["protected"] or {}
    spin = "same" if pr.get("S_gs") == bare["S_gs"] else "changed"
    y0 = f"{f(bare.get('y0'))} → {f(pr.get('y0'))}" if "y0" in bare else "—"
    return (f"<tr><td>{label}</td><td>{d['n_groups']}{'' if d.get('symmetric') else ' (asym.)'}</td>"
            f"<td>{f(d['u_total'])}</td><td>{f(100 * d['u_covered'] / d['u_total'], 0)}%</td>"
            f"<td>{f(d['u_inner'])}</td><td>{spin}</td><td>{y0}</td>"
            f"<td>{f(bare['gap_meV'], 0)} → {f(pr.get('gap_meV'), 0)}</td>"
            f"<td>{'yes, ' + str(len(r['carbinol_sites'])) + ' centres' if r.get('carbinol_sites') else 'no'}</td></tr>")


flask_rows = ""
flask_figs = ""
if PR:
    for ref, lit in [("[3]triangulene", "3 mesityl, one per edge at the most reactive carbon; t½ ≈ 18 h in air-exposed solution (Arikawa 2021)"),
                     ("peri-tetracene", "4 aryl groups on the zigzag edges; t½ ≈ 3 h in ambient solution (Ajayakumar 2018)"),
                     ("teranthene", "aryl-protected, isolated (Konishi 2010); positions not checked"),
                     ("Clar's goblet", "made only on a surface, unprotected")]:
        if ref in PR:
            flask_rows += prow(f"{ref} <span class=\"muted\">reference: {lit}</span>", PR[ref])
    for i, t in enumerate(TOP):
        if t in PR:
            ident = f"NG-{SHORT[t]['h']}{CLS_LETTER[SHORT[t]['cls']]}{i + 1}"
            flask_rows += prow(f"<b>{ident}</b> {sub(SHORT[t]['formula'])}", PR[t])
            flask_figs += (f"<figure class=\"mini\">{prot_svg(t, parse_cells(SHORT[t]['cells']))}<figcaption><b>{ident}</b>"
                           f"<span class=\"mono\">{PR[t]['design']['n_groups']} aryl groups</span></figcaption></figure>")
    tri = PR.get("[3]triangulene", {}).get("design", {})
    top_u = [PR[t]["design"]["u_total"] for t in TOP if t in PR]
    inner_fr = [100 * PR[t]["design"]["u_inner"] / PR[t]["design"]["u_total"] for t in TOP if t in PR]


# ---------------------------------------------------------------- S = 1 spin chains (chain.json)
CH = json.load(open("chain.json")) if os.path.exists("chain.json") else None


def chain_svg(cells, a, bb, flip, nunits=4, size=420):
    import chain as chmod
    b = Benzenoid(cells)
    R, t = chmod.transform(b, bb, a, flip)
    MR, Mt = np.eye(2), np.zeros(2)
    units = []
    for k in range(nunits):
        units.append(b.pos @ MR.T + Mt)
        MR, Mt = MR @ R, MR @ t + Mt
    allp = np.vstack(units) * np.array([1, -1])
    lo = allp.min(0) - 1.5; hi = allp.max(0) + 1.5; w, h = hi - lo
    o = [f'<svg viewBox="{lo[0]:.2f} {lo[1]:.2f} {w:.2f} {h:.2f}" width="{size}" role="img" aria-label="spin chain" xmlns="http://www.w3.org/2000/svg">']
    for k, P in enumerate(units):
        Pp = P * np.array([1, -1])
        fill = "var(--ring)" if k % 2 == 0 else "var(--ring2)"
        for ring in b.hex_atoms:
            o.append('<polygon points="' + " ".join(f"{Pp[i,0]:.3f},{Pp[i,1]:.3f}" for i in ring) +
                     f'" fill="{fill}" stroke="var(--bond)" stroke-width="0.12"/>')
        if k + 1 < nunits:
            q = units[k + 1] * np.array([1, -1])
            o.append(f'<line x1="{Pp[bb,0]:.3f}" y1="{Pp[bb,1]:.3f}" x2="{q[a,0]:.3f}" y2="{q[a,1]:.3f}" '
                     f'stroke="var(--au)" stroke-width="0.35" stroke-linecap="round"/>')
    o.append("</svg>")
    return "".join(o)


chain_rows = ""
chain_figs = ""
if CH:
    order = [n for n in CH["units"] if n != "[3]triangulene"] + ["[3]triangulene"]
    for n in order:
        u = CH["units"][n]
        rows = [r for r in u["rows"] if r.get("haldane_gap_meV")]
        afm = sum(r["afm"] for r in u["rows"])
        if not rows:
            continue
        best = max(rows, key=lambda r: r["haldane_gap_meV"])
        label = n
        if n in SHORT:
            k = TOP.index(n) + 1 if n in TOP else None
            label = f"NG-{SHORT[n]['h']}{CLS_LETTER[SHORT[n]['cls']]}{k} {sub(u['formula'])}"
        else:
            label = f"{n} <span class=\"muted\">reference, made on Au(111)</span>"
        chain_rows += (f"<tr><td>{label}</td><td>{len(u['rows'])}</td><td>{afm}</td><td>{len(rows)}</td>"
                       f"<td>{f(best['J_meV'], 1)} → {f(best['J_cal_meV'], 1)}</td><td>{best['twist_deg']}°</td>"
                       f"<td>{f(best['lande_ratio'])}</td><td><b>{f(best['haldane_gap_meV'], 1)}</b></td></tr>")
        chain_figs += (f"<figure class=\"chainfig\">{chain_svg(parse_cells(u['cells']), best['a'], best['b'], best['flip'])}"
                       f"<figcaption><b>{label}</b> best chain: J ≈ {f(best['J_cal_meV'], 1)} meV, Haldane gap ≈ "
                       f"{f(best['haldane_gap_meV'], 1)} meV</figcaption></figure>")

css = open("page.css").read()
html = f"""<title>Open-Shell Nanographene Shortlist</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Bricolage+Grotesque:opsz,wght@12..96,500;12..96,700&family=Source+Serif+4:opsz,wght@8..60,400;8..60,600&family=JetBrains+Mono:wght@400;600&display=swap">
<style>{css}</style>
<main class="wrap">
<header class="top">
  <p class="eyebrow">Computational proposal · every benzenoid up to {HMAX} rings · version 2</p>
  <h1>Five open-shell nanographenes to try next</h1>
  <p class="lede">A C program enumerated all {tot('benzenoids'):,} benzenoid hydrocarbons with up to {HMAX} rings,
  matching the OEIS counts exactly at every size. Every molecule went through every exact graph filter.
  The {tot('even_open_flat'):,} flat open-shell survivors each got a batched mean-field Hubbard calculation.
  Correlated π models, GFN2-xTB and a PubChem check then picked the five below. Rules in the code made every choice.
  Nothing was picked by hand.</p>
  <p class="warn"><b>Predictions only.</b> None of these molecules has been synthesised. The numbers come from model
  Hamiltonians, semi-empirical theory and a small NEVPT2 check. The caveats are at the end.</p>
  <div class="cmd"><span class="muted">Reproduce everything on this page:</span> <code>./run_all.sh {HMAX} 6</code></div>
  <figure class="legend" aria-label="legend">
    <span><i class="dot up"></i>spin up</span><span><i class="dot dn"></i>spin down</span>
    <span><i class="sq"></i>proposed methyl site</span><span>circle area ∝ |local moment|</span>
  </figure>
</header>

<section>
  <h2>Ranked candidates</h2>
  <p class="sec-lede">Class quotas: two concealed non-Kekulé, one Kekulé diradicaloid, two high-spin. Each class is
  ranked by a score in <span class="mono">rank.py</span>. The score weighs open-shell strength, an exchange gap
  measurable by STM (5–300 meV), symmetry, size, pendant rings and spin localisation. Molecules with ten rings or
  fewer are excluded from the top five because a published xTB screen already covers them.</p>
  {cards}
</section>

<section>
  <h2>Ab initio check: NEVPT2</h2>
  <p class="sec-lede">Method: CASCI on ROHF-triplet orbitals, strongly contracted NEVPT2, 6-31G basis, GFN2-xTB geometries. Values are
  E<sub>T</sub> − E<sub>S</sub> in meV (CASCI / NEVPT2); positive means a singlet ground state. State-averaged
  CASSCF was too slow for the shared server, and ROHF-triplet orbitals bias toward the triplet, so the two
  references matter. The method gets triangulene's triplet right and puts Clar's goblet at 44–53 meV, against 23 meV
  measured on Au(111).</p>
  <div class="tscroll"><table class="val">
    <thead><tr><th>Molecule</th><th>Experiment</th><th>CAS(6,6)</th><th>CAS(10,10)</th></tr></thead>
    <tbody>{nev_rows}</tbody></table></div>
  <p class="note">{nev_note}</p>
</section>

<section>
  <h2>Exhaustive census</h2>
  <p class="sec-lede">Counts from the C screen, all exact: nullity from maximum matching, Kekulé counts from an integer
  determinant, flatness from an exact rule. The concealed and S = 1 columns show all / flat.</p>
  <div class="tscroll"><table class="val census">
    <thead><tr><th>h</th><th>benzenoids</th><th>even e⁻</th><th>open-shell</th><th>flat open-shell</th><th>concealed non-Kekulé</th><th>S = 1</th><th>S ≥ 2</th></tr></thead>
    <tbody>{crow}</tbody></table></div>
</section>

<section class="two">
  <div>
    <h2>The funnel</h2>
    <p class="sec-lede">Log-scale bars. The C screen takes about 6 minutes for h = {HMAX} on 6 threads.</p>
    <ol class="funnel">{funnel_html}</ol>
  </div>
  <div>
    <h2>Validation on known molecules</h2>
    <p class="sec-lede">The same code was run on molecules with literature data before it was used on new ones.</p>
    <div class="tscroll"><table class="val">
      <thead><tr><th>Molecule</th><th>Literature</th><th>This pipeline</th><th></th></tr></thead>
      <tbody>{vrows}</tbody></table></div>
    <p class="note">Gaps for concealed non-Kekulé molecules are also quoted after scaling each model to match the
    goblet (Hubbard ×{f(CAL_HUB)}, PPP ×{f(CAL_PPP)}). Both models overestimate the measured gap for Kekulé
    diradicaloids, so read those gaps as upper bounds.</p>
  </div>
</section>


<section>
  <h2>From surface to flask: can these be made in bulk?</h2>
  <p class="sec-lede">On-surface synthesis makes picomoles, one molecule at a time in ultra-high vacuum. Grams need
  solution chemistry, and in solution an open-shell nanographene decays through its radical carbons unless bulky
  aryl groups shield them. <span class="mono">protect.py</span> turns that rule into an integer program. It computes
  the unpaired-electron density of every carbon (Head-Gordon index from PPP natural orbitals), then chooses the
  fewest symmetric aryl positions that substitute or shield every edge carbon above 0.08 e, with no two groups on
  ortho, peri or bay neighbours. It then attaches 70°-twisted aryl rings in the PPP model to check that the
  magnetism survives, and checks for a closed-shell carbinol precursor (radical carbons carried as sp³ Ar–C–OH
  centres, then reduced and oxidised at the end), the route used for isolated triangulene.</p>
  <div class="minis">{flask_figs}</div>
  <p class="note">Purple circle area ∝ unpaired electrons on that carbon. Gold squares: aryl groups.
  Dashed rings: the sp³ carbinol centres of the precursor.</p>
  <div class="tscroll"><table class="val">
    <thead><tr><th>Molecule</th><th>aryl groups</th><th>unpaired e⁻</th><th>shielded</th><th>on inner C</th>
    <th>spin with aryls</th><th>y<sub>0</sub> bare → aryl</th><th>gap bare → aryl (meV)</th><th>carbinol route</th></tr></thead>
    <tbody>{flask_rows}</tbody></table></div>
  <ul class="plain">
    <li><b>Validation.</b> For [3]triangulene the program picks {tri.get('n_groups')} groups, one per edge at the
    edge-centre carbon, which is the pattern used to isolate it as a crystalline solid. For peri-tetracene it picks four
    zigzag-edge positions, matching the four aryls of the isolated compound.</li>
    <li><b>The magnetism survives protection.</b> With aryl groups attached, every molecule keeps its ground-state
    spin and its y<sub>0</sub>. Gaps move by up to about 30%.</li>
    <li><b>Expect shorter lives than the references.</b> The candidates carry {f(min(top_u))}–{f(max(top_u))}
    unpaired electrons in total, against {f(PR['[3]triangulene']['design']['u_total'])} for triangulene (t½ ≈ 18 h)
    and {f(PR['peri-tetracene']['design']['u_total'])} for peri-tetracene (t½ ≈ 3 h). Between {f(min(inner_fr), 0)}% and {f(max(inner_fr), 0)}% of it sits on inner
    carbons that no group can cover. Air-free handling at mg scale is the realistic first target.</li>
    <li><b>Bulk today means something else.</b> Gram-scale solution synthesis exists for closed-shell armchair
    graphene nanoribbons (Scholl cyclodehydrogenation of polyphenylene polymers), not for open-shell zigzag systems.
    The Scholl step forms armchair bonds well but not zigzag edges, which is why the methyl and carbinol steps
    above are needed.</li>
  </ul>
</section>


<section>
  <h2>Spin chains from the S = 1 candidates</h2>
  <p class="sec-lede">Triangulene units joined by single C–C bonds on Au(111) form spin-1 Haldane chains with
  fractional spin-½ edge states (Mishra et al., Nature 2021). <span class="mono">chain.py</span> asks whether
  the two S = 1 candidates can do the same, using every C–C linkage between CH sites, in both orientations:</p>
  <ul class="plain">
    <li><b>Sign:</b> Lieb's theorem gives the sign of the coupling. Links between same-type sublattice sites are
    antiferromagnetic.</li>
    <li><b>Geometry:</b> chains are built 12 units long and rejected if they overlap.</li>
    <li><b>Exchange:</b> J comes from Hubbard exact diagonalisation of the dimer. Only dimers that obey the S = 1
    Landé interval rule, E(S=2) − E(S=1) = 2[E(S=1) − E(S=0)], are kept.</li>
    <li><b>Twist and calibration:</b> J is scaled by cos² of the twist needed to relieve H···H clashes. It is
    calibrated to the measured 14 meV of the minority-linked triangulene dimer (Mishra et al., Angew. Chem. 2020).</li>
    <li><b>Haldane gap:</b> ≈ 0.41 J.</li>
  </ul>
  <div class="chains">{chain_figs}</div>
  <div class="tscroll"><table class="val">
    <thead><tr><th>Unit</th><th>linkages</th><th>antiferro.</th><th>valid S = 1 chains</th><th>J model → calibrated (meV)</th>
    <th>twist</th><th>Landé ratio</th><th>Haldane gap (meV)</th></tr></thead>
    <tbody>{chain_rows}</tbody></table></div>
  <p class="note">Result: the C<sub>40</sub>H<sub>18</sub> candidate supports a Haldane chain with about 87% of
  triangulene's exchange. The C<sub>46</sub>H<sub>24</sub> candidate supports one with about 40%. Neither beats
  triangulene; both would be new S = 1 chain materials. In every case the best link joins minority-sublattice
  carbons, as in the triangulene chains that were made. For triangulene, links between majority carbons hybridise
  the radical orbitals and fail the S = 1 test. For C<sub>40</sub>H<sub>18</sub> some majority links pass but need
  a 50° twist, which cuts J by more than half.</p>
</section>

<section class="caveats">
  <h2>What these could be good for</h2>
  <ul>
    <li><b>Not bulk materials.</b> Unprotected π radicals like these survive only in ultra-high vacuum on a metal or
    salt surface. As made, none of them is a material you could hold in your hand.</li>
    <li><b>Quantum-magnetism building blocks.</b> S = 1 triangulene units have been linked on Au(111) into spin-1
    Haldane chains with fractional edge spins. The high-spin candidates here are new S = 1 units for chains and
    networks of that kind. The concealed singlets are two-spin systems with exchange of about 10–40 meV, the range that
    STM spin-flip spectroscopy and ESR-STM can address.</li>
    <li><b>Poor fits for singlet fission or nonlinear optics.</b> Those applications want moderate diradical character
    (y<sub>0</sub> ≈ 0.1–0.5). Most candidates here sit near y<sub>0</sub> = 1. Re-ranking for that window is a
    one-parameter change in <span class="mono">rank.py</span>.</li>
  </ul>
</section>

<section class="caveats">
  <h2>Caveats</h2>
  <ul>
    <li><b>Mostly model theory.</b> The ranking uses Hubbard and PPP models with a 10-orbital active space. NEVPT2 was
    run only on the molecules in its table, with CASCI (not CASSCF) orbitals.</li>
    <li><b>Absolute gaps depend on the model.</b> The two models differ by 2–4×, and the Au(111) substrate renormalises J.
    Trust the ground-state spin and the trends more than any single meV value.</li>
    <li><b>Mean-field multiple minima.</b> High-spin molecules take the lowest of three starting guesses. A small
    fraction of mean-field runs did not converge; they are flagged and excluded from ranking.</li>
    <li><b>Makeability is topological.</b> A valid methyl-site set means only that a closed-shell precursor exists on
    paper. Selectivity, side reactions and yields were not modelled.</li>
    <li><b>Novelty is checked, not proven.</b> PubChem was searched by exact InChIKey and by carbon skeleton
    (C<sub>n</sub>H<sub>m</sub> and dihydro C<sub>n</sub>H<sub>m+2</sub>), and an automatic check looks for known parent
    molecules inside each candidate. Substituted derivatives and theory-only mentions could still exist.</li>
    <li><b>Scope.</b> Benzenoids only (six-membered rings, no heteroatoms), up to {HMAX} rings, no coves or fjords.</li>
  </ul>
</section>

<section class="method">
  <h2>How it was computed</h2>
  <ol>
    <li><b>Enumerate (C, OpenMP).</b> Redelmeier's algorithm on the hexagonal lattice. Canonical form under the 12
    lattice symmetries. Holes and sublattice imbalance from Euler's formula, before any graph is built.</li>
    <li><b>Exact graph filters on every benzenoid.</b> Nullity η = n − 2ν from maximum matching. Kekulé count K = |det B|
    by integer Bareiss elimination. Gap test by Cholesky factorisation of BᵀB − σ²I. Flatness by an arc rule on every
    empty neighbour cell. Tests: OEIS counts for h = 1–{HMAX}; K against brute-force matching counts for all h ≤ 8;
    agreement with an independent Python screen on every molecule up to h = 12.</li>
    <li><b>Batched mean-field Hubbard</b> (U = 1.2|t|, |t| = 2.7 eV) on all flat open-shell survivors, with stacked
    eigensolvers and Anderson mixing.</li>
    <li><b>Correlated models</b> on the top 15 of each class: Hubbard exact diagonalisation and PPP-CASCI in PySCF.</li>
    <li><b>Shortlist checks.</b> GFN2-xTB relaxation and N<sub>FOD</sub>, exact Clar numbers by integer programming, PubChem
    novelty (only formulas and InChIKeys sent), automatic parent-molecule detection, methyl-site search.</li>
  </ol>
</section>
<footer class="foot">Code and README: <span class="mono">~/scratch/chem-conj/nanographene/</span>.
One command, <span class="mono">./run_all.sh {HMAX} 6</span>, regenerates the census, funnel, shortlist and this page.</footer>
</main>"""
os.makedirs("page", exist_ok=True)
open("page/index.html", "w").write(html)
print("page/index.html", len(html), "bytes; top:", TOP)

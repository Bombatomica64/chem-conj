"""Render page_data.json into page/index.html (the Artifact)."""
import json
import os
from html import escape

D = json.load(open("page_data.json"))
C = {c["tag"]: c for c in D["cands"]}
V = {r["name"]: r for r in D["validation"]}

NAMES = {
    "c-stretch": "Stretched Clar's goblet",
    "t-C3a": "C3 pinwheel triangulene",
    "k-stair": "Phenalenyl–staircase–phenalenyl",
    "c-B": "Triangulene–phenalenyl dumbbell",
    "t-C2b": "Naphtho-[4]triangulene",
    "c-benzoA": "Benzo-goblet (A)",
    "c-benzoC": "Benzo-goblet (C)",
    "k-18": "Linear phenalenyl dimer, Kekulé",
    "t-C3b": "C3 three-arm triplet (b)",
    "t-C3c": "C3 three-arm triplet (c)",
    "t-C2a": "C2v extended triangulene",
}

STORY = {
    "c-stretch": dict(
        kind="Concealed non-Kekulé · singlet diradical",
        why="Same topology class as Clar's goblet: equal sublattices (so Lieb predicts S = 0) but two "
            "zero-energy modes, so no Kekulé structure can be drawn. The two triangulene-like halves are "
            "joined through a naphthalene-wide neck instead of a single ring. Both correlated models "
            "give a singlet ground state with a goblet-sized exchange gap. It is the smallest "
            "goblet homologue our census finds that is not just a benzo-fused goblet.",
        related="Extended analogue of Clar's goblet (C38H18, Au(111), 2020). Published goblet extensions are much "
                "larger: the lateral C62H22 and the π-extended C76H26 tetraradical (2025). This C42H20 member did "
                "not turn up.",
        route="Use the goblet's own strategy. Two methyl groups sit on the sites marked in gold. They are related "
              "by the molecule's C2 axis, so the precursor can be C2-symmetric and built from two identical "
              "halves. Make the polyaryl in solution, sublime it onto Au(111), and anneal at about 300 °C. "
              "Cyclodehydrogenation fuses the aryls, and oxidative ring closure of the methyls forms the last "
              "two zigzag rings.",
    ),
    "t-C3a": dict(
        kind="Lieb high-spin · triplet",
        why="The sublattice imbalance is N_A − N_B = 2, so Lieb's theorem fixes S = 1 for the Hubbard model. "
            "It is compact and C3-symmetric, with the triplet well below the singlet in both models. "
            "Its largest site moment is the smallest of any triplet on our list (0.12): the spin "
            "is spread around the rim and not piled on one corner.",
        related="Triangulene family. The cell pattern contains a [3]triangulene core grown in a pinwheel. "
                "Neither PubChem nor our searches found it. The known on-surface triplets are triangulene, "
                "dibenzo- and π-extended triangulenes and triangulene oligomers.",
        route="Two methyls, on the marked sites. Removing them leaves a closed-shell Kekulé precursor. The pair cannot respect "
              "the C3 axis, so the precursor has lower symmetry than the product and needs a slightly "
              "longer solution synthesis. A dihydro-precursor with tip-induced H removal (the 2017 "
              "triangulene route) is the fallback.",
    ),
    "k-stair": dict(
        kind="Kekulé diradicaloid · singlet",
        why="A closed-shell Kekulé structure exists, but it is poor. Its best Clar structure has 2 sextets, "
            "while the diradical form, with one π electron unpaired at each end, has 5. Gaining three "
            "aromatic sextets pays for breaking a π bond, so y0 ≈ 0.96–0.98. The two phenalenyl-type ends "
            "talk through a [4]phenacene-like staircase.",
        related="Shares the zethrene design (two phenalenyl units bridged by a benzenoid linker). Here the "
                "linker is a phenacene staircase, not an acene or a single ring. It is not in PubChem as the "
                "parent hydrocarbon. Treat it as a new member of a known family.",
        route="Phenacene staircases are classic on-surface products. Two methyls, related by the C2 axis, close "
              "the two terminal phenalenyl rings. The ends carry the spin, so this is the most reactive "
              "candidate here. Expect it to be stable only in UHV.",
    ),
    "c-B": dict(
        kind="Concealed non-Kekulé · singlet diradical",
        why="Another concealed non-Kekulé system, but with a different arrangement from the goblet. A "
            "triangulene and an inverted phenalenyl-type unit are linked along a zigzag row, so one "
            "unpaired electron sits at each end. It has the weakest coupling on the list (J ≈ 9–13 meV "
            "after calibration). That makes it nearly two free spins, a good test of how far apart spins "
            "can sit and still be read by inelastic spin-flip spectroscopy.",
        related="A different arrangement within the same class as Clar's goblet (concealed non-Kekulé, 12 rings, no fjord). "
                "No exact or skeleton match in PubChem.",
        route="Two methyls (marked). The molecule has no symmetry, so the precursor needs an unsymmetrical "
              "coupling sequence. Expect a longer solution synthesis than for the goblet-type candidates.",
    ),
    "t-C2b": dict(
        kind="Lieb high-spin · triplet",
        why="[4]Triangulene has S = 3/2. Fusing a naphtho unit onto one edge removes one majority-sublattice "
            "excess, so the spin drops to S = 1. This candidate has the largest singlet–triplet "
            "separation on the list, so the triplet should survive substrate screening best.",
        related="Extended analogue of [4]triangulene, which has been made on surfaces. The parent is "
                "close, so its novelty is modest.",
        route="Two methyls, related by the mirror line. A [4]triangulene-type methyl precursor with "
              "one extra aryl on one edge should work. This is the most conservative route on the list.",
    ),
}

ORDER = ["c-stretch", "t-C3a", "k-stair", "c-B", "t-C2b"]
RUN = ["c-benzoA", "c-benzoC", "k-18", "t-C3b", "t-C3c", "t-C2a"]


def f(x, n=2, dash="—"):
    if x is None:
        return dash
    return f"{x:.{n}f}"


def sub(formula):
    import re
    return re.sub(r"(\d+)", r"<sub>\1</sub>", formula)


def novelty_line(c):
    nv = c["novelty"]
    srch = ", ".join(f"{sub(k)}: {v}" for k, v in nv["formula_hits_searched"].items())
    if nv["exact_cids"] or nv["skeleton_hits"]:
        return f"Found in PubChem: CID {', '.join(str(h['cid']) for h in nv['skeleton_hits'])}"
    return (f"Not in PubChem: no exact InChIKey match, and no compound with the same carbon skeleton among "
            f"{srch} entries.")


def card(rank, tag):
    c = C[tag]; s = STORY[tag]
    singlet = c["S"] == 0
    if singlet:
        y0 = f"{f(c['ppp_y0'])} <span class=\"muted\">PUHF</span> / {f(c['ppp_cas_y0'])} <span class=\"muted\">CAS</span>"
        gap_label = "ΔE<sub>ST</sub> (T − S)"
        gap = f"{f(c['hub_gap'],0)} – {f(c['ppp_gap'],0)} meV"
        if c.get("J_cal_hub"):
            gap += f"<div class=\"note\">goblet-calibrated: {f(c['J_cal_hub'],0)} / {f(c['J_cal_ppp'],0)} meV</div>"
    else:
        y0 = "<span class=\"muted\">n/a: S = 1, two unpaired e⁻ by Lieb</span>"
        gap_label = "ΔE<sub>ST</sub> (S − T)"
        gap = f"{f(c['hub_gap'],0)} – {f(c['ppp_gap'],0)} meV"
    clar = ""
    if c.get("clar"):
        clar = f"<tr><th>Clar sextets</th><td>{c['clar'].get('0')} closed-shell → {c['clar'].get('2')} diradical</td></tr>"
    return f"""
<article class="cand" id="{tag}">
  <header class="cand-head">
    <span class="rank">#{rank}</span>
    <div>
      <h3>{escape(NAMES[tag])}</h3>
      <p class="kind">{s['kind']} · <span class="mono">{sub(c['formula'])}</span> · {c['h']} rings · {c['pg']}</p>
    </div>
  </header>
  <div class="cand-body">
    <figure class="mol">{c['svg']}
      <figcaption>Mean-field Hubbard spin density (U = 1.2|t|, {'broken-symmetry singlet' if singlet else 'S<sub>z</sub> = 1'}). Gold squares are proposed methyl sites.</figcaption>
    </figure>
    <div class="facts">
      <table class="kv">
        <tr><th>Ground state</th><td>{'singlet (S = 0)' if singlet else 'triplet (S = 1)'}, Hubbard-CAS and PPP-CAS agree</td></tr>
        <tr><th>y<sub>0</sub> (PPP)</th><td>{y0}</td></tr>
        <tr><th>{gap_label}</th><td>{gap}<div class="note">range: Hubbard-CAS(10,10) to PPP-CASCI(10,10)</div></td></tr>
        <tr><th>Gap</th><td>Hückel {f(c['gap_huckel_eV'])} eV · spin-split MF {f(c['mf_gap_eV'])} eV</td></tr>
        {clar}
        <tr><th>Max site moment</th><td>{f(c['mmax'])} μ<sub>B</sub>/2 <span class="muted">(lower = less radical-localised)</span></td></tr>
        <tr><th>GFN2-xTB</th><td>N<sub>FOD</sub> {f(c['nfod'])} · relaxes planar (RMS {f(c['planarity'],3)} Å)</td></tr>
      </table>
    </div>
  </div>
  <div class="cand-text">
    <div><h4>Why it is interesting</h4><p>{s['why']}</p></div>
    <div><h4>Novelty evidence</h4><p>{novelty_line(c)}</p><p class="flag">{s['related']}</p></div>
    <div><h4>Route sketch</h4><p>{s['route']}</p></div>
  </div>
</article>"""


def val_row(name, lit, comp, ok):
    cls = {"y": "ok", "p": "part", "n": "bad"}[ok]
    word = {"y": "match", "p": "trend only", "n": "miss"}[ok]
    return f"<tr><td>{name}</td><td>{lit}</td><td>{comp}</td><td><span class=\"pill {cls}\">{word}</span></td></tr>"


v = V
G = V["Clar's goblet"]
rows = [
    val_row("[3]Triangulene C<sub>22</sub>H<sub>12</sub>", "S = 1 (Pavliček 2017, NaCl/Cu)",
            f"S = 1 in Hubbard-CAS and PPP-CAS; T below S by {f(v['[3]triangulene']['cas_gap_meV'],0)}–{f(v['[3]triangulene']['ppp_cas_gap_meV'],0)} meV", "y"),
    val_row("[4]Triangulene C<sub>33</sub>H<sub>15</sub>", "S = 3/2", "S = 3/2 (Hubbard-CAS)", "y"),
    val_row("[5]Triangulene C<sub>46</sub>H<sub>18</sub>", "S = 2 (Su 2019, Sci. Adv.)", "S = 2 in both models", "y"),
    val_row("Clar's goblet C<sub>38</sub>H<sub>18</sub>", "singlet, J = 23 meV (IETS on Au(111), Mishra 2020)",
            f"singlet; {f(G['cas_gap_meV'],0)} (Hubbard-CAS), {f(G['mf_dEST_yam_meV'],0)} (MF, Yamaguchi), {f(G['ppp_cas_gap_meV'],0)} meV (PPP-CAS)", "y"),
    val_row("[3]/[4]/[5]Rhombene", "open-shell character grows with size; J of the largest &gt; 100 meV (Mishra 2021)",
            f"y<sub>0</sub> {f(v['[3]rhombene']['ppp_y0'])} / {f(v['[4]rhombene']['ppp_y0'])} / {f(v['[5]rhombene']['ppp_y0'])}; [5] gap {f(v['[5]rhombene']['cas_gap_meV'],0)}–{f(v['[5]rhombene']['ppp_cas_gap_meV'],0)} meV", "y"),
    val_row("Bisanthene / teranthene / quarteranthene", "y<sub>0</sub> 0.12 / 0.59 / 0.84 (Kubo, UBHandHLYP; search snippet)",
            f"y<sub>0</sub> {f(v['bisanthene']['ppp_y0'])} / {f(v['teranthene']['ppp_y0'])} / {f(v['quarteranthene']['ppp_y0'])} (PPP-PUHF)", "y"),
    val_row("peri-Tetracene → peri-pentacene", "open-shell singlets; J<sub>eff</sub> 40.5 meV for peri-pentacene on Au(111)",
            f"y<sub>0</sub> {f(v['peri-tetracene']['ppp_y0'])} → {f(v['peri-pentacene']['ppp_y0'])}; gap {f(v['peri-pentacene']['cas_gap_meV'],0)}–{f(v['peri-pentacene']['ppp_cas_gap_meV'],0)} meV", "p"),
    val_row("Pentacene, benzene (controls)", "closed shell", f"closed shell; y<sub>0</sub> {f(v['pentacene']['ppp_y0'])}, {f(v['benzene']['ppp_y0'])}", "y"),
]

fmax = D["funnel"][0][1]
import math
funnel_html = ""
for label, n in D["funnel"]:
    w = 100 * math.log10(n) / math.log10(fmax)
    funnel_html += (f"<li><div class=\"bar\" style=\"--w:{w:.1f}%\"></div><span class=\"num\">{n:,}</span>"
                    f"<span class=\"lab\">{label}</span></li>")

cards = "".join(card(i + 1, t) for i, t in enumerate(ORDER))
runners = ""
for t in RUN:
    c = C[t]
    g = (f"T−S {f(c['hub_gap'],0)}–{f(c['ppp_gap'],0)} meV" if c["S"] == 0 else
         f"S−T {f(c['hub_gap'],0)}–{f(c['ppp_gap'],0)} meV")
    runners += (f"<figure class=\"mini\">{c['svg'].replace('width="260"', 'width="150"')}<figcaption><b>{escape(NAMES[t])}</b>"
                f"<span class=\"mono\">{sub(c['formula'])} · S = {c['S']} · {g}</span>"
                f"<span class=\"muted\">not in PubChem</span></figcaption></figure>")

css = open("page.css").read()
html = f"""<title>Open-Shell Nanographene Shortlist</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Bricolage+Grotesque:opsz,wght@12..96,500;12..96,700&family=Source+Serif+4:opsz,wght@8..60,400;8..60,600&family=JetBrains+Mono:wght@400;600&display=swap">
<style>{css}</style>
<main class="wrap">
<header class="top">
  <p class="eyebrow">Computational proposal · benzenoids with ≤ 12 rings · 1 Dec 2026</p>
  <h1>Five open-shell nanographenes to try next</h1>
  <p class="lede">I enumerated all 849,285 benzenoid hydrocarbons with up to 12 rings and screened them for
  radical character with graph theory, the Hubbard and PPP π-electron models, and GFN2-xTB.
  The pipeline was first checked against molecules already made on Au(111). Five candidates came out on top.
  Each is flat, has a closed-shell methyl precursor on paper, and could not be found in PubChem.</p>
  <p class="warn"><b>Predictions only.</b> None of these molecules has been synthesised, and every number on this
  page comes from model Hamiltonians or semi-empirical theory. The caveats are listed at the end.</p>
  <figure class="legend" aria-label="legend">
    <span><i class="dot up"></i>spin up</span><span><i class="dot dn"></i>spin down</span>
    <span><i class="sq"></i>proposed methyl site</span><span>circle area ∝ |local moment|</span>
  </figure>
</header>

<section>
  <h2>Ranked candidates</h2>
  <p class="sec-lede">The ranking weighs the kind of magnetism, how measurable it is by STM spin-flip spectroscopy
  (5–300 meV), symmetry (a simpler precursor), how localised the spin is, and how far the candidate is from a known
  molecule. y<sub>0</sub> is the diradical character (0 = closed shell, 1 = pure diradical).</p>
  {cards}
</section>

<section>
  <h2>Runners-up</h2>
  <p class="sec-lede">These also passed every filter and are absent from PubChem. Most are one benzo ring away
  from a top candidate or from a known molecule, so they make weaker novelty claims.</p>
  <div class="minis">{runners}</div>
</section>

<section class="two">
  <div>
    <h2>The funnel</h2>
    <p class="sec-lede">Bar length is on a log scale. The 12-ring enumeration reproduces OEIS A018190 exactly:
    1, 1, 3, 7, 22, 81, 331, 1435, 6505, 30086, 141229, 669584.</p>
    <ol class="funnel">{funnel_html}</ol>
    <p class="note">Of all 106 concealed non-Kekulé benzenoids with ≤ 12 rings (N<sub>A</sub> = N<sub>B</sub> but with zero modes), only
    5 are flat. Clar's goblet is the only one with 11 rings, and our census ran all 47 that have no fjord through both correlated models.</p>
  </div>
  <div>
    <h2>Validation on known molecules</h2>
    <p class="sec-lede">The same code was run on molecules with literature data before it was used on new ones.</p>
    <div class="tscroll"><table class="val">
      <thead><tr><th>Molecule</th><th>Literature</th><th>This pipeline</th><th></th></tr></thead>
      <tbody>{''.join(rows)}</tbody>
    </table></div>
    <p class="note">Calibration: for the goblet class the two models bracket experiment (17 and 61–70 vs 23 meV).
    Scaling each model by the goblet ratio gives J values for the new concealed molecules that agree to within
    2 meV, which is why those cards quote a calibrated number. For Kekulé diradicaloids such as peri-pentacene,
    both models overestimate the gap measured on Au(111) by 4–7×. Read the k-stair gap as an upper bound.</p>
  </div>
</section>

<section class="caveats">
  <h2>Caveats</h2>
  <ul>
    <li><b>No ab initio multireference theory.</b> The ΔE<sub>ST</sub> and y<sub>0</sub> values come from Hubbard and PPP model
    Hamiltonians with a CAS(10,10) active space. A single UB3LYP/6-31G run on a C<sub>38</sub> molecule took more than 10
    minutes on the shared server, so DFT and CASSCF/NEVPT2 were left for follow-up.</li>
    <li><b>Absolute gaps are model-dependent.</b> Hubbard and PPP differ by a factor of 2–4, and the active-space choice moves
    PPP gaps by about 15%. The Au(111) substrate screens and renormalises J. Trust the trends and the ground-state spin more than any single meV value.</li>
    <li><b>y<sub>0</sub> is a PUHF-type index.</b> UHF-based y<sub>0</sub> overestimates diradical character in weakly coupled systems.
    It reproduced the anthene literature trend but overshot bisanthene (0.26 vs 0.12).</li>
    <li><b>Makeability is topological.</b> "Methyl sites exist" means only that a closed-shell precursor exists on paper.
    Ring-closure selectivity, side reactions, rearrangements and yields were not modelled.</li>
    <li><b>Novelty is checked, not proven.</b> PubChem was searched by exact InChIKey and by carbon skeleton
    (C<sub>n</sub>H<sub>m</sub> and the dihydro C<sub>n</sub>H<sub>m+2</sub>), plus targeted literature searches. Substituted derivatives,
    theory-only mentions and very recent preprints could still exist. A SciFinder/Reaxys substructure search is the next step.</li>
    <li><b>Scope.</b> Only benzenoids (six-membered rings, no heteroatoms) with ≤ 12 rings were screened, and coves and fjords were
    excluded. Wahab &amp; Gershoni-Poranne (PCCP 2025) already screened all benzenoids up to 10 rings with xTB, so small
    open-shell benzenoids are not new territory. All five candidates here have 12 rings.</li>
    <li><b>Mean-field convergence.</b> 742 of 9,065 mean-field runs stopped at the iteration cap. They were kept and flagged, and none is on the shortlist.</li>
  </ul>
</section>

<section class="method">
  <h2>How it was computed</h2>
  <ol>
    <li><b>Enumerate.</b> Polyhexes grow cell by cell on the hexagonal lattice, are reduced to a canonical form under the 12 lattice
    symmetries, and are discarded if they contain a hole.</li>
    <li><b>Graph screen.</b> Hückel spectrum, nullity η, Kekulé count K = √|det A|, sublattice imbalance (Lieb: S = |N<sub>A</sub> − N<sub>B</sub>|/2),
    and steric checks on ideal planar geometry with C–H bonds.</li>
    <li><b>Mean-field Hubbard</b> at U = 1.2|t| with |t| = 2.7 eV: broken-symmetry singlet vs high-spin states, local moments, and Yamaguchi-projected gaps.</li>
    <li><b>Correlated models.</b> Exact diagonalisation of Hubbard in a 10-orbital active space. PPP (t = −2.4 eV, U = 11.26 eV,
    Ohno interpolation) UHF for y<sub>0</sub>, and PPP-CASCI(10,10) in PySCF for spin gaps and natural occupations.</li>
    <li><b>GFN2-xTB</b> (tblite): relaxation from a slightly buckled start, and N<sub>FOD</sub> at 5000 K.</li>
    <li><b>Novelty.</b> PubChem PUG REST (only formulas and InChIKeys sent), plus literature searches. <b>Precursor sites</b>: smallest set of edge
    CH carbons whose removal leaves a perfect matching, preferring symmetric, high-spin sites.</li>
  </ol>
</section>
<footer class="foot">Scripts and a README to reproduce everything are in <span class="mono">~/scratch/chem-conj/nanographene/</span>.
Spin-density pictures use mean-field Hubbard. Gaps are given in meV, with |t| = 2.7 eV.</footer>
</main>"""
os.makedirs("page", exist_ok=True)
open("page/index.html", "w").write(html)
print(len(html))

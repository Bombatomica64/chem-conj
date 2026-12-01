"""Novelty check against PubChem (PUG REST). Sends only formulas, InChIKeys and CIDs.

For each candidate:
  1. exact InChIKey lookup of the radical/Kekulé structure;
  2. carbon-skeleton search: every PubChem compound with formula CnHm or the dihydro form CnH(m+2)
     (how non-Kekulé radicals are often deposited, e.g. 4H-triangulene) is compared by its
     carbon skeleton (bond orders, H and radicals ignored) with networkx graph isomorphism.
"""
import json
import time
import urllib.parse
import urllib.request

import networkx as nx
from rdkit import Chem
from rdkit.Chem.inchi import MolToInchiKey, MolToInchi

from ng import Benzenoid

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
UA = {"User-Agent": "benzenoid-novelty-check/0.1"}


def to_rdkit(b: Benzenoid):
    G = nx.from_numpy_array(b.A)
    match = nx.max_weight_matching(G, maxcardinality=True)
    dbl = {frozenset(e) for e in match}
    rw = Chem.RWMol()
    for i in range(b.n):
        a = Chem.Atom(6)
        a.SetNoImplicit(True)
        nh = 1 if b.deg[i] == 2 else 0
        a.SetNumExplicitHs(nh)
        rw.AddAtom(a)
    for i, j in G.edges():
        rw.AddBond(int(i), int(j), Chem.BondType.DOUBLE if frozenset((i, j)) in dbl else Chem.BondType.SINGLE)
    matched = set().union(*dbl) if dbl else set()
    for i in range(b.n):
        if i not in matched:
            rw.GetAtomWithIdx(i).SetNumRadicalElectrons(1)
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return m


def skeleton_graph_from_smiles(smi):
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return None
    G = nx.Graph()
    for a in m.GetAtoms():
        if a.GetAtomicNum() != 6:
            if a.GetAtomicNum() != 1:
                return None  # heteroatom-containing: not a pure hydrocarbon skeleton
            continue
        G.add_node(a.GetIdx())
    for bd in m.GetBonds():
        i, j = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
        if i in G and j in G:
            G.add_edge(i, j)
    return G


def get(url, retries=3):
    for k in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            time.sleep(2 + 3 * k)
        except Exception:
            time.sleep(2 + 3 * k)
    return "ERROR"


def cids_by_formula(formula):
    r = get(f"{BASE}/compound/fastformula/{formula}/cids/JSON")
    time.sleep(0.4)
    if r in (None, "ERROR"):
        return [] if r is None else "ERROR"
    return r.get("IdentifierList", {}).get("CID", [])


def smiles_for(cids):
    out = {}
    for k in range(0, len(cids), 100):
        chunk = ",".join(map(str, cids[k:k + 100]))
        r = get(f"{BASE}/compound/cid/{chunk}/property/SMILES,IUPACName/JSON")
        time.sleep(0.4)
        if r in (None, "ERROR"):
            continue
        for p in r["PropertyTable"]["Properties"]:
            out[p["CID"]] = (p.get("SMILES") or p.get("CanonicalSMILES") or p.get("ConnectivitySMILES"),
                             p.get("IUPACName"))
    return out


def check(b: Benzenoid):
    m = to_rdkit(b)
    smi = Chem.MolToSmiles(m)
    key = MolToInchiKey(m)
    res = dict(smiles=smi, inchikey=key, inchi=MolToInchi(m))
    r = get(f"{BASE}/compound/inchikey/{key}/cids/JSON")
    time.sleep(0.4)
    res["exact_cids"] = [] if r is None else ("ERROR" if r == "ERROR" else r["IdentifierList"]["CID"])
    target = nx.from_numpy_array(b.A)
    hits = []
    searched = {}
    for f in (f"C{b.n}H{b.nH}", f"C{b.n}H{b.nH + 2}"):
        cids = cids_by_formula(f)
        searched[f] = len(cids) if cids != "ERROR" else "ERROR"
        if cids == "ERROR" or not cids:
            continue
        for cid, (s, name) in smiles_for(cids).items():
            G = skeleton_graph_from_smiles(s) if s else None
            if G is not None and G.number_of_nodes() == b.n and nx.is_isomorphic(G, target):
                hits.append(dict(cid=cid, formula=f, name=name))
    res["formula_hits_searched"] = searched
    res["skeleton_hits"] = hits
    return res

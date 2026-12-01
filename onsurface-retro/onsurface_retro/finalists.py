"""Checks that only run on finalist routes: a cheap 3D steric check and a PubChem lookup.

3D: RDKit ETKDG + MMFF94 on the monomer (fixed seed). Reports the closest non-bonded H...H
contact (atoms > 3 bonds apart) and the mean biaryl twist; H...H < 1.9 A flags overcrowding.

PubChem: exact InChIKey lookup of the monomer as Br and as I, and of the parent hydrocarbon. Only
InChIKeys are sent; responses are cached in lit/pubchem_cache.json so reruns are offline.
"""
from __future__ import annotations

import json
import math
import os
import time
import urllib.error
import urllib.request

from rdkit import Chem
from rdkit.Chem import AllChem

from .graph import Mol

CACHE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "lit", "pubchem_cache.json")


def monomer_rdkit(m: Mol, halogen="Br"):
    rm = Chem.RWMol(m.kekule_rdkit())
    z = {"Br": 35, "I": 53, "H": None}[halogen]
    if z is None:
        for a in sorted([a.GetIdx() for a in rm.GetAtoms() if a.GetAtomicNum() == 35], reverse=True):
            nb = rm.GetAtomWithIdx(a).GetNeighbors()[0]
            nb.SetNumExplicitHs(nb.GetNumExplicitHs() + 1)
            rm.RemoveAtom(a)
    else:
        for a in rm.GetAtoms():
            if a.GetAtomicNum() == 35:
                a.SetAtomicNum(z)
    mol = rm.GetMol()
    Chem.SanitizeMol(mol)
    return mol


def steric_check(m: Mol, seed=0xF00D):
    mol = Chem.AddHs(monomer_rdkit(m, "Br"))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        return {"ok": False, "note": "embedding failed"}
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
        props = AllChem.MMFFGetMoleculeProperties(mol)
        ff = AllChem.MMFFGetMoleculeForceField(mol, props)
        e = ff.CalcEnergy()
    except Exception:
        e = float("nan")
    conf = mol.GetConformer()
    dm = Chem.GetDistanceMatrix(mol)
    hs = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 1]
    dmin = 9.9
    for i in range(len(hs)):
        for j in range(i + 1, len(hs)):
            a, b = hs[i], hs[j]
            if dm[a, b] > 3:
                d = (conf.GetAtomPosition(a) - conf.GetAtomPosition(b)).Length()
                dmin = min(dmin, d)
    twists = []
    for b in mol.GetBonds():
        if b.GetBondType() == Chem.BondType.SINGLE and not b.IsInRing():
            a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
            if a1.GetIsAromatic() and a2.GetIsAromatic():
                n1 = [n.GetIdx() for n in a1.GetNeighbors() if n.GetIdx() != a2.GetIdx() and n.GetAtomicNum() == 6]
                n2 = [n.GetIdx() for n in a2.GetNeighbors() if n.GetIdx() != a1.GetIdx() and n.GetAtomicNum() == 6]
                if n1 and n2:
                    from rdkit.Chem import rdMolTransforms as T
                    t = abs(T.GetDihedralDeg(conf, n1[0], a1.GetIdx(), a2.GetIdx(), n2[0]))
                    twists.append(min(t, 180 - t))
    return {"ok": True, "mmff_kcal": round(e, 1), "min_HH": round(dmin, 2),
            "crowded": dmin < 1.9, "mean_biaryl_twist": round(sum(twists) / len(twists), 1) if twists else None}


def _load_cache():
    try:
        with open(CACHE) as f:
            return json.load(f)
    except Exception:
        return {}


def _save_cache(c):
    """Merge with whatever is on disk (another run may have added keys), then replace atomically."""
    os.makedirs(os.path.dirname(CACHE), exist_ok=True)
    merged = _load_cache()
    merged.update(c)
    tmp = f"{CACHE}.{os.getpid()}.tmp"
    with open(tmp, "w") as f:
        json.dump(merged, f, indent=1, sort_keys=True)
    os.replace(tmp, CACHE)


def pubchem_cids(inchikey, cache, offline=False):
    if inchikey in cache:
        return cache[inchikey]
    if offline:
        return None
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/{inchikey}/cids/JSON"
    req = urllib.request.Request(url, headers={"User-Agent": "onsurface-retro/0.1 (structure lookup)"})
    try:
        with urllib.request.urlopen(req, timeout=20) as r:
            cids = json.load(r).get("IdentifierList", {}).get("CID", [])
    except urllib.error.HTTPError as e:
        cids = [] if e.code == 404 else None
    except Exception:
        cids = None
    time.sleep(0.25)  # PubChem asks for <= 5 requests/s
    if cids is not None:
        cache[inchikey] = cids
    return cids


def pubchem_monomer(m: Mol, offline=False):
    cache = _load_cache()
    out = {}
    for hal in ("Br", "I", "H"):
        try:
            mol = monomer_rdkit(m, hal)
        except Exception:
            continue
        ik = Chem.MolToInchiKey(mol)
        cids = pubchem_cids(ik, cache, offline)
        out[hal] = {"inchikey": ik, "smiles": Chem.MolToSmiles(mol), "cids": cids}
    _save_cache(cache)
    return out

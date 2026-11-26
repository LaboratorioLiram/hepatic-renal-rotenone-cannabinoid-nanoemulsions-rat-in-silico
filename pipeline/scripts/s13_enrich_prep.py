# -*- coding: utf-8 -*-
"""13 - Enrichment test: for some panel targets, 15 ACTIVES (ChEMBL, pChEMBL >= 7) and 30 measured INACTIVES
(pChEMBL <= 5) matched by size (number of heavy atoms +-3), to check whether the docking score discriminates actives."""
import os, sys, csv, random, time, requests
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from meeko import MoleculePreparation, PDBQTWriterLegacy
CH = "https://www.ebi.ac.uk/chembl/api/data"
TGT = {"Cnr1-5XRA": "P21554", "Cnr2-5ZTY": "P34972", "Pparg-2PRG": "P37231", "Nos2-3E7G": "P35228"}   # human UniProt accessions
OUT = os.path.join(ROOT, "enrichment"); os.makedirs(OUT, exist_ok=True)
random.seed(7)

def get(url, **kw):
    for _ in range(8):
        try:
            r = requests.get(url, timeout=90, **kw)
            if r.status_code == 200: return r.json()
        except Exception: pass
        time.sleep(8)
    raise RuntimeError(url)

def acts(chembl_t):
    out, url, params = [], f"{CH}/activity.json", {"target_chembl_id": chembl_t, "standard_relation": "=", "pchembl_value__isnull": "false", "limit": 1000}
    while url:
        d = get(url, params=params); params = None
        out += [(a["molecule_chembl_id"], float(a["pchembl_value"]), a.get("canonical_smiles")) for a in d["activities"] if a.get("pchembl_value")]
        url = ("https://www.ebi.ac.uk" + d["page_meta"]["next"]) if d["page_meta"]["next"] else None
    return out

prep = MoleculePreparation(); summary = []
for gene, uni in TGT.items():
    if os.path.exists(os.path.join(OUT, f"{gene}_set.csv")): print(gene, 'already done'); continue
    tinfo = get(f"{CH}/target.json", params={"target_components__accession": uni, "target_type": "SINGLE PROTEIN", "limit": 5})["targets"]
    tid = tinfo[0]["target_chembl_id"]; print(gene, uni, "->", tid, tinfo[0]["pref_name"])
    A = acts(tid); best = {}
    for mid, p, smi in A:
        if smi: best.setdefault(mid, []).append((p, smi))
    mol_p = {m: (np.median([p for p, _ in v]), v[0][1]) for m, v in best.items()}
    ok = {}
    for m, (p, smi) in mol_p.items():
        mol = Chem.MolFromSmiles(smi)
        if mol is None: continue
        frag = max(Chem.GetMolFrags(mol, asMols=True), key=lambda x: x.GetNumHeavyAtoms())   # maior fragmento (remove sais)
        if 12 <= frag.GetNumHeavyAtoms() <= 45: ok[m] = (p, frag)
    act = [m for m, (p, _) in ok.items() if p >= 7]; ina = [m for m, (p, _) in ok.items() if p <= 5]
    print(f"   moleculas={len(ok)} ativos(>=7)={len(act)} inativos(<=5)={len(ina)}")
    if len(act) < 15 or len(ina) < 30: summary.append((gene, tid, len(act), len(ina), "INSUFICIENTE")); continue
    A15 = random.sample(act, 15); used = set(); I = []
    for m in A15:                                   # inactives matched by size to each active (2 per active)
        nh = ok[m][1].GetNumHeavyAtoms(); pool = sorted([i for i in ina if i not in used], key=lambda i: abs(ok[i][1].GetNumHeavyAtoms() - nh))
        for i in pool[:2]: used.add(i); I.append(i)
    rows = []
    for lab, ids in (("active", A15), ("inactive", I)):
        for m in ids:
            frag = ok[m][1]; mh = Chem.AddHs(frag); ps = AllChem.ETKDGv3(); ps.randomSeed = 11
            if AllChem.EmbedMolecule(mh, ps) != 0: continue
            try: AllChem.MMFFOptimizeMolecule(mh, maxIters=2000)
            except Exception: pass
            try:
                s, okk, err = PDBQTWriterLegacy.write_string(prep.prepare(mh)[0])
            except Exception: continue
            if not okk: continue
            f = os.path.join(OUT, f"{gene}_{m}.pdbqt"); open(f, "w").write(s)
            rows.append(dict(gene=gene, chembl=m, label=lab, pchembl=round(ok[m][0], 2), heavy=frag.GetNumHeavyAtoms(), smiles=Chem.MolToSmiles(frag), file=os.path.basename(f)))
    with open(os.path.join(OUT, f"{gene}_set.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    na = sum(r["label"] == "active" for r in rows); ni = len(rows) - na
    print(f"   conjunto: {na} ativos / {ni} inativos | atomos pesados medios: ativos {np.mean([r['heavy'] for r in rows if r['label']=='active']):.1f} x inativos {np.mean([r['heavy'] for r in rows if r['label']=='inactive']):.1f}")
    summary.append((gene, tid, na, ni, "ok"))
print(summary)

# -*- coding: utf-8 -*-
"""06 - Redocking validation: RMSD (heavy atoms, symmetry-corrected, NO superposition) between the
crystallographic pose of the reference ligand and the redocked poses (starting from the ideal CCD geometry).
Criterion: mean RMSD of the top-1 pose across seeds <= 2.0 A, per scoring function."""
import os, sys, csv, glob, warnings, statistics as st
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, TARGETS, SEEDS_VINA, SEEDS_VINARDO, RMSD_CUT
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from meeko import PDBQTMolecule, RDKitMolCreate
warnings.filterwarnings("ignore")
CCD = os.path.join(ROOT, "ligands", "ccd"); LIG = os.path.join(ROOT, "ligands")

def crystal_mol(t):
    """crystallographic ligand with CCD bond orders (template) and crystal coordinates"""
    tpl = Chem.RemoveHs(Chem.MolFromMolFile(os.path.join(CCD, f"{t['ref']}_ideal.sdf"), removeHs=False))
    pdbm = Chem.MolFromPDBFile(os.path.join(LIG, f"ref_{t['gene']}_{t['ref']}.pdb"), removeHs=True, sanitize=False)
    m = AllChem.AssignBondOrdersFromTemplate(tpl, pdbm); Chem.SanitizeMol(m); return m

def poses(path):
    pm = PDBQTMolecule(open(path).read(), skip_typing=True)
    mol = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(pm)[0]); out = []
    for cid in range(mol.GetNumConformers()):
        p = Chem.Mol(mol); p.RemoveAllConformers(); p.AddConformer(Chem.Conformer(mol.GetConformer(cid)), assignId=True); out.append(p)
    return out

rows, summ = [], []
print(f"{'target':14s} {'ref':4s} {'scoring':8s} {'top1 per seed (A)':26s} {'mean':>6s} {'best/20':>9s}  verdict")
for t in TARGETS:
    ref = crystal_mol(t)
    # SELF-CHECK: RMSD of the crystal against itself must be 0
    assert rdMolAlign.CalcRMS(Chem.Mol(ref), Chem.Mol(ref)) < 1e-3
    res = {}
    for sf, seeds in (("vina", SEEDS_VINA), ("vinardo", SEEDS_VINARDO)):
        tops, allv = [], []
        for sd in seeds:
            f = os.path.join(ROOT, "results", sf, f"{t['gene']}_ref_{t['ref']}_seed{sd}.pdbqt")
            if not os.path.exists(f): continue
            v = []
            for p in poses(f):
                try: v.append(rdMolAlign.CalcRMS(p, ref))
                except Exception: v.append(float("nan"))
            tops.append(v[0]); allv += v
            rows.append(dict(gene=t["gene"], scoring=sf, seed=sd, rmsd_top1=round(v[0], 2), rmsd_best_of_20=round(float(np.nanmin(v)), 2), n_modes=len(v)))
        if not tops: continue
        mean = st.mean(tops); sd_ = st.pstdev(tops) if len(tops) > 1 else 0.0
        res[sf] = (mean, sd_, min(allv), mean <= RMSD_CUT)
        print(f"{t['gene']:14s} {t['ref']:4s} {sf:8s} {' '.join('%5.2f' % x for x in tops):26s} {mean:6.2f} {min(allv):9.2f}  {'PASS' if mean <= RMSD_CUT else 'FAIL'}")
    if "vina" in res and "vinardo" in res:
        cat = "both" if res["vina"][3] and res["vinardo"][3] else "vina_only" if res["vina"][3] else "vinardo_only" if res["vinardo"][3] else "none"
        summ.append(dict(gene=t["gene"], pdb=t["pdb"], organism=t["org"], ref=t["ref"], ref_name=t["ref_name"], category=cat,
                         vina_mean=round(res["vina"][0], 2), vina_sd=round(res["vina"][1], 2), vina_best_any=round(res["vina"][2], 2),
                         vinardo_mean=round(res["vinardo"][0], 2), vinardo_sd=round(res["vinardo"][1], 2), vinardo_best_any=round(res["vinardo"][2], 2)))
for name, data in (("redock_per_seed.csv", rows), ("validation_summary.csv", summ)):
    if data:
        with open(os.path.join(ROOT, "results", name), "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
print("\ncategorias:", {c: [s["gene"] for s in summ if s["category"] == c] for c in ("both", "vina_only", "vinardo_only", "none")})

# -*- coding: utf-8 -*-
"""18 - Sensitivity analysis: redocking of the ACIDIC reference ligands (COOH, thiazolidinedione) in the
ionised form at pH 7.4, to test whether the validation failure comes from the ligand protonation state.
(Rotenone, CBD and THC are neutral and are not affected.)"""
import os, sys, csv, subprocess, time, warnings, statistics as st
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, TARGETS, VINA, SEEDS_VINA, SEEDS_VINARDO, EXH, MODES
from s05_dock import box
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate
ACID = {"cooh": Chem.MolFromSmarts("[CX3](=O)[OX2H1]"), "tzd": Chem.MolFromSmarts("[#6]1(=O)[NX3H1][#6](=O)[#16][#6]1")}
OUT = os.path.join(ROOT, "results", "ionized"); os.makedirs(OUT, exist_ok=True)

def ionize(m):
    rw = Chem.RWMol(m); n = 0
    for pat, idx in ((ACID["cooh"], 2), (ACID["tzd"], 2)):          # O-H of the carboxylic acid; N-H of the TZD
        for mt in rw.GetSubstructMatches(pat):
            a = rw.GetAtomWithIdx(mt[idx]); a.SetFormalCharge(-1); a.SetNumExplicitHs(0); n += 1
    mm = rw.GetMol(); Chem.SanitizeMol(mm); return mm, n

def run(job):
    gene, lp, sf, sd, c, s = job; out = os.path.join(OUT, f"{sf}_{gene}_seed{sd}.pdbqt")
    if os.path.exists(out): return "cache"
    cmd = [VINA, "--receptor", os.path.join(ROOT, "receptors", f"{gene}_rec.pdbqt"), "--ligand", lp, "--scoring", sf, "--center_x", f"{c[0]:.3f}", "--center_y", f"{c[1]:.3f}", "--center_z", f"{c[2]:.3f}",
           "--size_x", f"{s[0]:.2f}", "--size_y", f"{s[1]:.2f}", "--size_z", f"{s[2]:.2f}", "--exhaustiveness", str(EXH), "--num_modes", str(MODES), "--seed", str(sd), "--cpu", "4", "--out", out]
    return subprocess.run(cmd, capture_output=True, text=True).returncode

def main():
    prep = MoleculePreparation(); jobs = []; sel = []
    for t in TARGETS:
        m = Chem.MolFromMolFile(os.path.join(ROOT, "ligands", "ccd", f"{t['ref']}_ideal.sdf"), removeHs=False)
        if not (m.HasSubstructMatch(ACID["cooh"]) or m.HasSubstructMatch(ACID["tzd"])): continue
        im, n = ionize(Chem.RemoveHs(m)); mh = Chem.AddHs(im, addCoords=True); ps = AllChem.ETKDGv3(); ps.randomSeed = 42; assert AllChem.EmbedMolecule(mh, ps) == 0; AllChem.MMFFOptimizeMolecule(mh, maxIters=2000)
        s_, ok, err = PDBQTWriterLegacy.write_string(prep.prepare(mh)[0]); assert ok, err
        lp = os.path.join(OUT, f"ref_{t['gene']}_ion.pdbqt"); open(lp, "w").write(s_); sel.append((t, n)); c, s = box(t)
        for sf, seeds in (("vina", SEEDS_VINA), ("vinardo", SEEDS_VINARDO)):
            for sd in seeds: jobs.append((t["gene"], lp, sf, sd, c, s))
        print(t["gene"], t["ref"], "grupos ionizados:", n, "| carga formal total:", Chem.GetFormalCharge(im))
    with ProcessPoolExecutor(4) as ex:
        for f in as_completed([ex.submit(run, j) for j in jobs]): pass
    rows = []
    for t, n in sel:
        tpl = Chem.RemoveHs(Chem.MolFromMolFile(os.path.join(ROOT, "ligands", "ccd", f"{t['ref']}_ideal.sdf"), removeHs=False))
        pdbm = Chem.MolFromPDBFile(os.path.join(ROOT, "ligands", f"ref_{t['gene']}_{t['ref']}.pdb"), removeHs=True, sanitize=False)
        ref = AllChem.AssignBondOrdersFromTemplate(tpl, pdbm); Chem.SanitizeMol(ref)
        for sf, seeds in (("vina", SEEDS_VINA), ("vinardo", SEEDS_VINARDO)):
            tops, allv = [], []
            for sd in seeds:
                pm = PDBQTMolecule(open(os.path.join(OUT, f"{sf}_{t['gene']}_seed{sd}.pdbqt")).read(), skip_typing=True); mol = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(pm)[0]); v = []
                for cid in range(mol.GetNumConformers()):
                    p = Chem.Mol(mol); p.RemoveAllConformers(); p.AddConformer(Chem.Conformer(mol.GetConformer(cid)), assignId=True)
                    for a_ in p.GetAtoms(): a_.SetFormalCharge(0)       # compares only the heavy-atom graph with the neutral crystal
                    try: v.append(rdMolAlign.CalcRMS(p, ref))
                    except Exception: v.append(float("nan"))
                tops.append(float(v[0])); allv += [float(x) for x in v]
            old = [r for r in csv.DictReader(open(os.path.join(ROOT, "results", "validation_summary.csv"), encoding="utf-8")) if r["gene"] == t["gene"]][0]
            rows.append(dict(gene=t["gene"], pdb=t["pdb"], ref=t["ref"], scoring=sf, rmsd_neutral=old[sf + "_mean"], rmsd_ionized=round(st.mean(tops), 2), sd_ionized=round(st.pstdev(tops), 2), best_of_20_ionized=round(float(np.nanmin(allv)), 2), passes_ionized=st.mean(tops) <= 2.0))
            print(rows[-1])
    with open(os.path.join(ROOT, "results", "redock_ionized_sensitivity.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

if __name__ == "__main__":
    main()

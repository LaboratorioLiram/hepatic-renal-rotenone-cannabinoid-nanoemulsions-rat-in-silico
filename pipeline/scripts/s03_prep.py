# -*- coding: utf-8 -*-
"""03 - Protonates the receptors at pH 7.4 (PDBFixer) and writes rigid PDBQT; 04 - prepares the ligands
(rotenone, CBD, THC from SMILES; crystallographic ligands from the IDEAL CCD geometry,
 never from the crystal pose, so that redocking is a real test). Checks atom counts."""
import os, sys, csv, requests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, TARGETS, COMPOUNDS
from pdbfixer import PDBFixer
from openmm.app import PDBFile
from openbabel import pybel
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from meeko import MoleculePreparation, PDBQTWriterLegacy
pybel.ob.obErrorLog.SetOutputLevel(0)
REC = os.path.join(ROOT, "receptors"); LIG = os.path.join(ROOT, "ligands"); CCD = os.path.join(LIG, "ccd")

def split(path, cof):
    prot, c = [], []
    for ln in open(path):
        if ln.startswith(("ATOM", "HETATM")): (c if ln[17:20].strip() in cof else prot).append(ln)
    return prot, c

print("== RECEPTORES ==")
rep = []
for t in TARGETS:
    g = t["gene"]; src = os.path.join(REC, f"{g}_rec.pdb")
    prot, cof = split(src, set(t["cof"]))
    open(os.path.join(REC, f"{g}_prot.pdb"), "w").writelines(prot + ["END\n"])
    fx = PDBFixer(filename=os.path.join(REC, f"{g}_prot.pdb"))
    fx.findMissingResidues(); fx.missingResidues = {}
    fx.findNonstandardResidues(); fx.replaceNonstandardResidues()
    fx.findMissingAtoms(); nheavy = sum(len(v) for v in fx.missingAtoms.values())
    fx.addMissingAtoms(); fx.addMissingHydrogens(7.4)
    PDBFile.writeFile(fx.topology, fx.positions, open(os.path.join(REC, f"{g}_prot_H.pdb"), "w"), keepIds=True)
    lines = [l for l in open(os.path.join(REC, f"{g}_prot_H.pdb")) if l.startswith(("ATOM", "HETATM"))]
    if cof:
        open(os.path.join(REC, f"{g}_cof.pdb"), "w").writelines(cof + ["END\n"])
        m = next(pybel.readfile("pdb", os.path.join(REC, f"{g}_cof.pdb"))); m.OBMol.AddHydrogens(False, True, 7.4)
        lines += [l for l in m.write("pdb").splitlines(True) if l.startswith(("ATOM", "HETATM"))]
    open(os.path.join(REC, f"{g}_recH.pdb"), "w").writelines(lines + ["END\n"])
    m = next(pybel.readfile("pdb", os.path.join(REC, f"{g}_recH.pdb"))); m.OBMol.SetAutomaticPartialCharge(False)
    m.write("pdbqt", os.path.join(REC, f"{g}_rec.pdbqt"), overwrite=True, opt={"r": True, "c": True})
    types = {}
    for ln in open(os.path.join(REC, f"{g}_rec.pdbqt")):
        if ln.startswith(("ATOM", "HETATM")): types[ln[77:79].strip()] = types.get(ln[77:79].strip(), 0) + 1
    # CHECK: cofactors present in the PDBQT and atom types accepted by Vina
    cof_in = {ln[17:20].strip() for ln in open(os.path.join(REC, f"{g}_rec.pdbqt")) if ln.startswith(("ATOM", "HETATM"))}
    miss = set(t["cof"]) - cof_in
    print(f"{g:14s} faltantes_reconstruidos={nheavy:3d} atomos_pdbqt={sum(types.values()):5d} tipos={sorted(types)} cofatores={sorted(cof_in)}{'  <<< COFATOR PERDIDO: '+str(miss) if miss else ''}")
    rep.append((g, nheavy, sum(types.values()), sorted(miss)))

print("\n== LIGANTES ==")
prep = MoleculePreparation()
def embed(mol, seed):
    mol = Chem.AddHs(mol, addCoords=True); ps = AllChem.ETKDGv3(); ps.randomSeed = seed
    assert AllChem.EmbedMolecule(mol, ps) == 0, "embedding falhou"; AllChem.MMFFOptimizeMolecule(mol, maxIters=2000); return mol
def write(mol, out):
    s, ok, err = PDBQTWriterLegacy.write_string(prep.prepare(mol)[0]); assert ok, err; open(out, "w").write(s)
    return sum(1 for l in s.splitlines() if l.startswith("BRANCH")), sum(1 for l in s.splitlines() if l.startswith(("ATOM", "HETATM")) and not l[77:79].strip().startswith("H"))
for c in COMPOUNDS:
    ref = Chem.MolFromSmiles(c["smiles"]); m = embed(ref, 0xf00d)
    nt, nh = write(m, os.path.join(LIG, f"compound_{c['tag']}.pdbqt"))
    assert nh == ref.GetNumHeavyAtoms(), f"{c['name']}: heavy atoms {nh} != {ref.GetNumHeavyAtoms()}"
    Chem.MolToMolFile(m, os.path.join(LIG, f"compound_{c['tag']}.sdf"))
    print(f"{c['name']:30s} {rdMolDescriptors.CalcMolFormula(m):9s} MW={Descriptors.MolWt(m):6.2f} heavy_atoms={nh} torsions={nt}  [checked contra o SMILES]")
for t in TARGETS:
    cid = t["ref"]; sdf = os.path.join(CCD, f"{cid}_ideal.sdf")
    if not os.path.exists(sdf):
        r = requests.get(f"https://files.rcsb.org/ligands/download/{cid}_ideal.sdf", timeout=60); r.raise_for_status(); open(sdf, "wb").write(r.content)
    tpl = Chem.MolFromMolFile(sdf, removeHs=False); assert tpl is not None, cid
    mm = embed(Chem.RemoveHs(tpl), 42); nt, nh = write(mm, os.path.join(LIG, f"ref_{t['gene']}_{cid}.pdbqt"))
    # CHECK: heavy atoms of the PDBQT = atoms of the crystallographic ligand extracted from the receptor
    ncry = sum(1 for l in open(os.path.join(LIG, f"ref_{t['gene']}_{cid}.pdb")) if l.startswith("HETATM") and l[76:78].strip() != "H")
    flag = "" if ncry == nh else f"  <<< DIVERGE: cristal {ncry} x CCD {nh}"
    print(f"ref {t['gene']:14s} {cid:4s} {t['ref_name'][:26]:26s} MW={Descriptors.MolWt(mm):6.1f} heavy_atoms={nh:3d} (cristal {ncry:3d}) torsions={nt}{flag}")

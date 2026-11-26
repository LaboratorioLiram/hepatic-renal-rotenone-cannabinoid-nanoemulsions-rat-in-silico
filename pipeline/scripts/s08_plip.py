# -*- coding: utf-8 -*-
"""08 - Interaction profile (PLIP) of the best in-site pose (Vina, 3 seeds) of rotenone, CBD and THC and,
for comparison, of the crystallographic ligand in the same prepared receptor. Saves the complexes for rendering."""
import os, sys, csv, glob, subprocess
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, TARGETS, COMPOUNDS, SEEDS_VINA
from s05_dock import ref_xyz
import warnings; warnings.filterwarnings('ignore')
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import PDBQTMolecule, RDKitMolCreate
from openbabel import pybel
_orig = pybel.Molecule.write
def _write(self, format="smi", filename=None, overwrite=False, opt=None, **kw):
    if format in ("inchi", "inchikey"): return ""
    return _orig(self, format, filename, overwrite, opt, **kw)
pybel.Molecule.write = _write
from plip.basic import config
config.NOHYDRO = True               # keeps the pH 7.4 protonation done earlier
from plip.structure.preparation import PDBComplex

CPLX = os.path.join(ROOT, "results", "complexes"); os.makedirs(CPLX, exist_ok=True)
OBABEL = os.path.join(os.path.dirname(pybel.__file__), "bin", "obabel.exe")
if not os.path.exists(OBABEL): OBABEL = "obabel"
KINDS = [("hydrophobic_contacts", "Hydrophobic"), ("hbonds_pdon", "Hydrogen bond"), ("hbonds_ldon", "Hydrogen bond"), ("water_bridges", "Water bridge"),
         ("saltbridge_lneg", "Salt bridge"), ("saltbridge_pneg", "Salt bridge"), ("pistacking", "pi-Stacking"), ("pication_laro", "pi-Cation"),
         ("pication_paro", "pi-Cation"), ("halogen_bonds", "Halogen bond"), ("metal_complexes", "Metal coordination")]

CCD = os.path.join(ROOT, "ligands", "ccd")
def write_lig(mol, resname, out):
    """ligand with hydrogens and EXPLICIT BONDS (CONECT): avoids relying on bond perception from geometry"""
    mh = Chem.AddHs(mol, addCoords=True)
    for i, a in enumerate(mh.GetAtoms()):
        inf = Chem.AtomPDBResidueInfo(); inf.SetName(("%s%d" % (a.GetSymbol(), i + 1)).ljust(4)); inf.SetResidueName(resname); inf.SetChainId("Z"); inf.SetResidueNumber(901 if resname == "LIG" else 902)
        inf.SetSerialNumber(90001 + i); inf.SetIsHeteroAtom(True); a.SetMonomerInfo(inf)
    lines = [l for l in Chem.MolToPDBBlock(mh).splitlines() if l.startswith(("HETATM", "CONECT"))]
    open(out, "w").write(chr(10).join(lines) + chr(10))

def crystal_mol(t):
    tpl = Chem.RemoveHs(Chem.MolFromMolFile(os.path.join(CCD, f"{t['ref']}_ideal.sdf"), removeHs=False))
    pdbm = Chem.MolFromPDBFile(os.path.join(ROOT, "ligands", f"ref_{t['gene']}_{t['ref']}.pdb"), removeHs=True, sanitize=False)
    m = AllChem.AssignBondOrdersFromTemplate(tpl, pdbm); Chem.SanitizeMol(m); return m

def best_pose_pdb(t, tag, out_pdb):
    """best mode occupying the site (>=5 atoms within <=2.5 A of the crystal ligand or >=25 % covered) across the 3 seeds; if none, the top-1"""
    ref = ref_xyz(t); cands = []
    for f in glob.glob(os.path.join(ROOT, "results", "vina", f"{t['gene']}_{tag}_seed*.pdbqt")):
        idx, cur, aff = 0, [], None
        for ln in open(f):
            if ln.startswith("REMARK VINA RESULT:"): aff = float(ln.split()[3]); idx += 1; cur = []
            elif ln.startswith(("ATOM", "HETATM")) and not ln[77:79].strip().startswith("H"): cur.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            elif ln.startswith("ENDMDL"):
                d = np.linalg.norm(np.array(cur)[:, None, :] - ref[None, :, :], axis=2)
                cands.append((aff, f, idx, int((d.min(1) <= 2.5).sum()) >= 5 or float((d.min(0) <= 2.5).mean()) >= 0.25))
    inside = [c for c in cands if c[3]]; best, bf, mi, ok = min(inside) if inside else min(cands)
    pm = PDBQTMolecule(open(bf).read(), skip_typing=True); mol = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(pm)[0])
    one = Chem.Mol(mol); one.RemoveAllConformers(); one.AddConformer(Chem.Conformer(mol.GetConformer(mi - 1)), assignId=True)
    write_lig(one, "LIG", out_pdb); return best, os.path.basename(bf), mi, ok

def make_complex(rec_pdb, lig_pdb, out):
    with open(out, "w") as fh:
        for ln in open(rec_pdb):
            if ln.startswith(("ATOM", "HETATM")): fh.write(ln)
        fh.write("TER" + chr(10))
        for ln in open(lig_pdb): fh.write(ln)
        fh.write("END" + chr(10))

def profile(cplx, resname):
    m = PDBComplex(); m.load_pdb(cplx)
    for lig in m.ligands:
        if lig.hetid == resname: m.characterize_complex(lig)
    out = []
    for key, s in m.interaction_sets.items():
        if not key.startswith(resname + ":"): continue
        for attr, label in KINDS:
            for it in getattr(s, attr, []) or []:
                d = next((getattr(it, f) for f in ("distance", "distance_ad", "distance_ah", "distance_aw", "centdist", "dist") if hasattr(it, f)), None)
                out.append(dict(kind=label, resnr=getattr(it, "resnr", ""), restype=getattr(it, "restype", ""), reschain=getattr(it, "reschain", ""), dist=("%.2f" % d) if isinstance(d, float) else ""))
    return out

rows, summary = [], []
for t in TARGETS:
    g = t["gene"]
    if not all(os.path.exists(os.path.join(ROOT, "results", "vina", f"{g}_{c['tag']}_seed{SEEDS_VINA[-1]}.pdbqt")) for c in COMPOUNDS):
        print("pulado (docking incompleto):", g); continue
    recH = os.path.join(ROOT, "receptors", f"{g}_recH.pdb")
    rp = os.path.join(CPLX, f"{g}_ref_lig.pdb"); write_lig(crystal_mol(t), "REF", rp)
    cxr = os.path.join(CPLX, f"{g}_ref_complex.pdb"); make_complex(recH, rp, cxr)
    ref = profile(cxr, "REF"); rf = {(i["restype"], i["resnr"], i["reschain"]) for i in ref}
    for i in ref: rows.append(dict(gene=g, pdb=t["pdb"], ligand=t["ref_name"], **i))
    for c in COMPOUNDS:
        tag = c["tag"]; lp = os.path.join(CPLX, f"{g}_{tag}_lig.pdb")
        aff, src, mi, ok = best_pose_pdb(t, tag, lp)
        cx = os.path.join(CPLX, f"{g}_{tag}_complex.pdb"); make_complex(recH, lp, cx)
        ecd = profile(cx, "LIG")
        for i in ecd: rows.append(dict(gene=g, pdb=t["pdb"], ligand=c["name"], **i))
        rs = {(i["restype"], i["resnr"], i["reschain"]) for i in ecd}; sh = rs & rf
        lab = lambda a, b, c_: "%s%s%s" % (a, b, "" if c_ in ("A", "") else "/" + c_)
        key = lambda x: (x[2], int(x[1]))
        summary.append(dict(ligand=tag, gene=g, pdb=t["pdb"], affinity=aff, pose_file=src, pose_mode=mi, pose_in_site=ok, n_contacts=len(ecd), n_res=len(rs), n_res_ref=len(rf),
                            n_shared=len(sh), pct_shared=round(100.0 * len(sh) / max(len(rf), 1), 1), hbonds=sum(1 for i in ecd if i["kind"] == "Hydrogen bond"),
                            hydrophobic=sum(1 for i in ecd if i["kind"] == "Hydrophobic"), pi=sum(1 for i in ecd if i["kind"] in ("pi-Stacking", "pi-Cation")),
                            metal=sum(1 for i in ecd if i["kind"] == "Metal coordination"),
                            residues="; ".join(lab(*x) for x in sorted(rs, key=key)), residues_shared="; ".join(lab(*x) for x in sorted(sh, key=key))))
        print(f"{g:14s} {tag} {aff:7.2f} in_site={ok!s:5s}: {len(ecd):2d} contacts/{len(rs):2d} res ({summary[-1]['hbonds']} HB) | shares with {t['ref_name'][:14]:14s}: {len(sh)}/{len(rf)}", flush=True)
for name, data in (("interactions_all.csv", rows), ("interactions_summary.csv", summary)):
    with open(os.path.join(ROOT, "results", name), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
print("escrito interactions_all.csv / interactions_summary.csv")

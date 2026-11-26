# -*- coding: utf-8 -*-
"""07 - Orthosteric site occupancy: a mode occupies the site if >= 5 heavy atoms lie within <= 2.5 A of the
crystallographic ligand OR if >= 25 % of the crystallographic atoms are covered. For rotenone, CBD and THC,
for both scorings: % of modes in the site, best score in the site (mean +- SD across seeds), ligand efficiency."""
import os, sys, csv, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, TARGETS, COMPOUNDS, SEEDS_VINA, SEEDS_VINARDO
from s05_dock import ref_xyz
from rdkit import Chem
NH = {c["tag"]: Chem.MolFromSmiles(c["smiles"]).GetNumHeavyAtoms() for c in COMPOUNDS}

def heavy_modes(path):
    modes, cur, aff = [], [], None
    for ln in open(path):
        if ln.startswith("REMARK VINA RESULT:"): aff = float(ln.split()[3])
        elif ln.startswith(("ATOM", "HETATM")) and not ln[77:79].strip().startswith("H"): cur.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        elif ln.startswith("ENDMDL"): modes.append((aff, np.array(cur))); cur = []
    return modes

def in_site(xyz, ref):
    d = np.linalg.norm(xyz[:, None, :] - ref[None, :, :], axis=2)
    return int((d.min(1) <= 2.5).sum()) >= 5 or float((d.min(0) <= 2.5).mean()) >= 0.25

rows = []
for sf, seeds in (("vina", SEEDS_VINA), ("vinardo", SEEDS_VINARDO)):
    for c in COMPOUNDS:
        tag = c["tag"]
        for t in TARGETS:
            files = [os.path.join(ROOT, "results", sf, f"{t['gene']}_{tag}_seed{s}.pdbqt") for s in seeds]
            if not all(os.path.exists(f) for f in files): continue
            ref = ref_xyz(t); n_in = n_tot = 0; best_any = None; per_seed = []; top1 = []
            for f in files:
                sb = None; ms = heavy_modes(f)
                for i, (aff, xyz) in enumerate(ms):
                    ok = in_site(xyz, ref); n_tot += 1; n_in += ok
                    best_any = aff if best_any is None else min(best_any, aff)
                    if ok: sb = aff if sb is None else min(sb, aff)
                    if i == 0: top1.append(ok)
                per_seed.append(sb)
            v = [x for x in per_seed if x is not None]
            rows.append(dict(scoring=sf, ligand=tag, gene=t["gene"], pdb=t["pdb"], n_modes=n_tot, n_in_site=n_in, pct_in_site=round(100 * n_in / n_tot, 1),
                             top_pose_in_site="%d/%d" % (sum(top1), len(top1)), best_any=best_any, best_in_site=min(v) if v else "",
                             in_site_mean=round(float(np.mean(v)), 3) if v else "", in_site_sd=round(float(np.std(v)), 3) if v else "",
                             seeds_with_site_mode=len(v), n_heavy=NH[tag], ligand_efficiency=round((min(v) if v else best_any) / NH[tag], 3)))
with open(os.path.join(ROOT, "results", "site_occupancy.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows: print(r["scoring"], r["ligand"], r["gene"], r["pct_in_site"], "% in site | best in site", r["best_in_site"], "| top pose in site", r["top_pose_in_site"])

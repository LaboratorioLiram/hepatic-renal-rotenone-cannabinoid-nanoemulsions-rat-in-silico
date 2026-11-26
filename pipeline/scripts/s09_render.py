# -*- coding: utf-8 -*-
"""09 - PyMOL: poses of rotenone, CBD and THC with the crystallographic ligand, in two styles (color / bw).
   pose_*     overview (cartoon + pocket surface)
   closeup_*  pocket residues; H-bonded residues (PLIP) labelled
   redock_*   crystal (grey) vs best redocked pose, Vina (blue) and Vinardo (yellow)"""
import os, sys, csv, glob, subprocess, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, TARGETS, COMPOUNDS
import pymol
pymol.finish_launching(["pymol", "-qc"])
from pymol import cmd
from openbabel import pybel

PNG = os.path.join(ROOT, "figures", "panels"); os.makedirs(PNG, exist_ok=True)
CPLX = os.path.join(ROOT, "results", "complexes")
OBABEL = os.path.join(os.path.dirname(pybel.__file__), "bin", "obabel.exe")
if not os.path.exists(OBABEL): OBABEL = "obabel"
COF = "HEM+ZN+GSH+H4B"
RESGRP = {"hyd": "ALA+VAL+LEU+ILE+MET+PHE+TRP+PRO", "pol": "SER+THR+ASN+GLN+TYR+HIS+GLY+CYS", "pos": "ARG+LYS", "neg": "ASP+GLU"}
RESCOL = {"hyd": "0xe9c46a", "pol": "0x7fcdbb", "pos": "0x6f8fff", "neg": "0xff8a8a"}
PAL = {"color": {"rot": [0.0, 0.62, 0.45], "cbd": [0.835, 0.369, 0.0], "thc": [0.416, 0.239, 0.604], "ref": [0.38, 0.38, 0.38], "cart": "0xDCE6F2", "pocket": "grey82"},
       "bw":    {"rot": [0.0, 0.0, 0.0], "cbd": [0.42, 0.42, 0.42], "thc": [0.66, 0.66, 0.66], "ref": [0.80, 0.80, 0.80], "cart": "0xF0F0F0", "pocket": "grey60"}}
PAL["cprot"] = dict(PAL["color"])
TAGS = [c["tag"] for c in COMPOUNDS]; NAMES = {c["name"]: c["tag"] for c in COMPOUNDS}
only = os.environ.get("ONLY"); modes_to_do = os.environ.get("MODES", "color,bw").split(",")

HB = collections.defaultdict(set)
with open(os.path.join(ROOT, "results", "interactions_all.csv"), encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        if r["ligand"] in NAMES and r["kind"] == "Hydrogen bond": HB[r["gene"]].add((int(r["resnr"]), r["reschain"]))

def setup(mode):
    cmd.reinitialize(); cmd.bg_color("white")
    for k in ("rot", "cbd", "thc", "ref"): cmd.set_color("c_" + k, PAL[mode][k])
    for k, v in dict(ray_opaque_background=1, ray_shadows=0, antialias=2, ray_trace_mode=0, depth_cue=0, specular=0.2, cartoon_fancy_helices=1, cartoon_smooth_loops=1,
                     cartoon_side_chain_helper=1, stick_radius=0.16, dash_width=3.0, dash_gap=0.30, label_size=18, label_color="black", label_font_id=7,
                     label_outline_color="white", label_z_target=0, surface_quality=1, transparency_mode=2, valence=0, two_sided_lighting=1).items(): cmd.set(k, v)
    cmd.set("label_position", [0.0, 2.0, 12.0])

def load(t, mode, closeup=False):
    g = t["gene"]; P = PAL[mode]
    cmd.load(os.path.join(ROOT, "receptors", f"{g}_recH.pdb"), "rec")
    for tag in TAGS: cmd.load(os.path.join(CPLX, f"{g}_{tag}_lig.pdb"), tag)
    cmd.load(os.path.join(ROOT, "ligands", f"ref_{g}_{t['ref']}.pdb"), "ref")
    cmd.hide("everything"); cmd.show("cartoon", "rec and polymer"); cmd.color(P["cart"], "rec and polymer")
    if mode == "cprot":     # coloured protein: by chain (several chains) or by secondary structure (one chain)
        chains = cmd.get_chains("rec and polymer")
        if len(chains) > 1:
            for i, ch in enumerate(chains): cmd.color(["0x8fc1e8", "0xf6b98f", "0xa7d9a0", "0xd2b4e0"][i % 4], f"rec and polymer and chain {ch}")
        else:
            cmd.dss("rec"); cmd.color("0xd4d4d4", "rec and polymer"); cmd.color("0x84b4e6", "rec and polymer and ss H"); cmd.color("0xf2a97a", "rec and polymer and ss S")
    cmd.set("cartoon_transparency", (0.35 if mode != "cprot" else 0.55) if not closeup else 0.6)
    for tag in TAGS + ["ref"]:
        cmd.show("sticks", tag); cmd.color("c_" + tag, f"{tag} and elem C")
        if mode == "color": cmd.util.cnc(tag)
        else: cmd.color("c_" + tag, tag)
        cmd.set("stick_radius", 0.27 if tag != "ref" else 0.21, tag)
    cmd.hide("everything", "hydro")
    if cmd.count_atoms(f"rec and resn {COF}"):
        cmd.show("sticks", f"rec and resn {COF}")
        if mode == "color": cmd.color("grey40", f"rec and resn {COF} and elem C"); cmd.util.cnc(f"rec and resn {COF}")
        else: cmd.color("grey40", f"rec and resn {COF}")
        cmd.set("stick_radius", 0.12, f"rec and resn {COF}")
    allt = "(" + " or ".join(TAGS + ["ref"]) + ")"
    cmd.select("pocket", f"byres (rec and polymer within 4.5 of {allt})"); cmd.show("sticks", "pocket and sidechain")
    cmd.color(P["pocket"], "pocket and elem C" if mode != "bw" else "pocket"); cmd.set("stick_radius", 0.12, "pocket"); cmd.hide("everything", "hydro")
    if mode == "cprot":
        for k, col in RESCOL.items(): cmd.color(col, f"pocket and elem C and resn {RESGRP[k]}")
    if not closeup:
        cmd.select("surfsel", f"byres (rec and polymer within 7 of {allt})"); cmd.show("surface", "surfsel")
        cmd.set("surface_color", "white", "surfsel"); cmd.set("transparency", 0.62 if mode != "cprot" else 0.62, "surfsel")
        if mode == "cprot":
            for k, col in RESCOL.items(): cmd.set("surface_color", col, f"surfsel and resn {RESGRP[k]}")
    for tag in TAGS:
        nm = "hb_" + tag; cmd.distance(nm, tag, "rec and (elem N+O)", 3.5, mode=2); cmd.hide("labels", nm); cmd.color("c_" + tag, nm)
    return allt

def top_pdb(t, sf, out):
    best, bf = 1e9, None
    for f in glob.glob(os.path.join(ROOT, "results", sf, f"{t['gene']}_ref_{t['ref']}_seed*.pdbqt")):
        for ln in open(f):
            if ln.startswith("REMARK VINA RESULT:"):
                a = float(ln.split()[3])
                if a < best: best, bf = a, f
                break
    if bf: subprocess.run([OBABEL, bf, "-O", out, "-f", "1", "-l", "1"], capture_output=True)
    return bf is not None

for mode in modes_to_do:
    for t in TARGETS:
        g = t["gene"]
        if only and g not in only.split(","): continue
        if not all(os.path.exists(os.path.join(CPLX, f"{g}_{tag}_lig.pdb")) for tag in TAGS): print("pulado", g); continue
        setup(mode); allt = load(t, mode)
        cmd.orient(allt); cmd.zoom(allt, 9.0); cmd.clip("slab", 40, allt); cmd.ray(1500, 1250); cmd.png(os.path.join(PNG, f"pose_{g}_{mode}.png"), dpi=300)
        setup(mode); allt = load(t, mode, closeup=True)
        for n, ch in sorted(HB[g]):
            sel = f"rec and chain {ch} and resi {n} and (elem N+O) and (all within 3.7 of ({' or '.join(TAGS)}))"
            if cmd.count_atoms(sel) == 0: sel = f"rec and chain {ch} and resi {n} and name CA"
            cmd.select("lblsel", sel); cmd.label("(first lblsel)", '"%s%s" % (resn.title(), resi)')
        cmd.orient(allt); cmd.zoom(allt, 6.0); cmd.clip("slab", 20, allt); cmd.ray(1600, 1350); cmd.png(os.path.join(PNG, f"closeup_{g}_{mode}.png"), dpi=300)
        if mode == "cprot": print("renderizado", mode, g, flush=True); continue
        # redocking
        va, vo = os.path.join(CPLX, f"{g}_redock_vina.pdb"), os.path.join(CPLX, f"{g}_redock_vinardo.pdb")
        if top_pdb(t, "vina", va) and top_pdb(t, "vinardo", vo):
            setup(mode); cmd.load(os.path.join(ROOT, "ligands", f"ref_{g}_{t['ref']}.pdb"), "cry"); cmd.load(va, "dv"); cmd.load(vo, "dr")
            cmd.hide("everything"); cmd.show("sticks", "cry or dv or dr")
            if mode == "color": cmd.color("grey50", "cry and elem C"); cmd.color("marine", "dv and elem C"); cmd.color("yelloworange", "dr and elem C"); cmd.util.cnc("cry or dv or dr")
            else: cmd.color("black", "cry"); cmd.color("grey50", "dv"); cmd.color("grey80", "dr")
            cmd.set("stick_radius", 0.20, "cry"); cmd.set("stick_radius", 0.13, "dv or dr"); cmd.hide("everything", "hydro")
            cmd.orient("cry"); cmd.zoom("cry", 1.8); cmd.ray(1200, 1000); cmd.png(os.path.join(PNG, f"redock_{g}_{mode}.png"), dpi=300)
        print("renderizado", mode, g, flush=True)
print("done")

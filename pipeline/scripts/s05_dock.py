# -*- coding: utf-8 -*-
"""05 - Docking with AutoDock Vina 1.2.7 (vina AND vinardo scoring): redocking of the crystallographic ligand
(ref) and docking of rotenone, CBD and THC, with independent seeds. Resumes where it stopped."""
import os, sys, csv, time, subprocess
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, TARGETS, COMPOUNDS, VINA, SEEDS_VINA, SEEDS_VINARDO, EXH, MODES, PAD, FLOOR

NW, CPU = int(os.environ.get("NW", 4)), int(os.environ.get("VCPU", 4))

def ref_xyz(t):
    p = os.path.join(ROOT, "ligands", f"ref_{t['gene']}_{t['ref']}.pdb")
    return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(p) if l.startswith("HETATM")])

def box(t):
    x = ref_xyz(t); c = (x.max(0) + x.min(0)) / 2.0; s = np.maximum(x.max(0) - x.min(0) + 2 * PAD, FLOOR); return c, s

def run(job):
    gene, lname, lpath, sf, seed, c, s = job
    outdir = os.path.join(ROOT, "results", sf); os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, f"{gene}_{lname}_seed{seed}.pdbqt"); log = os.path.join(ROOT, "logs", f"{sf}_{gene}_{lname}_seed{seed}.log")
    if os.path.exists(out) and os.path.getsize(out) > 0: return job[:5], "cache"
    cmd = [VINA, "--receptor", os.path.join(ROOT, "receptors", f"{gene}_rec.pdbqt"), "--ligand", lpath, "--scoring", sf,
           "--center_x", f"{c[0]:.3f}", "--center_y", f"{c[1]:.3f}", "--center_z", f"{c[2]:.3f}",
           "--size_x", f"{s[0]:.2f}", "--size_y", f"{s[1]:.2f}", "--size_z", f"{s[2]:.2f}",
           "--exhaustiveness", str(EXH), "--num_modes", str(MODES), "--seed", str(seed), "--cpu", str(CPU), "--out", out]
    t0 = time.time(); r = subprocess.run(cmd, capture_output=True, text=True)
    open(log, "w").write(r.stdout + "\n" + r.stderr)
    return job[:5], (f"{time.time()-t0:.0f}s rc={r.returncode}" if r.returncode == 0 else f"FALHA {r.stderr[-200:]}")

def main():
    only = os.environ.get("ONLY"); jobs = []
    print(f"{'target':14s} {'centre (x,y,z)':26s} {'box (A)':20s} {'vol A3':>8s}")
    for t in TARGETS:
        if only and t["gene"] not in only.split(","): continue
        c, s = box(t); print(f"{t['gene']:14s} {c[0]:8.2f}{c[1]:9.2f}{c[2]:9.2f}   {s[0]:5.1f}x{s[1]:5.1f}x{s[2]:5.1f}  {np.prod(s):8.0f}")
        lig = [(k["tag"], os.path.join(ROOT, "ligands", f"compound_{k['tag']}.pdbqt")) for k in COMPOUNDS]
        lig.append((f"ref_{t['ref']}", os.path.join(ROOT, "ligands", f"ref_{t['gene']}_{t['ref']}.pdbqt")))
        for sf, seeds in (("vina", SEEDS_VINA), ("vinardo", SEEDS_VINARDO)):
            for ln, lp in lig:
                for sd in seeds: jobs.append((t["gene"], ln, lp, sf, sd, c, s))
    print(len(jobs), "corridas; exh", EXH, "| workers", NW, "x cpu", CPU, flush=True)
    done = 0
    with ProcessPoolExecutor(NW) as ex:
        for f in as_completed([ex.submit(run, j) for j in jobs]):
            k, msg = f.result(); done += 1
            if "FALHA" in msg or msg != "cache": print(f"[{done}/{len(jobs)}] {k[3]:7s} {k[0]:14s} {k[1]:10s} seed{k[4]} {msg}", flush=True)

if __name__ == "__main__":
    main()

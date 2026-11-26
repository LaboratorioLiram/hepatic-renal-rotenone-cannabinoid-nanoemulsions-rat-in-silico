# -*- coding: utf-8 -*-
"""14 - Docking of the active/inactive sets (Vina and Vinardo, seed 1) and AUC-ROC with bootstrap 95% CI;
baseline = number of heavy atoms (if the docking AUC does not exceed that of size, the score does not discriminate)."""
import os, sys, csv, glob, subprocess, time
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, VINA, MODES, tgt
EXH = int(os.environ.get('ENR_EXH', 16))
from s05_dock import box
from sklearn.metrics import roc_auc_score, roc_curve
ENR = os.path.join(ROOT, "enrichment"); OUT = os.path.join(ENR, f"out_exh{EXH}"); os.makedirs(OUT, exist_ok=True)

def run(job):
    gene, f, sf, c, s = job; out = os.path.join(OUT, f"{sf}_{os.path.basename(f)}")
    if os.path.exists(out) and os.path.getsize(out) > 0: return job[:3], "cache"
    cmd = [VINA, "--receptor", os.path.join(ROOT, "receptors", f"{gene}_rec.pdbqt"), "--ligand", os.path.join(ENR, f), "--scoring", sf,
           "--center_x", f"{c[0]:.3f}", "--center_y", f"{c[1]:.3f}", "--center_z", f"{c[2]:.3f}", "--size_x", f"{s[0]:.2f}", "--size_y", f"{s[1]:.2f}", "--size_z", f"{s[2]:.2f}",
           "--exhaustiveness", str(EXH), "--num_modes", "5", "--seed", "1", "--cpu", os.environ.get("VCPU", "4"), "--out", out]
    r = subprocess.run(cmd, capture_output=True, text=True); return job[:3], f"rc={r.returncode}"

def best(path): return min(float(l.split()[3]) for l in open(path) if l.startswith("REMARK VINA RESULT"))

def main():
    sets = {os.path.basename(p)[:-8]: p for p in glob.glob(os.path.join(ENR, "*_set.csv"))}; jobs = []
    if os.environ.get("GENES"): sets = {k: v for k, v in sets.items() if k in os.environ["GENES"].split(",")}
    for gene, p in sets.items():
        c, s = box(tgt(gene))
        for r in csv.DictReader(open(p, encoding="utf-8")):
            for sf in ("vina", "vinardo"): jobs.append((gene, r["file"], sf, c, s))
    print(len(jobs), "enrichment runs", flush=True)
    if os.environ.get("DOCK", "1") == "1":
        with ProcessPoolExecutor(int(os.environ.get('NW', 3))) as ex:
            for i, f in enumerate(as_completed([ex.submit(run, j) for j in jobs]), 1):
                if i % 20 == 0: print(f"[{i}/{len(jobs)}]", flush=True)
    rng = np.random.default_rng(3); rows, curves = [], {}
    for gene, p in sets.items():
        L = list(csv.DictReader(open(p, encoding="utf-8")))
        if not all(os.path.exists(os.path.join(OUT, f"{sf}_{r['file']}")) for sf in ("vina", "vinardo") for r in L):
            print("incomplete target, omitted from the analysis:", gene); continue
        for sf in ("vina", "vinardo"):
            ok = [r for r in L if os.path.exists(os.path.join(OUT, f"{sf}_{r['file']}"))]
            y = np.array([r["label"] == "active" for r in ok], int); sc = np.array([-best(os.path.join(OUT, f"{sf}_{r['file']}")) for r in ok])
            auc = roc_auc_score(y, sc); bs = []
            for _ in range(2000):
                i = rng.integers(0, len(y), len(y))
                if y[i].min() != y[i].max(): bs.append(roc_auc_score(y[i], sc[i]))
            lo, hi = np.percentile(bs, [2.5, 97.5]); curves[(gene, sf)] = roc_curve(y, sc)[:2]
            rows.append(dict(gene=gene, scoring=sf, n_active=int(y.sum()), n_inactive=int((1 - y).sum()), auc=round(auc, 3), ci_lo=round(lo, 3), ci_hi=round(hi, 3)))
        ok = L; y = np.array([r["label"] == "active" for r in ok], int); hv = np.array([float(r["heavy"]) for r in ok]); auc = roc_auc_score(y, hv); bs = []
        for _ in range(2000):
            i = rng.integers(0, len(y), len(y))
            if y[i].min() != y[i].max(): bs.append(roc_auc_score(y[i], hv[i]))
        lo, hi = np.percentile(bs, [2.5, 97.5]); rows.append(dict(gene=gene, scoring="heavy_atoms", n_active=int(y.sum()), n_inactive=int((1 - y).sum()), auc=round(auc, 3), ci_lo=round(lo, 3), ci_hi=round(hi, 3)))
    with open(os.path.join(ROOT, "results", "enrichment_summary.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    import pickle; pickle.dump(curves, open(os.path.join(ROOT, "results", "enrichment_curves.pkl"), "wb"))
    for r in rows: print(r)

if __name__ == "__main__":
    main()

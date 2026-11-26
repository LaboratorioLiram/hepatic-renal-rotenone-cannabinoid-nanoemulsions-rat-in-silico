# -*- coding: utf-8 -*-
"""19 - Figure 11: enrichment test (ROC of the Vina score per target; AUC with 95% CI for Vina, Vinardo and heavy-atom count)."""
import os, sys, pickle, pandas as pd, numpy as np
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, tgt
RES = os.path.join(ROOT, "results"); FIG = os.path.join(ROOT, "figures")
INK, INK2, GRID = "#111111", "#4d4d4d", "#e3e3e3"
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#b0b0b0", "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2})
S = pd.read_csv(os.path.join(RES, "enrichment_summary.csv")); curves = pickle.load(open(os.path.join(RES, "enrichment_curves.pkl"), "rb"))
genes = list(dict.fromkeys(S.gene)); NM = lambda g: g.split("-")[0]
CL = {"color": ["#0072B2", "#E69F00", "#009E73", "#CC79A7"], "bw": ["#000000", "#555555", "#999999", "#cccccc"]}; LS = ["-", "--", "-.", ":"]
for mode in ("color", "bw"):
    fig, axs = plt.subplots(1, 2, figsize=(14, 5.4), layout="constrained")
    ax = axs[0]
    for i, g in enumerate(genes):
        fpr, tpr = curves[(g, "vina")]; auc = S[(S.gene == g) & (S.scoring == "vina")].auc.values[0]
        ax.plot(fpr, tpr, color=CL[mode][i], ls=LS[i] if mode == "bw" else "-", lw=2.2, label=f"{NM(g)} (AUC {auc:.2f})")
    ax.plot([0, 1], [0, 1], color="#888", ls=":", lw=1); ax.set_xlabel("False positive rate"); ax.set_ylabel("True positive rate"); ax.legend(frameon=False, loc="lower right")
    ax.set_title("ROC curves of the Vina score", loc="left", fontsize=10, fontweight="bold"); ax.text(-0.1, 1.04, "A", transform=ax.transAxes, fontsize=13, fontweight="bold")
    ax = axs[1]; x = np.arange(len(genes)); w = 0.26
    cols = {"color": {"vina": "#2a78d6", "vinardo": "#2a9d8f", "heavy_atoms": "#8c8c8c"}, "bw": {"vina": "#333333", "vinardo": "#b0b0b0", "heavy_atoms": "#ffffff"}}[mode]
    for k, (sf, lab) in enumerate((("vina", "Vina"), ("vinardo", "Vinardo"), ("heavy_atoms", "Heavy-atom count"))):
        d = [S[(S.gene == g) & (S.scoring == sf)].iloc[0] for g in genes]; v = np.array([r.auc for r in d]); lo = v - np.array([r.ci_lo for r in d]); hi = np.array([r.ci_hi for r in d]) - v
        ax.bar(x + (k - 1) * w, v, w, yerr=[lo, hi], color=cols[sf], edgecolor=INK if mode == "bw" else "none", hatch=["", "///", "..."][k] if mode == "bw" else None, label=lab, error_kw=dict(ecolor=INK2, elinewidth=0.9, capsize=2.5), zorder=3)
    ax.axhline(0.5, color="#888", ls=":", lw=1); ax.set_xticks(x); ax.set_xticklabels([f"{NM(g)}\n{tgt(g)['pdb']}\n{int(S[S.gene==g].n_active.iloc[0])} actives / {int(S[S.gene==g].n_inactive.iloc[0])} inactives" for g in genes], fontsize=8)
    ax.set_ylabel("ROC AUC (95% bootstrap interval)"); ax.set_ylim(0, 1.05); ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True); ax.legend(frameon=False, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.3))
    ax.set_title("Actives (pChEMBL ≥ 7) versus size-matched inactives (pChEMBL ≤ 5)", loc="left", fontsize=10, fontweight="bold"); ax.text(-0.1, 1.04, "B", transform=ax.transAxes, fontsize=13, fontweight="bold")
    d = os.path.join(FIG, mode); os.makedirs(d, exist_ok=True)
    for ext in ("png", "tiff", "pdf"):
        kw = dict(bbox_inches="tight")
        if ext == "tiff": kw["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(os.path.join(d, f"Figure11_enrichment_{mode}.{ext}"), dpi=300, **kw)
    plt.close(fig); print("salvo", mode)

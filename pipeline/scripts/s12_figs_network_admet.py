# -*- coding: utf-8 -*-
"""12 - Figure 5 (targets, STRING network, Reactome, hubs) and Figure 6 (ADMET), each in COLOUR and B&W."""
import os, sys, json, shutil
import numpy as np, pandas as pd, networkx as nx
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, COMPOUNDS
RES = os.path.join(ROOT, "results"); NET = os.path.join(RES, "network"); FIG = os.path.join(ROOT, "figures")
OLD = os.environ.get("OLD_RESULTS")
if OLD and not os.path.exists(os.path.join(RES, "admet_ai_predictions.csv")): shutil.copy(os.path.join(OLD, "admet_ai_predictions.csv"), os.path.join(RES, "admet_ai_predictions.csv"))
INK, INK2, MUTED, GRID = "#111111", "#4d4d4d", "#8a8a8a", "#e3e3e3"
LC = {"color": {"Rotenone": "#009E73", "CBD": "#D55E00", "THC": "#6A3D9A"}, "bw": {"Rotenone": "#111111", "CBD": "#6b6b6b", "THC": "#b5b5b5"}}
HT = {"Rotenone": None, "CBD": "///", "THC": "xxx"}
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#b0b0b0", "axes.linewidth": 0.7, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "savefig.dpi": 300, "figure.dpi": 150})
def save(fig, name, mode):
    d = os.path.join(FIG, mode); os.makedirs(d, exist_ok=True)
    for ext in ("png", "tiff", "pdf"):
        kw = dict(bbox_inches="tight")
        if ext == "tiff": kw["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(os.path.join(d, f"{name}_{mode}.{ext}"), dpi=300, **kw)
    print("salvo", mode, name); plt.close(fig)
def plabel(ax, s, dx=-0.08, dy=1.05): ax.text(dx, dy, s, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="left")

CLASS = {}
for cls, gs in {"Respiratory complex I": "NDUFS2 NDUFS3 NDUFS7 NDUFA9 NDUFV1 MT-ND1 MT-ND4 MT-ND5",
                "Enzyme": "SOD1 SOD2 CAT GSTA1 GSTM1 GSTP1 GPX1 HMOX1 NQO1 NOS1 NOS2 NOS3 PTGS2 CYP3A4 CYP3A5 CYP19A1 CYP1A1 CYP2B6 CYP2C19 CASP1 CASP3 CASP9 GPT GOT1 GOT2 ENPP2 PDE9A MTOR TDP1",
                "GPCR": "CNR1 CNR2 GPR55 GPR18 GPR183 DRD2 DRD3 OPRM1 HTR6", "Ion channel": "TRPV1 TRPM8 KCNMA1 GABRB2", "Nuclear receptor": "PPARG NR3C1 NR1I2",
                "Transcription / signalling": "NFE2L2 KEAP1 NFKB1 TP53", "Cytokine / apoptosis": "TNF IL6 IL1B BAX BCL2 CYCS", "Transport / binding": "FABP1 ALB SLC29A1"}.items():
    for g in gs.split(): CLASS[g] = cls
CC = {"Respiratory complex I": "#56B4E9", "Enzyme": "#009E73", "GPCR": "#0072B2", "Ion channel": "#E69F00", "Nuclear receptor": "#CC79A7", "Transcription / signalling": "#F0E442",
      "Cytokine / apoptosis": "#a0522d", "Transport / binding": "#999999", "Other": "#dddddd"}
CB = {k: str(round(0.12 + 0.78 * i / (len(CC) - 1), 2)) for i, k in enumerate(CC)}
CS = dict(zip(CC, "o s ^ D v P h < >".split()))
nodes = pd.read_csv(os.path.join(NET, "nodes.csv")); edges = pd.read_csv(os.path.join(NET, "edges.csv")); gs = json.load(open(os.path.join(RES, "gene_sets.json")))
met = pd.read_csv(os.path.join(RES, "network_metrics.csv"), index_col=0); tg = pd.read_csv(os.path.join(RES, "chembl_targets_by_ligand.csv"))
rc = pd.read_csv(os.path.join(RES, "reactome_clusters.csv"))
G = nx.Graph(); [G.add_node(r.id) for r in nodes.itertuples()]; [G.add_edge(r.source, r.target, score=r.score) for r in edges.itertuples()]
G.remove_nodes_from([n for n in list(G) if G.degree(n) == 0]); docked = set(gs["docked"])
for g in G: CLASS.setdefault(g, "Other")
unk = [g for g in G if CLASS[g] == "Other"]; print("genes without a class (Other):", unk)

def fig5(mode):
    fig = plt.figure(figsize=(15, 11.5), layout="constrained"); gsp = fig.add_gridspec(2, 2, height_ratios=[1, 1.0], width_ratios=[0.8, 1.2])
    # A: atividades ChEMBL
    ax = fig.add_subplot(gsp[0, 0]); piv = tg.pivot_table(index="gene", columns="Ligand", values="pchembl_med").fillna(0)
    npiv = tg.pivot_table(index="gene", columns="Ligand", values="n").fillna(0)
    piv = piv[piv.max(axis=1) >= 6.0].assign(m=lambda d: d.max(axis=1)).sort_values("m", ascending=True).drop(columns="m").tail(16); npiv = npiv.loc[piv.index]
    y = np.arange(len(piv)); off = {"Rotenone": 0.27, "CBD": 0, "THC": -0.27}
    for lg in ("Rotenone", "CBD", "THC"):
        if lg in piv: ax.barh(y + off[lg], piv[lg], 0.25, color=LC[mode][lg], edgecolor=INK if mode == "bw" else "none", hatch=HT[lg] if mode == "bw" else None, linewidth=0.5, label=lg, zorder=3)
        for yy, v, n_ in zip(y + off[lg], piv[lg], npiv[lg]):
            if v > 0: ax.text(v + 0.05, yy, f"n={int(n_)}", va="center", fontsize=6.5, color=INK2)
    ax.set_yticks(y); ax.set_yticklabels(piv.index, fontsize=8); ax.set_xlabel("Median pChEMBL of the measurements (human; n = number of records)"); ax.set_xlim(5, float(piv.values.max()) + 0.7)
    ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True); ax.legend(frameon=False, loc="lower right", fontsize=8)
    ax.set_title("Targets with measured activity (ChEMBL, median pChEMBL ≥ 6)", loc="left", fontsize=10, fontweight="bold", pad=6); plabel(ax, "A", dx=-0.2)
    # B: network
    ax = fig.add_subplot(gsp[0, 1]); pos = nx.spring_layout(G, seed=11, k=2.6 / np.sqrt(len(G)), iterations=400)
    for u, v, d in G.edges(data=True): ax.plot(*zip(pos[u], pos[v]), color="#c9c9c9" if mode == "color" else "#bdbdbd", lw=0.3 + 2.4 * (d["score"] - 0.4) / 0.6, alpha=0.7, zorder=1)
    for cls in CC:
        ns = [n for n in G if CLASS[n] == cls]
        if not ns: continue
        sz = [70 + 14 * G.degree(n) for n in ns]
        ax.scatter([pos[n][0] for n in ns], [pos[n][1] for n in ns], s=sz, c=CC[cls] if mode == "color" else CB[cls], marker=CS[cls] if mode == "bw" else "o", edgecolor=INK, linewidths=0.5, zorder=2, label=cls)
    dk = [n for n in G if n in docked]
    ax.scatter([pos[n][0] for n in dk], [pos[n][1] for n in dk], s=[70 + 14 * G.degree(n) + 120 for n in dk], facecolors="none", edgecolors=INK, linewidths=2.0, zorder=3)
    for n in G: ax.text(*pos[n], n, fontsize=5.6 if n not in docked else 6.6, ha="center", va="center", fontweight="bold" if n in docked else None, zorder=4, color=INK if mode == "bw" or CLASS[n] not in ("Respiratory complex I",) else INK)
    ax.set_axis_off(); h = [Line2D([], [], marker=CS[c] if mode == "bw" else "o", ls="", mfc=CC[c] if mode == "color" else CB[c], mec=INK, mew=0.5, ms=7, label=c) for c in CC if any(CLASS[n] == c for n in G)]
    h.append(Line2D([], [], marker="o", ls="", mfc="none", mec=INK, mew=2, ms=9, label="docked target")); ax.legend(handles=h, frameon=False, fontsize=7.5, loc="lower left", ncol=2, title="Color: class · size: degree", title_fontsize=8)
    ax.set_title(f"STRING network: {len(G)} connected genes of {len(gs['genes'])} queried (score ≥ 0.40)", loc="left", fontsize=10, fontweight="bold", pad=6); plabel(ax, "B", dx=-0.02)
    # C: Reactome
    ax = fig.add_subplot(gsp[1, 0]); r = rc.head(14).iloc[::-1]; y = np.arange(len(r))
    ax.scatter(-np.log10(r.FDR.clip(lower=1e-300)), y, s=40 + 28 * r.found, c="#3a6ea5" if mode == "color" else "0.45", edgecolor=INK, linewidths=0.6, zorder=3)
    ax.axvline(-np.log10(0.05), color=INK, ls=":", lw=0.9); ax.set_yticks(y); ax.set_yticklabels([p[:46] + ("…" if len(p) > 46 else "") for p in r.pathway], fontsize=8); ax.set_xlabel("−log10 FDR (representative pathway of each cluster)")
    ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
    for s_, lab in ((3, "3 genes"), (10, "10 genes"), (20, "20 genes")): ax.scatter([], [], s=40 + 28 * s_, c="#3a6ea5" if mode == "color" else "0.45", edgecolor=INK, label=lab)
    ax.legend(frameon=False, loc="lower right", fontsize=7.5, title="Query genes in pathway", title_fontsize=7.5, labelspacing=1.3)
    ax.set_title(f"Reactome over-representation ({len(rc)} clusters; dotted = FDR 0.05)", loc="left", fontsize=10, fontweight="bold", pad=6); plabel(ax, "C", dx=-0.52)
    # D: hubs of the docked targets
    ax = fig.add_subplot(gsp[1, 1]); d = met.loc[[g for g in met.index if g in docked]].sort_values("degree", ascending=True); y = np.arange(len(d))
    ax.barh(y, d.degree, 0.62, color=[CC[CLASS[g]] if mode == "color" else CB[CLASS[g]] for g in d.index], edgecolor=INK, linewidth=0.6, zorder=3)
    for yy, v in zip(y, d.degree): ax.text(v + 0.4, yy, str(int(v)), va="center", fontsize=8, color=INK2)
    ax.set_yticks(y); ax.set_yticklabels(d.index); ax.set_xlabel("Degree in the STRING network (n of study genes connected)"); ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
    ax.set_title("Connectivity of the docked targets", loc="left", fontsize=10, fontweight="bold", pad=6); plabel(ax, "D", dx=-0.08)
    save(fig, "Figure5_targets_network", mode)

# ---------------- Figure 6: ADMET ----------------
ad = pd.read_csv(os.path.join(RES, "admet_ai_predictions.csv"), index_col=0); ad = ad.rename(index={"Rotenone": "Rotenone", "CBD": "CBD", "THC": "THC"})
assert list(ad.index) == ["Rotenone", "CBD", "THC"], ad.index.tolist()
props = {}
for c in COMPOUNDS:
    m = Chem.MolFromSmiles(c["smiles"]); nm = {"rot": "Rotenone", "cbd": "CBD", "thc": "THC"}[c["tag"]]
    props[nm] = dict(mw=Descriptors.MolWt(m), logp=Crippen.MolLogP(m), tpsa=rdMolDescriptors.CalcTPSA(m), hbd=Lipinski.NumHDonors(m), hba=Lipinski.NumHAcceptors(m), rot=Lipinski.NumRotatableBonds(m))
    assert abs(props[nm]["mw"] - ad.loc[nm, "molecular_weight"]) < 0.1, "MW differs between RDKit and ADMET-AI for " + nm
LIM = [("mw", "Molecular weight (g/mol)", 500, 600), ("logp", "log P (Crippen)", 5, 7), ("tpsa", "TPSA (Å²)", 140, 160), ("hbd", "H-bond donors", 5, 6), ("hba", "H-bond acceptors", 10, 12), ("rot", "Rotatable bonds", 10, 12)]
EP = [("Absorption / distribution", "#4c78a8", [("BBB_Martins", "BBB penetration"), ("HIA_Hou", "Human intestinal absorption"), ("Bioavailability_Ma", "Oral bioavailability (≥ 20 %)"), ("Pgp_Broccatelli", "P-gp inhibitor")]),
      ("Metabolism", "#59a14f", [("CYP3A4_Substrate_CarbonMangels", "CYP3A4 substrate"), ("CYP3A4_Veith", "CYP3A4 inhibitor"), ("CYP2C9_Veith", "CYP2C9 inhibitor"), ("CYP2C19_Veith", "CYP2C19 inhibitor"), ("CYP2D6_Veith", "CYP2D6 inhibitor"), ("CYP1A2_Veith", "CYP1A2 inhibitor")]),
      ("Toxicity", "#b07aa1", [("DILI", "Drug-induced liver injury"), ("hERG", "hERG blocker"), ("AMES", "Ames mutagenicity"), ("ClinTox", "Clinical toxicity"), ("Carcinogens_Lagunin", "Carcinogenicity"), ("Skin_Reaction", "Skin reaction"),
                   ("SR-MMP", "Mitochondrial membrane potential (Tox21)"), ("SR-ARE", "Antioxidant response element (Tox21)"), ("NR-AhR", "AhR activation (Tox21)")])]
def fig6(mode):
    fig = plt.figure(figsize=(14, 9.5), layout="constrained"); gsp = fig.add_gridspec(1, 2, width_ratios=[0.8, 1.25])
    sub = gsp[0].subgridspec(len(LIM), 1)
    for i, (k, lab, lim, mx) in enumerate(LIM):
        ax = fig.add_subplot(sub[i]); ax.axvspan(0, lim, color="#d9ead3" if mode == "color" else "#e6e6e6", zorder=0); ax.axvline(lim, color=INK, lw=1.4, zorder=1)
        for j, nm in enumerate(("Rotenone", "CBD", "THC")):
            v = props[nm][k]; ax.scatter(v, 0.22 - 0.22 * j, s=58, c=LC[mode][nm], edgecolors=INK, linewidths=0.8, zorder=3, marker="o" if mode == "color" else ["o", "s", "^"][j])
            ax.text(v + mx * 0.015, 0.22 - 0.22 * j, f"{v:.1f}" if k in ("mw", "logp", "tpsa") else f"{int(v)}", fontsize=8, va="center", color=INK if mode == "bw" else LC[mode][nm], fontweight="bold")
        ax.set_xlim(0, mx); ax.set_ylim(-0.4, 0.45); ax.set_yticks([]); ax.spines[["left"]].set_visible(False); ax.set_title(f"{lab}  (limit {lim})", fontsize=8.5, loc="left", color=INK2, pad=2)
        if i == 0: plabel(ax, "A", dx=-0.02, dy=1.4)
    ax = fig.add_subplot(gsp[1]); y0 = 0; ticks, labs = [], []; first = True
    for grp, col, items in EP:
        for k, lab in items:
            for j, nm in enumerate(("Rotenone", "CBD", "THC")):
                v = ad.loc[nm, k]; yy = y0 - (j - 1) * 0.26
                ax.barh(yy, v, 0.24, color=LC[mode][nm], edgecolor=INK if mode == "bw" else "none", hatch=HT[nm] if mode == "bw" else None, linewidth=0.5, zorder=3)
                ax.text(v + 0.012, yy, f"{v:.2f}", va="center", fontsize=6.8, color=INK2)
            ticks.append(y0); labs.append((lab, col)); y0 -= 1
        y0 -= 0.4
    ax.set_yticks(ticks); ax.set_yticklabels([l for l, _ in labs], fontsize=8.5)
    for t, (_, col) in zip(ax.get_yticklabels(), labs): t.set_color(col if mode == "color" else INK)
    ax.axvline(0.5, color=INK, ls=":", lw=0.9); ax.set_xlim(0, 1.12); ax.set_xlabel("Model probability of the positive class (0–1)"); ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
    ax.set_title("Predicted ADMET endpoints (ADMET-AI, Chemprop models trained on TDC data)", loc="left", fontsize=10, fontweight="bold", pad=6)
    h = [Patch(fc=LC[mode][n], ec=INK, hatch=HT[n] if mode == "bw" else None, label=n) for n in ("Rotenone", "CBD", "THC")]
    if mode == "color": h += [Patch(fc="none", ec=c, label=g) for g, c, _ in EP]
    ax.legend(handles=h, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.12), fontsize=8); plabel(ax, "B", dx=-0.32)
    save(fig, "Figure6_ADMET", mode)

if __name__ == "__main__":
    for mode in os.environ.get("MODES", "color,bw").split(","): fig5(mode); fig6(mode)

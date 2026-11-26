# -*- coding: utf-8 -*-
"""10 - Docking figures in the style of the reference study (panels A/B/C, PyMOL pose grid),
   each in COLOUR (figures/color) and BLACK AND WHITE (figures/bw), PNG/TIFF/PDF 300 dpi.
   Figure 7  redocking validation, scores, site occupancy
   Figure 8  poses of rotenone, CBD, THC and the crystallographic ligand
   Figure 9  binding-site detail
   Figure 10 interaction profile
   Figure S1 redocking overlays"""
import os, sys, csv, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, TARGETS, COMPOUNDS, ROLE
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt, matplotlib.ticker, matplotlib.image as mpimg
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

RES, FIG = os.path.join(ROOT, "results"), os.path.join(ROOT, "figures"); PAN = os.path.join(FIG, "panels")
INK, INK2, MUTED, GRID = "#111111", "#4d4d4d", "#8a8a8a", "#e3e3e3"
STY = {"color": dict(rot="#009E73", cbd="#D55E00", thc="#6A3D9A", ref="#616161", vina="#2a78d6", vinardo="#2a9d8f", bad="#c0392b", ok="#2a78d6",
                     hatch=dict(rot=None, cbd=None, thc=None, ref=None, vina=None, vinardo=None)),
       "bw": dict(rot="#111111", cbd="#5a5a5a", thc="#a0a0a0", ref="#d9d9d9", vina="#333333", vinardo="#b0b0b0", bad="#ffffff", ok="#333333",
                  hatch=dict(rot=None, cbd="///", thc="xxx", ref="...", vina=None, vinardo="///"))}
STY["cprot"] = STY["color"]
DIRN = {"color": "color", "bw": "bw", "cprot": "color_protein"}; SUF = {"color": "color", "bw": "bw", "cprot": "colorprot"}
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#b0b0b0", "axes.linewidth": 0.7, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "savefig.dpi": 300, "figure.dpi": 150})

def read(p):
    with open(os.path.join(RES, p), encoding="utf-8") as fh: return list(csv.DictReader(fh))
def save(fig, name, mode):
    d = os.path.join(FIG, DIRN[mode]); os.makedirs(d, exist_ok=True)
    for ext in ("png", "tiff", "pdf"):
        kw = dict(bbox_inches="tight");
        if ext == "tiff": kw["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(os.path.join(d, f"{name}_{SUF[mode]}.{ext}"), dpi=300, **kw)
    print("salvo", mode, name); plt.close(fig)
def plabel(ax, s, dx=-0.08, dy=1.05): ax.text(dx, dy, s, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="left")

val = {v["gene"]: v for v in read("validation_summary.csv")}
occ = {(r["scoring"], r["ligand"], r["gene"]): r for r in read("site_occupancy.csv")}
isum = {(r["ligand"], r["gene"]): r for r in read("interactions_summary.csv")}
perseed = read("redock_per_seed.csv")
TM = {t["gene"]: t for t in TARGETS}; GENES = [t["gene"] for t in TARGETS]
NM = lambda g: g.split("-")[0]; LBL = lambda g: "%s\n%s" % (NM(g), TM[g]["pdb"])
VOK = {sf: [g for g in GENES if g in val and float(val[g][sf + "_mean"]) <= 2.0] for sf in ("vina", "vinardo")}
ANY = [g for g in GENES if g in val and val[g]["category"] != "none"]
LIGS = [("rot", "Rotenone"), ("cbd", "CBD"), ("thc", "THC")]
CAT = {"both": ("validated with both", "#1b7f3b"), "vina_only": ("Vina only", "#b5179e"), "vinardo_only": ("Vinardo only", "#e07b00"), "none": ("not validated", "#c0392b")}
SYM = {"both": "V+VD", "vina_only": "V", "vinardo_only": "VD", "none": "–"}
f1 = lambda x: ("%.1f" % x).replace("-", "−")

def bar_kw(S, key): return dict(color=S[key], edgecolor=INK if S is STY["bw"] else "none", linewidth=0.6, hatch=S["hatch"][key], zorder=3)

def fig7(mode):
    S = STY[mode]; fig = plt.figure(figsize=(14, 11), layout="constrained"); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.1]); x = np.arange(len(GENES)); w = 0.38
    ax = fig.add_subplot(gs[0, :])
    for k, sf in enumerate(("vina", "vinardo")):
        m = np.array([float(val[g][sf + "_mean"]) for g in GENES]); e = np.array([float(val[g][sf + "_sd"]) for g in GENES])
        ax.bar(x + (k - 0.5) * w, m, w, label={"vina": "Vina", "vinardo": "Vinardo"}[sf], **bar_kw(S, sf))
        ax.errorbar(x + (k - 0.5) * w, m, yerr=e, fmt="none", ecolor=INK2, elinewidth=0.9, capsize=2.2, zorder=4)
    ax.axhline(2.0, color=MUTED, lw=1.1, ls=(0, (4, 2)), zorder=2); ax.text(len(GENES) - 0.5, 2.08, "2.0 Å acceptance criterion", ha="right", va="bottom", fontsize=8, color=INK2)
    ax.set_xticks(x); ax.set_xticklabels([f"{NM(g)}\n{TM[g]['pdb']}\n{TM[g]['ref']}\n[{SYM[val[g]['category']]}]" for g in GENES], fontsize=7.5)
    if mode == "color":
        for lab, g in zip(ax.get_xticklabels(), GENES): lab.set_color(CAT[val[g]["category"]][1])
    ax.set_ylabel("Redocking RMSD (Å)"); ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
    top = max(float(val[g][s + "_mean"]) + float(val[g][s + "_sd"]) for g in GENES for s in ("vina", "vinardo")); ax.set_ylim(0, min(top * 1.1, 16))
    ax.legend(frameon=False, loc="upper left", ncol=2)
    ax.text(0.995, 0.97, "[V+VD] validated with both · [V] Vina only · [VD] Vinardo only · [–] not validated", transform=ax.transAxes, ha="right", va="top", fontsize=8, color=INK2)
    ax.set_title("Redocking of the co-crystallized ligand (mean ± SD of three runs per scoring function)", loc="left", fontsize=10, fontweight="bold", pad=6); plabel(ax, "A", dx=-0.04)
    for j, (sf, ttl) in enumerate((("vina", "Vina"), ("vinardo", "Vinardo"))):
        ax = fig.add_subplot(gs[1, j]); G = VOK[sf]; xx = np.arange(len(G)); ww = 0.2
        for k, (tag, lab) in enumerate(LIGS):
            v = np.array([float(occ[(sf, tag, g)]["in_site_mean"]) if (sf, tag, g) in occ and occ[(sf, tag, g)]["in_site_mean"] != "" else np.nan for g in G])
            s = np.array([float(occ[(sf, tag, g)]["in_site_sd"]) if (sf, tag, g) in occ and occ[(sf, tag, g)]["in_site_sd"] != "" else 0 for g in G])
            ax.bar(xx + (k - 1.5) * ww, v, ww, yerr=s, label=lab, error_kw=dict(ecolor=INK2, elinewidth=0.8, capsize=1.8), **bar_kw(S, tag))
        rv = []
        for g in G:
            vals = [float(l.split()[3]) for sd in (1, 2, 3) for l in open(os.path.join(RES, sf, f"{g}_ref_{TM[g]['ref']}_seed{sd}.pdbqt")) if l.startswith("REMARK VINA RESULT")][::1]
            tops = []
            for sd in (1, 2, 3):
                fp = os.path.join(RES, sf, f"{g}_ref_{TM[g]['ref']}_seed{sd}.pdbqt"); tops.append(min(float(l.split()[3]) for l in open(fp) if l.startswith("REMARK VINA RESULT")))
            rv.append((np.mean(tops), np.std(tops)))
        ax.bar(xx + 1.5 * ww, [a for a, _ in rv], ww, yerr=[b for _, b in rv], label="Co-crystallized ligand", error_kw=dict(ecolor=INK2, elinewidth=0.8, capsize=1.8), **bar_kw(S, "ref"))
        ax.set_xticks(xx); ax.set_xticklabels([LBL(g) for g in G], fontsize=7); ax.set_ylabel(f"{ttl} score (kcal mol$^{{-1}}$)")
        ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
        ax.set_title(f"{ttl}: best mode in the site (receptors validated with {ttl})", loc="left", fontsize=9.5, fontweight="bold", pad=6); plabel(ax, "BC"[j], dx=-0.12)
        if j == 0: ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(1.05, -0.2), ncol=4, fontsize=8)
    save(fig, "Figure7_docking_validation_scores", mode)

def grid(genes, prefix, mode, ncols, figw, rowh, titlefn, fs=8.2):
    nrows = int(np.ceil(len(genes) / ncols)); fig, axes = plt.subplots(nrows, ncols, figsize=(figw, rowh * nrows), layout="constrained"); axes = np.atleast_1d(axes).ravel()
    for a in axes: a.set_axis_off()
    for k, (a, g) in enumerate(zip(axes, genes)):
        p = os.path.join(PAN, f"{prefix}_{g}_{mode}.png")
        if os.path.exists(p):
            im = mpimg.imread(p); ys, xs = np.where(im[..., :3].min(axis=2) < 0.97)
            if len(ys): im = im[max(ys.min() - 15, 0):ys.max() + 15, max(xs.min() - 15, 0):xs.max() + 15]
            a.imshow(im)
        a.set_title(chr(65 + k) + "  " + titlefn(g), fontsize=fs, loc="left", pad=3)
    return fig

def score_in(g, tag, sf="vina"):
    r = occ.get((sf, tag, g)); return float(r["best_in_site"]) if r and r["best_in_site"] != "" else None
def ref_best(g, sf="vina"):
    return min(min(float(l.split()[3]) for l in open(os.path.join(RES, sf, f"{g}_ref_{TM[g]['ref']}_seed{sd}.pdbqt")) if l.startswith("REMARK VINA RESULT")) for sd in (1, 2, 3))

def legend_poses(fig, mode):
    S = STY[mode]
    fig.legend(handles=[Patch(fc=S["rot"], ec=INK, label="Rotenone"), Patch(fc=S["cbd"], ec=INK, label="CBD"), Patch(fc=S["thc"], ec=INK, label="THC"), Patch(fc=S["ref"], ec=INK, label="Co-crystallized ligand"),
                        Line2D([], [], color=INK, ls=":", label="hydrogen bond (≤ 3.5 Å)")] + ([Patch(fc=c, ec=INK, label=l) for c, l in (("#e9c46a", "hydrophobic residues"), ("#7fcdbb", "polar residues"), ("#6f8fff", "basic residues"), ("#ff8a8a", "acidic residues"))] if mode == "cprot" else []),
               loc="outside lower center", ncol=5 if mode != "cprot" else 5, frameon=False, fontsize=9)

def fig8(mode):
    def t8(g):
        sc = [score_in(g, tag) for tag, _ in LIGS]; short = {"Rotenone": "rotenone", "THC": "THC (crystal)"}.get(TM[g]["ref_name"], TM[g]["ref_name"])
        return "%s (%s) · %s\nRot %s · CBD %s · THC %s · %s %s kcal mol$^{-1}$" % (NM(g), TM[g]["pdb"], TM[g]["org"].split()[0][0] + ". " + TM[g]["org"].split()[1], *[f1(s) if s is not None else "n/a" for s in sc], short[:22], f1(ref_best(g)))
    fig = grid(ANY, "pose", mode, 3, 15.5, 5.2, t8); legend_poses(fig, mode); save(fig, "Figure8_docking_poses", mode)

def fig9(mode):
    det = sorted(ANY, key=lambda g: -max(float(isum[(t, g)]["pct_shared"]) for t, _ in LIGS if (t, g) in isum))[:6]
    def t9(g):
        o = ["%s: %s HB, %s/%s" % (lab[:3], isum[(tag, g)]["hbonds"], isum[(tag, g)]["n_shared"], isum[(tag, g)]["n_res_ref"]) for tag, lab in LIGS]
        return "%s (%s)\n%s ref. residues" % (NM(g), TM[g]["pdb"], " · ".join(o))
    fig = grid(det, "closeup", mode, 3, 15.5, 5.4, t9); legend_poses(fig, mode); save(fig, "Figure9_binding_site_detail", mode); json.dump(det, open(os.path.join(RES, "figure9_targets.json"), "w"))

def fig10(mode):
    S = STY[mode]; fig = plt.figure(figsize=(14, 6.6), layout="constrained"); gs = fig.add_gridspec(1, 3); G = ANY; y = np.arange(len(G))[::-1]; off = {"rot": 0.26, "cbd": 0, "thc": -0.26}
    for j, (key, ttl) in enumerate((("hbonds", "Hydrogen bonds"), ("hydrophobic", "Hydrophobic contacts"), ("pct_shared", "Overlap with the co-crystallized ligand"))):
        ax = fig.add_subplot(gs[0, j])
        for tag, lab in LIGS:
            sparse = [key == "pct_shared" and int(isum[(tag, g)]["n_res_ref"]) < 3 for g in G]      # PLIP profile of the reference ligand too sparse
            v = np.array([0.0 if sp else float(isum[(tag, g)][key]) for g, sp in zip(G, sparse)]); ax.barh(y + off[tag], v, 0.24, label=lab, **bar_kw(S, tag))
            for yy, vv, sp in zip(y + off[tag], v, sparse): ax.text(vv + (1.5 if key == "pct_shared" else 0.15), yy, ("n/a" if sp else "%.0f%%" % vv) if key == "pct_shared" else str(int(vv)), va="center", fontsize=7, color=INK2)
        ax.set_yticks(y); ax.set_yticklabels(["%s (%s)" % (NM(g), TM[g]["pdb"]) for g in G] if j == 0 else [], fontsize=8.5)
        ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True); ax.set_title(ttl + (" (n/a: reference profile < 3 residues)" if key == "pct_shared" else ""), loc="left", fontsize=9.5, fontweight="bold", pad=6)
        ax.set_xlabel("Reference-ligand residues also contacted (%)" if key == "pct_shared" else "Contacts in the pose (n)")
        if key == "pct_shared": ax.set_xlim(0, 115)
        else: ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
        if j == 0: ax.legend(frameon=False, loc="lower right", fontsize=8)
        plabel(ax, "ABC"[j], dx=-0.32 if j == 0 else -0.08)
    save(fig, "Figure10_interactions", mode)

def figS1(mode):
    S = STY[mode]
    def ts(g): return "%s (%s) · %s\nVina %.2f ± %.2f Å · Vinardo %.2f ± %.2f Å" % (NM(g), TM[g]["pdb"], TM[g]["ref"], float(val[g]["vina_mean"]), float(val[g]["vina_sd"]), float(val[g]["vinardo_mean"]), float(val[g]["vinardo_sd"]))
    fig = grid(GENES, "redock", mode, 4, 15.5, 4.1, ts, fs=7.6)
    cols = ["#7f7f7f", "#1f5fb4", "#e8a317"] if mode == "color" else ["#000000", "#808080", "#cccccc"]
    fig.legend(handles=[Patch(fc=cols[0], ec=INK, label="crystallographic pose"), Patch(fc=cols[1], ec=INK, label="top redocked pose, Vina"), Patch(fc=cols[2], ec=INK, label="top redocked pose, Vinardo")], loc="outside lower center", ncol=3, frameon=False, fontsize=9)
    save(fig, "FigureS1_redocking_overlays", mode)

if __name__ == "__main__":
    for mode in os.environ.get("MODES", "color,bw").split(","):
        for fn in ((fig8, fig9) if mode == "cprot" else (fig7, fig8, fig9, fig10, figS1)): fn(mode)
    print("validados Vina:", VOK["vina"], "\nvalidados Vinardo:", VOK["vinardo"])

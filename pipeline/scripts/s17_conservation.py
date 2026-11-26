# -*- coding: utf-8 -*-
"""17 - Pocket conservation in the RAT ortholog: for each structure, aligns the receptor chains with the rat protein
(UniProt Swiss-Prot) and compares the residues within <= 4.5 A of the crystallographic ligand (identical / similar / substitutions)."""
import os, sys, json, csv, requests, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, TARGETS
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.SeqUtils import seq1
REC = os.path.join(ROOT, "receptors"); LIG = os.path.join(ROOT, "ligands")
B62 = substitution_matrices.load("BLOSUM62")
al = PairwiseAligner(); al.substitution_matrix = B62; al.open_gap_score = -10; al.extend_gap_score = -0.5; al.mode = "local"
RAT_CI = {"NDUFS2": "Q641Y2", "NDUFS7": None, "49": "Q641Y2", "PSST": None}
_seq = {}
def uni_seq(acc):
    if acc not in _seq:
        t = requests.get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=60).text; _seq[acc] = "".join(t.split("\n")[1:])
    return _seq[acc]
def rat_ndufs7():
    r = requests.get("https://rest.uniprot.org/uniprotkb/search", params={"query": "gene_exact:Ndufs7 AND organism_id:10116", "fields": "accession,reviewed,length", "format": "tsv"}, timeout=60).text.strip().split("\n")[1:]
    return r[0].split("\t")[0] if r else None
RAT_CI["NDUFS7"] = RAT_CI["PSST"] = rat_ndufs7(); print("rat Ndufs7:", RAT_CI["NDUFS7"])

def rat_acc(t, desc):
    if t["gene"].startswith("ComplexI"):
        d = desc.upper(); return RAT_CI["NDUFS7"] if ("PSST" in d or "SULFUR PROTEIN 7" in d) else RAT_CI["NDUFS2"]
    return t["uni_rat"].split()[0]

rows = []
for t in TARGETS:
    chains = json.load(open(os.path.join(REC, f"{t['gene']}_chains.json")))
    atoms = [(l[21], int(l[22:26]), l[17:20].strip(), l[12:16].strip(), np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])) for l in open(os.path.join(REC, f"{t['gene']}_rec.pdb")) if l.startswith("ATOM")]
    lig = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(os.path.join(LIG, f"ref_{t['gene']}_{t['ref']}.pdb")) if l.startswith("HETATM")])
    pocket = {}
    for ch, rn, name, an, xyz in atoms:
        if np.linalg.norm(lig - xyz, axis=1).min() <= 4.5: pocket[(ch, rn)] = name
    tot = ident = sim = 0; subs = []; chain_id = []
    for letter, info in chains.items():
        res = []; seen = set()
        for ch, rn, name, an, xyz in atoms:
            if ch == letter and (ch, rn) not in seen: seen.add((ch, rn)); res.append((rn, seq1(name, custom_map={"UNK": "X"}) if name not in ("HID", "HIE", "HIP") else "H"))
        if not res: continue
        s_struct = "".join(a for _, a in res); acc = rat_acc(t, info["desc"]); s_rat = uni_seq(acc)
        a = al.align(s_struct, s_rat)[0]; mp = {}
        for (qs, qe), (ts, te) in zip(*a.aligned):
            for k in range(qe - qs): mp[qs + k] = ts + k
        idn = sum(1 for i, j in mp.items() if s_struct[i] == s_rat[j]); chain_id.append(f"{letter}:{acc}:{100*idn/len(s_struct):.0f}%id")
        for i, (rn, aa) in enumerate(res):
            if (letter, rn) not in pocket: continue
            tot += 1
            if i in mp:
                r_aa = s_rat[mp[i]]
                if r_aa == aa: ident += 1; sim += 1
                else:
                    sim += B62[aa][r_aa] > 0; subs.append(f"{aa}{rn}{r_aa}" + ("" if letter == "A" else f"/{letter}"))
            else: subs.append(f"{aa}{rn}->gap")
    rows.append(dict(gene=t["gene"], pdb=t["pdb"], organism_structure=t["org"], rat_ortholog=t["uni_rat"] if not t["gene"].startswith("ComplexI") else "Ndufs2 Q641Y2 + Ndufs7 " + str(RAT_CI["NDUFS7"]),
                     chains_vs_rat="; ".join(chain_id), pocket_residues=tot, identical=ident, similar_or_identical=sim, pct_identical=round(100 * ident / max(tot, 1), 1),
                     pct_similar=round(100 * sim / max(tot, 1), 1), substitutions="; ".join(subs)))
    r = rows[-1]; print(f"{r['gene']:14s} {r['organism_structure']:16s} bolso {r['pocket_residues']:2d} res: {r['pct_identical']:5.1f}% identicos, {r['pct_similar']:5.1f}% similares | {r['substitutions'][:70]}")
with open(os.path.join(ROOT, "results", "conservation_rat.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

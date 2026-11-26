# -*- coding: utf-8 -*-
"""11 - Study genes -> STRING (network + enrichment) -> Reactome (over-representation + clustering of redundant pathways)
Each gene has an explicit ORIGIN: 'docked' (docking panel), 'paper' (markers measured in the manuscript) or 'chembl' (activity measured
for rotenone/CBD/THC in ChEMBL, pChEMBL >= 6)."""
import os, sys, io, json, time, shutil
import numpy as np, pandas as pd, requests, networkx as nx
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT
RES = os.path.join(ROOT, "results"); NET = os.path.join(RES, "network"); os.makedirs(NET, exist_ok=True)
OLD = os.environ.get("OLD_RESULTS")   # folder of the first run (ChEMBL already downloaded)
for f in ("chembl_targets_by_ligand.csv", "chembl_activities.csv"):
    if OLD and os.path.exists(os.path.join(OLD, f)) and not os.path.exists(os.path.join(RES, f)): shutil.copy(os.path.join(OLD, f), os.path.join(RES, f))
tg = pd.read_csv(os.path.join(RES, "chembl_targets_by_ligand.csv"))
assert len(tg) > 20 and set(tg.Ligand) >= {"Rotenone", "CBD", "THC"}, "unexpected ChEMBL table"

DOCKED = {"ComplexI": ["NDUFS2", "NDUFS7", "MT-ND1"], "Cnr1": ["CNR1"], "Cnr2": ["CNR2"], "Pparg": ["PPARG"], "Cyp3a4": ["CYP3A4"], "Fabp1": ["FABP1"],
          "Gstp1": ["GSTP1"], "Keap1": ["KEAP1"], "Nos2": ["NOS2"], "Nr3c1": ["NR3C1"]}
PAPER = {"Defesa antioxidante": ["SOD1", "SOD2", "CAT", "GSTA1", "GSTM1", "GPX1", "NFE2L2", "HMOX1", "NQO1"], "Oxido nitrico / inflamacao": ["NOS1", "NOS3", "TNF", "IL6", "IL1B", "NFKB1", "PTGS2"],
         "Apoptose": ["TP53", "CASP3", "CASP9", "BAX", "BCL2", "CYCS"], "Marcadores sericos": ["ALB", "GPT", "GOT1", "GOT2"], "Complexo I": ["NDUFS3", "NDUFA9", "NDUFV1", "MT-ND5"]}
docked = sorted({g for v in DOCKED.values() for g in v}); paper = sorted({g for v in PAPER.values() for g in v})
chembl = sorted(set(tg[tg.pchembl_max >= 6]["gene"]))
origin = {}
for g in sorted(set(docked) | set(paper) | set(chembl)):
    origin[g] = "+".join(k for k, s in (("docked", docked), ("paper", paper), ("chembl", chembl)) if g in s)
genes = sorted(origin); print(len(genes), "genes:", {k: sum(1 for v in origin.values() if k in v) for k in ("docked", "paper", "chembl")})
lig_of = {g: sorted(set(tg[(tg.gene == g) & (tg.pchembl_max >= 6)].Ligand)) for g in chembl}

S = "https://string-db.org/api"; common = {"identifiers": "\r".join(genes), "species": 9606, "caller_identity": "insilico_rotenone_hepatorenal"}
ids = pd.read_csv(io.StringIO(requests.post(f"{S}/tsv/get_string_ids", data={**common, "limit": 1, "echo_query": 1}, timeout=120).text), sep="\t")
missing = sorted(set(genes) - set(ids["queryItem"])); print("no STRING ID:", missing)
edges = pd.read_csv(io.StringIO(requests.post(f"{S}/tsv/network", data={**common, "required_score": 400}, timeout=120).text), sep="\t")
edges.to_csv(os.path.join(NET, "string_edges.tsv"), sep="\t", index=False)
enr = pd.read_csv(io.StringIO(requests.post(f"{S}/tsv/enrichment", data=common, timeout=180).text), sep="\t"); enr.to_csv(os.path.join(RES, "string_enrichment.tsv"), sep="\t", index=False)
print("STRING: arestas", len(edges), "| termos", len(enr))

G = nx.Graph()
for g in genes: G.add_node(g, origin=origin[g], ligands=",".join(lig_of.get(g, [])))
for _, e in edges.iterrows(): G.add_edge(e["preferredName_A"], e["preferredName_B"], score=float(e["score"]))
G.remove_nodes_from([n for n in list(G) if n not in genes])
m = pd.DataFrame({"degree": dict(G.degree()), "betweenness": nx.betweenness_centrality(G), "closeness": nx.closeness_centrality(G)})
m["origin"] = [origin[n] for n in m.index]; m = m.sort_values("degree", ascending=False); m.to_csv(os.path.join(RES, "network_metrics.csv"))
pd.DataFrame([dict(source=u, target=v, score=d["score"]) for u, v, d in G.edges(data=True)]).to_csv(os.path.join(NET, "edges.csv"), index=False)
pd.DataFrame([dict(id=n, **d, degree=G.degree(n)) for n, d in G.nodes(data=True)]).to_csv(os.path.join(NET, "nodes.csv"), index=False)

# ---------------- Reactome ----------------
r = requests.post("https://reactome.org/AnalysisService/identifiers/projection?interactors=false&pageSize=1000&page=1&sortBy=ENTITIES_PVALUE&order=ASC&resource=TOTAL&pValue=1&includeDisease=true",
                  data="\n".join(["#genes"] + genes), headers={"Content-Type": "text/plain"}, timeout=180).json()
tok = r["summary"]["token"]
pw = pd.DataFrame([dict(stId=p["stId"], pathway=p["name"], found=p["entities"]["found"], total=p["entities"]["total"], pvalue=p["entities"]["pValue"], FDR=p["entities"]["fdr"],
                        species=p["species"]["name"]) for p in r["pathways"] if p["species"]["name"] == "Homo sapiens"])
sig = pw[pw.FDR < 0.05].copy(); sig.to_csv(os.path.join(RES, "reactome_significant.csv"), index=False)
print("Reactome: pathways with FDR<0.05 =", len(sig), "| token", tok)
use = sig.head(120); found = {}
for sid in use.stId:
    x = requests.get(f"https://reactome.org/AnalysisService/token/{tok}/found/all/{sid}", timeout=60).json()
    found[sid] = {e["id"] for e in x["entities"]}
ids_ = list(use.stId); n = len(ids_); D = np.zeros((n, n))
for i in range(n):
    for j in range(n):
        a, b = found[ids_[i]], found[ids_[j]]; D[i, j] = 1 - len(a & b) / max(len(a | b), 1)
cl = fcluster(linkage(squareform(D, checks=False), "average"), t=0.6, criterion="distance"); use = use.assign(cluster=cl)
rep = use.sort_values("FDR").groupby("cluster").head(1).copy(); rep["n_pathways_in_cluster"] = [int((use.cluster == c).sum()) for c in rep.cluster]
rep["genes"] = [";".join(sorted(found[s])) for s in rep.stId]; rep = rep.sort_values("FDR"); rep.to_csv(os.path.join(RES, "reactome_clusters.csv"), index=False)
print("clusters:", len(rep)); print(rep[["pathway", "found", "FDR", "n_pathways_in_cluster"]].head(15).to_string())
json.dump({"genes": genes, "origin": origin, "docked": docked, "paper": paper, "chembl": chembl, "string_missing": missing, "reactome_token": tok}, open(os.path.join(RES, "gene_sets.json"), "w"), indent=1)

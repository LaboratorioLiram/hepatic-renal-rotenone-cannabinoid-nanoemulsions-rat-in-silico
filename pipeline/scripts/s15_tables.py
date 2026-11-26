# -*- coding: utf-8 -*-
"""15 - Supplementary material: consolidates the results into tables (CSV) and a single XLSX."""
import os, sys, glob, csv, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, TARGETS
RES = os.path.join(ROOT, "results"); SUP = os.path.join(ROOT, "tables"); os.makedirs(SUP, exist_ok=True)
# all docking modes
rows = []
for sf in ("vina", "vinardo"):
    for f in sorted(glob.glob(os.path.join(RES, sf, "*.pdbqt"))):
        b = os.path.basename(f)[:-6]; gene, lig, seed = b.rsplit("_", 2)[0], b.rsplit("_", 2)[1], int(b.rsplit("_seed", 1)[1])
        gene = b.split("_")[0]; lig = b[len(gene) + 1:b.rindex("_seed")]
        for i, l in enumerate([x for x in open(f) if x.startswith("REMARK VINA RESULT")], 1):
            a, lb, ub = (float(v) for v in l.split(":")[1].split()); rows.append(dict(scoring=sf, gene=gene, pdb=[t["pdb"] for t in TARGETS if t["gene"] == gene][0], ligand=lig, seed=seed, mode=i, affinity=a, rmsd_lb=lb, rmsd_ub=ub))
pd.DataFrame(rows).to_csv(os.path.join(SUP, "TableS_docking_all_modes.csv"), index=False)
sheets = {"structure_audit": "structure_audit.csv", "redock_summary": "validation_summary.csv", "redock_per_seed": "redock_per_seed.csv", "site_occupancy": "site_occupancy.csv",
          "interactions_summary": "interactions_summary.csv", "interactions_all": "interactions_all.csv", "enrichment": "enrichment_summary.csv", "chembl_targets": "chembl_targets_by_ligand.csv",
          "network_metrics": "network_metrics.csv", "reactome_clusters": "reactome_clusters.csv", "reactome_signif": "reactome_significant.csv", "admet_ai": "admet_ai_predictions.csv"}
with pd.ExcelWriter(os.path.join(SUP, "SupplementaryTables_InSilico.xlsx")) as w:
    for name, f in sheets.items():
        p = os.path.join(RES, f)
        if os.path.exists(p): pd.read_csv(p).to_excel(w, sheet_name=name[:31], index=False); pd.read_csv(p).to_csv(os.path.join(SUP, f"Table_{name}.csv"), index=False)
    pd.DataFrame(rows).to_excel(w, sheet_name="docking_todos_modos", index=False)
    pd.read_csv(os.path.join(RES, "string_enrichment.tsv"), sep="\t").to_excel(w, sheet_name="string_enrichment", index=False)
print("tables:", len(os.listdir(SUP)), "files;", len(rows), "docking modes")

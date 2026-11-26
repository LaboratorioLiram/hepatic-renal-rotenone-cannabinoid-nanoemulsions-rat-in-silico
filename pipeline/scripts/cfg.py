# -*- coding: utf-8 -*-
"""Single configuration of the study: rotenone + CBD/THC, rat liver and kidney.
Each target below was chosen for what the MANUSCRIPT measures/discusses (the 'role' field) and each structure
was CHECKED against RCSB/UniProt (organism, protein, ligand, resolution) before being listed here.
The targets are not those of the companion Parkinson study: there is no TRPV2, HTR1A, MAO-B or autotaxin."""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
VINA = os.path.join(ROOT, "bin", "vina.exe")

COMPOUNDS = [
    dict(tag="rot", name="Rotenone", cid=6758, smiles="CC(=C)[C@H]1CC2=C(O1)C=CC3=C2O[C@@H]4COC5=CC(=C(C=C5[C@@H]4C3=O)OC)OC"),
    dict(tag="cbd", name="Cannabidiol", cid=644019, smiles="CCCCCC1=CC(=C(C(=C1)O)[C@@H]2C=C(CC[C@H]2C(=C)C)C)O"),
    dict(tag="thc", name="Delta9-tetrahydrocannabinol", cid=16078, smiles="CCCCCC1=CC(=C2[C@@H]3C=C(CC[C@H]3C(OC2=C1)(C)C)C)O"),
]

SEEDS_VINA = [1, 2, 3]
SEEDS_VINARDO = [1, 2, 3]
EXH, MODES = 32, 20
PAD, FLOOR = 5.0, 30.0        # box = ligand extent + 2x5 A, minimum 30 A
NEIGH = 6.0                   # chains within 6 A of the ligand are included in the receptor
RMSD_CUT = 2.0

# biological role in the STUDY (manuscript): key used in the figures
ROLE = {
    "rot": "Toxicant target (rotenone)",
    "ox": "Antioxidant defence / NO, as measured (SOD, CAT, GST, NO, FRAP)",
    "cb": "Cannabinoid system (CBD/THC target)",
    "adme": "Hepatic metabolism and transport of CBD/THC",
    "inf": "Inflammation / tissue injury (PPARγ)",
    "neg": "Negative control of the method",
}

# gene = short label; uni_rat = Rattus norvegicus UniProt Swiss-Prot entry (VERIFIED through the UniProt API)
TARGET_PANEL = [
    dict(gene="ComplexI-7W1Z", pdb="7W1Z", chain=None, ref="970", ref_name="Rotenone", cof=[], org="Sus scrofa",
         protein="Respiratory complex I, quinone (Q) site", role="rot", uni_rat="Q641Y2 (Ndufs2)"),
    dict(gene="ComplexI-6ZKL", pdb="6ZKL", chain=None, ref="970", ref_name="Rotenone", cof=[], org="Ovis aries",
         protein="Respiratory complex I, quinone (Q) site", role="rot", uni_rat="Q641Y2 (Ndufs2)"),
    dict(gene="Cnr1-5XRA", pdb="5XRA", chain="A", ref="8D3", ref_name="AM11542", cof=[], org="Homo sapiens",
         protein="Cannabinoid receptor 1", role="cb", uni_rat="P20272 (Cnr1)"),
    dict(gene="Cnr2-5ZTY", pdb="5ZTY", chain="A", ref="9JU", ref_name="AM10257", cof=[], org="Homo sapiens",
         protein="Cannabinoid receptor 2", role="cb", uni_rat="Q9QZN9 (Cnr2)"),
    dict(gene="Cnr2-6KPF", pdb="6KPF", chain="R", ref="E3R", ref_name="AM12033", cof=[], org="Homo sapiens",
         protein="Cannabinoid receptor 2 (cryo-EM)", role="cb", uni_rat="Q9QZN9 (Cnr2)"),
    dict(gene="Pparg-2PRG", pdb="2PRG", chain="A", ref="BRL", ref_name="Rosiglitazone", cof=[], org="Homo sapiens",
         protein="PPAR-gamma ligand-binding domain", role="inf", uni_rat="O88275 (Pparg)"),
    dict(gene="Pparg-7AWC", pdb="7AWC", chain="A", ref="BRL", ref_name="Rosiglitazone", cof=[], org="Homo sapiens",
         protein="PPAR-gamma ligand-binding domain", role="inf", uni_rat="O88275 (Pparg)"),
    dict(gene="Cyp3a4-3UA1", pdb="3UA1", chain="A", ref="08Y", ref_name="Bromoergocryptine", cof=["HEM"], org="Homo sapiens",
         protein="Cytochrome P450 3A4 (human ortholog of Cyp3a1/Cyp3a2)", role="adme", uni_rat="P04800 (Cyp3a1)"),
    dict(gene="Cyp3a4-9PLJ", pdb="9PLJ", chain="A", ref="TCI", ref_name="THC", cof=["HEM"], org="Homo sapiens",
         protein="Cytochrome P450 3A4 (human ortholog of Cyp3a1/Cyp3a2)", role="adme", uni_rat="P04800 (Cyp3a1)"),
    dict(gene="Fabp1-6MP4", pdb="6MP4", chain="A", ref="TCI", ref_name="THC", cof=[], org="Homo sapiens",
         protein="Liver fatty acid-binding protein (FABP1)", role="adme", uni_rat="P02692 (Fabp1)"),
    dict(gene="Gstp1-3DGQ", pdb="3DGQ", chain="A", ref="EAA", ref_name="Ethacrynic acid", cof=[], org="Homo sapiens",
         protein="Glutathione S-transferase P", role="ox", uni_rat="P04906 (Gstp1)"),
    dict(gene="Gstp1-5J41", pdb="5J41", chain="A", ref="3LF", ref_name="Piperlongumine hydrolysis product", cof=["GSH"], org="Homo sapiens",
         protein="Glutathione S-transferase P (with GSH)", role="ox", uni_rat="P04906 (Gstp1)"),
    dict(gene="Keap1-4L7B", pdb="4L7B", chain="B", ref="1VV", ref_name="KEAP1 Kelch inhibitor", cof=[], org="Homo sapiens",
         protein="KEAP1 Kelch domain (NRF2 axis)", role="ox", uni_rat="P57790 (Keap1)"),
    dict(gene="Nos2-3E7M", pdb="3E7M", chain="A", ref="AT2", ref_name="AR-C95791", cof=["HEM", "H4B", "ZN"], org="Mus musculus",
         protein="Inducible nitric oxide synthase (oxygenase)", role="ox", uni_rat="Q06518 (Nos2)"),
    dict(gene="Nos2-3E7G", pdb="3E7G", chain="A", ref="AT2", ref_name="AR-C95791", cof=["HEM", "H4B", "ZN"], org="Homo sapiens",
         protein="Inducible nitric oxide synthase (oxygenase)", role="ox", uni_rat="Q06518 (Nos2)"),
    dict(gene="Nr3c1-3MNE", pdb="3MNE", chain="A", ref="DEX", ref_name="Dexamethasone", cof=[], org="Mus musculus",
         protein="Glucocorticoid receptor LBD", role="neg", uni_rat="P06536 (Nr3c1)"),
]
TARGETS = TARGET_PANEL

JUNK = {"HOH", "GOL", "EDO", "PEG", "PGE", "SO4", "PO4", "CL", "NA", "K", "MG", "CA", "ACT", "DMS", "TRS", "MPD", "BOG", "NAG",
        "OLC", "OLA", "PLM", "MES", "EPE", "IMD", "FMT", "ACY", "CIT", "TLA", "NO3", "BME", "PG4", "MLI", "IOD", "SCN", "CLR", "PEE", "PC1", "CDL",
        "3PE", "MYR", "FMN"}

def tgt(gene):
    return [t for t in TARGET_PANEL if t["gene"] == gene][0]

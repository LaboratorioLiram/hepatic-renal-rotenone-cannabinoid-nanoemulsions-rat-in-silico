# Hepatic and renal responses to rotenone exposure and treatment with cannabinoid-containing nanoemulsions in rats

Code, input structures and outputs of the in silico part of the study: docking of rotenone, cannabidiol (CBD) and delta-9-tetrahydrocannabinol (THC) against targets related to the measured liver and kidney endpoints, STRING/Reactome network analysis and ADMET predictions. Experimental (in vivo) data are not part of this repository.

## Contents

| Folder | Content |
|---|---|
| `pipeline/scripts/` | Numbered scripts `s02` to `s19` and the configuration `cfg.py` (targets, compounds, search-box and sampling parameters) |
| `pipeline/receptors/`, `pipeline/ligands/` | Downloaded and prepared receptor structures and ligands |
| `pipeline/results/` | Docking poses (Vina and Vinardo), PLIP complexes, network and enrichment outputs, result tables |
| `pipeline/enrichment/` | Active/inactive sets and docking outputs of the enrichment test |
| `pipeline/logs/` | Vina logs |
| `tables/` | Supplementary tables (CSV and a single XLSX) |

## Requirements

Python 3 with `numpy`, `pandas`, `scipy`, `scikit-learn`, `matplotlib`, `requests`, `gemmi`, `rdkit`, `meeko`, `openmm`, `pdbfixer`, `openbabel`, `plip`, `admet-ai` and `py4cytoscape`; PyMOL for the pose renderings; Cytoscape (CyREST) for the network session; AutoDock Vina 1.2.7 placed at `pipeline/bin/vina.exe` (not included).

## Pipeline

Run the scripts in `pipeline/scripts/` in numerical order:

| Script | Purpose |
|---|---|
| `s02_receptors.py` | Download structures, split receptor and reference ligand, check organism, ligand and contacts |
| `s03_prep.py` | Protonation at pH 7.4, rigid-receptor PDBQT, ligand preparation |
| `s05_dock.py` | Redocking and docking with Vina and Vinardo scoring, independent seeds |
| `s06_validate.py` | Redocking validation (RMSD of 2 Å or less) |
| `s07_site.py` | Orthosteric site occupancy and ligand efficiency |
| `s08_plip.py` | Interaction profiles |
| `s09_render.py`, `s10_figs_docking.py` | Pose renderings and docking figures |
| `s11_network.py`, `s12_figs_network_admet.py`, `s16_cytoscape.py` | STRING/Reactome network, ADMET and Cytoscape figures |
| `s13_enrich_prep.py`, `s14_enrich_dock.py`, `s19_fig_enrich.py` | Retrospective enrichment test |
| `s15_tables.py` | Supplementary tables |
| `s17_conservation.py` | Pocket conservation in the rat ortholog |
| `s18_ionized_redock.py` | Sensitivity test with ionised acidic reference ligands |

## Protocol summary

- Rigid receptors prepared at pH 7.4; search box centred on the co-crystallised ligand with 5 Å of padding and a 30 Å minimum edge.
- Exhaustiveness 32, 20 modes, three seeds per scoring function.
- Redocking validation criterion: heavy-atom RMSD of 2 Å or less.

## License

The code is released under the MIT License (see `LICENSE`). Structures, tables and other data files derive from public sources (RCSB PDB, UniProt, ChEMBL, STRING, Reactome, CTD) and remain subject to the terms of those resources.

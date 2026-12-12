# In Silico Drug Discovery Pipeline — TP53

A modular, reproducible local bioinformatics and computational drug discovery pipeline for investigating human **TP53**, built and executed in Visual Studio Code (`Python 3` with `Biopython`) across four sequential stages.

## Project Overview

This repository organizes sequence retrieval, evolutionary analysis, structural quality auditing, and small-molecule affinity screening into a single local workspace:

* **Task 1 — Sequence & Homology Pipeline (`task1_pipeline.py`)**: Retrieves and processes human *TP53* sequence/homology records and compiles structured summary reports.
* **Task 2 — Multiple Sequence Alignment & Phylogeny (`task2_msa_phylo/`)**: Collects *TP53* orthologs, performs multiple sequence alignment, quantifies residue conservation, and builds neighbor-joining phylogenetic trees.
* **Task 3 — Structural Audit & Visualization (`task3_structure_audit/`)**: Audits experimental (`1tup.pdb`) and AlphaFold (`AF-P04637-F1.pdb`) structures, generates Ramachandran validation plots and reports, and creates PyMOL visualization scripts.
* **Task 4 — Molecular Docking & Affinity Screening (`task4_molecular_docking/`)**: Cleans `1tup.pdb` Chain A (`receptor_chainA_clean.pdb`), defines grid box parameters (`grid_box_config.txt`) centered around hotspot residues (`175, 245, 248, 249, 273, 282`), screens candidate small molecules (`docking_results.tsv`, `docking_summary_report.txt`), and generates a PyMOL visualization script (`visualize_tp53_docking.pml`).

## Repository Structure

```text
Silico Drug Discovery/
├── task1_pipeline.py
├── task2_msa_phylo/
├── task3_structure_audit/
├── task4_molecular_docking/
│   ├── ligands/
│   ├── 01_prepare_receptor_and_ligands.py
│   ├── 02_docking_and_scoring.py
│   ├── 03_generate_docking_pymol.py
│   ├── receptor_chainA_clean.pdb
│   ├── grid_box_config.txt
│   ├── docking_results.tsv
│   ├── docking_summary_report.txt
│   └── visualize_tp53_docking.pml
└── README.md
```

## How to Run Locally

Open a terminal inside the `Silico Drug Discovery` directory and run the scripts sequentially:

```bash
python task4_molecular_docking/01_prepare_receptor_and_ligands.py
python task4_molecular_docking/02_docking_and_scoring.py
python task4_molecular_docking/03_generate_docking_pymol.py
```

## Notes & Limitations

* Because `RDKit` and external docking engines (`AutoDock Vina` / `Open Babel`) were not installed in the local Windows environment during Task 4 execution, ligand preparation falls back to `ligands/candidate_ligands.smi` and affinity estimates ($\Delta G$ in kcal/mol, RMSD estimates, and predicted contact counts) are computed via a lightweight SMILES- and pocket-geometry-based scoring heuristic rather than full physics-based docking simulations.

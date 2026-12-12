# MAVISp_ensemble_md_data

This repository provides a curated example of the molecular dynamics simulations and analyses used in **MAVISp ensemble mode**. It includes a validator, an exporter, and a Streamlit app for exploring results by protein and replicate.

## DLG4 pilot

DLG4 (PSD-95) is the example protein. **`md_rep1`** includes the full set of pilot analyses. **`md_rep2` and `md_rep3`** include the quality-control plots for main-chain RMSD, Cα radius of gyration, and minimum distance.

The Streamlit app displays a protein overview and has three sections for exploring the data:

- **Quality control** shows the trajectory time series in nanoseconds.
- **Ensemble analyses** shows clustering and representative structures, the snapshots used for stability analyses, and residue-level results such as AlphaFold pLDDT, RMSF, solvent accessibility, and protein structure network analyses.
- **Simulation files** links to the ZIP bundle for each replicate. The DLG4 bundles are hosted on [Zenodo](https://doi.org/10.5281/zenodo.25133431).

## Data layout

Each protein has a `metadata.yaml` with its identifiers, curators, study reference, simulation details, and Zenodo record. Each replicate has its own directory. When clustering metadata is available, the replicate’s `metadata.yaml` records the method, RMSD selection and cutoff, mean pairwise RMSD, and sampled frame count.

```text
data/
└── DLG4/
    ├── metadata.yaml
    └── md_rep1/
        ├── metadata.yaml
        ├── timeseries/
        ├── per_residue/
        ├── summaries/
        └── pdbs/
```

A replicate can be added with quality-control data first. Other analyses can be added as they become available.

## Validate and run the pilot

From the repository root, using Python 3.12:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r app/requirements.txt

python app/export_quality_control.py data app \
  --dry-run --rmsf-window-ns 100 --report qc-report.json

python app/export_quality_control.py data app --rmsf-window-ns 100

cd app
python -m streamlit run app.py --server.address localhost
```

Open the URL printed by Streamlit. The structure viewers use WebGL and load 3Dmol.js in the browser.

The validator reports results by protein, replicate, and module. Missing optional inputs are marked `NOT_AVAILABLE`. Warnings allow export, while errors block it. The `--rmsf-window-ns 100` option describes the RMSF windows used in the DLG4 pilot.

## Publishing the full collection

A local server holds the full curated analysis tree and runs validation and export. GitHub holds the app, exporter, and a small set of examples for testing. The exporter produces `catalog.json` and compact plot and structure files, which are deployed together for Streamlit to read. The simulation bundles stay on Zenodo, and the app links directly to the matching bundle for each replicate.

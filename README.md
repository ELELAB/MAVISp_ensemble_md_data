# MAVISp_ensemble_md_data
The database of MD simulations and their analysis used for the MAVISp framework

## DLG4 pilot

The repository contains curated analysis inputs and a Streamlit browser. The
simulation bundles are stored on [Zenodo](https://doi.org/10.5281/zenodo.25133431).

- `data/DLG4/metadata.yaml` describes the protein, simulation, and deposited replicates.
- `data/DLG4/md_rep1/` contains the full pilot analyses and clustering metadata.
- `data/DLG4/md_rep2/` and `data/DLG4/md_rep3/` contain the quality-control inputs.
- `app/` contains the local validator, catalog exporter, and Streamlit browser.

The pilot demonstrates that a replicate can publish quality-control plots
before the remaining ensemble analyses are ready. Optional analysis files can
be added incrementally using the same module layout as `md_rep1`. Generated catalogs and plot previews are built locally.

## Validate and run

From the repository root with Python 3.12:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r app/requirements.txt

python app/export_quality_control.py data app --dry-run --rmsf-window-ns 100 --report qc-report.json
python app/export_quality_control.py data app --rmsf-window-ns 100
cd app
python -m streamlit run app.py --server.address localhost
```

The validator reports checks by protein, replicate, and module. Warnings allow
export. Errors block release generation. Use `--rmsf-window-ns 100` when all
inputs in the release use 100 ns windows, as in the DLG4 pilot. The browser
links directly to the Zenodo bundles. The structure viewers use WebGL and
load 3Dmol.js in the browser.

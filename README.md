# MAVISp Ensemble MD Data

This repository provides a curated example of the molecular dynamics simulations and analyses used in **MAVISp ensemble mode**. It includes a validator, an exporter, and a Streamlit app for exploring results by protein and replicate.

## DLG4 pilot

DLG4 (PSD-95) is the example protein. **`md_rep1`** includes the full set of pilot analyses. **`md_rep2` and `md_rep3`** include the quality-control plots for main-chain RMSD, Cα radius of gyration, and minimum distance.

The Streamlit app displays a protein overview and has three sections for exploring the data:

- **Quality control** shows the trajectory time series in nanoseconds.
- **Ensemble analyses** shows clustering and representative structures, the snapshots used for stability analyses, and residue-level results such as AlphaFold pLDDT, RMSF, solvent accessibility, and protein structure network analyses.
- **Simulation files** links to the ZIP bundle for each replicate. The DLG4 bundles are hosted on [Zenodo](https://doi.org/10.5281/zenodo.25133431).

## Data layout

Each protein has a `metadata.yaml` with identifiers, curators, and study
reference. Add one item under `simulations` for each construct. Each item
declares `construct_id`, `structure_source`, `construct_ranges`,
`simulation_force_field`, `simulation_length` (ns), and the Zenodo record and
replicate bundles for that construct. The optional `ensemble_files` URL can
link to a repository at the protein or construct level.

```text
data/
└── DLG4/
    ├── metadata.yaml
    └── AFDB_312-394/
        ├── md_rep1/
        │   ├── metadata.yaml
        │   ├── timeseries/
        │   ├── per_residue/
        │   ├── summaries/
        │   └── pdbs/
        ├── md_rep2/
        └── md_rep3/
```

Construct IDs combine a MAVISp structure source and residue ranges, for
example `AFDB_312-394` or `Mod_6-204_856-1038`. The ID must match the
source and ranges declared in the metadata. Replicate names are scoped to a
construct, so different constructs can each have an `md_rep1`. The
Streamlit browser selects the protein, then the construct, then the replicate.

An existing flat protein folder (for example `DLG4/md_rep1/`) can still be
exported if it declares exactly one construct. Move those replicate folders
under the declared construct ID before adding a second construct. Each
replicate can start with QC files and gain other analyses over time.

### Example metadata for two constructs

Keep shared annotations in `DLG4/metadata.yaml` and declare the starting
structure source and residue ranges in each simulation entry. The AF3
construct below is illustrative.

```yaml
uniprot_ac: P78352
refseq_id: NP_001308004
ensembl_transcript_id: ENST00000399506
curators:
  Eirini Giannakopoulou:
    affiliation:
      - DTU, Denmark
      - DCI, Denmark
reference: in_preparation

simulations:
  - id: afdb_charmm36m
    construct_id: AFDB_312-394
    structure_source: AFDB
    construct_ranges:
      - "312-394"
    simulation_force_field: CHARMM36m
    simulation_length: 1000
    replicates:
      - id: md_rep1
      - id: md_rep2

  - id: af3_charmm36m
    construct_id: AF3_430-515
    structure_source: AF3
    construct_ranges:
      - "430-515"
    simulation_force_field: CHARMM36m
    simulation_length: 1000
    replicates:
      - id: md_rep1
```

The two `md_rep1` folders are `DLG4/AFDB_312-394/md_rep1/` and
`DLG4/AF3_430-515/md_rep1/`.

## Import quality-control files

On the data server, run the importer from the repository root:

```bash
python app/import_ensemble_qc.py /path/to/mavisp_ensemble_md_data --gene DLG4
python app/import_ensemble_qc.py /path/to/mavisp_ensemble_md_data --gene DLG4 --apply
```

The importer scans the simulation storage for MAVISp ensemble-mode entries
and previews changes by default. It writes the three QC XVGs beneath
`GENENAME/<construct>/md_repN/timeseries/`. Legacy `AF` prefixes become
`AFDB`. The importer preserves the source residue ranges, so check the
construct against the curated metadata before publishing. It skips variant
constructs and run folders without XTC files. If two eligible source runs
target the same protein, construct, and replicate, the importer reports
both paths and stops before copying. If all three existing destination XVGs
match a single eligible source run file for file, the importer reports the
matching and competing paths as a warning and keeps the existing files.

Use the read-only construct audit before importing a batch:

```bash
python app/import_ensemble_qc.py --audit-constructs
```

The audit lists proteins with multiple eligible raw constructs and checks ranges
against curated `ensemble_mode` data. For `free` and cofactor states, it reads construct ranges
from `stability/md`, `stability/md_25`, `stability/md_repN`, and
`stability/md_repN_25` folders. If these provide no usable range, the
importer infers coverage from the `residue` column in
`sas/<md run>/acc_REL.csv`. The report identifies when SASA supplies the
reference. For `complex` and
`*_complex`, it reconstructs consecutive residue ranges from the `residue`
column in `local_interactions/*/acc_REL.csv`. A match to any range set in
that module passes. A missing usable reference is reported separately from
a range mismatch.

Cofactor states accept one or more underscore-separated codes in any order and
case, with repetitions and an optional `_bound` suffix (for example `MG_ATP`,
`mg_atp`, `mG_AtP`, `atp_mg_bound`, or `zn_zn_bound`). Supported codes are
`ADP`, `ATP`, `GDP`, `GTP`, `NADH`, `NAD+`, `FADH`, `FAD+`, `ZN`, `MG`,
`CA`, `MN`, `FE2`, and `FE3`, plus the `nad` and `fad` aliases used by
MAVISp_automatization. Unlike that workflow's canonical input convention,
the importer does not require lowercase, alphabetical order, or `_bound`.
Unknown cofactors and empty components remain errors. State validation does
not rename raw directories; command-line filters and exception entries still
use their exact names. `free`, `complex`, and `*_complex` are also recognized
case-insensitively.

Run the regular import dry run to see both range and QC file errors. After
reviewing a construct finding, record the exact protein, raw state, construct,
issue and reason in a tab-separated file:

```tsv
gene	state	construct	issue	reason
DLG4	free	AFDB_311-394	range_mismatch	Verified the simulation used residues 311–394
```

```bash
python app/import_ensemble_qc.py /path/to/mavisp_ensemble_md_data --exceptions exceptions.tsv
python app/import_ensemble_qc.py /path/to/mavisp_ensemble_md_data --exceptions exceptions.tsv --apply
```

Exceptions can waive `range_mismatch` and `no_curated_range`. Each waiver is
printed with its reason. Unsupported states, missing or empty QC files,
duplicate source runs and conflicting destination files still block the affected runs.

By default, `--apply` copies nothing if any run fails a check. To apply only
the passing runs in a batch:

```bash
python app/import_ensemble_qc.py /path/to/mavisp_ensemble_md_data \
  --apply --skip-errors > import_apply.log 2>&1
```

Include the same source, saturation, filter, and exception options you used
for the dry run. Runs with errors are listed as `SKIPPED ERROR` with their
source directories, and the command exits with status 1 if any run failed
even when other runs were imported. Unresolved runs that share a destination are all skipped. A destination file with different content is left intact.

### Generate metadata for imported runs

With PyYAML installed, add `--generate-metadata` to an apply command:

```bash
python app/import_ensemble_qc.py /path/to/ensemble_data \
  --apply --skip-errors --generate-metadata
```

The importer uses each protein's curated `ensemble_mode/metadata.yaml` and
the successfully imported runs to write or extend the app's protein metadata.
Both `CHARMM36` and `CHARMM36m` are written as `CHARMM36m`. Existing citations
and download annotations are preserved. Missing Ensembl transcript IDs or
simulation lengths without a unique curated value are reported and omitted.

QC-only entries can be exported before their Zenodo records and download
bundles are available. Add the real record ID and DOI under the simulation's
`zenodo` key, and the ZIP filename under each published replicate's `bundle`
key, when the files are ready.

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

## License and attribution

- **Code** is released under [GPL-3.0](LICENSE).
- **Data** in `data/` and the [DLG4 Zenodo record](https://doi.org/10.5281/zenodo.25133431) are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The DLG4 pLDDT scores are from the [AlphaFold Protein Structure Database](https://www.alphafold.com/), developed by Google DeepMind and EMBL-EBI and released under CC BY 4.0. The app maps the scores onto the simulation starting structure. Please cite [Jumper et al.](https://doi.org/10.1038/s41586-021-03819-2) and [Varadi et al.](https://doi.org/10.1093/nar/gkab1061) when using these data.

## Hosting on DTU Health Tech

The Streamlit app uses a wide layout so the analysis plots and interactive
structures have room. DTU Health Tech can link to the app from a service
landing page titled **MAVISp Ensemble MD Data**, following the [existing MAVISp service](https://services.healthtech.dtu.dk/services/MAVISp-1.0/).
The app includes the MAVISp and affiliation logos from the MAVISp repository.
The Danish Cancer Institute is represented by the Danish Cancer Society mark
used in MAVISp.

Run Streamlit behind the service's HTTPS reverse proxy. If the public app URL
uses a path prefix, set Streamlit's `server.baseUrlPath` to the agreed prefix.
The proxy should pass WebSocket upgrades for the app. Start Streamlit from
`app/` so it uses the checked-in theme. Set `MAVISP_ENSEMBLE_CATALOG` to the
deployed catalog path if the release data is stored separately from the app.
The publisher can update the catalogue and its assets together independently
of the app code.

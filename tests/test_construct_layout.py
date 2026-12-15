# SPDX-License-Identifier: GPL-3.0-or-later
"""Regression checks for construct-scoped importing and catalog generation."""

import copy
import json
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import yaml

REPO = Path(__file__).resolve().parents[1]
APP = REPO / "app"
QC_FILES = ("rmsd.xvg", "r_gyrate.xvg", "min_pbc_dist_merged.xvg")


class ConstructLayoutTests(unittest.TestCase):
    def run_script(self, script, *args):
        return subprocess.run(
            [sys.executable, str(APP / script), *map(str, args)],
            capture_output=True, text=True,
        )

    def test_import_scopes_replicate_by_construct(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            saturation = root / "saturation"
            curated = root / "curated"
            source = root / "raw"
            for construct in ("AFDB_312-394", "AFDB_400-500"):
                (saturation / "DLG4/ensemble_mode/stability/md_rep1" / construct).mkdir(parents=True)
            for index, construct in enumerate(("AF_312-394", "AF_400-500")):
                run = source / f"study/dlg4/free/{construct}/replicate1/CHARMM36/md"
                analysis = run / "Mol_An"
                analysis.mkdir(parents=True)
                (run / "production.xtc").touch()
                for name in QC_FILES:
                    (analysis / name).write_text(f"0 {index + 1}\n")
            args = (curated, "--source", source, "--saturation", saturation, "--apply")
            result = self.run_script("import_ensemble_qc.py", *args)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            for index, construct in enumerate(("AFDB_312-394", "AFDB_400-500")):
                path = curated / f"DLG4/{construct}/md_rep1/timeseries/rmsd_mainchain/rmsd.xvg"
                self.assertEqual(path.read_text(), f"0 {index + 1}\n")
            duplicate = source / "other/dlg4/free/AFDB_312-394/replicate1/CHARMM36/md"
            duplicate.mkdir(parents=True)
            (duplicate / "production.xtc").touch()
            result = self.run_script("import_ensemble_qc.py", *args)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("existing XVGs match an eligible source", result.stdout)

    def test_import_reads_single_replicate_stability_ranges(self):
        for curated_run in ("md", "md_25"):
            with self.subTest(curated_run=curated_run), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                saturation = root / "saturation"
                source = root / "raw"
                destination = root / "destination"
                stability = saturation / "WDR89/ensemble_mode/stability"
                (stability / curated_run / "AFDB_4-351").mkdir(parents=True)
                analysis = source / "elegant/wdr89/free/AF_4-351/replicate1/CHARMM36/md/Mol_An"
                analysis.mkdir(parents=True)
                (analysis.parent / "production.xtc").touch()
                for name in QC_FILES:
                    (analysis / name).write_text("0 1\n")
                result = self.run_script(
                    "import_ensemble_qc.py", destination, "--source", source,
                    "--saturation", saturation, "--apply",
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                output = destination / "WDR89/AFDB_4-351/md_rep1/timeseries/rmsd_mainchain/rmsd.xvg"
                self.assertEqual(output.read_text(), "0 1\n")

    def test_free_range_falls_back_to_md_sasa(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ensemble = root / "saturation/TCL1B/ensemble_mode"
            for run, residues in (("md_rep1", [10, 11, 14, 15]), ("bioemu_run1", [1, 2])):
                folder = ensemble / "sas" / run
                folder.mkdir(parents=True)
                (folder / "acc_REL.csv").write_text(
                    "residue,acc_average,acc_std\n"
                    + "".join(f"{residue},1,1\n" for residue in residues)
                )
            source = root / "raw"
            for state, construct in (
                ("free", "AF_10-11_14-15"), ("free", "AF_1-2"), ("complex", "AF_10-11_14-15"),
            ):
                md = source / f"study/tcl1b/{state}/{construct}/replicate1/CHARMM36/md"
                md.mkdir(parents=True)
                (md / "production.xtc").touch()
            args = ("--audit-constructs", "--source", source, "--saturation", root / "saturation")
            result = self.run_script("import_ensemble_qc.py", *args)
            self.assertEqual(result.returncode, 1)
            self.assertIn("/sas for free-state residue ranges", result.stdout)
            self.assertIn("ERROR range_mismatch TCL1B free AFDB_1-2", result.stdout)
            self.assertIn("ERROR no_curated_range TCL1B complex AFDB_10-11_14-15", result.stdout)
            self.assertNotIn("ERROR range_mismatch TCL1B free AFDB_10-11_14-15", result.stdout)

            (ensemble / "stability/md/AFDB_1-2").mkdir(parents=True)
            result = self.run_script("import_ensemble_qc.py", *args, "--state", "free")
            self.assertEqual(result.returncode, 1)
            self.assertNotIn("/sas for free-state residue ranges", result.stdout)
            self.assertIn("ERROR range_mismatch TCL1B free AFDB_10-11_14-15", result.stdout)

    def test_state_specific_ranges_and_waived_mismatches(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            saturation = root / "saturation"
            ensemble = saturation / "DLG4/ensemble_mode"
            (ensemble / "stability/md_rep1/AFDB_312-394").mkdir(parents=True)
            interaction = ensemble / "local_interactions/md_model1"
            interaction.mkdir(parents=True)
            (interaction / "acc_REL.csv").write_text(
                "residue,acc_average,acc_std\n11,1,1\n10,1,1\n14,1,1\n15,1,1\n"
            )
            source = root / "raw"
            destination = root / "destination"
            for state, construct, replicate in (
                ("free", "AF_311-394", 1),
                ("free", "AF_312-394", 1),
                ("complex", "AF3_10-11_14-15", 1),
                ("partner_complex", "AF3_10-11_14-15", 2),
                ("other_complex", "AF_311-394", 2),
            ):
                md = source / f"study/dlg4/{state}/{construct}/replicate{replicate}/CHARMM36/md"
                analysis = md / "Mol_An"
                analysis.mkdir(parents=True)
                (md / "production.xtc").touch()
                for name in QC_FILES:
                    if state != "free" or construct != "AF_311-394" or name != "rmsd.xvg":
                        (analysis / name).write_text("0 1\n")
            args = (destination, "--source", source, "--saturation", saturation)
            result = self.run_script("import_ensemble_qc.py", *args)
            self.assertEqual(result.returncode, 1)
            self.assertIn("ERROR range_mismatch DLG4 free AFDB_311-394", result.stdout)
            self.assertIn("ERROR range_mismatch DLG4 other_complex AFDB_311-394", result.stdout)
            self.assertIn("missing or empty required XVG", result.stdout)
            self.assertNotIn("ERROR range_mismatch DLG4 complex", result.stdout)
            self.assertNotIn("ERROR range_mismatch DLG4 partner_complex", result.stdout)
            self.assertFalse(destination.exists())

            exceptions = root / "exceptions.tsv"
            exceptions.write_text(
                "gene\tstate\tconstruct\tissue\treason\n"
                "DLG4\tfree\tAFDB_311-394\trange_mismatch\tVerified source range\n"
            )
            args = (*args, "--exceptions", exceptions)
            result = self.run_script("import_ensemble_qc.py", *args, "--apply")
            self.assertEqual(result.returncode, 1)
            self.assertIn("WAIVED range_mismatch DLG4 free AFDB_311-394", result.stdout)
            self.assertIn("ERROR range_mismatch DLG4 other_complex AFDB_311-394", result.stdout)
            self.assertIn("missing or empty required XVG", result.stdout)
            self.assertFalse(destination.exists())

            missing = source / "study/dlg4/free/AF_311-394/replicate1/CHARMM36/md/Mol_An/rmsd.xvg"
            missing.write_text("0 1\n")
            result = self.run_script("import_ensemble_qc.py", *args, "--state", "free", "--apply")
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            imported = destination / "DLG4/AFDB_311-394/md_rep1/timeseries/rmsd_mainchain/rmsd.xvg"
            self.assertEqual(imported.read_text(), "0 1\n")

    def test_duplicate_sources_require_a_complete_match_to_one_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            saturation = root / "saturation"
            source = root / "raw"
            destination = root / "destination"
            ensemble = saturation / "PPIF/ensemble_mode"
            (ensemble / "stability/md/AFDB_44-207").mkdir(parents=True)
            for project, value in (("cosmic_tsg", "0 1\n"), ("other", "0 2\n")):
                analysis = source / f"{project}/ppif/free/AF_44-207/replicate1/CHARMM36/md/Mol_An"
                analysis.mkdir(parents=True)
                (analysis.parent / "production.xtc").touch()
                for name in QC_FILES:
                    raw_name = "rmsd_Protein.xvg" if project == "cosmic_tsg" and name == "rmsd.xvg" else name
                    (analysis / raw_name).write_text(value)

            args = (destination, "--source", source, "--saturation", saturation)
            first = self.run_script("import_ensemble_qc.py", *args, "--project", "cosmic_tsg", "--apply")
            self.assertEqual(first.returncode, 0, first.stdout + first.stderr)
            target = destination / "PPIF/AFDB_44-207/md_rep1/timeseries"
            files = {path: path.read_bytes() for path in target.rglob("*.xvg")}
            resolved = self.run_script("import_ensemble_qc.py", *args, "--apply")
            self.assertEqual(resolved.returncode, 0, resolved.stdout + resolved.stderr)
            self.assertIn("existing XVGs match an eligible source", resolved.stdout)
            self.assertIn("cosmic_tsg", resolved.stdout)
            self.assertIn("(competing source)", resolved.stdout)
            self.assertIn("Copied 0 files", resolved.stdout)
            self.assertEqual({path: path.read_bytes() for path in files}, files)

            rmsd = target / "rmsd_mainchain/rmsd.xvg"
            rmsd.unlink()
            incomplete = self.run_script("import_ensemble_qc.py", *args, "--apply", "--skip-errors")
            self.assertEqual(incomplete.returncode, 1)
            self.assertIn("ERROR", incomplete.stdout)
            self.assertIn("multiple source runs", incomplete.stdout)
            self.assertFalse(rmsd.exists())

            rmsd.write_text("0 2\n")
            mixed = self.run_script("import_ensemble_qc.py", *args, "--apply", "--skip-errors")
            self.assertEqual(mixed.returncode, 1)
            self.assertIn("multiple source runs", mixed.stdout)
            self.assertNotIn("existing XVGs match an eligible source", mixed.stdout)
            self.assertEqual(rmsd.read_text(), "0 2\n")

    def test_partial_apply_imports_only_complete_passing_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            saturation = root / "saturation"
            source = root / "raw"
            destination = root / "destination"
            (saturation / "DLG4/ensemble_mode/stability/md/AFDB_312-394").mkdir(parents=True)
            selected = (
                ("AF_312-394", 1, "study"),
                ("AF_312-394", 2, "study"),
                ("AF_311-394", 3, "study"),
                ("AF_312-394", 4, "study"),
                ("AF_312-394", 4, "duplicate"),
                ("AF_312-394", 5, "study"),
                ("AF_311-394", 6, "study"),
            )
            for construct, replicate, project in selected:
                analysis = source / f"{project}/dlg4/free/{construct}/replicate{replicate}/CHARMM36/md/Mol_An"
                analysis.mkdir(parents=True)
                (analysis.parent / "production.xtc").touch()
                for name in QC_FILES:
                    if (replicate, name) != (2, "rmsd.xvg"):
                        (analysis / name).write_text("0 1\n")

            conflict = destination / "DLG4/AFDB_312-394/md_rep5/timeseries/rmsd_mainchain/rmsd.xvg"
            conflict.parent.mkdir(parents=True)
            conflict.write_text("0 99\n")
            args = (destination, "--source", source, "--saturation", saturation)
            default = self.run_script("import_ensemble_qc.py", *args, "--apply")
            self.assertEqual(default.returncode, 1)
            self.assertEqual(set(destination.rglob("*.xvg")), {conflict})

            result = self.run_script("import_ensemble_qc.py", *args, "--apply", "--skip-errors")
            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stdout.count("SKIPPED ERROR:"), 6)
            self.assertIn("missing or empty required XVG", result.stdout)
            self.assertIn("ERROR range_mismatch", result.stdout)
            self.assertIn("multiple source runs", result.stdout)
            self.assertIn("destination already exists with different content", result.stdout)
            imported = set((destination / "DLG4/AFDB_312-394/md_rep1").rglob("*.xvg"))
            self.assertEqual({path.name for path in imported}, set(QC_FILES))
            self.assertEqual(set(destination.rglob("*.xvg")), imported | {conflict})
            self.assertEqual(conflict.read_text(), "0 99\n")

            exceptions = root / "exceptions.tsv"
            exceptions.write_text(
                "gene\tstate\tconstruct\tissue\treason\n"
                "DLG4\tfree\tAFDB_311-394\trange_mismatch\tVerified source range\n"
            )
            rerun = self.run_script(
                "import_ensemble_qc.py", *args, "--apply", "--skip-errors", "--exceptions", exceptions,
            )
            self.assertEqual(rerun.returncode, 1)
            self.assertIn("WAIVED range_mismatch", rerun.stdout)
            self.assertEqual(rerun.stdout.count("SKIPPED ERROR:"), 4)
            self.assertEqual(len(list(destination.rglob("*.xvg"))), 10)

    def test_generates_and_exports_qc_only_metadata(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            saturation = root / "saturation"
            source = root / "raw"
            destination = root / "curated"
            ensemble = saturation / "WDR89/ensemble_mode"
            (ensemble / "stability/md_25/AFDB_4-351").mkdir(parents=True)
            (ensemble / "metadata.yaml").write_text(yaml.safe_dump({
                "uniprot_ac": "Q96FK6", "refseq_id": "NP_542397",
                "curators": {"Example curator": {"affiliation": ["DTU"]}},
                "simulation_force_field": ["CHARMM36m"], "simulation_length": [1000],
            }))
            fixture = REPO / "data/DLG4/AFDB_312-394/md_rep1/timeseries"
            for replicate, force_field in enumerate(("CHARMM36", "CHARMM36m"), 1):
                md = source / f"study/wdr89/free/AF_4-351/replicate{replicate}/{force_field}/md"
                analysis = md / "Mol_An"
                analysis.mkdir(parents=True)
                (md / "production.xtc").touch()
                for name in QC_FILES:
                    shutil.copyfile(next(fixture.glob(f"*/{name}")), analysis / name)
            incomplete = source / "study/wdr89/free/AF_4-351/replicate3/CHARMM36/md"
            incomplete.mkdir(parents=True)
            (incomplete / "production.xtc").touch()

            args = (destination, "--source", source, "--saturation", saturation,
                    "--apply", "--skip-errors", "--generate-metadata")
            imported = self.run_script("import_ensemble_qc.py", *args)
            self.assertEqual(imported.returncode, 1)
            self.assertIn("SKIPPED ERROR:", imported.stdout)
            target = destination / "WDR89/metadata.yaml"
            metadata = yaml.safe_load(target.read_text())
            simulation, = metadata["simulations"]
            self.assertEqual(simulation["simulation_force_field"], "CHARMM36m")
            self.assertEqual(simulation["simulation_length"], 1000)
            self.assertEqual(simulation["construct_id"], "AFDB_4-351")
            self.assertEqual(simulation["replicates"], [{"id": "md_rep1"}, {"id": "md_rep2"}])
            self.assertNotIn("ensembl_transcript_id", metadata)

            metadata["reference"] = "Curated citation"
            target.write_text(yaml.safe_dump(metadata))
            rerun = self.run_script("import_ensemble_qc.py", *args)
            self.assertEqual(rerun.returncode, 1)
            self.assertEqual(yaml.safe_load(target.read_text()), metadata)
            release = root / "release"
            result = self.run_script("export_quality_control.py", destination, release)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            entry, = json.loads((release / "catalog.json").read_text())["entries"]
            self.assertEqual(entry["id"], "WDR89")
            self.assertIsNone(entry["ensembl_transcript_id"])
            construct, = entry["constructs"]
            self.assertEqual(construct["simulation_force_field"], "CHARMM36m")
            self.assertIsNone(construct["dataset_doi"])
            for replicate in construct["replicates"]:
                self.assertEqual(replicate["files"], {})
                self.assertEqual(len(replicate["quality_control"]), 3)

    def test_export_scopes_assets_and_bundles_by_construct(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            curated = root / "input"
            protein = curated / "DLG4"
            protein.mkdir(parents=True)
            metadata = yaml.safe_load((REPO / "data/DLG4/metadata.yaml").read_text())
            first = metadata["simulations"][0]
            second = copy.deepcopy(first)
            second.update(construct_id="AFDB_400-500", construct_ranges=["400-500"])
            metadata["simulations"] = [first, second]
            for index, simulation in enumerate(metadata["simulations"], 1):
                simulation["replicates"] = [{"id": "md_rep1", "bundle": f"construct{index}.zip"}]
                analysis = protein / simulation["construct_id"] / "md_rep1/timeseries/rmsd_mainchain"
                analysis.mkdir(parents=True)
                (analysis / "rmsd.xvg").write_text(
                    f'@ xaxis label "Time (ps)"\n@ yaxis label "RMSD (nm)"\n0 {index}\n'
                )
            (protein / "metadata.yaml").write_text(yaml.safe_dump(metadata))
            release = root / "release"
            report = root / "report.json"
            result = self.run_script("export_quality_control.py", curated, release, "--report", report)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            entry, = json.loads((release / "catalog.json").read_text())["entries"]
            self.assertEqual(len(entry["constructs"]), 2)
            for index, construct in enumerate(entry["constructs"], 1):
                replicate, = construct["replicates"]
                self.assertEqual(replicate["files"]["bundle"]["name"], f"construct{index}.zip")
                plot, = replicate["quality_control"]
                self.assertIn(f"/{construct['id']}/md_rep1/", plot["series_file"])
                self.assertTrue((release / plot["series_file"]).is_file())
            checks = json.loads(report.read_text())["checks"]
            self.assertEqual({row["construct"] for row in checks if row["module"] == "rmsd_mainchain"},
                             {"AFDB_312-394", "AFDB_400-500"})


if __name__ == "__main__":
    unittest.main()

# SPDX-License-Identifier: GPL-3.0-or-later
"""Regression checks for construct-scoped importing and catalog generation."""

import copy
import json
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
            (saturation / "DLG4" / "ensemble_mode").mkdir(parents=True)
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
            self.assertEqual(result.returncode, 1)
            self.assertIn("multiple source runs", result.stdout)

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

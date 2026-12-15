# SPDX-License-Identifier: GPL-3.0-or-later
"""Regression checks for cofactor-state imports."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

APP = Path(__file__).resolve().parents[1] / "app"
sys.path.insert(0, str(APP))
from import_ensemble_qc import is_cofactor_state


class CofactorStateTests(unittest.TestCase):
    def test_cofactor_vocabulary_and_combinations(self):
        codes = ('ADP', 'ATP', 'GDP', 'GTP', 'NADH', 'NAD+', 'FADH',
                 'FAD+', 'ZN', 'MG', 'CA', 'MN', 'FE2', 'FE3', 'nad', 'fad')
        for first in codes:
            for second in codes:
                for state in (f'{first}_{second}', f'{second}_{first}'.lower() + '_bound'):
                    with self.subTest(state=state):
                        self.assertTrue(is_cofactor_state(state))
        self.assertTrue(is_cofactor_state('mG_AtP_Zn_BOUND'))

    def test_rejects_unknown_or_malformed_states(self):
        for state in ('', 'bound', '_bound', 'mg__atp', 'mg_unknown',
                      'mg_atp_', 'free_atp', 'mg_bound_bound'):
            with self.subTest(state=state):
                self.assertFalse(is_cofactor_state(state))

    def test_pms2_import_and_range_checks(self):
        for state, curated_range, expected in (
            ('MG_ATP', '1-368', 0), ('mg_atp', '1-368', 0),
            ('mG_AtP', '1-368', 0), ('atp_mg_bound', '1-368', 0),
            ('MG_ATP', '1-367', 1), ('MG_UNKNOWN', '1-368', 1),
        ):
            with self.subTest(state=state, curated_range=curated_range), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                (root / f'saturation/PMS2/ensemble_mode/stability/md/AFDB_{curated_range}').mkdir(parents=True)
                run = root / f'raw/study/pms2/{state}/AFDB_1-368/replicate1/CHARMM36/md'
                analysis = run / 'Mol_An'
                analysis.mkdir(parents=True)
                (run / 'production.xtc').touch()
                for name in ('rmsd.xvg', 'r_gyrate.xvg', 'min_pbc_dist_merged.xvg'):
                    (analysis / name).write_text('0 1\n')
                result = subprocess.run(
                    [sys.executable, str(APP / 'import_ensemble_qc.py'), str(root / 'out'),
                     '--source', str(root / 'raw'), '--saturation', str(root / 'saturation'), '--apply'],
                    capture_output=True, text=True,
                )
                self.assertEqual(result.returncode, expected, result.stdout + result.stderr)
                output = root / 'out/PMS2/AFDB_1-368/md_rep1/timeseries/rmsd_mainchain/rmsd.xvg'
                self.assertEqual(output.exists(), expected == 0)
                if expected == 0:
                    self.assertEqual(output.read_text(), '0 1\n')
                else:
                    issue = 'unsupported_state' if state == 'MG_UNKNOWN' else 'range_mismatch'
                    self.assertIn(issue, result.stdout)


if __name__ == '__main__':
    unittest.main()

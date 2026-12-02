"""Regression checks for screening chemistry, ordering, and crash recovery."""
import csv
from contextlib import closing
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest

import screen


class ScreeningTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        screen.init_worker()

    def test_ro5_boundaries(self):
        self.assertEqual(screen.ro5_violations(500, 5, 5, 10), 0)
        self.assertEqual(screen.ro5_violations(500.0001, 5, 5, 10), 1)
        self.assertEqual(screen.ro5_violations(500.0001, 5.0001, 5, 10), 2)
        self.assertEqual(screen.ro5_violations(501, 6, 6, 11), 4)

    def test_descriptors_and_scaffolds_on_rejected_molecules(self):
        rows = screen.calculate_chunk([
            (1, 'ethanol', 'CCO'), (2, 'bad', 'not_a_smiles'),
            (3, 'toluene', 'Cc1ccccc1'), (4, 'phenol', 'Oc1ccccc1'),
            (5, 'large', 'C' * 50), (6, 'pains', 'Oc1ccccc1O'),
            (7, 'empty', ''), (8, 'hydrogen', '[H][H]')])
        self.assertAlmostEqual(rows[0]['MW'], 46.069, places=3)
        self.assertAlmostEqual(rows[0]['TPSA'], 20.23, places=2)
        self.assertEqual(rows[0]['heavy_atoms'], 3)
        self.assertEqual(rows[0]['scaffold'], '(acyclic)')
        self.assertEqual(rows[1]['status'], 'invalid')
        self.assertEqual(rows[2]['scaffold'], rows[3]['scaffold'])
        self.assertEqual(rows[2]['status'], 'passed')
        self.assertEqual(rows[3]['status'], 'passed')
        self.assertEqual(rows[4]['status'], 'Ro5')
        self.assertEqual(rows[4]['violations'], 2)
        self.assertEqual(rows[4]['scaffold'], '(acyclic)')
        self.assertEqual(rows[5]['PAINS'], 1)
        self.assertEqual(rows[5]['status'], 'passed')
        self.assertTrue(rows[5]['PAINS_matches'])
        self.assertEqual(rows[6]['exclusion_reason'], 'no_heavy_atoms')
        self.assertEqual(rows[7]['exclusion_reason'], 'no_heavy_atoms')

    def test_resume_parallel_order_and_safety(self):
        with tempfile.TemporaryDirectory(prefix='screen_test_') as tmp:
            root = Path(tmp)
            source = root / 'input.tsv'
            smiles = ['CCO', 'Cc1ccccc1', 'not_a_smiles', 'OCC',
                      'Oc1ccccc1', 'C' * 50, 'Oc1ccccc1O', '', 'c1ccccc1C']
            source.write_text('chembl_id\tsmiles\n' + ''.join(
                f'ID{i}\t{s}\n' for i, s in enumerate(smiles)), encoding='utf-8')
            clean, resumed = root / 'clean', root / 'resumed'

            def execute(out, workers=2, ok=True):
                result = subprocess.run([sys.executable, str(screen.ROOT / 'screen.py'),
                    str(source), '--out', str(out), '--workers', str(workers), '--chunk-size', '2'],
                    capture_output=True, text=True, timeout=60)
                if ok:
                    self.assertEqual(result.returncode, 0, result.stderr)
                else:
                    self.assertNotEqual(result.returncode, 0)
                return result

            execute(clean)
            with (clean / 'audit_full.csv').open(encoding='utf-8-sig', newline='') as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows), len(smiles))
            self.assertEqual(rows[3]['status'], 'duplicate')
            self.assertEqual(rows[3]['duplicate_of'], 'ID0')
            self.assertEqual(rows[8]['duplicate_of'], 'ID1')
            self.assertTrue(rows[3]['TPSA'])
            self.assertEqual(rows[4]['status'], 'passed')  # Same scaffold retained.
            counts = json.loads((clean / 'progress.json').read_text())['counts']
            self.assertEqual(sum(counts.get(k, 0) for k in
                ['passed', 'invalid', 'duplicate', 'Ro5', 'calculation_error']), len(smiles))

            # Build a checkpoint after two rows, then simulate a process dying
            # with uncommitted CSV bytes and uncommitted deduplication inserts.
            resumed.mkdir()
            audit_path = resumed / 'audit_full.csv'
            audit_path.write_bytes(b'\xef\xbb\xbf' + screen.csv_bytes([], screen.FIELDS, True))
            state = dict(processed=0, audit_bytes=audit_path.stat().st_size,
                         counts={}, elapsed_seconds=0.0, complete=False)
            config = json.loads((clean / 'manifest.json').read_text())
            with closing(sqlite3.connect(resumed / 'checkpoint.sqlite3')) as db:
                db.execute('CREATE TABLE metadata (key TEXT PRIMARY KEY, value TEXT)')
                db.execute('CREATE TABLE seen (smiles TEXT PRIMARY KEY, id TEXT) WITHOUT ROWID')
                db.execute("INSERT INTO metadata VALUES ('config', ?)", (json.dumps(config),))
                db.commit()
                with audit_path.open('ab') as audit:
                    screen.commit_chunk(db, audit, state, screen.calculate_chunk(
                        [(1, 'ID0', smiles[0]), (2, 'ID1', smiles[1])]), 0.01)
                    audit.write(b'crash,partial,garbage\n')
                db.execute('INSERT INTO seen VALUES (?,?)', ('Oc1ccccc1', 'UNCOMMITTED'))
                db.rollback()
            (resumed / 'counts_full.csv').write_text('stale counts')
            execute(resumed, workers=1)
            self.assertEqual(audit_path.read_bytes(), (clean / 'audit_full.csv').read_bytes())
            self.assertEqual((resumed / 'counts_full.csv').read_bytes(),
                             (clean / 'counts_full.csv').read_bytes())
            self.assertTrue(json.loads((resumed / 'progress.json').read_text())['complete'])
            before = audit_path.read_bytes()
            execute(resumed)  # Completed runs are idempotent.
            self.assertEqual(before, audit_path.read_bytes())
            with screen.output_lock(resumed):
                self.assertIn('Another screening process', execute(resumed, ok=False).stderr)
            source.write_text(source.read_text() + 'extra\tCCN\n')
            self.assertIn('changed', execute(resumed, ok=False).stderr)
            self.assertEqual(before, audit_path.read_bytes())


if __name__ == '__main__':
    unittest.main(verbosity=2)

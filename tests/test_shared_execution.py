"""Tests for M3: one shared execution path and spawned-worker propagation receipts."""
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from fastfish.commands.example import prepare as prepare_example
from fastfish.processing.jobs import STAGE_WORKER
from fastfish.processing.pipeline import run_stage
from fastfish.processing.settings import defaults
from fastfish.processing.stages import run_stage_engine


class SharedExecutionTests(unittest.TestCase):
    def test_stage_worker_uses_organized_module_path(self):
        self.assertEqual(STAGE_WORKER, 'fastfish.processing.stages')

    def test_run_stage_engine_records_worker_propagation_receipts(self):
        with tempfile.TemporaryDirectory() as tmp:
            session_dir = Path(tmp) / 'example'
            session_path = prepare_example(session_dir)
            session = json.loads(Path(session_path).read_text(encoding='utf-8'))
            cfg = json.loads(Path(session['config']).read_text(encoding='utf-8'))
            params = defaults(cfg)
            root = Path(session['root'])

            summary = run_stage_engine(session['config'], session['selection'], root, 'reference', params)
            self.assertEqual(summary['stage'], 'reference')
            self.assertIn('worker_backends', summary)
            self.assertTrue(len(summary['worker_backends']) >= 1)
            self.assertIn('worker_pids', summary)
            self.assertTrue(len(summary['worker_pids']) >= 1)

            # Verify done.json inside the stage directory also carries the worker receipt
            done_files = list((root / 'stages' / 'reference').rglob('done.json'))
            self.assertEqual(len(done_files), 1)
            done = json.loads(done_files[0].read_text(encoding='utf-8'))
            self.assertIn('worker', done)
            self.assertEqual(done['worker']['gain_method'], 'sci_tsys_gain_transfer')
            self.assertEqual(done['worker']['gpu'], False)
            self.assertEqual(done['worker']['compute']['backend'], 'numpy/scipy')

    def test_legacy_pipeline_run_stage_delegates_to_shared_engine(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            session_path = prepare_example(tmp_dir / 'example')
            session = json.loads(Path(session_path).read_text(encoding='utf-8'))
            cfg_path = session['config']
            sel_path = session['selection']

            # Missing selection.json fails with a clear message
            with self.assertRaisesRegex(ValueError, 'selection.json'):
                run_stage(cfg_path, 'reduce', selection=str(tmp_dir / 'missing.json'), engine='shared')

            calls = []
            def fake_engine(config, selection, root, stage, params, validate=False):
                calls.append((stage, validate))
                return {'stage': stage, 'ok': True}

            with patch('fastfish.processing.stages.run_stage_engine', side_effect=fake_engine):
                res = run_stage(cfg_path, 'reduce', selection=sel_path, engine='shared')
            self.assertEqual([c[0] for c in calls], ['reference', 'calibration', 'baseline', 'resample'])
            self.assertEqual(set(res.keys()), {'reference', 'calibration', 'baseline', 'resample'})


if __name__ == '__main__':
    unittest.main()

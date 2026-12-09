"""Reports must compose saved diagnostics without invoking preview fits."""
import importlib.util
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from fastfish.reporting.diagnostics import export_report, representative_indices, merge_pdfs

QA_AVAILABLE=all(importlib.util.find_spec(name) for name in ('scienceplots','pypdf'))


@unittest.skipUnless(QA_AVAILABLE, 'Install the qa extra for PDF report tests')
class DiagnosticReports(unittest.TestCase):
    def test_missing_products_are_reported_and_no_fits_are_run(self):
        from fastfish.commands.example import prepare
        from pypdf import PdfReader
        with tempfile.TemporaryDirectory() as directory:
            session=prepare(Path(directory)/'example')
            output=Path(directory)/'qa'
            from matplotlib.backends.backend_pdf import PdfPages
            original_close=PdfPages.close
            closed=set()
            def strict_close(pdf):
                if pdf in closed: raise AssertionError('Legacy Matplotlib cannot close a PDF twice')
                closed.add(pdf)
                return original_close(pdf)
            with patch.object(PdfPages,'close',strict_close), patch('fastfish.processing.preview.PreviewDataset.calibrated',side_effect=AssertionError('No refitting in reports')), patch('fastfish.baseline.components.fit_components',side_effect=AssertionError('No baseline fits')):
                report=export_report(session,output,samples=1)
            self.assertFalse(report['fitting_performed'])
            self.assertGreater(len(report['errors']),0)
            self.assertEqual(len(report['sections']),8)
            pages=sum(len(PdfReader(output/item['file']).pages) for item in report['sections'])
            self.assertEqual(pages,len(PdfReader(output/'diagnostic_report.pdf').pages))
            composed=merge_pdfs([output/item['file'] for item in report['sections']],output/'recombined.pdf')
            self.assertEqual(composed['pages'],pages)
            self.assertEqual(len(composed['sources']),8)
            self.assertIn('unavailable', ''.join(page.extract_text() for page in PdfReader(output/'diagnostic_report.pdf').pages).lower())
            with self.assertRaisesRegex(ValueError,'empty'):
                export_report(session,output,samples=1)

    def test_sampling_is_deterministic_and_bounded(self):
        from types import SimpleNamespace
        import numpy as np
        files=[];offsets=[0]
        for scan in ('S01','S02','S03','S04'):
            for beam in ('M01','M02','M18'):
                files.append(dict(scan=scan,beam=beam,coords={'ids':np.arange(100)}))
                offsets.append(offsets[-1]+100)
        def address(index):
            file_id=int(np.searchsorted(offsets,index,side='right')-1)
            return file_id,0,0
        ds=SimpleNamespace(files=files,offsets=np.asarray(offsets),address=address)
        chosen=representative_indices(ds,4)
        self.assertEqual(chosen,representative_indices(ds,4))
        self.assertEqual(len(chosen),4)
        self.assertEqual([files[address(i)[0]]['beam'] for i in chosen],['M02','M18','M02','M18'])

    def test_historical_source_receipt_requires_matching_inputs_and_unambiguous_stage(self):
        import json
        from fastfish.commands.example import prepare
        from fastfish.processing.session import read_session
        from fastfish.processing.preview import PreviewDataset
        from fastfish.processing.stages import stage_path, fingerprint
        from fastfish.reporting.diagnostics import resolve_stage_root
        with tempfile.TemporaryDirectory() as directory:
            state=read_session(prepare(Path(directory)/'example'))
            ds=PreviewDataset(state['config'],state['selection'])
            params=state['params'];root=Path(state['root'])
            folders=[]
            for source in ('a'*64,'b'*64):
                folder=stage_path(root,'calibration',ds,params,source_sha256=source)
                folder.mkdir(parents=True)
                (folder/'recipe.json').write_text(json.dumps({'source_sha256':source}))
                (folder/'summary.json').write_text(json.dumps({'fingerprint':fingerprint('calibration',ds,params,source_sha256=source)}))
                folders.append(folder)
                if len(folders)==1:
                    self.assertEqual(resolve_stage_root(root,'calibration',ds,params),folder)
            with self.assertRaisesRegex(ValueError,'Multiple compatible'):
                resolve_stage_root(root,'calibration',ds,params)
            ds.input_signature='changed-input'
            self.assertNotIn(resolve_stage_root(root,'calibration',ds,params),folders)

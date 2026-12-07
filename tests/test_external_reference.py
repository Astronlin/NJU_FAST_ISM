"""An observation's imported Tsys must reach the ordinary reference reader."""
import tempfile
import unittest
from pathlib import Path

import numpy as np

from fastfish.calibration.extracted import calibration_info, read_reference
from fastfish.calibration.reference import write_tsys_reference
from fastfish.io.project_input import associations


class ExternalReference(unittest.TestCase):
    def test_project_reference_takes_precedence_and_is_pinned(self):
        with tempfile.TemporaryDirectory() as folder:
            project = Path(folder)
            (project/'feed_info').mkdir()
            (project/'feed_info/scan.xlsx').touch()
            path = project/'temperatures/scan/M01/Tsys.fits'
            path.parent.mkdir(parents=True)
            mjd = 60000.0 + np.arange(4)/86400
            frequency = np.arange(1418., 1424., 0.25)
            temperature = 20 + np.arange(4*2*len(frequency)).reshape(4, 2, -1)/20
            write_tsys_reference(path, mjd, frequency, temperature)

            items, _ = associations(project, [{'path': 'scan-M01_N_0001.fits'}], 'temperatures')
            cfg = dict(extracted_cal_root='unused', tcal_path='unused', n_t_apply=1, n_t_cal=10)
            pack = read_reference(items[0], mjd[0], mjd[-1], frequency/1000, cfg)
            np.testing.assert_array_equal(pack['mjd'], mjd)
            np.testing.assert_allclose(pack['frequency_ghz'], frequency/1000, rtol=0, atol=5e-16)
            np.testing.assert_array_equal(pack['smoothed'], temperature.astype(np.float32))
            self.assertEqual(pack['info']['reference_path'], str(path.resolve()))
            self.assertEqual(pack['info']['reference_source'], 'precomputed_tsys')
            self.assertEqual(pack['info']['gain_method'], 'sci_tsys_gain_transfer')
            self.assertEqual(calibration_info(cfg, items), {
                'reference_sources': ['precomputed_tsys'],
                'gain_method': 'sci_tsys_gain_transfer',
            })
            self.assertFalse(pack['info']['onoff_control_applied'])
            with self.assertRaisesRegex(ValueError, 'extend beyond'):
                read_reference(items[0], mjd[0]-1/86400, mjd[-1], frequency/1000, cfg)

            with path.open('ab') as file:
                file.write(b'changed')
            with self.assertRaisesRegex(ValueError, 'reference changed'):
                read_reference(items[0], mjd[0], mjd[-1], frequency/1000, cfg)

    def test_explicit_root_requires_a_reference_for_each_feed(self):
        with tempfile.TemporaryDirectory() as folder:
            project = Path(folder)
            (project/'feed_info').mkdir()
            (project/'feed_info/scan.xlsx').touch()
            records = [{'path': 'scan-M02_N_0001.fits'}]
            with self.assertRaisesRegex(FileNotFoundError, 'scan/M02'):
                associations(project, records, 'temperatures')
            active, _ = associations(project, records)
            self.assertNotIn('reference_file_stat', active[0])
            self.assertTrue(active[0]['reference'].endswith('Tsys_reference_not_precomputed.fits'))

    def test_reference_choice_uses_cal_inputs_regardless_of_scan_name(self):
        cfg = dict(extracted_cal_root='org_cal', tcal_path='diode.fits')
        items = [dict(scan='Sun15_56_ra_OTF', beam='M01'),
                 dict(scan='Sun17_A_01', beam='M01')]
        for item in items:
            self.assertEqual(calibration_info(cfg, [item]), {
                'reference_sources': ['extracted_psrfits_cal'],
                'gain_method': 'sci_tsys_gain_transfer',
            })

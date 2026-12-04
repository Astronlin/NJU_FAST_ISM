"""Regression tests for project telemetry, feed rotations, and coordinate reuse."""
import json
from pathlib import Path
import tempfile
import unittest

import astropy.units as u
from astropy.time import Time
import numpy as np
from openpyxl import Workbook
from scipy.spatial.transform import Rotation

from fastfish.io.fits_stream import spectral_metadata
from fastfish.io.project_input import pointing, register
from fastfish.pointing.coordinates import (
    CABIN_POSE, POSE_COLUMNS, TANGENT_PLANE, _cabin_displacement, reconstruct_pointing,
)
from fastfish.pointing.telemetry import KEYS, telemetry_cache
from fastfish.pointing.time_tables import initialize_earth_orientation


def write_telemetry(path, times, columns=POSE_COLUMNS):
    book = Workbook()
    book.active.append(KEYS + list(columns))
    local_times = (Time(times, format='mjd') + 8*u.hr).iso
    for stamp in local_times:
        book.active.append([stamp, -18., 24., -130., -0.24, *[0.18]*len(columns)])
    book.save(path)
    book.close()


class PointingTests(unittest.TestCase):
    def test_feed_rotation_matches_matrix_order(self):
        angle = np.array([-0.5, 0.2])
        pose = np.array([[0.8, -0.4, 0.1], [-0.2, 0.3, 0.4]])
        rotated = Rotation.from_euler('ZYX', pose) * Rotation.from_euler('Z', angle)
        center = [0., 0., 0.]
        outer = [-0.405, 0.27*np.sqrt(3)/2, 0.]
        for beam, feed in [(1, center), (9, outer)]:
            got = np.column_stack(_cabin_displacement(beam, angle, *pose.T))
            np.testing.assert_allclose(got, rotated.apply(feed), atol=1e-13)

    def test_xlsx_legacy_and_partial_pose(self):
        t = 59800.25
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            sheet = root/'scan.xlsx'
            write_telemetry(sheet, t + np.array([-1., 1.])/86400, ())
            old = telemetry_cache('old', sheet, t, t, root)
            self.assertEqual(old['pointing_model'], TANGENT_PLANE)
            with np.load(old['path']) as data:
                self.assertEqual(data.files, KEYS)
                initialize_earth_orientation()
                ra, dec = reconstruct_pointing(np.array([t, t+2/86400]), data, 9)
                self.assertTrue(np.isfinite([ra[0], dec[0]]).all())
                self.assertTrue(np.isnan([ra[1], dec[1]]).all())
            write_telemetry(sheet, t + np.array([-1., 1.])/86400, POSE_COLUMNS[:1])
            with self.assertRaisesRegex(ValueError, 'Incomplete FAST cabin pose'):
                telemetry_cache('broken', sheet, t, t, root)

    def test_project_uses_pose_and_reuses_its_coordinate_product(self):
        example = Path(__file__).resolve().parents[1]/'examples/minimal_calibration/data/science.fits'
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            obs = root/'Trial-M09_N_0001.fits'
            obs.symlink_to(example)
            meta, times = spectral_metadata(obs, read_times=True)
            feed_info = root/'feed_info'
            feed_info.mkdir()
            sheet = feed_info/'Trial_2021_01_01.xlsx'
            write_telemetry(sheet, np.array([times[0]-1/86400, times[-1]+1/86400]))
            cfg, records = register(root, [obs])
            config = root/'config.json'
            inventory = root/'metadata.json'
            config.write_text(json.dumps(cfg))
            inventory.write_text(json.dumps(records))
            for run, hits in [('first', 0), ('second', 1)]:
                workspace = root/run
                pointing(config, inventory, workspace, workers=1)
                selection = json.loads((workspace/'selection.json').read_text())
                self.assertEqual(selection['pointing_models'], {'Trial': CABIN_POSE})
                self.assertEqual(selection['spectra'], meta['rows'])
                coordinates = selection['items'][0]['files'][0]['coordinates']
                with np.load(coordinates) as table:
                    self.assertEqual(str(table['pointing_model']), CABIN_POSE)
                    np.testing.assert_array_equal(table['mjd'], times)
                stats = json.loads((workspace/'pointing_performance.json').read_text())
                self.assertEqual(stats['cache_hits'], hits)


if __name__ == '__main__':
    unittest.main()

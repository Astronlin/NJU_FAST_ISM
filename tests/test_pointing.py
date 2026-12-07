"""Regression tests for project telemetry, feed rotations, and coordinate reuse."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import astropy.units as u
from astropy.coordinates import AltAz, SkyCoord
from astropy.time import Time
import numpy as np
from openpyxl import Workbook
from scipy.spatial.transform import Rotation

from fastfish.io.fits_stream import spectral_metadata
from fastfish.io.project_input import pointing, register
from fastfish.pointing.coordinates import (
    CABIN_POSE, FAST_SITE, POSE_COLUMNS, SPHERICAL_LEGACY, SPHERICAL_POSE,
    _cabin_displacement, reconstruct_pointing,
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
    def test_viewer_initial_pointing_respects_galactic_wcs_and_ra_wrap(self):
        from astropy.coordinates import Galactic
        from astropy.wcs import WCS
        from scipy.spatial import cKDTree
        from fastfish.acceleration.gridding import xyz
        from fastfish.processing.preview import PreviewDataset

        dataset = PreviewDataset.__new__(PreviewDataset)
        centre = SkyCoord(l=43*u.deg, b=5*u.deg, frame=Galactic()).icrs
        dataset.tree = cKDTree(xyz([43, centre.ra.deg, 359.99, .5],
                                   [5, centre.dec.deg, 0, 0]))
        wcs = WCS(naxis=2)
        wcs.wcs.ctype = ['GLON-TAN', 'GLAT-TAN']
        wcs.wcs.crval = [43, 5]
        wcs.wcs.crpix = [1.7, 2.4]
        wcs.wcs.cdelt = [-1/60, 1/60]
        dataset.selection = {'header': dict(wcs.to_header())}
        dataset.cfg = {}
        self.assertEqual(dataset.centre_index(), 1)
        self.assertEqual(dataset.closest(0.01, 0), 2)

    def test_feed_rotation_matches_matrix_order(self):
        angle = np.array([-0.5, 0.2])
        pose = np.array([[0.8, -0.4, 0.1], [-0.2, 0.3, 0.4]])
        rotated = Rotation.from_euler('ZYX', pose) * Rotation.from_euler('Z', angle)
        center = [0., 0., 0.]
        outer = [-0.405, 0.27*np.sqrt(3)/2, 0.]
        for beam, feed in [(1, center), (9, outer)]:
            got = np.column_stack(_cabin_displacement(beam, angle, *pose.T))
            np.testing.assert_allclose(got, rotated.apply(feed), atol=1e-13)

    def test_default_and_spherical_offsets_with_cabin_pose(self):
        initialize_earth_orientation()
        times = np.array([59800.25, 59800.25 + 1/86400])
        position_and_angle = [-18., 24., -130., -0.24]
        telemetry = dict(zip(KEYS, [(Time(times, format='mjd') + 8*u.hr).iso]
                             + [np.repeat(value, 2) for value in position_and_angle]))
        telemetry.update(zip(POSE_COLUMNS, ([0.18, 0.62], [0.3, 0.31], [-0.4, -0.41])))

        def sky(beam, **options):
            ra, dec = reconstruct_pointing(times, telemetry, beam, **options)
            return SkyCoord(ra*u.deg, dec*u.deg)

        center = sky(1)
        full_m02 = sky(2, full_cabin=True)
        np.testing.assert_array_equal(sky(2).cartesian.xyz, full_m02.cartesian.xyz)
        with patch('fastfish.pointing.coordinates._cabin_displacement',
                   side_effect=AssertionError('spherical model must use the angular beam table')):
            m02, m09 = sky(2, full_cabin=False), sky(9, full_cabin=False)
        np.testing.assert_allclose(center.separation(m09).arcmin, np.hypot(8.61, -4.96),
                                   rtol=0, atol=1e-10)
        pa02 = center.position_angle(m02)
        pa09 = center.position_angle(m09)
        np.testing.assert_allclose(pa02.deg, center.position_angle(full_m02).deg,
                                   rtol=0, atol=0.005)
        table_difference = np.rad2deg(np.arctan2(8.61, -4.96) - np.arctan2(5.74, 0.00811))
        np.testing.assert_allclose((pa09-pa02).wrap_at(180*u.deg).deg, table_difference,
                                   rtol=0, atol=1e-9)
        self.assertGreater(abs(pa02.deg[0] - pa02.deg[1]), 10.)

    def test_spherical_legacy_ra_wrap(self):
        initialize_earth_orientation()
        times = np.array([59800.25, 59800.25 + 1/86400])
        t = Time(times, format='mjd')
        target = SkyCoord(359.99*u.deg, 86*u.deg)
        los = target.transform_to(AltAz(location=FAST_SITE, obstime=t))
        telemetry = dict(zip(KEYS, [(t + 8*u.hr).iso, -los.cartesian.y.value,
                                    -los.cartesian.x.value, -los.cartesian.z.value, [0., 0.]]))
        ra, dec = reconstruct_pointing(times, telemetry, 8)
        self.assertTrue(((ra >= 0.) & (ra < 3.)).all())
        result = SkyCoord(ra*u.deg, dec*u.deg)
        np.testing.assert_allclose(target.separation(result).arcmin, np.hypot(11.5, 0.0116),
                                   rtol=0, atol=1e-6)
        np.testing.assert_allclose(target.position_angle(result).rad, np.arctan2(11.5, 0.0116),
                                   rtol=0, atol=1e-8)

    def test_xlsx_legacy_and_partial_pose(self):
        t = 59800.25
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            sheet = root/'scan.xlsx'
            write_telemetry(sheet, t + np.array([-1., 1.])/86400, ())
            old = telemetry_cache('old', sheet, t, t, root)
            self.assertEqual(old['pointing_model'], SPHERICAL_LEGACY)
            with np.load(old['path']) as data:
                self.assertEqual(data.files, KEYS)
                initialize_earth_orientation()
                ra, dec = reconstruct_pointing(np.array([t, t+2/86400]), data, 9)
                self.assertTrue(np.isfinite([ra[0], dec[0]]).all())
                self.assertTrue(np.isnan([ra[1], dec[1]]).all())
                approximate = reconstruct_pointing(np.array([t, t+2/86400]), data, 9, full_cabin=False)
                np.testing.assert_array_equal(approximate, (ra, dec))
                with self.assertRaisesRegex(ValueError, 'requires yaw, pitch and roll'):
                    reconstruct_pointing(np.array([t]), data, 9, full_cabin=True)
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
            paths = {}
            for run, option, model, hits in [
                ('first', None, CABIN_POSE, 0), ('second', None, CABIN_POSE, 1),
                ('spherical', False, SPHERICAL_POSE, 0), ('spherical_cached', False, SPHERICAL_POSE, 1),
            ]:
                config.write_text(json.dumps(dict(cfg, full_cabin=option)))
                workspace = root/run
                pointing(config, inventory, workspace, workers=1)
                selection = json.loads((workspace/'selection.json').read_text())
                self.assertEqual(selection['pointing_models'], {'Trial': model})
                self.assertEqual(selection['spectra'], meta['rows'])
                coordinates = selection['items'][0]['files'][0]['coordinates']
                with np.load(coordinates) as table:
                    self.assertEqual(str(table['pointing_model']), model)
                    np.testing.assert_array_equal(table['mjd'], times)
                paths[run] = coordinates
                stats = json.loads((workspace/'pointing_performance.json').read_text())
                self.assertEqual(stats['cache_hits'], hits)
            self.assertNotEqual(paths['first'], paths['spherical'])


if __name__ == '__main__':
    unittest.main()

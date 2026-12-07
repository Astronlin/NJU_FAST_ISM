import contextlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from astropy.io import fits
from fastfish.io.extract_cal_batch import main, plan, extract_batch


def raw_fixture(path, rows=4, pol=2, seconds=0):
    path.parent.mkdir(parents=True, exist_ok=True)
    channels, samples = 8, 8
    data = np.arange(rows * samples * pol * channels, dtype=np.uint8).reshape(rows, samples, pol, channels, 1)
    primary = fits.PrimaryHDU()
    primary.header.update(STT_IMJD=60000, STT_SMJD=seconds, STT_OFFS=.25,
                          OBSFREQ=1400., OBSNCHAN=channels, OBSBW=8., FITSTYPE='PSRFITS')
    columns = [fits.Column(name='DATA', format=str(samples * pol * channels) + 'B',
                          dim='(1,8,%d,8)' % pol, array=data)]
    for name in ['DAT_OFFS', 'DAT_SCL', 'DAT_WTS', 'DAT_FREQ']:
        columns.append(fits.Column(name=name, format='E', array=np.zeros(rows)))
    table = fits.BinTableHDU.from_columns(columns)
    table.header.update(TBIN=.000098304, NSBLK=samples, CHAN_BW=1.)
    fits.HDUList([primary, table]).writeto(path)
    return data


class BatchExtraction(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name).resolve()
        self.raw = self.base / 'raw'; self.raw.mkdir()
        self.project = self.base / 'project'
        (self.project / 'org_spec' / 'Scan_A_01').mkdir(parents=True)
        (self.project / 'org_spec' / 'Scan_A_02').mkdir()

    def test_header_plan_needs_no_org_cal_and_dry_run_writes_nothing(self):
        raw_fixture(self.raw / 'Scan_A_01-M01_0001.fits')
        fits.PrimaryHDU().writeto(self.raw / 'science.fits')
        with contextlib.redirect_stdout(io.StringIO()):
            result = main([str(self.raw), '--project', str(self.project), '--dry-run'])
        self.assertEqual(result, 0)
        self.assertFalse((self.project / 'org_cal').exists())
        self.assertFalse((self.project / 'fish_runs').exists())
        p = plan([self.raw], self.project)
        self.assertEqual(len(p['files']), 1)
        self.assertEqual(p['ignored_non_PSR_FITS'], 1)
        self.assertEqual(p['files'][0]['scan'], 'Scan_A_01')
        self.assertEqual(p['files'][0]['beam'], 'M01')
        self.assertEqual(p['cal_backend'], 'psrfits')
        self.assertEqual(p['cal_timing'], 'crafts_high_cadence')

    def test_extract_two_scans_feeds_legacy_equivalence_and_verified_resume(self):
        a = self.raw / 'Scan_A_01-M01_0001.fits'
        b = self.raw / 'Scan_A_02-M02_0001.fits'
        raw_fixture(a, pol=2)
        raw_fixture(b, pol=4, seconds=10)
        before = {f: f.read_bytes() for f in [a, b]}
        p = plan([self.raw], self.project)
        with contextlib.redirect_stdout(io.StringIO()):
            result = extract_batch(p)
        self.assertEqual(result['completed'], 2)
        for rec in p['files']:
            # Independent invocation of the historical extractor on the exact
            # same fixture; compare both numerical fields without a refit.
            folder = self.base / ('legacy_' + rec['beam']); folder.mkdir()
            (folder / 'HighCAL').mkdir()
            subprocess.run([sys.executable, '-m', 'fastfish.io.extract_crafts_cal', rec['source']],
                           cwd=folder, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            reference = next((folder / 'HighCAL').glob('*.fits'))
            with fits.open(reference) as old, fits.open(rec['output']) as new:
                np.testing.assert_array_equal(old[2].data['CAL'], new[2].data['CAL'])
                np.testing.assert_array_equal(old[2].data['MJD'], new[2].data['MJD'])
            self.assertEqual(Path(rec['output']).parent, self.project / 'org_cal' / rec['scan'] / rec['beam'])
        with contextlib.redirect_stdout(io.StringIO()):
            again = extract_batch(p)
        self.assertEqual(again['completed'], 0)
        self.assertEqual(again['reused'], 2)
        for f, contents in before.items():
            self.assertEqual(f.read_bytes(), contents)

    def test_existing_unverified_or_corrupt_output_is_preserved(self):
        raw_fixture(self.raw / 'Scan_A_01-M01_0001.fits')
        p = plan([self.raw], self.project)
        target = Path(p['files'][0]['output'])
        target.parent.mkdir(parents=True); target.write_bytes(b'preserve me')
        with self.assertRaisesRegex(ValueError, 'Existing output'):
            extract_batch(p)
        self.assertEqual(target.read_bytes(), b'preserve me')

    def test_missing_scan_requests_override_and_beam_filter(self):
        f = self.raw / 'Unknown-M01_0001.fits'; raw_fixture(f)
        with self.assertRaisesRegex(ValueError, '--scan'):
            plan([self.raw], self.project)
        self.assertEqual(plan([self.raw], self.project, scan='Scan_A_01')['files'][0]['scan'], 'Scan_A_01')
        raw_fixture(self.raw / 'Scan_A_01-M02_0002.fits', seconds=2)
        self.assertEqual(len(plan([self.raw], self.project, scan='Scan_A_01', beams=['M02'])['files']), 1)

    def test_legacy_unsupported_tail_and_path_escape_are_rejected(self):
        f = self.raw / 'Scan_A_01-M01_0001.fits'; raw_fixture(f, rows=6)
        with self.assertRaisesRegex(ValueError, 'grouping needs review'):
            plan([self.raw], self.project)
        f.unlink(); raw_fixture(f)
        with self.assertRaisesRegex(ValueError, 'Invalid scan'):
            plan([self.raw], self.project, scan='../escape')

    def test_odd_tail_and_telemetry_scan_mapping(self):
        f = self.raw / 'Survey_A-M03_0001.fits'; raw_fixture(f, rows=3)
        folder = self.project / 'feed_info'; folder.mkdir()
        (folder / 'Survey_A_2023_02_25_00_00_00_000.xlsx').touch()
        p = plan([self.raw], self.project)
        self.assertEqual(p['files'][0]['expected_rows'], 2)
        with contextlib.redirect_stdout(io.StringIO()):
            result = extract_batch(p)
        self.assertEqual(result['completed'], 1)

    def test_input_tree_can_contain_outputs_without_reimporting_them(self):
        raw_fixture(self.raw / 'Scan_A_01-M01_0001.fits')
        hidden = self.raw / 'fish_runs'; hidden.mkdir()
        raw_fixture(hidden / 'Scan_A_02-M02_0001.fits')
        os.symlink(self.raw, self.raw / 'loop')
        self.assertEqual(len(plan([self.raw], self.project)['files']), 1)

    def test_changed_source_and_changed_output_are_not_reused(self):
        f = self.raw / 'Scan_A_01-M01_0001.fits'; raw_fixture(f)
        p = plan([self.raw], self.project)
        stamp=f.stat()
        os.utime(f, ns=(stamp.st_atime_ns, stamp.st_mtime_ns+1000000))
        with self.assertRaisesRegex(ValueError, 'Input changed'):
            extract_batch(p)
        p = plan([self.raw], self.project)
        with contextlib.redirect_stdout(io.StringIO()):
            extract_batch(p)
        target=Path(p['files'][0]['output'])
        original=target.read_bytes();target.write_bytes(original+b'changed')
        with self.assertRaisesRegex(ValueError, 'Existing output'):
            extract_batch(p)
        self.assertEqual(target.read_bytes(), original+b'changed')


if __name__ == '__main__':
    unittest.main()

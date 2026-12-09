"""Acceptance tests for the reusable spectral-backend CAL adapter (M1)."""
import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from astropy.io import fits
import numpy as np

from fastfish.calibration.extracted import read_reference, temperature_interpolator
from fastfish.calibration.gain import calibrate
from fastfish.calibration.spectral_adapter import (
    SpectralCalConfig,
    adapt_spectral_arrays,
    adapt_spectral_fits,
    write_mode_reference,
)


def _write_single_dish_fits(path, mjd_start, exposure_s, f0_mhz, df_mhz, data):
    """Write a minimal uncompressed FAST SINGLE DISH FITS table."""
    nrows, nchan, npol = data.shape
    cols = [
        fits.Column(name='UTOBS', format='D', array=np.asarray(mjd_start, dtype='>f8')),
        fits.Column(name='EXPOSURE', format='D', array=np.asarray(exposure_s, dtype='>f8')),
        fits.Column(name='FREQ', format='D', array=np.full(nrows, f0_mhz, dtype='>f8')),
        fits.Column(name='CHAN_BW', format='D', array=np.full(nrows, df_mhz, dtype='>f8')),
        fits.Column(name='NCHAN', format='J', array=np.full(nrows, nchan, dtype='>i4')),
        fits.Column(
            name='DATA',
            format=f'{nchan * npol}E',
            dim=f'({npol},{nchan})',
            array=np.asarray(data, dtype='>f4'),
        ),
    ]
    hdu = fits.BinTableHDU.from_columns(cols, name='SINGLE DISH')
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path, overwrite=True)


class SpectralCalAdapterTests(unittest.TestCase):
    def setUp(self):
        self.cadence = 0.50331648
        self.nchan = 256
        self.f0 = 1416.25
        self.df = (1424.60 - 1416.25) / self.nchan
        self.freq = self.f0 + self.df * np.arange(self.nchan)

    def _make_stream(self, nrows=24, phase=0, diode_levels=None, line_amp=0.0, vary_exposure=False):
        t_start = 59800.0 + np.arange(nrows) * (self.cadence / 86400.0)
        exp = np.full(nrows, self.cadence, dtype=float)
        if vary_exposure:
            exp[1::2] *= 1.25
        t_mid = t_start + exp / (2.0 * 86400.0)
        x = np.linspace(-1.0, 1.0, self.nchan)
        gain_base = np.stack([300.0 + 12.0 * np.sin(2.0 * x), 280.0 + 10.0 * np.cos(2.0 * x)], axis=-1)
        time_drift = np.linspace(0.99, 1.01, nrows)[:, None, None]
        gain = gain_base[None, :, :] * time_drift  # (nrows, nchan, 2)

        tcal_low = np.stack([1.15 + 0.03 * x, 1.10 - 0.02 * x], axis=-1)
        tcal_high = np.stack([12.5 + 0.2 * x, 11.8 - 0.15 * x], axis=-1)
        tsys_sky = 22.0
        line = line_amp * np.exp(-0.5 * ((self.freq - 1420.4) / 0.15) ** 2)
        sky = np.broadcast_to(tsys_sky + line[None, :, None], (1, self.nchan, 2))

        data = np.empty((nrows, self.nchan, 2), dtype=float)
        for i in range(nrows):
            is_on = (i % 2) == phase
            temp = sky[0].copy()
            if is_on:
                lvl = 'low' if diode_levels is None else diode_levels[i]
                if lvl == 'low':
                    temp += tcal_low
                elif lvl == 'high':
                    temp += tcal_high
                elif lvl == 'transition':
                    temp += 0.5 * (tcal_low + tcal_high)
            scale = exp[i] / self.cadence
            data[i] = temp * gain[i] * scale
        return t_start, t_mid, exp, data, gain, tcal_low, tcal_high, line

    def test_synthetic_fits_end_to_end_known_gain_and_line_recovery(self):
        for phase in (0, 1):
            t_start, t_mid, exp, data, gain, tcal_low, _, line = self._make_stream(
                nrows=24, phase=phase, line_amp=-0.15
            )
            cfg = SpectralCalConfig(coarse_channels=1, min_stable_pulses=2, transition_guard_s=2.0)
            with tempfile.TemporaryDirectory() as tmp:
                tmp_dir = Path(tmp)
                sci_path = tmp_dir / 'IC443_test-M01_N_0001.fits'
                _write_single_dish_fits(sci_path, t_start, exp, self.f0, self.df, data)

                res = adapt_spectral_fits(
                    sci_path,
                    tcal_by_mode={'low': tcal_low.T},
                    config=cfg,
                )
                self.assertEqual(res.phase, phase)
                self.assertIn('low', res.modes)
                mode_res = res.modes['low']
                # All selected science rows must be CAL-OFF rows
                self.assertTrue(np.all(mode_res.science_row_ids % 2 == (1 - phase)))
                np.testing.assert_allclose(mode_res.science_mjd, t_mid[mode_res.science_row_ids], atol=1e-12)

                ref_fits = tmp_dir / 'Tsys_low.fits'
                receipt_json = tmp_dir / 'receipt_low.json'
                write_mode_reference(mode_res, ref_fits, receipt=res.receipt, receipt_path=receipt_json)
                saved_receipt = json.loads(receipt_json.read_text(encoding='utf-8'))
                self.assertEqual(saved_receipt['phase'], phase)
                self.assertEqual(saved_receipt['pairing'], 'off_at_on_time')
                self.assertEqual(saved_receipt['written_mode'], 'low')

                # Feed into shared direct-CAL reader and calibrate()
                direct_cfg = dict(
                    gain_method='cal_onoff_direct',
                    gain_sigma_mhz=0.0,
                    cal_gain_model='interpolate',
                    n_t_cal=1,
                    n_t_apply=1,
                    tsys_root='references',
                    rest_freq_ghz=1.420405751768,
                    native_df_hz=self.df * 1e6,
                    gain_degree=3,
                )
                # Restrict science rows to interior of ON time support for strict bounds_error=True interpolation
                interior = (res.science_mjd >= mode_res.paired.mjd[0]) & (res.science_mjd <= mode_res.paired.mjd[-1])
                sci_ids = res.science_row_ids[interior]
                sci_mjd = res.science_mjd[interior]
                pack = read_reference(
                    dict(reference=str(ref_fits)),
                    sci_mjd[0],
                    sci_mjd[-1],
                    self.freq / 1000.0,
                    direct_cfg,
                )
                with patch('fastfish.calibration.gain.track_intervals', return_value=([], [])):
                    cal = calibrate(
                        data[sci_ids],
                        self.freq / 1000.0,
                        temperature_interpolator(pack)(sci_mjd),
                        self.freq / 1000.0,
                        np.ones(len(sci_ids)),
                        [],
                        direct_cfg,
                    )
                expected_sky = 22.0 + line[None, :, None]
                np.testing.assert_allclose(cal['pol'], np.broadcast_to(expected_sky, cal['pol'].shape), atol=1e-3)

    def test_high_to_low_transition_separates_modes_and_enforces_guard(self):
        nrows = 60
        levels = {}
        for i in range(nrows):
            if i < 24:
                levels[i] = 'high'
            elif i < 30:
                levels[i] = 'transition'
            else:
                levels[i] = 'low'
        _, t_mid, exp, data, _, tcal_low, tcal_high, _ = self._make_stream(
            nrows=nrows, phase=0, diode_levels=levels
        )
        cfg = SpectralCalConfig(coarse_channels=4, min_stable_pulses=3, transition_guard_s=2.0)
        res = adapt_spectral_arrays(
            t_mid,
            self.freq,
            data,
            exp,
            tcal_by_mode={'low': tcal_low.T, 'high': tcal_high.T},
            config=cfg,
        )
        self.assertEqual(set(res.modes.keys()), {'high', 'low'})
        self.assertGreater(len(res.excluded_transition_row_ids), 0)
        # Transition rows (24..29) must not appear in science_row_ids
        self.assertEqual(len(np.intersect1d(res.science_row_ids, np.arange(24, 30))), 0)
        # No duplicate science rows across high and low modes
        self.assertEqual(len(np.intersect1d(res.modes['high'].science_row_ids, res.modes['low'].science_row_ids)), 0)

    def test_exposure_normalization_toggle(self):
        _, t_mid, exp, data, _, tcal_low, _, _ = self._make_stream(nrows=20, phase=0, vary_exposure=True)
        with self.assertRaisesRegex(ValueError, 'normalize_by_exposure'):
            adapt_spectral_arrays(
                t_mid, self.freq, data, exp,
                tcal_by_mode={'low': tcal_low.T},
                config=SpectralCalConfig(coarse_channels=4, normalize_by_exposure=False, max_cadence_jitter_s=0.15),
            )
        res = adapt_spectral_arrays(
            t_mid, self.freq, data, exp,
            tcal_by_mode={'low': tcal_low.T},
            config=SpectralCalConfig(coarse_channels=4, normalize_by_exposure=True, max_cadence_jitter_s=0.15),
        )
        self.assertEqual(res.receipt['exposure_normalization'], 'exposure_scaled_to_median')
        self.assertIn('low', res.modes)

    def test_rejects_ambiguous_and_unsupported_schedules(self):
        with self.assertRaisesRegex(ValueError, 'Unsupported CAL schedule'):
            SpectralCalConfig(schedule='arbitrary_burst')

        _, t_mid, exp, data, _, tcal_low, _, _ = self._make_stream(nrows=20, phase=0)
        # Zero contrast -> ambiguous phase
        flat = np.full_like(data, 1000.0)
        with self.assertRaisesRegex(ValueError, 'Ambiguous alternating CAL phase'):
            adapt_spectral_arrays(t_mid, self.freq, flat, exp, tcal_by_mode={'low': tcal_low.T},
                                  config=SpectralCalConfig(coarse_channels=4))

        # Non-contiguous timestamps -> rejected
        bad_t = t_mid.copy()
        bad_t[10:] += 0.2 / 86400.0
        with self.assertRaisesRegex(ValueError, 'Non-contiguous'):
            adapt_spectral_arrays(bad_t, self.freq, data, exp, tcal_by_mode={'low': tcal_low.T},
                                  config=SpectralCalConfig(coarse_channels=4))

        # Compressed FITS input -> rejected early
        with tempfile.TemporaryDirectory() as tmp:
            gz_path = Path(tmp) / 'fake.fits.gz'
            with gzip.open(gz_path, 'wb') as fh:
                fh.write(b'not uncompressed fits')
            with self.assertRaisesRegex(ValueError, 'uncompressed'):
                adapt_spectral_fits(gz_path, tcal_by_mode={'low': tcal_low.T})

    def test_bounded_replay_matches_preserved_ic443_pairing_equations(self):
        """Verify bitwise/close agreement with preserved extract_otf.py pairing math."""
        _, t_mid, exp, data, _, tcal_low, _, _ = self._make_stream(nrows=32, phase=1)
        coarse_factor = 8
        cfg = SpectralCalConfig(coarse_channels=coarse_factor, min_stable_pulses=2)
        res = adapt_spectral_arrays(t_mid, self.freq, data, exp, tcal_by_mode={'low': tcal_low.T}, config=cfg)

        # Preserved extract_otf.py equations
        coarse = data.reshape(len(data), -1, coarse_factor, 2).mean(axis=2)
        cf = self.freq.reshape(-1, coarse_factor).mean(axis=1)
        wing = (cf < 1418.9) | (cf > 1421.9)
        power = np.median(coarse[:, wing, :], axis=1)
        pairs = len(power) // 2
        even, odd = power[:2 * pairs:2], power[1:2 * pairs:2]
        contrast = np.median((even - odd)[pairs // 2:] / ((even + odd)[pairs // 2:] * 0.5), axis=0)
        expected_phase = 0 if contrast[0] > 0 else 1
        on = np.arange(expected_phase, len(power), 2)
        bracketed = on[(on > 0) & (on + 1 < len(power))]
        midpoint_off = 0.5 * (coarse[bracketed - 1] + coarse[bracketed + 1])

        self.assertEqual(res.phase, expected_phase)
        np.testing.assert_allclose(res.contrast, contrast, atol=1e-12)
        p = res.modes['low'].paired
        np.testing.assert_allclose(p.on, coarse[bracketed].transpose(0, 2, 1), atol=1e-12)
        np.testing.assert_allclose(p.off, midpoint_off.transpose(0, 2, 1), atol=1e-12)
        np.testing.assert_allclose(p.mjd, t_mid[bracketed], atol=1e-12)


if __name__ == '__main__':
    unittest.main()

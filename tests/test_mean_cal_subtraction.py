"""Mean CAL must be included in gain fitting before subtracting it in kelvin."""
import unittest

import numpy as np

from fastfish.calibration.extracted import CRAFTS_DUTY, read_reference, temperature_interpolator
from fastfish.processing.preview import calibrate, reconstruct_calibrated


class MeanCalSubtraction(unittest.TestCase):
    def test_recovers_off_spectrum_with_a_known_gain_and_line(self):
        frequency = 1.4 + np.arange(4096)*1e-5
        coarse_frequency = frequency[15] + 5e-6 + np.arange(128)*32e-5
        times = np.array([60000., 60000.0001])
        off = np.array([[20., 24.], [22., 26.]])
        mean_cal = CRAFTS_DUTY*np.stack([1 + 3*(frequency-1.42), 1.2 + 2*(frequency-1.42)], axis=1)
        reference = {
            'mjd': times, 'frequency_ghz': coarse_frequency,
            'smoothed': np.broadcast_to(off[:, :, None], (2, 2, len(coarse_frequency))),
            'cal_frequency_ghz': frequency, 'mean_cal_K': mean_cal.T,
        }
        rest = 1.420405751768
        line = np.where(np.abs(frequency-rest) < .00015, 30., 0.)
        true_temperature = off[:, None, :] + line[None, :, None]
        raw = (true_temperature + mean_cal)*np.array([[200., 350.], [300., 500.]])[:, None, :]
        cfg = dict(rest_freq_ghz=rest, gain_degree=3, protect_kms=250.)
        result = calibrate(raw, frequency, temperature_interpolator(reference)(times),
                           coarse_frequency, np.ones(2), [], cfg, mean_cal_K=mean_cal)
        supported = np.isfinite(result['pol'])
        np.testing.assert_allclose(result['pol'][supported], true_temperature[supported], atol=2e-12, rtol=0)
        saved = reconstruct_calibrated(raw, frequency, result['coefficients'],
                                       result['reference_edges_ghz'], mean_cal_K=mean_cal)
        np.testing.assert_array_equal(saved, result['pol'])

    def test_external_tsys_cannot_enable_crafts_assumptions(self):
        cfg = dict(remove_crafts_cal=True)
        with self.assertRaisesRegex(ValueError, 'requires extracted CRAFTS CAL'):
            read_reference(dict(reference='unused.fits', reference_file_stat=[]), 1., 2., [1.4], cfg)

    def test_missing_reference_does_not_become_a_gain_anchor(self):
        times = np.array([60000., 60000.0001])
        frequencies = np.array([1.4, 1.5])
        reference = {
            'mjd': times, 'frequency_ghz': frequencies,
            'smoothed': np.broadcast_to([[0., -.1], [20., 21.]], (2, 2, 2)),
            'cal_frequency_ghz': frequencies, 'mean_cal_K': np.full((2, 2), .42),
        }
        adjusted = temperature_interpolator(reference)(times)
        self.assertTrue(np.isnan(adjusted[:, 0, :]).all())
        np.testing.assert_allclose(adjusted[:, 1, :], [[20.42, 21.42]]*2)

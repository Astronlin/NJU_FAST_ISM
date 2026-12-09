"""Tests for the standard SavedGainRecord schema, reconstruction, and legacy compatibility (M2)."""
import tempfile
import unittest
from pathlib import Path

import numpy as np

from fastfish.calibration.gain import reconstruct_calibrated
from fastfish.calibration.record import SavedGainRecord


class SavedGainRecordTests(unittest.TestCase):
    def setUp(self):
        self.f = np.linspace(1.416, 1.425, 128)
        self.cf = np.linspace(1.416, 1.425, 32)
        self.raw = np.full((3, len(self.f), 2), 6000.0, dtype=float)
        self.scales = np.ones(3, dtype=float)

    def test_roundtrip_all_three_models_without_pickle_and_exact_reconstruction(self):
        cases = [
            (
                dict(gain_method='sci_tsys_gain_transfer', cal_gain_model='interpolate'),
                np.broadcast_to(np.array([np.log(300.0), 0.02, -0.01, 0.005])[None, None, :], (3, 2, 4)).copy(),
                np.array([self.f[0], self.f[-1]]),
                'log_polynomial',
                'science_band_midpoint_halfspan',
            ),
            (
                dict(gain_method='cal_onoff_direct', cal_gain_model='interpolate'),
                np.full((3, len(self.cf), 2), 250.0, dtype=float),
                self.cf,
                'sampled_linear',
                'none_sampled_grid',
            ),
            (
                dict(gain_method='cal_onoff_direct', cal_gain_model='log_cubic'),
                np.broadcast_to(np.array([np.log(280.0), -0.01, 0.004, -0.002])[None, None, :], (3, 2, 4)).copy(),
                np.array([self.f[0], self.f[-1]]),
                'log_cubic',
                'science_band_midpoint_halfspan',
            ),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            for idx, (cfg, coeffs, edges, rep, norm) in enumerate(cases):
                rec = SavedGainRecord.from_fit(coeffs, edges, cfg, frequency_scale=self.scales)
                self.assertEqual(rec.representation, rep)
                self.assertEqual(rec.frequency_normalization, norm)
                self.assertEqual(rec.units, 'count/K')
                self.assertFalse(rec.legacy_inferred)

                path = Path(tmp) / f'case_{idx}_calibration.npz'
                rec.save_npz(path)
                # Must load strictly without pickle
                with np.load(path, allow_pickle=False) as raw_npz:
                    self.assertEqual(int(raw_npz['gain_record_schema_version']), 1)
                loaded = SavedGainRecord.from_npz(path)
                self.assertFalse(loaded.legacy_inferred)
                loaded.validate_against_cfg(cfg, expect_mean_cal=False)

                # Reconstructed temperature and gain must match reconstruct_calibrated bitwise
                pol = loaded.reconstruct(self.raw, self.f, slice(0, 3), cfg)
                expected = reconstruct_calibrated(self.raw, self.f, coeffs, edges, cfg)
                np.testing.assert_array_equal(pol, expected)
                gain = loaded.evaluate_gain(self.f, slice(0, 3), cfg)
                np.testing.assert_allclose(self.raw / gain, pol, rtol=1e-12, atol=1e-12)

    def test_legacy_untyped_npz_loads_and_reconstructs(self):
        coeffs = np.broadcast_to(np.array([np.log(310.0), 0.01, 0.0, 0.0])[None, None, :], (3, 2, 4)).copy()
        edges = np.array([self.f[0], self.f[-1]])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'legacy_calibration.npz'
            np.savez_compressed(path, coefficients=coeffs, reference_edges_ghz=edges, frequency_scale=self.scales)
            loaded = SavedGainRecord.from_npz(path)
            self.assertTrue(loaded.legacy_inferred)
            self.assertEqual(loaded.gain_method, 'sci_tsys_gain_transfer')
            self.assertEqual(loaded.representation, 'log_polynomial')
            pol = loaded.reconstruct(self.raw, self.f)
            expected = reconstruct_calibrated(self.raw, self.f, coeffs, edges, {})
            np.testing.assert_array_equal(pol, expected)

    def test_rejects_partial_unknown_contradictory_and_mismatched_records(self):
        coeffs = np.broadcast_to(np.array([np.log(300.0), 0.0, 0.0, 0.0])[None, None, :], (3, 2, 4)).copy()
        edges = np.array([self.f[0], self.f[-1]])
        rec = SavedGainRecord.from_fit(coeffs, edges, {'gain_method': 'cal_onoff_direct', 'cal_gain_model': 'log_cubic'})

        # Partial metadata rejected
        d = rec.to_npz_dict()
        del d['gain_units']
        with self.assertRaisesRegex(ValueError, 'Incomplete'):
            SavedGainRecord.from_mapping(d)

        # Unknown schema version rejected
        d = rec.to_npz_dict()
        d['gain_record_schema_version'] = 99
        with self.assertRaisesRegex(ValueError, 'Unsupported'):
            SavedGainRecord.from_mapping(d)

        # Contradictory representation rejected
        d = rec.to_npz_dict()
        d['gain_representation'] = 'sampled_linear'
        with self.assertRaisesRegex(ValueError, 'contradicts'):
            SavedGainRecord.from_mapping(d)

        # Config mismatch rejected
        with self.assertRaisesRegex(ValueError, 'different calibration method'):
            rec.validate_against_cfg({'gain_method': 'sci_tsys_gain_transfer'})
        with self.assertRaisesRegex(ValueError, 'different CAL gain model'):
            rec.validate_against_cfg({'gain_method': 'cal_onoff_direct', 'cal_gain_model': 'interpolate'})
        with self.assertRaisesRegex(ValueError, 'CAL subtraction'):
            rec.validate_against_cfg({'gain_method': 'cal_onoff_direct', 'cal_gain_model': 'log_cubic'}, expect_mean_cal=True)


if __name__ == '__main__':
    unittest.main()

"""Direct gain must preserve lines and survive reference/batch serialization."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace
import numpy as np
from scipy.ndimage import gaussian_filter1d
from fastfish.calibration.direct import direct_gain, write_cal_reference
from fastfish.calibration.extracted import read_reference, temperature_interpolator
from fastfish.calibration.gain import calibrate, reconstruct_calibrated
from fastfish.calibration.reference import write_tsys_reference
from fastfish.processing.settings import defaults, validate_params
from fastfish.processing.stages import _load_reference, _reference_files, _calibrate_file, _calibrated_chunks


class DirectGain(unittest.TestCase):
    def setUp(self):
        self.f = np.linspace(1416., 1425., 1024)
        self.t = 60000. + np.arange(5)/86400
        x = np.arange(1024)
        self.tcal = np.broadcast_to(1.3 + .05*np.cos(x/12), (5, 2, 1024)).copy()
        self.gain = np.broadcast_to(300 + 7*np.sin(x/90), (5, 2, 1024)).copy()
        self.gain *= np.linspace(.99, 1.01, 5)[:, None, None]
        self.off = 24*self.gain
        self.on = self.off + self.tcal*self.gain
        self.cfg = dict(gain_method='cal_onoff_direct', gain_sigma_mhz=0., n_t_cal=1, n_t_apply=1,
                        tsys_root='references', rest_freq_ghz=1.420405751768, native_df_hz=476.837158203125, gain_degree=3)

    def test_reference_native_line_recovery_and_saved_gain(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'Tsys.fits'
            write_cal_reference(path, self.t, self.f, self.on, self.off, self.tcal)
            pack = read_reference(dict(reference=str(path)), self.t[0], self.t[-1], self.f/1000, self.cfg)
            np.testing.assert_allclose(pack['gain'], self.gain, atol=2e-12, rtol=0)
            # Inject a weak narrow line AFTER forming independent CAL references.
            line = -.008*np.exp(-.5*((self.f-1420.4)/.022)**2)
            truth = np.broadcast_to(24+line[None,:,None], (5,1024,2))
            raw = truth*self.gain.transpose(0,2,1)
            with patch('fastfish.calibration.gain.track_intervals', return_value=([], [])):
                result = calibrate(raw, self.f/1000, temperature_interpolator(pack)(self.t),
                                   self.f/1000, np.ones(5), [], self.cfg)
            np.testing.assert_allclose(result['pol'], truth, atol=2e-12, rtol=0)
            recovered = result['pol'][0,:,0]-24
            np.testing.assert_allclose(recovered, line, atol=2e-12, rtol=0)
            self.assertAlmostEqual(float(np.sum(recovered)), float(np.sum(line)), places=10)
            output = Path(directory)/'gain.npz'
            np.savez_compressed(output, coefficients=result['coefficients'], edges=result['reference_edges_ghz'])
            with np.load(output) as saved:
                rebuilt = reconstruct_calibrated(raw, self.f/1000, saved['coefficients'], saved['edges'], self.cfg)
            np.testing.assert_array_equal(rebuilt, result['pol'])
            np.savez_compressed(Path(directory)/'temperature_reference.npz', **{k:pack[k] for k in ('mjd','frequency_ghz','smoothed','gain')})
            self.assertIn('gain', _load_reference(Path(directory), self.cfg))
            with self.assertRaisesRegex(ValueError, 'different gain method'):
                _load_reference(Path(directory), {})

    def test_sigma_is_physical_separate_smoothing_not_ratio_smoothing(self):
        sigma = .1
        expected = gaussian_filter1d(self.on-self.off, sigma/(self.f[1]-self.f[0]), axis=-1, mode='nearest')
        expected /= gaussian_filter1d(self.tcal, sigma/(self.f[1]-self.f[0]), axis=-1, mode='nearest')
        np.testing.assert_allclose(direct_gain(self.on-self.off, self.tcal, self.f, sigma), expected)
        for bad in (-1, float('nan'), True):
            with self.assertRaises(ValueError):
                direct_gain(self.on-self.off, self.tcal, self.f, bad)
        with self.assertRaisesRegex(ValueError, 'Nonpositive'):
            direct_gain(-self.gain, self.tcal, self.f)

    def test_plain_tsys_cannot_be_misinterpreted_as_gain(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'Tsys.fits'
            write_tsys_reference(path, self.t, self.f, np.ones_like(self.off)*24)
            with self.assertRaisesRegex(ValueError, 'CAL_INPUTS'):
                read_reference(dict(reference=str(path)), self.t[0], self.t[-1], self.f/1000, self.cfg)

    def test_settings_reject_incompatible_combinations(self):
        valid=validate_params(self.cfg, defaults(self.cfg))
        self.assertEqual(valid['gain_method'], 'cal_onoff_direct')
        for change in (dict(gpu=True), dict(remove_crafts_cal=True), dict(gain_method='OTF')):
            with self.assertRaises(ValueError):
                validate_params(self.cfg, dict(valid, **change))
        with self.assertRaises(ValueError):
            validate_params({}, dict(valid))

    def test_science_crop_does_not_change_frequency_filter(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'Tsys.fits'
            write_cal_reference(path, self.t, self.f, self.on, self.off, self.tcal)
            cfg=dict(self.cfg, gain_sigma_mhz=.1)
            full=read_reference(dict(reference=str(path)), self.t[0],self.t[-1],self.f/1000,cfg)
            crop=read_reference(dict(reference=str(path)), self.t[0],self.t[-1],self.f[300:700]/1000,cfg)
            np.testing.assert_array_equal(full['gain'], crop['gain'])

    def test_batch_reference_gain_and_downstream_reconstruction(self):
        with tempfile.TemporaryDirectory() as directory:
            folder=Path(directory)
            path=folder/'Tsys.fits'
            write_cal_reference(path,self.t,self.f,self.on,self.off,self.tcal)
            counts=self.off.transpose(0,2,1)
            context=dict(reference=str(path),scan='scan',beam='M01',
                         coords={'mjd':self.t,'ids':np.arange(5)},entry={'path':'science.fits'})
            dataset=SimpleNamespace(files=[context],frequency=lambda _:self.f/1000,
                                    scales=lambda _:np.ones(5),priors={'scan':[]})
            cfg=dict(self.cfg,chunk_rows=2)
            _reference_files(dataset,[0],cfg,folder)
            reference=_load_reference(folder,cfg)
            def chunks(context,size):
                for start in range(0,5,size):
                    selected=slice(start,min(start+size,5))
                    yield selected,counts[selected]
            with patch('fastfish.processing.stages._native_chunks',side_effect=chunks), patch('fastfish.calibration.gain.track_intervals',return_value=([],[])):
                _calibrate_file(dataset,0,cfg,reference,temperature_interpolator(reference),folder)
                outputs=list(_calibrated_chunks(dataset,0,context,self.f/1000,cfg,folder))
            recovered=np.concatenate([result[2] for result in outputs])
            np.testing.assert_allclose(recovered,24.,atol=2e-12,rtol=0)
            with np.load(folder/'science_calibration.npz') as saved:
                self.assertEqual(str(saved['gain_method']),'cal_onoff_direct')

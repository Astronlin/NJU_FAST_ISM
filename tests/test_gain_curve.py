"""Final CAL curve choice must survive preview, batch saving and reconstruction."""
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
from fastfish.calibration.curve import log_cubic_gain
from fastfish.calibration.gain import calibrate, reconstruct_calibrated
from fastfish.calibration.direct import write_cal_reference
from fastfish.calibration.extracted import temperature_interpolator
from fastfish.processing.stages import _reference_files, _load_reference, _calibrate_file, _calibrated_chunks, fingerprint
from fastfish.processing.settings import defaults, validate_params


class FinalCalGain(unittest.TestCase):
    def setUp(self):
        self.f=np.linspace(1.416,1.425,1024)
        self.t=60000+np.arange(3)/86400
        x=(self.f-self.f.mean())/((self.f[-1]-self.f[0])/2)
        self.gain=np.broadcast_to(np.exp(5+.03*x+.02*x*x-.01*x*x*x)[None,:,None],(3,1024,2)).copy()
        self.gain[:,:,1]*=1.2
        self.cfg=dict(gain_method='cal_onoff_direct',cal_gain_model='log_cubic',gain_sigma_mhz=0.,tsys_root='refs',n_t_cal=1,n_t_apply=1,rest_freq_ghz=1.420405751768,gain_degree=3,chunk_rows=2,native_df_hz=476.837158203125)

    def test_known_curve_diagnostics_saved_reconstruction_and_impulse(self):
        reference=self.gain.transpose(0,2,1)
        raw=24*self.gain
        # A SCI spike cannot change the independent CAL gain when RFI detection is fixed.
        raw[:,520,0]-=.008*self.gain[:,520,0]
        args=(raw,self.f,reference,self.f,np.ones(3),[],self.cfg)
        with patch('fastfish.calibration.gain.track_intervals',return_value=([],[])):
            shown=calibrate(*args,diagnostics=True)
            compact=calibrate(*args,compact=True)
        rebuilt=reconstruct_calibrated(raw,self.f,compact['coefficients'],compact['reference_edges_ghz'],self.cfg)
        np.testing.assert_array_equal(rebuilt,shown['pol'])
        np.testing.assert_allclose(shown['pol'],raw/self.gain,atol=2e-12,rtol=0)
        self.assertEqual(shown['coefficients'].shape,(3,2,4))
        d=shown['gain_diagnostics'];self.assertFalse(d['used_anchors'][:,~d['eligible_channels']].any())
        self.assertTrue(d['used_anchors_available'])
        with patch('fastfish.calibration.gain.track_intervals',return_value=([],[])):
            flat=calibrate(24*self.gain,*args[1:])
        delta=shown['pol']-flat['pol']
        self.assertEqual(np.flatnonzero(delta[0,:,0]).tolist(),[520])

    def test_masks_outliers_and_insufficient_or_one_sided_anchors(self):
        samples=self.gain.copy();samples[:,200:205,:]*=3
        excluded=[(1.419,1.422)]
        fit=log_cubic_gain(samples,self.f,self.f,excluded,self.cfg['rest_freq_ghz'])
        self.assertFalse(fit['used_anchors'][:,200:205].any())
        rebuilt=reconstruct_calibrated(np.ones_like(samples),self.f,fit['coefficients'],fit['reference_edges_ghz'],self.cfg)
        np.testing.assert_allclose(1/rebuilt,self.gain,rtol=2e-12)
        for blocked in [[(1.415,1.426)],[(1.415,1.422)]]:
            with self.assertRaises(ValueError):log_cubic_gain(samples,self.f,self.f,blocked,self.cfg['rest_freq_ghz'])
        with self.assertRaisesRegex(ValueError,'normalization'):
            log_cubic_gain(samples,self.f,self.f,[],1.430)

    def test_input_conversion_normalization_is_explicit(self):
        samples=self.gain.copy();pivot=abs(self.f-self.cfg['rest_freq_ghz'])<.000125
        samples[:,pivot,:]*=1.02
        fit=log_cubic_gain(samples,self.f,self.f,[(1.419,1.422)],self.cfg['rest_freq_ghz'])
        gain=1/reconstruct_calibrated(np.ones_like(samples),self.f,fit['coefficients'],fit['reference_edges_ghz'],self.cfg)
        np.testing.assert_allclose(np.median(1/gain[:,pivot],axis=1),np.median(1/samples[:,pivot],axis=1),rtol=2e-12)
        np.testing.assert_allclose(fit['conversion_multiplier'],1/1.02,rtol=2e-12)

    def test_settings_and_fingerprints_distinguish_models(self):
        valid=validate_params(self.cfg,defaults(self.cfg));self.assertEqual(valid['cal_gain_model'],'log_cubic')
        with self.assertRaisesRegex(ValueError,'cal_gain_model'):
            validate_params(self.cfg,dict(valid,cal_gain_model='cubic_counts'))
        ds=SimpleNamespace(cfg=self.cfg,input_signature='input',catalog_sha256='catalog')
        a=fingerprint('calibration',ds,dict(valid,cal_gain_model='interpolate'),source_sha256='fixed')
        b=fingerprint('calibration',ds,valid,source_sha256='fixed');self.assertNotEqual(a,b)

    def test_actual_batch_serialization_and_representation_guard(self):
        with tempfile.TemporaryDirectory() as directory:
            folder=Path(directory);path=folder/'Tsys.fits'
            gain=self.gain.transpose(0,2,1);off=24*gain;tcal=np.ones_like(off)*1.3
            write_cal_reference(path,self.t,self.f*1000,off+tcal*gain,off,tcal)
            ctx=dict(reference=str(path),scan='scan',beam='M01',coords={'mjd':self.t,'ids':np.arange(3)},entry={'path':'science.fits'})
            ds=SimpleNamespace(files=[ctx],frequency=lambda _:self.f,scales=lambda _:np.ones(3),priors={'scan':[]})
            _reference_files(ds,[0],self.cfg,folder);ref=_load_reference(folder,self.cfg)
            def chunks(context,size):
                for start in range(0,3,size):
                    selected=slice(start,min(start+size,3));yield selected,off.transpose(0,2,1)[selected]
            with patch('fastfish.processing.stages._native_chunks',side_effect=chunks),patch('fastfish.calibration.gain.track_intervals',return_value=([],[])):
                _calibrate_file(ds,0,self.cfg,ref,temperature_interpolator(ref),folder)
                output=list(_calibrated_chunks(ds,0,ctx,self.f,self.cfg,folder))
                np.testing.assert_allclose(np.concatenate([o[2] for o in output]),24,atol=2e-12,rtol=0)
                with self.assertRaisesRegex(ValueError,'different CAL gain model'):
                    list(_calibrated_chunks(ds,0,ctx,self.f,dict(self.cfg,cal_gain_model='interpolate'),folder))
            with np.load(folder/'science_calibration.npz') as saved:
                self.assertEqual(str(saved['cal_gain_model']),'log_cubic')
                self.assertEqual(saved['coefficients'].shape,(3,2,4))

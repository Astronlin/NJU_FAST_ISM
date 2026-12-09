"""Gain diagnostics must describe the fit without changing calibration."""
import unittest
import numpy as np
from fastfish.calibration.gain import calibrate
from fastfish.processing.spectral import frequency_gain


class GainDiagnostics(unittest.TestCase):
    def test_diagnostic_arrays_do_not_change_fitted_gain(self):
        f = np.linspace(1.4, 1.44, 4096)
        cf = np.linspace(1.4003, 1.4397, 128)
        reference = np.ones((2,2,128))*24
        x=(f-f.mean())/((f[-1]-f[0])/2)
        gain=np.exp(5 + .04*x + .02*x*x - .01*x*x*x)
        raw=np.broadcast_to(24*gain[None,:,None],(2,4096,2)).copy()
        # A narrow, positive contamination should not enter the final fit.
        raw[:,900:950,:]*=1.2
        exclusions=[(1.419,1.422)]
        plain, info = frequency_gain(raw,f,reference,cf,excluded_ranges=exclusions,return_coefficients=True)
        diagnostic, details = frequency_gain(raw,f,reference,cf,excluded_ranges=exclusions,return_coefficients=True,diagnostics=True)
        np.testing.assert_array_equal(plain,diagnostic)
        np.testing.assert_array_equal(info['coefficients'],details['coefficients'])
        self.assertEqual(details['candidate_gain'].shape,details['used_anchors'].shape)
        self.assertFalse(details['used_anchors'][:,~details['eligible_channels'],:].any())
        self.assertTrue(details['used_anchors_available'])
        self.assertGreater(info['rejected_anchors'],0)

    def test_calibrate_exposes_same_model_and_anchors(self):
        f=np.linspace(1.4,1.44,4096)
        cf=np.linspace(1.4003,1.4397,128)
        raw=np.full((2,4096,2),2400.)
        cfg=dict(rest_freq_ghz=1.420405751768,gain_degree=3)
        args=(raw,f,np.full((2,2,128),24.),cf,np.ones(2),[],cfg)
        plain=calibrate(*args)
        shown=calibrate(*args,diagnostics=True)
        np.testing.assert_array_equal(plain['pol'],shown['pol'])
        self.assertIn('gain_diagnostics',shown)
        np.testing.assert_allclose(shown['gain_diagnostics']['candidate_gain'],100.,atol=1e-10)

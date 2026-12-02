"""Bounded CPU/CUDA regression checks; no observation files or products required.

Run: python -m unittest discover -s tests -p test_gpu_backend.py -v
CUDA cases skip without a CUDA-enabled PyTorch installation/device.
"""
import importlib.util
import subprocess
import sys
import unittest
import numpy as np


class DefaultCPU(unittest.TestCase):
    def test_no_torch_import_and_strict_switch(self):
        subprocess.run([sys.executable,'-c',
            "import sys; from fastfish.acceleration.runtime import options,info; "
            "assert options({})==(False,0,.5); assert info({})['requested'] is False; "
            "assert 'torch' not in sys.modules"],check=True)
        from fastfish.acceleration.runtime import options
        for cfg in [dict(gpu='false'),dict(gpu_device=-1),dict(gpu_memory_fraction=0),dict(gpu_memory_fraction=1)]:
            with self.assertRaises(ValueError):options(cfg)


class CUDA(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if importlib.util.find_spec('torch') is None:raise unittest.SkipTest('PyTorch not installed')
        import torch
        if not torch.cuda.is_available():raise unittest.SkipTest('CUDA unavailable')

    def test_gain_fit_application_and_clipping(self):
        from fastfish.processing.spectral import frequency_gain
        from fastfish.processing.preview import reconstruct_calibrated
        rng=np.random.default_rng(321);f=np.linspace(1.4048,1.436,8192);cf=np.linspace(f[10],f[-11],128)
        raw=np.exp(3+.05*(f-f.mean())/(np.ptp(f)/2))[None,:,None]*np.ones((4,1,2))
        raw=raw*(1+rng.normal(0,.002,raw.shape));ref=np.ones((4,2,len(cf)))
        ref[0,0,8]=-1;ref[1,1,100]=np.nan;ref[2,0,75]=.2
        kw=dict(degree=3,excluded_ranges=[(1.419,1.422)],return_coefficients=True,evaluate=False)
        _,cpu=frequency_gain(raw,f,ref,cf,**kw)
        _,gpu=frequency_gain(raw,f,ref,cf,gpu_cfg=dict(gpu=True),**kw)
        np.testing.assert_allclose(cpu['coefficients'],gpu['coefficients'],atol=1e-9,rtol=1e-9)
        self.assertEqual(cpu['rejected_anchors'],gpu['rejected_anchors'])
        a=reconstruct_calibrated(raw,f,cpu['coefficients'],cpu['reference_edges_ghz'])
        b=reconstruct_calibrated(raw,f,gpu['coefficients'],gpu['reference_edges_ghz'],dict(gpu=True))
        np.testing.assert_allclose(a,b,atol=1e-8,rtol=1e-9,equal_nan=True)

    def test_baseline_masks_and_ranges(self):
        from fastfish.baseline.components import fit_components,reconstruct_components
        rng=np.random.default_rng(123);f=np.linspace(1.4048,1.436,8192);scales=np.array([.99998,1.00002])
        v=(1-f[None,:]*scales[:,None]/1.420405751)*299792.458
        pol=30+.3*np.cos(2*np.pi*(f-f.mean())*1000/12)[None,:,None]+rng.normal(0,.1,(2,len(f),2))
        cfg=dict(baseline=True,baseline_fit_bin=16,rest_freq_ghz=1.420405751,protect_kms=250,baseline_components=[dict(function='sincos',range_kms=None,period_MHz=12),dict(function='polynomial',degree=2,range_kms=[-1500,1500])])
        records,_=fit_components(pol,f,scales,[[1430,1430.2]],cfg)
        gc=dict(cfg,gpu=True);gpu,_=fit_components(pol,f,scales,[[1430,1430.2]],gc)
        a,_=reconstruct_components(pol,f,scales,cfg,records)
        b,models=reconstruct_components(pol,f,scales,gc,gpu,return_components=True)
        np.testing.assert_allclose(a,b,atol=1e-8,rtol=1e-8)
        self.assertTrue(np.all(models[1][abs(v)>1500]==0))
        injected=pol+np.where(abs(v)<200,1000,0)[:,:,None]
        again,_=fit_components(injected,f,scales,[[1430,1430.2]],gc)
        for r,s in zip(gpu,again):np.testing.assert_array_equal(r['coefficients'],s['coefficients'])
        # Empty list is identity; row slices reconstruct the right coefficients.
        identity,_=reconstruct_components(pol,f,scales,gc,[]);np.testing.assert_array_equal(identity,pol)
        sliced,_=reconstruct_components(pol[1:],f,scales[1:],gc,gpu,rows=slice(1,None))
        np.testing.assert_allclose(sliced,b[1:],atol=1e-12)

    def test_spherical_grid_coverage_and_values(self):
        from astropy.wcs import WCS
        from fastfish.processing.pipeline import _gridder
        rng=np.random.default_rng(45)
        for types,centre in [(['RA---TAN','DEC--TAN'],359.99),(['GLON-TAN','GLAT-TAN'],43)]:
            w=WCS(naxis=2);w.wcs.ctype=types;w.wcs.crval=[centre,4.7];w.wcs.crpix=[9,9];w.wcs.cdelt=[-1/60,1/60]
            h=dict(w.to_header());h.update(NAXIS=2,NAXIS1=17,NAXIS2=17)
            lon,lat=w.all_pix2world(rng.uniform(1,15,240),rng.uniform(1,15,240),0)
            data=rng.normal(20,3,(240,8)).astype('float32');data[:,4:]=rng.uniform(0,1,(240,4))
            cpu=_gridder(h);gpu=_gridder(h,dict(gpu=True))
            try:
                for i in range(0,240,67):
                    cpu.grid(lon[i:i+67],lat[i:i+67],data[i:i+67]);gpu.grid(lon[i:i+67],lat[i:i+67],data[i:i+67])
                a,b=cpu.get_datacube(),gpu.get_datacube()
                np.testing.assert_array_equal(np.isfinite(a),np.isfinite(b))
                np.testing.assert_allclose(a,b,atol=1e-4,rtol=1e-6,equal_nan=True)
                np.testing.assert_allclose(cpu.get_weights(),gpu.get_weights(),atol=1e-5,rtol=1e-6)
                self.assertGreaterEqual(np.nanmin(b[4:]),0);self.assertLessEqual(np.nanmax(b[4:]),1)
            finally:gpu.close()

    def test_memory_guard(self):
        from fastfish.acceleration.runtime import session
        with self.assertRaises(MemoryError):
            with session(dict(gpu=True),10**15):pass


if __name__=='__main__':unittest.main()

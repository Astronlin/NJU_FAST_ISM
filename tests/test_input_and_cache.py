"""Input rejection and preview/batch dependencies found during consolidation."""
from collections import OrderedDict
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import hashlib
import tempfile
import unittest
import numpy as np
from astropy.io import fits
from fastfish.calibration.gain import calibrate
from fastfish.io.file_input import expand_inputs
from fastfish.io.fits_stream import spectral_metadata, fixed_table
from fastfish.processing.preview import PreviewDataset
from fastfish.processing.settings import defaults
from fastfish.processing.stages import fingerprint


class PreviewGainCache(unittest.TestCase):
    def setUp(self):
        self.ds=object.__new__(PreviewDataset)
        self.ds.cfg=dict(chunk_rows=1,n_t_cal=1,n_t_apply=1,rest_freq_ghz=1.420405751768,gain_degree=3)
        self.ds.cache=OrderedDict();self.ds.cache_bytes=0;self.ds.memory_limit=4*1024*1024
        self.ds.files=[dict(scan='scan',coords=dict(mjd=np.array([60000.])))]
        self.f=np.linspace(1.4,1.44,4096);self.cf=np.linspace(1.4003,1.4397,128)
        self.ds.reference=lambda *args:dict(frequency_ghz=self.cf,mjd=np.array([59999.,60001.]),smoothed=np.ones((2,2,128))*24)
        self.ds.frequency=lambda _:self.f;self.ds.raw=lambda *args:np.ones((1,4096,2))*2400
        self.ds.scales=lambda _:np.ones(1);self.ds.priors={'scan':[]}

    def test_changed_protection_recomputes_but_repeated_settings_reuse(self):
        # Use the actual calibrator; isolate detections rather than changing its math.
        with patch('fastfish.calibration.gain.track_intervals',return_value=([],[])) as detector,patch('fastfish.processing.preview.calibrate',wraps=calibrate) as fitted:
            first=self.ds.calibrated(0,0,{'protect_kms':250.})
            same=self.ds.calibrated(0,0,{'protect_kms':250.})
            changed=self.ds.calibrated(0,0,{'protect_kms':300.})
            self.assertIs(first,same);self.assertIsNot(first,changed)
            self.assertIs(changed,self.ds.calibrated(0,0,{'protect_kms':300.}))
            self.assertEqual(fitted.call_count,2)
            self.assertEqual([c.kwargs['protect'] for c in detector.call_args_list],[250.,300.])
            fresh=calibrate(self.ds.raw(0,0),self.f,np.ones((1,2,128))*24,self.cf,np.ones(1),[],dict(self.ds.cfg,protect_kms=300.),diagnostics=True)
            np.testing.assert_array_equal(changed['pol'],fresh['pol'])
            np.testing.assert_array_equal(changed['coefficients'],fresh['coefficients'])

    def test_preview_only_baseline_changes_keep_calibration_cache(self):
        with patch('fastfish.calibration.gain.track_intervals',return_value=([],[])),patch('fastfish.processing.preview.calibrate',wraps=calibrate) as fitted:
            a=self.ds.calibrated(0,0,{'protect_kms':250.,'baseline':True})
            b=self.ds.calibrated(0,0,{'protect_kms':250.,'baseline':False})
            self.assertIs(a,b);self.assertEqual(fitted.call_count,1)

    def test_batch_fingerprint_matches_protection_dependency(self):
        ds=SimpleNamespace(cfg=self.ds.cfg,input_signature='same inputs',catalog_sha256='same catalogue')
        a=defaults(self.ds.cfg);b=dict(a,protect_kms=300.)
        self.assertEqual(fingerprint('reference',ds,a,source_sha256='fixed'),fingerprint('reference',ds,b,source_sha256='fixed'))
        for stage in ['calibration','baseline','resample','cube']:
            self.assertNotEqual(fingerprint(stage,ds,a,source_sha256='fixed'),fingerprint(stage,ds,b,source_sha256='fixed'),stage)


class StreamingInputPolicy(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name)
        cols=[fits.Column(name='UTOBS',format='D',array=[60000.,60000.+1/86400]),fits.Column(name='EXPOSURE',format='D',array=[1.,1.]),fits.Column(name='FREQ',format='D',array=[1418.,1418.]),fits.Column(name='CHAN_BW',format='D',array=[.001,.001]),fits.Column(name='NCHAN',format='J',array=[128,128]),fits.Column(name='DATA',format='256E',dim='(2,128)',array=np.arange(512,dtype=float).reshape(2,128,2))]
        hdus=fits.HDUList([fits.PrimaryHDU(),fits.BinTableHDU.from_columns(cols)])
        self.plain=self.root/'scan-M01_N_0002.fits';self.gz=self.root/'scan-M01_N_0002.fits.gz'
        hdus.writeto(self.plain);hdus.writeto(self.gz)
        self.before={p:hashlib.sha256(p.read_bytes()).hexdigest() for p in (self.plain,self.gz)}

    def tearDown(self):
        for path,digest in self.before.items():self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(),digest)
        self.temp.cleanup()

    def test_plain_metadata_data_and_selection_unchanged(self):
        info,times=spectral_metadata(self.plain,read_times=True)
        self.assertEqual(info['rows'],2);self.assertEqual(info['channels'],128)
        np.testing.assert_array_equal(times,np.array([60000.,60000.+1/86400])+1/(2*86400))
        with fixed_table(self.plain) as (table,_):
            np.testing.assert_array_equal(table['DATA'],np.arange(512).reshape(2,128,2))
        self.assertEqual(expand_inputs([str(self.plain)]),[self.plain.resolve()])

    def test_compressed_direct_glob_and_list_rejected_early(self):
        listing=self.root/'inputs.txt';listing.write_text(self.gz.name+'\n')
        for words in [[str(self.gz)],[str(self.root/'*.fits*')],['/list',str(listing)]]:
            with self.subTest(words=words),self.assertRaisesRegex(ValueError,'Decompress a copy'):
                expand_inputs(words)

    def test_metadata_and_direct_table_guard_renamed_compression(self):
        renamed=self.root/'renamed.fits';renamed.write_bytes(self.gz.read_bytes())
        for path in [self.gz,renamed]:
            with self.subTest(path=path),patch('fastfish.io.fits_stream.fits.open',side_effect=AssertionError('must reject before Astropy')):
                with self.assertRaisesRegex(ValueError,'uncompressed input'):spectral_metadata(path)
                with self.assertRaisesRegex(ValueError,'uncompressed input'):
                    with fixed_table(path):pass
        # Astropy-based paths (including extracted CAL) are not disabled globally.
        with fits.open(self.gz) as hdus:self.assertEqual(hdus[1].data.shape,(2,))

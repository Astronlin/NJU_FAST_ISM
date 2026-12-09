"""Quantity, units and axis validation without changing legacy calculations."""
from dataclasses import replace
from pathlib import Path
import tempfile
import unittest
import numpy as np
from astropy.io import fits
from scipy.interpolate import interp1d
from fastfish.calibration.inputs import (TEMPERATURE, GAIN, CalibrationSeries, PairedCalInput,
    METADATA_KEYS, declare_reference)
from fastfish.calibration.direct import write_cal_reference
from fastfish.calibration.reference import write_tsys_reference, reference_data
from fastfish.calibration.extracted import read_reference, temperature_interpolator
from fastfish.processing.stages import _load_reference


class CalibrationInputContract(unittest.TestCase):
    def setUp(self):
        self.t=60000+np.arange(4)/86400
        self.f=np.linspace(1.416,1.425,128)
        self.temp=(20+np.arange(4*2*128).reshape(4,2,128)/100).astype(np.float32)
        self.gain=np.ones_like(self.temp,dtype=float)*300
        self.series=CalibrationSeries(TEMPERATURE,'K',self.t,self.f,self.temp)

    def test_units_axes_times_and_shapes_are_checked(self):
        invalid=[dict(units='count/K'),dict(kind=GAIN),dict(polarizations=('BB','AA')),
                 dict(axis_order='time,frequency,polarization'),dict(time_reference='utc_start'),
                 dict(frequency_units='MHz'),dict(mjd=self.t[::-1]),dict(mjd=np.ones(4)*self.t[0]),
                 dict(frequency_ghz=self.f[::-1]),dict(mjd=self.t.astype(str)),dict(values=self.temp.transpose(0,2,1)),
                 dict(values=np.ones_like(self.temp)*np.inf)]
        for change in invalid:
            with self.subTest(change=list(change)),self.assertRaises(ValueError):replace(self.series,**change)

    def test_temperature_invalid_samples_stay_in_place_gain_must_be_positive(self):
        values=self.temp.copy();values[0,0,:3]=[np.nan,0,-1]
        series=replace(self.series,values=values)
        self.assertFalse(series.valid[0,0,:3].any());self.assertTrue(np.isnan(values[0,0,0]))
        for bad in [np.nan,0,-1,np.inf]:
            gain=self.gain.copy();gain[0,0,0]=bad
            with self.assertRaises(ValueError):CalibrationSeries(GAIN,'count/K',self.t,self.f,gain)

    def test_legacy_adaptation_and_interpolation_are_bitwise_unchanged(self):
        for kind,values in [(TEMPERATURE,self.temp),(GAIN,self.gain)]:
            pack=dict(mjd=self.t,frequency_ghz=self.f,smoothed=self.temp)
            if kind==GAIN:pack['gain']=values
            legacy=CalibrationSeries.from_reference(pack);self.assertTrue(legacy.legacy_inferred)
            self.assertEqual(legacy.kind,kind)
            query=self.t[:3]+.25/86400
            expected=interp1d(self.t,values,axis=0,bounds_error=True)(query)
            np.testing.assert_array_equal(temperature_interpolator(pack)(query),expected)
            declare_reference(pack,kind)
            typed=CalibrationSeries.from_reference(pack);self.assertFalse(typed.legacy_inferred)
            np.testing.assert_array_equal(temperature_interpolator(pack)(query),expected)
            with self.assertRaises(ValueError):temperature_interpolator(pack)(self.t[0]-1/86400)

    def test_partial_conflicting_and_unknown_metadata_rejected(self):
        pack=declare_reference(dict(mjd=self.t,frequency_ghz=self.f,smoothed=self.temp),TEMPERATURE)
        for key in METADATA_KEYS:
            broken=dict(pack);broken.pop(key)
            with self.subTest(key=key),self.assertRaisesRegex(ValueError,'Incomplete'):
                CalibrationSeries.from_reference(broken)
        for version in [0,2,True,1.5]:
            with self.subTest(version=version),self.assertRaisesRegex(ValueError,'schema'):
                CalibrationSeries.from_reference(dict(pack,input_schema_version=version))
        with self.assertRaisesRegex(ValueError,'contradicts'):
            CalibrationSeries.from_reference(dict(pack,gain=self.gain))
        with self.assertRaisesRegex(ValueError,'kind/units'):
            CalibrationSeries.from_reference(dict(pack,input_units='count/K'))

    def test_typed_npz_roundtrip_and_legacy_batch_compatibility(self):
        with tempfile.TemporaryDirectory() as directory:
            folder=Path(directory);path=folder/'temperature_reference.npz'
            for kind,values,cfg in [(TEMPERATURE,self.temp,{}),(GAIN,self.gain,{'gain_method':'cal_onoff_direct'})]:
                pack=dict(mjd=self.t,frequency_ghz=self.f,smoothed=self.temp)
                if kind==GAIN:pack['gain']=values
                # Untyped historical records are accepted through the compatibility boundary.
                np.savez_compressed(path,**pack);loaded=_load_reference(folder,cfg)
                self.assertTrue(loaded['input_legacy_inferred'])
                declare_reference(pack,kind);np.savez_compressed(path,**{k:v for k,v in pack.items() if k!='info'})
                loaded=_load_reference(folder,cfg)
                np.testing.assert_array_equal(CalibrationSeries.from_reference(loaded).values,values)
                self.assertEqual(loaded['input_units'],'K' if kind==TEMPERATURE else 'count/K')
                with self.assertRaisesRegex(ValueError,'different gain method'):
                    _load_reference(folder,{'gain_method':'cal_onoff_direct'} if kind==TEMPERATURE else {})

    def test_paired_inputs_require_matching_scale_units_and_rows(self):
        pairs=PairedCalInput(self.t,self.f,self.temp+1,self.temp,np.ones((2,128))*1.3)
        for change in [dict(normalization='unknown'),dict(pairing='nearest_unchecked'),dict(count_units='K'),
                       dict(tcal_units='count'),dict(frequency_units='MHz'),dict(off=self.temp[:-1]),
                       dict(tcal_K=np.ones((2,128))*-1),dict(polarizations=('BB','AA'))]:
            with self.subTest(change=list(change)),self.assertRaises(ValueError):replace(pairs,**change)

    def test_fits_temperature_and_paired_readers_declare_kind(self):
        with tempfile.TemporaryDirectory() as directory:
            temp=Path(directory)/'Tsys.fits';pairs=Path(directory)/'paired.fits'
            write_tsys_reference(temp,self.t,self.f*1000,self.temp)
            pack=reference_data(temp,self.t[0],self.t[-1],self.f,n_t=1)
            self.assertEqual(pack['input_kind'],TEMPERATURE)
            np.testing.assert_array_equal(pack['smoothed'],self.temp)
            off=self.gain*24;tcal=np.ones_like(off)*1.3
            write_cal_reference(pairs,self.t,self.f*1000,off+self.gain*tcal,off,tcal)
            cfg=dict(gain_method='cal_onoff_direct',n_t_cal=1,n_t_apply=1)
            pack=read_reference({'reference':str(pairs)},self.t[0],self.t[-1],self.f,cfg)
            self.assertEqual(pack['input_kind'],GAIN);self.assertEqual(pack['input_units'],'count/K')
            np.testing.assert_allclose(pack['gain'],self.gain,rtol=0,atol=2e-12)
            with fits.open(pairs,mode='update') as hdus:hdus[3].header['TUNIT3']='count'
            with self.assertRaisesRegex(ValueError,'TCAL must be in K'):
                read_reference({'reference':str(pairs)},self.t[0],self.t[-1],self.f,cfg)

    def test_new_fits_contract_rejects_mislabeling_and_legacy_still_reads(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'Tsys.fits';write_tsys_reference(path,self.t,self.f*1000,self.temp)
            with fits.open(path,mode='update') as hdus:hdus[0].header['CALPOLS']='BB,AA'
            with self.assertRaisesRegex(ValueError,'FITS calibration'):
                reference_data(path,self.t[0],self.t[-1],self.f,n_t=1)
            with fits.open(path,mode='update') as hdus:
                for key in ['CALSCHEM','CALKIND','CALAXIS','CALPOLS','CALTIME','CALFUNIT']:del hdus[0].header[key]
            legacy=reference_data(path,self.t[0],self.t[-1],self.f,n_t=1)
            np.testing.assert_array_equal(legacy['smoothed'],self.temp)
            self.assertTrue(legacy['input_legacy_inferred'])


    def test_declared_time_and_temperature_column_units(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'Tsys.fits';write_tsys_reference(path,self.t,self.f*1000,self.temp)
            with fits.open(path,mode='update') as hdus:hdus[2].header['TUNIT1']='s'
            with self.assertRaisesRegex(ValueError,'MJD must be in days'):
                reference_data(path,self.t[0],self.t[-1],self.f,n_t=1)
            with fits.open(path,mode='update') as hdus:
                hdus[2].header['TUNIT1']='d';hdus[2].header['TUNIT2']='count'
            with self.assertRaisesRegex(ValueError,'must be in kelvin'):
                reference_data(path,self.t[0],self.t[-1],self.f,n_t=1)

    def test_pair_extension_row_mismatch_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'pairs.fits';off=self.gain*24;tcal=np.ones_like(off)*1.3
            write_cal_reference(path,self.t,self.f*1000,off+self.gain*tcal,off,tcal)
            with fits.open(path,mode='update') as hdus:
                hdus[3]=fits.BinTableHDU.from_columns(hdus[3].columns,header=hdus[3].header,nrows=len(self.t)+1)
            cfg=dict(gain_method='cal_onoff_direct',n_t_cal=1,n_t_apply=1)
            with self.assertRaisesRegex(ValueError,'CAL_INPUTS time rows must match'):
                read_reference({'reference':str(path)},self.t[0],self.t[-1],self.f,cfg)

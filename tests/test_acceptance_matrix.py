"""M4: End-to-end acceptance matrix across all 4 calibration paths.

Runs bounded reference -> calibration -> baseline -> resample -> cube (with
validation) through the shared stage engine (M3) and verifies SavedGainRecord
(M2), worker propagation receipts, cube validation, and signal recovery.
"""
import json
import tempfile
import unittest
from pathlib import Path

from astropy.io import fits
import numpy as np

from fastfish.calibration.record import SavedGainRecord
from fastfish.calibration.reference import write_tsys_reference
from fastfish.calibration.spectral_adapter import (
    SpectralCalConfig,
    adapt_spectral_fits,
    write_mode_reference,
)
from fastfish.commands.example import prepare as prepare_example
from fastfish.io.fits_stream import spectral_metadata
from fastfish.processing.settings import defaults, validate_params
from fastfish.processing.stages import run_stage_engine, stage_path
from fastfish.processing.preview import PreviewDataset


def _write_single_dish_fits(path, mjd_start, exposure_s, f0_mhz, df_mhz, data):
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


def _run_full_pipeline(config_path, selection_path, root, params):
    summaries = {}
    for stage in ('reference', 'calibration', 'baseline', 'resample'):
        summaries[stage] = run_stage_engine(config_path, selection_path, root, stage, params)
    summaries['cube'] = run_stage_engine(
        config_path, selection_path, root, 'cube', params, validate=True, teaching=True
    )
    return summaries


class EndToEndAcceptanceMatrix(unittest.TestCase):
    def test_path1_extracted_psrfits_cal_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            session_path = prepare_example(Path(tmp) / 'p1')
            session = json.loads(Path(session_path).read_text(encoding='utf-8'))
            cfg = json.loads(Path(session['config']).read_text(encoding='utf-8'))
            params = validate_params(cfg, defaults(cfg))
            root = Path(session['root'])

            summaries = _run_full_pipeline(session['config'], session['selection'], root, params)
            self.assertEqual(summaries['reference']['worker_backends'], ['numpy/scipy'])
            self.assertTrue(summaries['cube']['validation']['passed'])

            ds = PreviewDataset(session['config'], session['selection'], memory_mib=128)
            cal_dir = stage_path(root, 'calibration', ds, params)
            gain_files = list(cal_dir.rglob('*_calibration.npz'))
            self.assertEqual(len(gain_files), 1)
            rec = SavedGainRecord.from_npz(gain_files[0])
            self.assertFalse(rec.legacy_inferred)
            self.assertEqual(rec.gain_method, 'sci_tsys_gain_transfer')
            self.assertEqual(rec.representation, 'log_polynomial')

    def test_path2_external_tsys_reference_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'p2'
            session_path = prepare_example(root)
            session = json.loads(Path(session_path).read_text(encoding='utf-8'))
            cfg = json.loads(Path(session['config']).read_text(encoding='utf-8'))
            sel = json.loads(Path(session['selection']).read_text(encoding='utf-8'))

            # Build an external temperature reference covering the Sun17 M01 time & frequency range
            with np.load(root / 'pointings.npz') as c:
                mjd = c['mjd'].copy()
            ref_mjd = np.linspace(mjd[0] - 5.0 / 86400.0, mjd[-1] + 5.0 / 86400.0, 12)
            ref_freq_mhz = np.linspace(1404.0, 1437.0, 256)
            tsys_K = np.full((len(ref_mjd), 2, len(ref_freq_mhz)), 22.0, dtype=float)
            tsys_dir = root / 'ext_tsys' / 'Sun17_A_01' / 'M01'
            tsys_dir.mkdir(parents=True, exist_ok=True)
            tsys_path = tsys_dir / 'Tsys.fits'
            write_tsys_reference(tsys_path, ref_mjd, ref_freq_mhz, tsys_K)

            cfg.pop('extracted_cal_root', None)
            cfg['tsys_root'] = str(root / 'ext_tsys')
            cfg['n_t_cal'] = 1
            cfg['n_t_apply'] = 1
            Path(session['config']).write_text(json.dumps(cfg, indent=2), encoding='utf-8')
            sel['items'][0]['reference'] = str(tsys_path)
            Path(session['selection']).write_text(json.dumps(sel, indent=2), encoding='utf-8')

            params = validate_params(cfg, defaults(cfg))
            summaries = _run_full_pipeline(session['config'], session['selection'], root, params)
            self.assertEqual(summaries['calibration']['worker_backends'], ['numpy/scipy'])
            self.assertTrue(summaries['cube']['validation']['passed'])

            ds = PreviewDataset(session['config'], session['selection'], memory_mib=128)
            cal_dir = stage_path(root, 'calibration', ds, params)
            rec = SavedGainRecord.from_npz(next(cal_dir.rglob('*_calibration.npz')))
            self.assertEqual(rec.gain_method, 'sci_tsys_gain_transfer')
            self.assertEqual(rec.representation, 'log_polynomial')

    def _run_direct_cal_path(self, cal_gain_model, expected_rep):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / f'direct_{cal_gain_model}'
            root.mkdir(parents=True, exist_ok=True)
            cadence = 0.50331648
            nrows = 28
            nchan = 4096  # divisible by baseline_fit_bin=128 with >=16 bins per side
            f0 = 1412.0
            df = 16.0 / nchan
            freq_mhz = f0 + df * np.arange(nchan)
            t_start = 59800.0 + np.arange(nrows) * (cadence / 86400.0)
            exp = np.full(nrows, cadence, dtype=float)
            x = np.linspace(-1.0, 1.0, nchan)
            gain = np.stack([300.0 + 8.0 * np.sin(x), 290.0 + 6.0 * np.cos(x)], axis=-1)
            tcal_low = np.stack([1.2 + 0.02 * x, 1.15 - 0.02 * x], axis=-1)
            rest_mhz = 1420.405751768
            line = 2.0 * np.exp(-0.5 * ((freq_mhz - rest_mhz) / 0.12) ** 2)
            sky = np.broadcast_to(22.0 + line[:, None], (nchan, 2))

            raw = np.empty((nrows, nchan, 2), dtype=float)
            for i in range(nrows):
                temp = sky + (tcal_low if i % 2 == 0 else 0.0)
                raw[i] = temp * gain

            raw_fits = root / 'raw_M01_N_0001.fits'
            _write_single_dish_fits(raw_fits, t_start, exp, f0, df, raw)

            # M1: adapt alternating spectral FITS -> PairedCalInput -> Tsys.fits (CAL_INPUTS)
            adapter_cfg = SpectralCalConfig(
                fit_band_mhz=(1412.0, 1428.0),
                coarse_channels=1,
                min_stable_pulses=2,
                transition_guard_s=1.0,
            )
            adapted = adapt_spectral_fits(raw_fits, tcal_by_mode={'low': tcal_low.T}, beam=1, config=adapter_cfg)
            mode_res = adapted.modes['low']
            tsys_dir = root / 'refs' / 'SYN_01' / 'M01'
            tsys_dir.mkdir(parents=True, exist_ok=True)
            tsys_path = tsys_dir / 'Tsys.fits'
            write_mode_reference(mode_res, tsys_path)

            # Write CAL-OFF science rows within ON time support
            interior = (adapted.science_mjd >= mode_res.paired.mjd[0]) & (adapted.science_mjd <= mode_res.paired.mjd[-1])
            sci_ids = adapted.science_row_ids[interior]
            sci_fits = root / 'SYN_01-M01_N_0001.fits'
            _write_single_dish_fits(sci_fits, t_start[sci_ids], exp[sci_ids], f0, df, raw[sci_ids])

            # Small sky track for gridding
            n_sci = len(sci_ids)
            coord_path = root / 'pointings.npz'
            np.savez(
                coord_path,
                mjd=adapted.science_mjd[interior],
                ids=np.arange(n_sci, dtype=int),
                ra=180.0 + np.linspace(0.0, 0.05, n_sci),
                dec=20.0 + np.linspace(0.0, 0.02, n_sci),
                frequency_scale=np.ones(n_sci, dtype=float),
            )

            cfg = dict(
                scans=['SYN_01'],
                beams=['M01'],
                rest_freq_ghz=rest_mhz / 1000.0,
                chunk_rows=16,
                gain_degree=3,
                gain_method='cal_onoff_direct',
                gain_sigma_mhz=0.0,
                cal_gain_model=cal_gain_model,
                n_t_cal=1,
                n_t_apply=1,
                baseline=True,
                protect_kms=250.0,
                local_fit_kms=1000.0,
                alternative_fit_kms=800.0,
                baseline_exclusions_kms=[],
                baseline_components=[dict(function='polynomial', degree=1, range_kms=None)],
                baseline_fit_bin=128,
                spectral_mode='rebin',
                n_b=2,
                n_g=2.0,
                native_fwhm_chan=1.0,
                native_df_hz=df * 1e6,
                velocity_range_kms=[-250.0, 250.0],
                rfi_catalog='packaged',
                rfi_profile=None,
                tsys_root=str(root / 'refs'),
                workers=1,
                pointing_workers=1,
                io_workers=1,
                science_timestamp_reference='start',
            )
            cfg_path = root / 'config.json'
            cfg_path.write_text(json.dumps(cfg, indent=2), encoding='utf-8')
            entry = spectral_metadata(sci_fits)
            sel_path = root / 'selection.json'
            sel_path.write_text(json.dumps(dict(items=[dict(
                scan='SYN_01',
                beam='M01',
                reference=str(tsys_path),
                files=[dict(entry=entry, coordinates=str(coord_path))],
            )]), indent=2), encoding='utf-8')

            params = validate_params(cfg, defaults(cfg))
            summaries = _run_full_pipeline(str(cfg_path), str(sel_path), root, params)
            self.assertEqual(summaries['calibration']['worker_backends'], ['numpy/scipy'])
            self.assertTrue(summaries['cube']['validation']['passed'])

            ds = PreviewDataset(str(cfg_path), str(sel_path), memory_mib=128)
            cal_dir = stage_path(root, 'calibration', ds, params)
            rec = SavedGainRecord.from_npz(next(cal_dir.rglob('*_calibration.npz')))
            self.assertFalse(rec.legacy_inferred)
            self.assertEqual(rec.gain_method, 'cal_onoff_direct')
            self.assertEqual(rec.cal_gain_model, cal_gain_model)
            self.assertEqual(rec.representation, expected_rep)

            # Verify injected 2.0 K H I line peak is recovered in the resampled spectral table
            res_dir = stage_path(root, 'resample', ds, params)
            processed = json.loads((res_dir / 'processed.json').read_text(encoding='utf-8'))
            table_data = np.load(processed[0]['products'][0]['data'])
            self.assertAlmostEqual(float(np.nanmax(table_data)), 2.0, delta=0.15)

    def test_path3_paired_spectral_cal_direct_interpolate_end_to_end(self):
        self._run_direct_cal_path('interpolate', 'sampled_linear')

    def test_path4_paired_spectral_cal_direct_log_cubic_end_to_end(self):
        self._run_direct_cal_path('log_cubic', 'log_cubic')


if __name__ == '__main__':
    unittest.main()

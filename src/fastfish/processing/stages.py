"""Compact restartable batch records for the four interactive processing stages."""
from pathlib import Path
import argparse
import fcntl
import hashlib
import json
import multiprocessing
import os
import time
import traceback
from fastfish.processing.scheduler import memory_map,worker_estimate
import numpy as np
from fastfish.baseline.broad import fit_polarization_baselines, reconstruct_polarization_baselines
from fastfish.calibration.gain import calibrate, reconstruct_calibrated
from fastfish.calibration.record import SavedGainRecord
from fastfish.calibration.direct import gain_settings, gain_model
from fastfish.calibration.inputs import TEMPERATURE, GAIN, CalibrationSeries
from fastfish.processing.preview import PreviewDataset
from fastfish.processing.settings import (
    BASELINE_DEFAULTS, REFERENCE_DEFAULTS, SPECTRAL_DEFAULTS, STAGE_DEPENDENCIES,
)
from fastfish.processing.spectral import output_grid, resample
from fastfish.calibration.extracted import cal_subtraction_enabled, mean_cal_spectrum, read_reference, temperature_interpolator
from fastfish.io.fits_stream import fixed_table,contiguous_rows
from fastfish.processing.pipeline import _auto_header,dump,read,source_hash,grid,combine,validate
from fastfish.rfi.detection import C
from fastfish.baseline.components import fit_components,reconstruct_components
from fastfish.rfi.catalog import load_catalog
from fastfish._paths import DATA_ROOT

_WORKER=None
TEACHING_CUBE_NAME = "Sun17_A_01_M01_teaching"


def fingerprint(stage,ds,params,*,source_sha256=None):
    record = dict(
        input=ds.input_signature,
        source=source_sha256 or source_hash(),
        catalog=ds.catalog_sha256,
        stage=stage,
        gpu=bool(params.get('gpu', ds.cfg.get('gpu', False))),
    )
    record.update({key: params.get(key, default) for key, default in REFERENCE_DEFAULTS.items()})
    method, sigma = gain_settings(dict(ds.cfg, **params))
    if method != 'sci_tsys_gain_transfer' or sigma:
        record.update(gain_method=method, gain_sigma_mhz=sigma)
        if method == 'cal_onoff_direct':
            record['cal_gain_model'] = gain_model(dict(ds.cfg, **params))
    if cal_subtraction_enabled(dict(ds.cfg, **params)):
        record['remove_crafts_cal'] = True
    if stage == 'calibration':
        # RFI identification inside calibrate() depends on this width too.
        # Keep default-width historical receipts compatible; nondefault widths
        # must no longer share a calibration fingerprint with the default.
        protected_width = float(params.get('protect_kms', ds.cfg.get('protect_kms', 250.)))
        if protected_width != 250.:
            record['gain_protect_kms'] = protected_width
    if stage in ('baseline', 'resample', 'cube'):
        record['baseline'] = {key: params[key] for key in BASELINE_DEFAULTS if key != 'baseline_exclusions_kms'}
        record['baseline']['baseline_exclusions_kms'] = params.get('baseline_exclusions_kms', [])
        record['baseline']['baseline_components'] = params.get('baseline_components')
    if stage in ('resample', 'cube'):
        record['spectral'] = {key: params[key] for key in SPECTRAL_DEFAULTS}
    if stage == 'cube' and params.get('cube_cell_arcmin') is not None:
        record['cube_cell_arcmin'] = params['cube_cell_arcmin']
    return hashlib.sha256(json.dumps(record,sort_keys=True).encode()).hexdigest()


def stage_path(root, stage, ds, params, *, source_sha256=None):
    identifier = fingerprint(stage, ds, params, source_sha256=source_sha256)
    return Path(root) / 'stages' / stage / identifier[:16]


def cube_table_path(root, ds, params):
    """Resolve a complete table, allowing only explicitly verified source pairs."""
    current_source = source_hash()
    receipt = DATA_ROOT / 'cube_table_compatibility.txt'
    compatible_sources = []
    if receipt.is_file():
        for line in receipt.read_text().splitlines():
            prior, verified = line.split()
            if verified == current_source:
                compatible_sources.append(prior)
    for source in (current_source, *compatible_sources):
        fingerprint_id = fingerprint('resample', ds, params, source_sha256=source)
        folder = Path(root) / 'stages' / 'resample' / fingerprint_id[:16]
        if all((folder / name).is_file() for name in ('summary.json', 'processed.json')):
            if read(folder / 'summary.json').get('fingerprint') == fingerprint_id:
                return folder, source
    raise ValueError('Complete table run first with these settings and a compatible source version')


def init_worker(config,selection,params,root,stage):
    global _WORKER
    ds=PreviewDataset(config,selection,memory_mib=128)
    _WORKER=(ds,params,Path(root),stage)


def _groups(ds):
    groups={}
    for fi,ctx in enumerate(ds.files):groups.setdefault((ctx['scan'],ctx['beam']),[]).append(fi)
    return groups


def _reference_files(dataset, group, cfg, output):
    first = group[0]
    times = [dataset.files[index]['coords']['mjd'][[0, -1]] for index in group]
    bounds = np.concatenate(times)
    reference = read_reference(dataset.files[first], bounds.min(), bounds.max(), dataset.frequency(first), cfg)
    fields = ('mjd', 'frequency_ghz', 'smoothed', 'cal_frequency_ghz', 'mean_cal_K', 'gain')
    reference_path = output / 'temperature_reference.npz'
    provenance_path = output / 'reference_provenance.json'
    series = CalibrationSeries.from_reference(reference)
    payload = {key: reference[key] for key in fields if key in reference}
    payload.update(series.metadata())
    np.savez_compressed(reference_path, **payload)
    dump(provenance_path, reference['info'])
    return [str(reference_path), str(provenance_path)]


def _native_chunks(context, chunk_rows):
    """Yield selected row slices and native counts with shape (row, channel, AA/BB)."""
    rows = context['coords']['ids']
    sequential = contiguous_rows(rows)
    with fixed_table(context['entry']['path'], random_access=not sequential, sequential_access=sequential) as (table, _):
        for start in range(0, len(rows), chunk_rows):
            selected = slice(start, min(start + chunk_rows, len(rows)))
            yield selected, table['DATA'][rows[selected], :, :2].astype(float)


def _load_reference(folder, cfg):
    with np.load(folder / 'temperature_reference.npz') as record:
        reference = {key: record[key] for key in record.files}
    series = CalibrationSeries.from_reference(reference)
    expected = GAIN if gain_settings(cfg)[0] == 'cal_onoff_direct' else TEMPERATURE
    if series.kind != expected:
        raise ValueError('Saved reference has a different gain method / calibration quantity')
    reference.update(series.metadata())
    if ('mean_cal_K' in reference) != cal_subtraction_enabled(cfg):
        raise ValueError('Saved temperature reference has a different CAL subtraction setting')
    return reference


def _calibrate_file(dataset, index, cfg, reference, interpolate, output):
    context = dataset.files[index]
    times = context['coords']['mjd']
    frequency = dataset.frequency(index)
    scales = dataset.scales(index)
    priors = dataset.priors[context['scan']]
    coefficients, masks = [], []
    for selected, counts in _native_chunks(context, cfg['chunk_rows']):
        fit = calibrate(
            counts, frequency, interpolate(times[selected]), reference['frequency_ghz'],
            scales[selected], priors, cfg, compact=True,
        )
        coefficients.append(fit['coefficients'])
        edges = fit['reference_edges_ghz']
        masks.append(dict(start=selected.start, stop=selected.stop,
                          intervals=fit['intervals'], tracks=fit['tracks']))

    mean_cal_K = mean_cal_spectrum(reference, frequency)
    gain_record = SavedGainRecord.from_fit(
        np.concatenate(coefficients),
        edges,
        cfg,
        frequency_scale=scales,
        mean_cal_K=mean_cal_K,
    )
    stem = Path(context['entry']['path']).stem
    gain_path = output / (stem + '_calibration.npz')
    mask_path = output / (stem + '_intervals.json')
    gain_record.save_npz(gain_path)
    dump(mask_path, masks)
    return [str(gain_path), str(mask_path)]


def _calibrated_chunks(dataset, index, context, frequency, cfg, calibration):
    stem = Path(context['entry']['path']).stem
    gain_record = SavedGainRecord.from_npz(calibration / (stem + '_calibration.npz'))
    gain_record.validate_against_cfg(cfg, expect_mean_cal=cal_subtraction_enabled(cfg))
    scales = gain_record.frequency_scale.copy() if gain_record.frequency_scale is not None else dataset.scales(index)
    masks = read(calibration / (stem + '_intervals.json'))
    for chunk, (selected, counts) in enumerate(_native_chunks(context, cfg['chunk_rows'])):
        temperature = gain_record.reconstruct(counts, frequency, selected, cfg)
        yield chunk, selected, temperature, scales[selected], masks[chunk]['intervals']


def _fit_file_baseline(dataset, index, cfg, calibration, output):
    context = dataset.files[index]
    frequency = dataset.frequency(index)
    stem = Path(context['entry']['path']).stem
    ordered = cfg.get('baseline_components') is not None
    reports, component_records, periods = [], [], []
    coefficient_names = ('global_coeff', 'local_coeff', 'alternative_coeff')
    coefficients = {key: [] for key in coefficient_names}
    for _, _, temperature, scales, intervals in _calibrated_chunks(dataset, index, context, frequency, cfg, calibration):
        if ordered:
            components, report = fit_components(temperature, frequency, scales, intervals, cfg)
            component_records.append(json.dumps(components))
        else:
            fit = fit_polarization_baselines(
                temperature, frequency, scales, intervals, cfg, sensitivity=True, compact=True,
            )
            report = fit['report']
            for key in coefficient_names:
                coefficients[key].append(fit[key])
            periods.append([report['polarizations'][polarization]['period_MHz'] for polarization in ('AA', 'BB')])
        reports.append(report)

    if ordered:
        arrays = dict(component_records_json=np.asarray(component_records), baseline_mode='ordered_components')
    else:
        arrays = {key: np.concatenate(values) for key, values in coefficients.items()}
        arrays.update(period_MHz=periods, baseline_mode='per_polarization')
    baseline_path = output / (stem + '_baseline.npz')
    report_path = output / (stem + '_fit_reports.json')
    np.savez_compressed(baseline_path, **arrays)
    dump(report_path, reports)
    return [str(baseline_path), str(report_path)]


def _resample_file(dataset, index, cfg, calibration, baseline, output):
    context = dataset.files[index]
    frequency = dataset.frequency(index)
    output_frequency = output_grid(cfg)
    stem = Path(context['entry']['path']).stem
    baseline_path = baseline / (stem + '_baseline.npz')
    with np.load(baseline_path) as record:
        coefficients = {key: record[key] for key in record.files}
    shape = (len(context['coords']['ids']), len(output_frequency))
    fields = ('data', 'delta', 'rfi')
    if cfg.get('baseline_components') is not None:
        fields += ('sensitivity_missing',)
    product = {key: str(output / (stem + '_' + key + '.npy')) for key in fields}
    product['coordinates'] = context['coordinates']
    buffers = {
        key: np.lib.format.open_memmap(product[key], mode='w+', dtype='float32', shape=shape)
        for key in fields
    }
    for chunk, selected, temperature, scales, intervals in _calibrated_chunks(dataset, index, context, frequency, cfg, calibration):
        if 'component_records_json' in coefficients:
            components = json.loads(str(coefficients['component_records_json'][chunk]))
            corrected, _ = reconstruct_components(temperature, frequency, scales, cfg, components)
            residual = corrected.mean(axis=2)
            delta = np.zeros_like(residual)
            buffers['sensitivity_missing'][selected] = 1.
        else:
            residual, delta = reconstruct_polarization_baselines(
                temperature, frequency, scales,
                coefficients['global_coeff'][selected], coefficients['local_coeff'][selected],
                coefficients['period_MHz'][chunk], cfg, coefficients['alternative_coeff'][selected],
            )
        values, fraction = resample(residual, frequency, scales, intervals, cfg, output_frequency)
        buffers['data'][selected] = values
        buffers['rfi'][selected] = fraction
        buffers['delta'][selected] = resample(delta, frequency, scales, intervals, cfg, output_frequency)[0]
    for array in buffers.values():
        array.flush()
    return [product[key] for key in fields], product


def run_group(key):
    dataset, params, root, stage = _WORKER
    cfg = dict(dataset.cfg, **params)
    scan, beam = key
    group = _groups(dataset)[(scan, beam)]
    output = stage_path(root, stage, dataset, params) / scan / beam
    output.mkdir(parents=True, exist_ok=True)
    done = output / 'done.json'
    if done.exists():
        record = read(done)
        if all(Path(path).is_file() for path in record['outputs']) and all(
            Path(path).is_file() for product in record.get('products', []) for path in product.values()
        ):
            return record

    outputs, products = [], []
    if stage == 'reference':
        outputs = _reference_files(dataset, group, cfg, output)
    else:
        if stage == 'calibration':
            folder = stage_path(root, 'reference', dataset, params) / scan / beam
            reference = _load_reference(folder, cfg)
            interpolate = temperature_interpolator(reference)
        else:
            calibration = stage_path(root, 'calibration', dataset, params) / scan / beam
        if stage == 'resample':
            baseline = stage_path(root, 'baseline', dataset, params) / scan / beam

        for index in group:
            if stage == 'calibration':
                outputs.extend(_calibrate_file(dataset, index, cfg, reference, interpolate, output))
            elif stage == 'baseline':
                outputs.extend(_fit_file_baseline(dataset, index, cfg, calibration, output))
            else:
                paths, product = _resample_file(dataset, index, cfg, calibration, baseline, output)
                outputs.extend(paths)
                products.append(product)
            path = dataset.files[index]['entry']['path']
            print(stage, scan, beam, Path(path).stem, len(dataset.files[index]['coords']['ids']), flush=True)
    from fastfish.acceleration.runtime import info as _compute_info
    record = dict(
        scan=scan, beam=beam, rows=sum(len(dataset.files[index]['coords']['ids']) for index in group),
        outputs=outputs, products=products, stage=stage, fingerprint=fingerprint(stage, dataset, params),
        worker=dict(
            pid=os.getpid(),
            compute=_compute_info(cfg),
            gain_method=gain_settings(cfg)[0],
            cal_gain_model=gain_model(cfg),
            gpu=bool(cfg.get('gpu', False)),
        ),
    )
    dump(done, record)
    return record


def run_batch(recipe_path):
    recipe=read(recipe_path);root=Path(recipe['root']);root.mkdir(parents=True,exist_ok=True)
    ds=PreviewDataset(recipe['config'],recipe['selection'],memory_mib=128);params=recipe['params'];stage=recipe['stage']
    if ds.catalog_sha256!=recipe['catalog_sha256'] or source_hash()!=recipe['source_sha256']:
        raise ValueError('Source/catalog changed since preview; reopen the app before running')
    out=stage_path(root,stage,ds,params);out.mkdir(parents=True,exist_ok=True)
    with (root/'.batch.lock').open('a+') as lock:
        fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        dump(out/'recipe.json',recipe)
        catalog=load_catalog(ds.cfg.get('rfi_catalog','packaged'),ds.config_path.parent);dump(out/'rfi_catalog_snapshot.json',catalog)
        started=time.time()
        try:
            if stage=='cube':
                previous, table_source = cube_table_path(root, ds, params)
                cfg = dict(ds.cfg, **params, config_sha256=fingerprint(stage, ds, params))
                selection = dict(ds.selection, output_freq_ghz=output_grid(cfg).tolist())
                cell = params.get('cube_cell_arcmin')
                teaching = recipe.get('teaching_example', False)
                if teaching:
                    cfg.update(teaching_example=True, name=TEACHING_CUBE_NAME,
                               grid_row_block=256, grid_channel_block=64)
                    selection['spectra'] = len(ds.ra)
                    if cell is None:
                        cell = 0.5
                if cell is not None:
                    selection['header'] = _auto_header(
                        ds.ra, ds.dec, cell, frame=cfg.get('coordinate_frame', 'icrs')
                    )
                dump(out/'selection.json',selection)
                dump(out/'processed.json',read(previous/'processed.json'))
                dump(out/'table_source.json', dict(path=str(previous), source_sha256=table_source))
                if cfg.get('baseline_components') is not None:cfg['sensitivity_missing_diagnostic']=True
                dump(root/'status.json',dict(stage=stage,state='running',phase='scan gridding',output=str(out)))
                grid(cfg,out)
                dump(root/'status.json',dict(stage=stage,state='running',phase='combination',output=str(out)))
                result=combine(cfg,out)
                result['table_source_sha256'] = table_source
                result['cube_cell_arcmin'] = cell
                if teaching:
                    result['teaching_example'] = True
                from fastfish.acceleration.runtime import info
                result['compute']=info(cfg)
                if recipe.get('validate',False):
                    dump(root/'status.json',dict(stage=stage,state='running',phase='validation',output=str(out)))
                    result['validation']=validate(cfg,out)
                dump(out/'summary.json',result)
            else:
                dependency = STAGE_DEPENDENCIES.get(stage)
                if dependency and not (stage_path(root,dependency,ds,params)/'summary.json').exists():
                    raise ValueError('Run all '+dependency+' first with these same parameters')
                keys=list(_groups(ds));results=[]
                def completed(result,number,total):
                    dump(root/'status.json',dict(stage=stage,state='running',completed=number,total=total,output=str(out),scheduler=str(out/'scheduler.json')))
                results=memory_map(run_group,keys,dict(ds.cfg,**params),stage,
                    worker_estimate(ds.cfg,stage,channels=max(ctx['entry']['channels'] for ctx in ds.files)),
                    initializer=init_worker,initargs=(str(ds.config_path),str(ds.selection_path),params,str(root),stage),
                    status_path=out/'scheduler.json',on_result=completed)
                results.sort(key=lambda x:(x['scan'],x['beam']))
                from fastfish.acceleration.runtime import info
                worker_backends = sorted({
                    r.get('worker', {}).get('compute', {}).get('backend', 'unknown')
                    for r in results
                })
                worker_pids = sorted({
                    r['worker']['pid'] for r in results if isinstance(r.get('worker'), dict) and 'pid' in r['worker']
                })
                result=dict(
                    compute=info(dict(ds.cfg,**params)),
                    worker_backends=worker_backends,
                    worker_pids=worker_pids,
                    stage=stage,
                    scan_beams=len(results),
                    spectra=sum(x['rows'] for x in results),
                    seconds=time.time()-started,
                    fingerprint=fingerprint(stage,ds,params),
                )
                if stage=='resample':dump(out/'processed.json',results)
                dump(out/'summary.json',result)
            dump(root/'status.json',dict(stage=stage,state='complete',output=str(out),summary=result))
            print('COMPLETE',json.dumps(result),flush=True)
        except Exception as e:
            dump(root/'status.json',dict(stage=stage,state='failed',error=str(e),output=str(out)))
            raise


def run_stage_engine(config_path, selection_path, root, stage, params=None, *, validate=False, teaching=False):
    """Unified synchronous entry point to run one stage via the shared stage engine."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    ds = PreviewDataset(config_path, selection_path, memory_mib=128)
    merged_params = dict(params or {})
    recipe_dir = root / 'jobs'
    recipe_dir.mkdir(parents=True, exist_ok=True)
    recipe_path = recipe_dir / f'{stage}_{int(time.time() * 1000)}.json'
    recipe = dict(
        config=str(Path(config_path).resolve()),
        selection=str(Path(selection_path).resolve()),
        root=str(root.resolve()),
        stage=stage,
        params=merged_params,
        validate=bool(validate),
        teaching_example=bool(teaching),
        catalog_sha256=ds.catalog_sha256,
        source_sha256=source_hash(),
    )
    dump(recipe_path, recipe)
    run_batch(recipe_path)
    out = stage_path(root, stage, ds, merged_params)
    return read(out / 'summary.json')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--recipe',required=True);args=p.parse_args();run_batch(args.recipe)

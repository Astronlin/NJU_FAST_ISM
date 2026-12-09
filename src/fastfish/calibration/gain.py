"""Fit and apply SCI gain on native channels in AA/BB order."""
import numpy as np

from fastfish.processing.spectral import frequency_gain
from fastfish.calibration.direct import gain_settings, gain_model
from fastfish.calibration.curve import log_cubic_gain
from scipy.interpolate import interp1d
from fastfish.rfi.detection import C, track_intervals


def calibrate(raw, f, reference, cf, scales, priors, cfg, compact=False, *, mean_cal_K=None, diagnostics=False):
    """Fit the SCI gain and optionally return the calibrated native AA/BB spectra."""
    anchor_power = raw.mean(axis=(0, 2)).reshape(-1, 128).mean(axis=1)
    anchor_frequency = f.reshape(-1, 128).mean(axis=1)
    rest = cfg['rest_freq_ghz']
    intervals, tracks = track_intervals(
        anchor_power, anchor_frequency, priors, float(np.median(scales)), rest,
        protect=float(cfg.get('protect_kms', 250.)), catalog=cfg.get('rfi_catalog', 'packaged'),
    )
    excluded = [((1 - 700 / C) * rest, (1 + 700 / C) * rest)]
    excluded.extend((lower / 1000, upper / 1000) for lower, upper in intervals)
    gpu = cfg.get('gpu', False)
    if gain_settings(cfg)[0] == 'cal_onoff_direct':
        samples = reference.transpose(0, 2, 1)
        model = gain_model(cfg)
        details = log_cubic_gain(samples, cf, f, excluded, rest) if model == 'log_cubic' else dict(
            coefficients=samples, reference_edges_ghz=cf, anchor_frequency_ghz=cf, candidate_gain=samples,
            used_anchors=np.ones_like(samples, dtype=bool), eligible_channels=np.ones(len(cf), dtype=bool),
            used_anchors_available=True)
        result = dict(coefficients=details['coefficients'], reference_edges_ghz=details['reference_edges_ghz'],
                      intervals=intervals, tracks=tracks, gain_method='cal_onoff_direct', cal_gain_model=model)
        if diagnostics:
            result['gain_diagnostics'] = details
        if compact:
            return result
        temperature = reconstruct_calibrated(raw, f, result['coefficients'], result['reference_edges_ghz'], cfg)
        return dict(result, pol=temperature, average=temperature.mean(axis=2))
    gain, details = frequency_gain(
        raw, f, reference, cf, excluded_ranges=excluded, degree=cfg['gain_degree'],
        return_coefficients=True, evaluate=not compact and not gpu, gpu_cfg=cfg, diagnostics=diagnostics,
    )
    result = dict(coefficients=details['coefficients'],
                  reference_edges_ghz=details['reference_edges_ghz'], intervals=intervals, tracks=tracks)
    if diagnostics:
        result['gain_diagnostics'] = details
    if compact:
        return result
    if gpu:
        temperature = reconstruct_calibrated(raw, f, result['coefficients'], result['reference_edges_ghz'], cfg)
    else:
        temperature = raw / gain
    if mean_cal_K is not None:
        temperature -= mean_cal_K
    return dict(result, pol=temperature, average=temperature.mean(axis=2))


def reconstruct_calibrated(raw, f, coefficients, reference_edges, cfg=None, *, mean_cal_K=None):
    """Apply saved gain coefficients to counts with shape (row, frequency, AA/BB)."""
    direct = gain_settings(cfg or {})[0] == 'cal_onoff_direct'
    if direct and gain_model(cfg or {}) == 'interpolate':
        # Equivalent FITS frequency formulas can differ by a few float64 ULPs.
        tolerance = 8*np.finfo(float).eps*max(1., abs(reference_edges[0]), abs(reference_edges[-1]))
        if f[0] < reference_edges[0]-tolerance or f[-1] > reference_edges[-1]+tolerance:
            raise ValueError('Direct gain does not cover science frequency centers')
        centers = np.clip(f, reference_edges[0], reference_edges[-1])
        gain = interp1d(reference_edges, coefficients, axis=1, bounds_error=True)(centers)
        if not np.isfinite(gain).all() or np.any(gain <= 0):
            raise ValueError('Direct gain must remain positive and finite on science channels')
        temperature = raw / gain
    elif cfg and cfg.get('gpu', False) and not direct:
        from fastfish.acceleration.numerics import calibrated
        temperature = calibrated(raw, f, coefficients, reference_edges, cfg)
    else:
        normalized_frequency = (f - (f[0] + f[-1]) / 2) / ((f[-1] - f[0]) / 2)
        log_gain = np.polynomial.polynomial.polyval(normalized_frequency, coefficients.transpose(2, 0, 1))
        gain = np.exp(log_gain).transpose(0, 2, 1)
        tolerance = 8*np.finfo(float).eps*max(1., abs(reference_edges[0]), abs(reference_edges[-1])) if direct else 0.
        supported = (f >= reference_edges[0]-tolerance) & (f <= reference_edges[1]+tolerance)
        if direct and (not supported.all() or not np.isfinite(gain).all() or np.any(gain <= 0)):
            raise ValueError('Log-cubic CAL gain must be positive and finite across all science channels')
        gain[:, ~supported, :] = np.nan
        temperature = raw / gain
    if mean_cal_K is not None:
        temperature -= mean_cal_K
    return temperature

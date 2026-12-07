"""Fit and apply SCI gain on native channels in AA/BB order."""
import numpy as np

from fastfish.processing.spectral import frequency_gain
from fastfish.rfi.detection import C, track_intervals


def calibrate(raw, f, reference, cf, scales, priors, cfg, compact=False, *, mean_cal_K=None):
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
    gain, details = frequency_gain(
        raw, f, reference, cf, excluded_ranges=excluded, degree=cfg['gain_degree'],
        return_coefficients=True, evaluate=not compact and not gpu, gpu_cfg=cfg,
    )
    result = dict(coefficients=details['coefficients'],
                  reference_edges_ghz=details['reference_edges_ghz'], intervals=intervals, tracks=tracks)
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
    if cfg and cfg.get('gpu', False):
        from fastfish.acceleration.numerics import calibrated
        temperature = calibrated(raw, f, coefficients, reference_edges, cfg)
    else:
        normalized_frequency = (f - (f[0] + f[-1]) / 2) / ((f[-1] - f[0]) / 2)
        log_gain = np.polynomial.polynomial.polyval(normalized_frequency, coefficients.transpose(2, 0, 1))
        gain = np.exp(log_gain).transpose(0, 2, 1)
        supported = (f >= reference_edges[0]) & (f <= reference_edges[1])
        gain[:, ~supported, :] = np.nan
        temperature = raw / gain
    if mean_cal_K is not None:
        temperature -= mean_cal_K
    return temperature

"""Processing defaults, validated session settings and stage dependencies."""
import numpy as np

from fastfish.acceleration.runtime import options
from fastfish.baseline.components import default_components, normalize_components
from fastfish.baseline.windows import normalize_windows
from fastfish.calibration.extracted import cal_subtraction_enabled
from fastfish.calibration.direct import GAIN_DEFAULTS, gain_settings
from fastfish.calibration.reference import REFERENCE_DEFAULTS, smoothing_rows
from fastfish.processing.spectral import output_grid


BASELINE_DEFAULTS = {
    'baseline': True,
    'protect_kms': 250.,
    'local_fit_kms': 1500.,
    'baseline_exclusions_kms': (),
}
SPECTRAL_DEFAULTS = {
    'spectral_mode': 'rebin',
    'n_b': 2,
    'n_g': 2.,
    'native_fwhm_chan': 1.,
    'velocity_range_kms': (-250., 250.),
}
PROJECT_SETUP_KEYS = (
    'tcal_path', 'tsys_root', 'full_cabin', 'coordinate_frame',
    'workers', 'io_workers', 'pointing_workers',
)
STAGE_DEPENDENCIES = {
    'calibration': 'reference',
    'baseline': 'calibration',
    'resample': 'baseline',
    'cube': 'resample',
}
STAGE_PARAMS = {
    'reference': (*GAIN_DEFAULTS, *REFERENCE_DEFAULTS, 'remove_crafts_cal', 'gpu'),
    'calibration': (*GAIN_DEFAULTS, *REFERENCE_DEFAULTS, 'gpu'),
    'baseline': ('baseline', 'baseline_components', 'protect_kms', 'baseline_exclusions_kms', 'gpu'),
    'resample': (*SPECTRAL_DEFAULTS, 'gpu'),
    'cube': ('gpu',),
}


def processing_defaults():
    """Defaults for a new observation project."""
    return dict(
        **GAIN_DEFAULTS,
        **REFERENCE_DEFAULTS,
        **dict(BASELINE_DEFAULTS, baseline_exclusions_kms=[]),
        **dict(SPECTRAL_DEFAULTS, velocity_range_kms=list(SPECTRAL_DEFAULTS['velocity_range_kms'])),
        rest_freq_ghz=1.420405751768, native_df_hz=476.837158203125,
        coordinate_frame='icrs', alternative_fit_kms=1000., gain_degree=3,
        chunk_rows=32, grid_channel_block=64, grid_row_block=256, workers=64, io_workers=4,
        pixel_arcmin=1., spatial_margin_pixels=1.910974050648043,
        science_timestamp_reference='start', rfi_catalog='packaged', rfi_profile=None,
    )


def defaults(cfg):
    """Read effective user-facing defaults from an observation configuration."""
    settings = {
        key: cfg.get(key, default)
        for group in (GAIN_DEFAULTS, REFERENCE_DEFAULTS, BASELINE_DEFAULTS, SPECTRAL_DEFAULTS)
        for key, default in group.items()
    }
    settings['n_t_apply'] = cfg.get('n_t_apply', cfg.get('n_t', REFERENCE_DEFAULTS['n_t_apply']))
    settings['gpu'] = cfg.get('gpu', False)
    settings['remove_crafts_cal'] = cal_subtraction_enabled(cfg)
    settings['baseline_components'] = default_components(cfg)
    return settings


def validate_params(cfg, params):
    settings = dict(params)
    for key, value in GAIN_DEFAULTS.items():
        settings.setdefault(key, cfg.get(key, value))
    method, sigma = gain_settings(settings)
    if method == 'cal_onoff_direct' and settings.get('gpu', cfg.get('gpu', False)):
        raise ValueError('Direct CAL gain currently runs on CPU; set gpu false')
    settings['gain_sigma_mhz'] = sigma
    if method == 'cal_onoff_direct' and (not cfg.get('tsys_root') or settings.get('remove_crafts_cal', cfg.get('remove_crafts_cal', False))):
        raise ValueError('Direct gain requires tsys_root with paired CAL_INPUTS, CAL-OFF science, and remove_crafts_cal=false')
    settings.setdefault('gpu', cfg.get('gpu', False))
    settings.setdefault('remove_crafts_cal', cal_subtraction_enabled(cfg))
    if cal_subtraction_enabled(settings) and (
        cfg.get('tsys_root') or not (cfg.get('extracted_cal_root') and cfg.get('tcal_path'))
    ):
        raise ValueError('remove_crafts_cal requires extracted CRAFTS CAL and its Tcal file')
    options(dict(cfg, **settings))

    default_baseline = default_components(dict(cfg, **settings))
    settings['baseline_components'] = normalize_components(
        settings.get('baseline_components', default_baseline)
    )
    for key in REFERENCE_DEFAULTS:
        settings[key] = smoothing_rows(settings[key])
    limit = cfg.get('reference_context_max_rows')
    if limit is not None and max(settings[key] for key in REFERENCE_DEFAULTS) > int(limit):
        raise ValueError(
            'This extracted reference supports smoothing windows up to %d timestamps; '
            'obtain more CAL context for larger windows' % int(limit)
        )
    if not isinstance(settings['baseline'], bool):
        raise ValueError('baseline must be true or false')
    protected_width = settings['protect_kms']
    if not np.isfinite(protected_width) or protected_width < 0:
        raise ValueError('Protected H I half-width must be finite and nonnegative')
    settings['baseline_exclusions_kms'] = normalize_windows(settings['baseline_exclusions_kms'])

    if settings['spectral_mode'] not in ('rebin', 'gaussian'):
        raise ValueError('spectral_mode must be rebin or gaussian')
    rebin = settings['n_b']
    if int(rebin) != rebin or rebin < 1:
        raise ValueError('n_b must be a positive integer')
    target_width = settings['n_g']
    native_width = settings['native_fwhm_chan']
    if not np.isfinite([target_width, native_width]).all() or native_width <= 0 or target_width < native_width:
        raise ValueError('Invalid Gaussian widths')
    settings['n_b'] = int(rebin)
    for key in ('protect_kms', 'local_fit_kms', 'n_g', 'native_fwhm_chan'):
        settings[key] = float(settings[key])
    settings['velocity_range_kms'] = list(map(float, settings['velocity_range_kms']))
    output_grid(dict(cfg, **settings))
    return settings

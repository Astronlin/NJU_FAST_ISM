"""Direct diode gain for explicitly paired, exposure-normalized CAL samples.

Arrays use (time, AA/BB, frequency). Pairing and diode timing belong to the
acquisition adapter; these equations do not depend on the scan pattern.
"""
import argparse
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from fastfish.calibration.reference import reference_data, write_tsys_reference, smooth_temperature_reference
from fastfish.io.fits_stream import fixed_table
from fastfish.calibration.inputs import (GAIN, PairedCalInput, declare_reference,
    validate_axes, write_fits_contract, validate_fits_contract)

GAIN_DEFAULTS = {'gain_method': 'sci_tsys_gain_transfer', 'gain_sigma_mhz': 0.0,
                 'cal_gain_model': 'interpolate'}


def gain_model(cfg):
    model = cfg.get('cal_gain_model', 'interpolate')
    if model not in ('interpolate', 'log_cubic'):
        raise ValueError('cal_gain_model must be interpolate or log_cubic')
    return model

GAIN_METHODS = ('sci_tsys_gain_transfer', 'cal_onoff_direct')


def gain_settings(cfg):
    gain_model(cfg)
    method = cfg.get('gain_method', GAIN_DEFAULTS['gain_method'])
    sigma = cfg.get('gain_sigma_mhz', 0.0)
    if method not in GAIN_METHODS:
        raise ValueError('gain_method must be ' + ' or '.join(GAIN_METHODS))
    if isinstance(sigma, bool) or not np.isscalar(sigma) or not np.isfinite(float(sigma)) or float(sigma) < 0:
        raise ValueError('gain_sigma_mhz must be finite and nonnegative (Gaussian sigma in MHz; 0 disables smoothing)')
    return method, float(sigma)


def direct_gain(delta, tcal, frequency_mhz, sigma_mhz=0.):
    """G = smooth(P_ON - P_OFF) / smooth(Tcal), in counts/K.

    Both inputs must be finite and Tcal strictly positive. Invalid channels
    require an explicit acquisition-level mask/repair before this operation.
    No spike repair or spectral-feature rejection is inferred here.
    """
    delta = np.asarray(delta, dtype=float)
    tcal = np.broadcast_to(np.asarray(tcal, dtype=float), delta.shape)
    frequency = np.asarray(frequency_mhz, dtype=float)
    if frequency.ndim != 1 or len(frequency) < 2 or not np.isfinite(frequency).all():
        raise ValueError('Direct gain needs finite frequency centers')
    step = np.diff(frequency)
    if np.any(step <= 0) or not np.allclose(step, step[0], rtol=1e-8, atol=1e-10):
        raise ValueError('Direct gain needs an increasing uniform MHz frequency grid')
    if delta.ndim != 3 or delta.shape[1:] != (2, len(frequency)):
        raise ValueError('CAL arrays must have shape (time, 2, frequency), AA then BB')
    if not np.isfinite(delta).all() or not np.isfinite(tcal).all() or np.any(tcal <= 0):
        raise ValueError('Direct gain requires finite CAL differences and positive Tcal')
    _, sigma_mhz = gain_settings({'gain_method': 'cal_onoff_direct', 'gain_sigma_mhz': sigma_mhz})
    if sigma_mhz:
        delta = gaussian_filter1d(delta, sigma_mhz / step[0], axis=-1, mode='nearest')
        tcal = gaussian_filter1d(tcal, sigma_mhz / step[0], axis=-1, mode='nearest')
    gain = delta / tcal
    if np.any(gain <= 0) or not np.isfinite(gain).all():
        raise ValueError('Nonpositive/nonfinite direct gain; inspect CAL pairs before calibration')
    return gain


def write_cal_reference(path, mjd, frequency_mhz, on, off, tcal_K):
    """Save matched CAL pairs as Tsys.fits plus lossless float64 gain inputs.

    ON and OFF must already share count normalization and integration scale.
    OFF must be evaluated at the ON time (e.g. bracketed adjacent OFFs).
    Tcal is the diode temperature for the selected feed and polarizations.
    Science selection remains the caller's responsibility; use CAL-OFF rows.
    """
    on, off = np.asarray(on, dtype=float), np.asarray(off, dtype=float)
    PairedCalInput(np.asarray(mjd), np.asarray(frequency_mhz)/1000, on, off, np.asarray(tcal_K))
    delta = on - off
    tcal = np.broadcast_to(np.asarray(tcal_K, dtype=float), delta.shape)
    gain = direct_gain(delta, tcal, frequency_mhz)
    temperature_K = off / gain
    write_tsys_reference(path, mjd, frequency_mhz, temperature_K)
    channels = len(frequency_mhz)
    columns = [fits.Column(name=name, format=f'{2*channels}D', dim=f'({channels},2)', unit=unit, array=data)
               for name, unit, data in [('CAL_DELTA', 'count', delta), ('CAL_OFF', 'count', off), ('TCAL', 'K', tcal)]]
    with fits.open(path, mode='append') as hdus:
        hdus.append(fits.BinTableHDU.from_columns(columns, name='CAL_INPUTS'))
        hdus[3].header['PAIRING'] = 'EXPLICIT'
        write_fits_contract(hdus[3].header, 'paired_cal')
        hdus.flush()


def read_direct_reference(path, tmin, tmax, science_freq, cfg):
    # Read the full reference frequency band so smoothing is independent of
    # the science crop. Time context and diagnostics reuse the bounded reader.
    with fits.open(path, memmap=True) as hdus:
        header = hdus[0].header
        frequency = (header['OBSFREQ'] - header['OBSBW']/2 + np.arange(header['OBSNCHAN'])*hdus[1].header['CHAN_BW'])
        if 'CAL_INPUTS' not in hdus:
            raise ValueError('cal_onoff_direct requires paired CAL_INPUTS in Tsys.fits; ordinary Tsys alone cannot recover diode gain')
    pack = reference_data(path, tmin, tmax, frequency/1000, n_t=1,
                          context_rows=cfg.get('n_t_cal', 10)+cfg.get('n_t_apply', 10))
    a, b = pack['info']['time_slice']
    with fixed_table(path, extension=3, random_access=True) as (table, hdus):
        if len(table) != pack['info']['full_rows']:
            raise ValueError('CAL_INPUTS time rows must match TSYS time rows')
        pair_header = hdus[3].header
        declared_pair_contract = validate_fits_contract(pair_header, 'paired_cal')
        if pair_header.get('PAIRING', 'EXPLICIT') != 'EXPLICIT':
            raise ValueError('CAL_INPUTS must declare explicit ON/OFF pairing')
        for name, unit in (('CAL_DELTA', 'count'), ('CAL_OFF', 'count'), ('TCAL', 'K')):
            if name not in table.dtype.names:
                raise ValueError('CAL_INPUTS missing required quantity: ' + name)
            declared_unit = hdus[3].columns[name].unit
            if declared_unit and declared_unit.strip() != unit:
                raise ValueError('CAL_INPUTS ' + name + ' must be in ' + unit)
        delta = table['CAL_DELTA'][a:b].astype(float)
        off = table['CAL_OFF'][a:b].astype(float)
        tcal = table['TCAL'][a:b].astype(float)
    if delta.shape != pack['raw'].shape:
        raise ValueError('CAL_INPUTS rows/channels must match TSYS rows/channels')
    for values in (delta, off, tcal):
        validate_axes(pack['mjd'], frequency/1000, values)
    if not np.isfinite(off).all():
        raise ValueError('Paired CAL OFF must contain finite counts')
    _, sigma = gain_settings(cfg)
    delta = smooth_temperature_reference(delta, cfg.get('n_t_cal', 10))
    gain = direct_gain(delta, tcal, frequency, sigma)
    gain = smooth_temperature_reference(gain, cfg.get('n_t_apply', 10))
    if science_freq[0] < frequency[0]/1000 or science_freq[-1] > frequency[-1]/1000:
        raise ValueError('Direct CAL gain does not cover the native science frequency band')
    pack['gain'] = gain
    pack['smoothed'] = off / gain
    pack['info'].update(gain_method='cal_onoff_direct', gain_sigma_mhz=sigma,
        gain_units='count/K', temperature_smoothing_rows=None, gain_time_smoothing_rows=cfg.get('n_t_apply', 10), gain_equation='smooth(ON-OFF)/smooth(Tcal)',
        frequency_boundary='nearest', reference_source='precomputed_tsys',
        onoff_control_applied=True, onoff_smoothing_rows=cfg.get('n_t_cal', 10),
        reference_path=str(path), cal_pairing='explicit exposure-normalized inputs',
        input_delta_min=float(delta.min()), input_delta_max=float(delta.max()),
        gain_min=float(gain.min()), gain_max=float(gain.max()))
    return declare_reference(pack, GAIN,
                             legacy_inferred=pack['input_legacy_inferred'] or not declared_pair_contract)


def main():
    parser = argparse.ArgumentParser(description='Build a FISH CAL reference from explicitly paired spectral-backend ON/OFF FITS')
    parser.add_argument('pairs', help='FITS with standard frequency headers and HDU 2: MJD, CAL_ON, CAL_OFF, TCAL')
    parser.add_argument('output', help='New Tsys.fits; parent directory must exist')
    args = parser.parse_args()
    with fits.open(args.pairs, memmap=True) as hdus:
        h = hdus[0].header
        frequency = h['OBSFREQ'] - h['OBSBW']/2 + np.arange(h['OBSNCHAN'])*hdus[1].header['CHAN_BW']
        table = hdus[2].data
        write_cal_reference(args.output, table['MJD'], frequency, table['CAL_ON'], table['CAL_OFF'], table['TCAL'])


if __name__ == '__main__':
    main()

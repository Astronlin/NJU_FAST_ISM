"""Bounded reference reads and streaming telemetry; retained reference smoothing."""
from pathlib import Path
import hashlib
from astropy.io import fits
import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.interpolate import interp1d
from fastfish.pointing.telemetry import telemetry_cache  # historical import path
from fastfish.io.fits_stream import fixed_table
from fastfish.calibration.inputs import TEMPERATURE, declare_reference, write_fits_contract, validate_fits_contract

REFERENCE_DEFAULTS = {'n_t_cal': 10, 'n_t_apply': 10}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def reference_file_stat(path):
    """Identify a reference without reading the full spectral array."""
    stat = Path(path).stat()
    return [stat.st_size, stat.st_mtime_ns]


def check_reference_file(item):
    expected = item.get('reference_file_stat')
    if expected is not None and reference_file_stat(item['reference']) != expected:
        raise ValueError('Tsys reference changed; open a new project session: ' + item['reference'])


def write_tsys_reference(path, mjd, frequency_mhz, temperature_K):
    """Write a FISH temperature reference from already calibrated OFF samples.

    Input dimensions are (time, AA/BB, frequency). Frequencies are the
    ascending, uniformly spaced topocentric channel centers in MHz.
    Times are UTC MJD integration midpoints. Invalid channels may be NaN.
    """
    times = np.asarray(mjd, dtype=float)
    frequency = np.asarray(frequency_mhz, dtype=float)
    temperature = np.asarray(temperature_K, dtype=np.float32)
    if (times.ndim != 1 or times.size < 2 or not np.isfinite(times).all()
            or np.any(np.diff(times) <= 0)):
        raise ValueError('Tsys needs at least two finite, strictly increasing UTC MJD values')
    if frequency.ndim != 1 or frequency.size < 2 or not np.isfinite(frequency).all():
        raise ValueError('Tsys needs at least two finite frequency centers')
    channels = frequency.size
    step = (frequency[-1] - frequency[0]) / (channels - 1)
    if step <= 0 or frequency[0] <= 0 or not np.allclose(np.diff(frequency), step, rtol=1e-8, atol=1e-10):
        raise ValueError('Tsys frequency centers must be positive, increasing and uniformly spaced in MHz')
    if temperature.shape != (times.size, 2, channels):
        raise ValueError('Tsys needs a Kelvin array of shape (time, 2, frequency) in AA/BB order')
    if np.isinf(temperature).any():
        raise ValueError('Tsys values must be finite Kelvin or NaN')
    primary = fits.PrimaryHDU()
    write_fits_contract(primary.header, TEMPERATURE)
    primary.header['OBSNCHAN'] = channels
    primary.header['OBSBW'] = channels * step
    primary.header['OBSFREQ'] = frequency[0] + channels * step / 2
    axis = fits.BinTableHDU(name='FREQUENCY')
    axis.header['CHAN_BW'] = step
    reference = fits.BinTableHDU.from_columns([
        fits.Column(name='MJD', format='D', unit='d', array=times),
        fits.Column(name='TSYS_PSR', format=f'{2 * channels}E', dim=f'({channels},2)',
                    unit='K', array=temperature),
    ], name='TSYS')
    with fits.HDUList([primary, axis, reference]) as hdus:
        hdus.writeto(path)


def bracket(x, value, right=False):
    """Binary search without copying a huge strided FITS time column."""
    lo,hi=0,len(x)
    while lo<hi:
        mid=(lo+hi)//2
        if float(x[mid])<value or (right and float(x[mid])==value):lo=mid+1
        else:hi=mid
    return lo


def smoothing_rows(n_t=10):
    value=int(n_t)
    if value!=n_t or not 1<=value<=3000:
        raise ValueError('n_t must be an integer from 1 to 3000; 1 disables time averaging')
    return value


def reference_smoothing_rows(settings):
    """Return ON−OFF and application windows, including the legacy n_t setting."""
    on_off = settings.get('n_t_cal', REFERENCE_DEFAULTS['n_t_cal'])
    application = settings.get('n_t_apply', settings.get('n_t', REFERENCE_DEFAULTS['n_t_apply']))
    return smoothing_rows(on_off), smoothing_rows(application)


def smooth_temperature_reference(temperature_K, rows):
    """Smooth along time while preserving channels with insufficient support."""
    finite = np.isfinite(temperature_K)
    if rows == 1:
        return np.where(finite, temperature_K, np.nan)
    if finite.all():
        return uniform_filter1d(temperature_K, rows, axis=0, mode='nearest')
    support = uniform_filter1d(finite.astype(float), rows, axis=0, mode='nearest')
    total = uniform_filter1d(np.where(finite, temperature_K, 0.), rows, axis=0, mode='nearest')
    return np.divide(total, support, out=np.full_like(total, np.nan), where=support >= .9)


def reference_data(path, tmin, tmax, science_freq, verify=False, n_t=10, *, context_rows=0):
    n_t=smoothing_rows(n_t)
    with fixed_table(path,extension=2,random_access=True) as (tab,h):
        declared_contract = validate_fits_contract(h[0].header, TEMPERATURE)
        time_unit = h[2].columns['MJD'].unit
        if time_unit and time_unit.strip() not in ('d', 'day', 'days'):
            raise ValueError('Temperature reference MJD must be in days')
        times=tab['MJD'];n=len(times)
        if n<2:
            raise ValueError('Temperature reference needs at least two MJD rows')
        if tmin<float(times[0]) or tmax>float(times[-1]):
            raise ValueError('Selected science spectra extend beyond temperature reference')
        # Enough context for the chosen filter; retain a useful diagnostic time span.
        pad=max(160,(n_t+1)//2+2,(context_rows+1)//2+2)
        i0=max(0,bracket(times,tmin)-pad);i1=min(n,bracket(times,tmax,True)+pad)
        nf=int(h[0].header['OBSNCHAN']);df=float(h[1].header['CHAN_BW'])/1e3
        spectra = tab['TSYS_PSR']
        if spectra.ndim != 3 or spectra.shape[1] < 2 or spectra.shape[2] != nf or not np.isfinite(df) or df<=0:
            raise ValueError('Temperature reference needs AA/BB and an ascending frequency grid matching OBSNCHAN')
        unit = h[2].columns['TSYS_PSR'].unit
        if unit and unit.strip() != 'K':
            raise ValueError('Temperature reference TSYS_PSR must be in kelvin')
        cf=(float(h[0].header['OBSFREQ'])-float(h[0].header['OBSBW'])/2)/1e3+np.arange(nf)*df
        j0=max(0,np.searchsorted(cf,science_freq[0])-2)
        j1=min(nf,np.searchsorted(cf,science_freq[-1])+3)
        temp=spectra[i0:i1,:2,j0:j1].astype(float)
        tt=times[i0:i1].copy();cf=cf[j0:j1]
        if not np.isfinite(tt).all() or np.any(np.diff(tt)<=0):
            raise ValueError('Temperature-reference times must increase')
        finite = np.isfinite(temp)
        smoothed = smooth_temperature_reference(temp, n_t)
        # Three finite channels independently verify crop+padding against the
        # corresponding full-time historical smoothing on the same channels.
        errors=[]
        for local_j in (sorted(set([0,len(cf)//2,len(cf)-1])) if verify else []):
            full=spectra[:,0,j0+local_j].astype(float)
            if np.isfinite(full).all():
                historical=uniform_filter1d(full,n_t,mode='nearest')
                select=(tt>=tmin)&(tt<=tmax)
                error=float(np.max(np.abs(historical[i0:i1][select]-smoothed[:,0,local_j][select])))
                errors.append(error)
        info={'temperature_smoothing_rows':n_t,'rows_read':len(tt),'full_rows':n,'frequency_channels_read':len(cf),'full_frequency_channels':nf,
              'time_slice':[i0,i1],'frequency_slice':[int(j0),int(j1)],
              'nonfinite_input_fraction':float((~finite).mean()),'minimum_smoothing_support':.9,
              'finite_channel_full_filter_comparison_max_K':max(errors) if errors else None}
    return declare_reference(dict(mjd=tt, frequency_ghz=cf, raw=temp, smoothed=smoothed, info=info),
                             TEMPERATURE, legacy_inferred=not declared_contract)


# Kept for reference. The current pipeline has no callers.
# def reference_slice(path, tmin, tmax, science_freq, verify=False, n_t=10, *, context_rows=0):
#     pack=reference_data(path,tmin,tmax,science_freq,verify=verify,n_t=n_t)
#     return interp1d(pack["mjd"],pack["smoothed"],axis=0,bounds_error=True),pack["frequency_ghz"],pack["info"]

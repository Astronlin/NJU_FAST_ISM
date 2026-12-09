"""Bounded regeneration of missing Tsys references from existing extracted CAL.

No raw PSR extraction. This retains the legacy gaincal diode factor, configurable
ON-OFF filter, 16-channel Tcal filter, float32 stored-reference rounding, and
a configurable subsequent temperature-reference time filter (n_t_apply, default 10).
"""
from datetime import datetime,timezone
from functools import lru_cache
from pathlib import Path
import re
import numpy as np
from scipy.interpolate import interp1d
from scipy.ndimage import uniform_filter1d
from astropy.io import fits
from fastfish.calibration.reference import (
    bracket, check_reference_file, reference_data, reference_smoothing_rows,
    smooth_temperature_reference, smoothing_rows,
)
from fastfish.io.fits_stream import fixed_table
from fastfish.calibration.direct import gain_settings, read_direct_reference
from fastfish.calibration.inputs import TEMPERATURE, CalibrationSeries, declare_reference

SCI_TSYS_GAIN_TRANSFER = 'sci_tsys_gain_transfer'
CRAFTS_ON_TICKS = 20480
CRAFTS_OFF_TICKS = 28672
CRAFTS_DUTY = CRAFTS_ON_TICKS / (CRAFTS_ON_TICKS + CRAFTS_OFF_TICKS)


def cal_subtraction_enabled(settings):
    enabled = settings.get('remove_crafts_cal', False)
    if type(enabled) is not bool:
        raise ValueError('remove_crafts_cal must be true or false')
    return enabled


def mean_cal_spectrum(reference, frequency):
    """Sample the mean diode signal on a topocentric grid as (frequency, AA/BB)."""
    if 'mean_cal_K' not in reference:
        return None
    return interp1d(reference['cal_frequency_ghz'], reference['mean_cal_K'],
                    axis=1, bounds_error=True)(frequency).T


def temperature_interpolator(reference):
    """Interpolate the declared quantity; historical function name is retained.

    Temperature references return K; direct-gain references return count/K.
    The explicit kind is validated before either quantity reaches calibration.
    """
    series = CalibrationSeries.from_reference(reference)
    interpolate = series.interpolator()
    mean_cal = mean_cal_spectrum(reference, reference['frequency_ghz'])
    if mean_cal is None:
        return interpolate
    if series.kind != TEMPERATURE:
        raise ValueError('Mean CAL addition requires a temperature reference, not gain samples')

    def with_mean_cal(mjd):
        off = interpolate(mjd)
        return np.where(off > 0, off + mean_cal.T, np.nan)

    return with_mean_cal


@lru_cache(maxsize=128)
def cal_index(root,scan,beam):
    result=[]
    for p in (Path(root)/scan).glob('*/*-'+beam+'_*.fits*'):
        match=re.search(r'_(\d{6})_(\d{6})(?:_cal)?\.fits(?:\.gz)?$',p.name)
        if match:
            stamp=datetime.strptime(''.join(match.groups()),'%y%m%d%H%M%S').replace(tzinfo=timezone.utc)
            result.append((stamp.timestamp()/86400+40587,str(p)))
    if not result:raise FileNotFoundError('No extracted CAL files for '+scan+'/'+beam)
    return tuple(sorted(result))


@lru_cache(maxsize=32)
def diode_reference(path,beam):
    with fits.open(path,memmap=True) as h:
        frequency=h[1].data['freq'][0].copy()/1e3
        values=h[1].data['tcal'][0,int(beam[1:])-1].astype(float).T
    return frequency,uniform_filter1d(values,16,axis=1,mode='nearest')


@lru_cache(maxsize=96)
def extracted_band(name,lower,upper):
    """Cache only the relevant ~260 PSR channels, never whole gzipped files."""
    with fits.open(name,memmap=False) as h:
        nf=int(h[0].header['OBSNCHAN']);df=float(h[1].header['CHAN_BW'])
        all_f=np.arange(float(h[0].header['OBSFREQ'])-float(h[0].header['OBSBW'])/2,
                        float(h[0].header['OBSFREQ'])+float(h[0].header['OBSBW'])/2,df)/1e3
        if len(all_f)!=nf:raise ValueError('Extracted CAL frequency metadata mismatch')
        a=max(0,np.searchsorted(all_f,lower)-2);b=min(nf,np.searchsorted(all_f,upper)+3)
        tab=h[2].data
        return tab['MJD'].copy(),tab['CAL'][:,1,:2,a:b].astype('float32'),tab['CAL'][:,0,:2,a:b].astype('float32'),all_f[a:b]


def rebuild_reference(paths,tmin,tmax,science_freq,tcal_path,beam,n_t=10,n_t_cal=10,*,remove_crafts_cal=False):
    n_t=smoothing_rows(n_t);n_t_cal=smoothing_rows(n_t_cal)
    times=[];ons=[];offs=[];cf=None
    for name in paths:
        tt,on,off,frequency=extracted_band(str(name),float(science_freq[0]),float(science_freq[-1]))
        if cf is not None and not np.array_equal(cf,frequency):raise ValueError('CAL frequency grids differ')
        cf=frequency;times.append(tt);ons.append(on);offs.append(off)
    tt=np.concatenate(times);on=np.concatenate(ons);off=np.concatenate(offs);order=np.argsort(tt)
    tt=tt[order];on=on[order];off=off[order]
    if np.any(np.diff(tt)<=0):raise ValueError('Duplicate/non-increasing extracted CAL timestamps')
    if tmin<tt[0] or tmax>tt[-1]:raise ValueError('Extracted CAL does not bracket selected science timestamps')
    onoff=(on-off)/CRAFTS_ON_TICKS*(CRAFTS_ON_TICKS+CRAFTS_OFF_TICKS)/2
    smooth=onoff.copy() if n_t_cal==1 else uniform_filter1d(onoff,n_t_cal,axis=0,mode='nearest')
    # Retain the legacy interpolation-at-own-timestamps arithmetic as well.
    smooth=interp1d(tt,smooth,axis=0,fill_value='extrapolate')(tt)
    noise_f,noise=diode_reference(str(Path(tcal_path).resolve()),beam)
    diode=interp1d(noise_f,noise,axis=1,bounds_error=True)(cf)
    with np.errstate(divide='ignore',invalid='ignore'):
        temperature=(diode[None]/smooth*off).astype('float32').astype(float)
    pad=max(160,(n_t+1)//2+2)
    a=max(0,bracket(tt,tmin)-pad);b=min(len(tt),bracket(tt,tmax,True)+pad)
    temperature=temperature[a:b];time=tt[a:b]
    filtered = smooth_temperature_reference(temperature, n_t)
    pack = dict(mjd=time,frequency_ghz=cf,raw=temperature,smoothed=filtered,
        info=dict(origin='Regenerated in memory from extracted CAL; original Tsys file unavailable',CAL_files=list(paths),
            raw_PSR_extraction=False,duty_factor=1.2,onoff_smoothing_rows=n_t_cal,onoff_control_applied=True,temperature_smoothing_rows=n_t,
            tcal_smoothing_channels=16,tcal_path=str(tcal_path),input_time_rows=len(tt),rows_read=len(time),frequency_channels_read=len(cf),
            CAL_time_range=[float(tt[0]),float(tt[-1])],unavailable_original_reference_comparison=True))
    if remove_crafts_cal:
        lo, hi = min(cf[0], science_freq[0]), max(cf[-1], science_freq[-1])
        start = max(0, np.searchsorted(noise_f, lo) - 1)
        stop = min(len(noise_f), np.searchsorted(noise_f, hi, side='right') + 1)
        cal_frequency = noise_f[start:stop]
        mean_cal = CRAFTS_DUTY * noise[:2, start:stop]
        if (cal_frequency.size < 2 or cal_frequency[0] > lo or cal_frequency[-1] < hi
                or np.any(np.diff(cal_frequency) <= 0)
                or not np.isfinite(mean_cal).all() or np.any(mean_cal <= 0)):
            raise ValueError('Mean CAL subtraction needs a positive Tcal covering the native science and reference bands')
        pack.update(cal_frequency_ghz=cal_frequency, mean_cal_K=mean_cal)
        pack['info'].update(remove_crafts_cal=True, cal_duty_fraction=CRAFTS_DUTY,
                            gain_reference='PSR OFF reference + duty-weighted Tcal')
    return declare_reference(pack, TEMPERATURE)


def reference_source(ctx, cfg):
    """Choose the reference from the registered CAL inputs for this feed."""
    if 'reference_file_stat' in ctx:
        return 'precomputed_tsys'
    if cfg.get('extracted_cal_root') and cfg.get('tcal_path'):
        return 'extracted_psrfits_cal'
    if ctx.get('reference') and Path(ctx['reference']).is_file():
        return 'precomputed_tsys'
    return 'unconfigured'


def calibration_info(cfg, items=()):
    """Describe the configured reference inputs and SCI gain method without reading spectra."""
    if not items and cfg.get('tsys_root'):
        sources = ['precomputed_tsys']
    else:
        sources = sorted({reference_source(item, cfg) for item in (items or ({},))})
    info = dict(reference_sources=sources, gain_method=gain_settings(cfg)[0])
    if info['gain_method'] == 'cal_onoff_direct':
        info['gain_sigma_mhz'] = gain_settings(cfg)[1]
    return info


def read_reference(ctx,tmin,tmax,science_freq,cfg):
    remove_cal=cal_subtraction_enabled(cfg)
    n_t_cal, n_t = reference_smoothing_rows(cfg)
    source = reference_source(ctx, cfg)
    if gain_settings(cfg)[0] == 'cal_onoff_direct':
        if remove_cal or source != 'precomputed_tsys':
            raise ValueError('Direct gain needs paired CAL_INPUTS in an imported Tsys.fits and CAL-OFF science rows')
        check_reference_file(ctx)
        pack = read_direct_reference(ctx['reference'], tmin, tmax, science_freq, cfg)
        check_reference_file(ctx)
        return pack
    if source == 'precomputed_tsys':
        if remove_cal:
            raise ValueError('remove_crafts_cal requires extracted CRAFTS CAL and its Tcal file')
        check_reference_file(ctx)
        pack=reference_data(ctx['reference'],tmin,tmax,science_freq,n_t=n_t)
        check_reference_file(ctx)
        pack['info'].update(reference_source=source, gain_method=SCI_TSYS_GAIN_TRANSFER,
                            onoff_control_applied=False, onoff_smoothing_rows=cfg.get('reference_onoff_rows'),
                            origin='Precomputed Tsys; ON-OFF smoothing embedded in input',
                            reference_path=ctx['reference'])
        if 'reference_file_stat' in ctx:
            pack['info']['reference_file_stat'] = ctx['reference_file_stat']
        return pack
    if source == 'unconfigured':
        raise FileNotFoundError('Missing Tsys reference: '+ctx['reference']+'. Configure extracted_cal_root and tcal_path to use extracted PSRFITS CAL.')
    entries=cal_index(cfg['extracted_cal_root'],ctx['scan'],ctx['beam'])
    # > two half-filter contexts, plus whole-file boundary allowance.
    extra=0.
    context_rows=n_t+n_t_cal
    if context_rows>600:
        nearest=min(entries,key=lambda pair:abs(pair[0]-(tmin+tmax)/2))[1]
        times=extracted_band(nearest,float(science_freq[0]),float(science_freq[-1]))[0]
        extra=(context_rows-600)/2*float(np.median(np.diff(times)))
    paths=[name for mjd,name in entries if tmin-120/86400-extra<=mjd<=tmax+100/86400+extra]
    if not paths:raise ValueError('No extracted CAL files around selected time')
    pack = rebuild_reference(paths,tmin,tmax,science_freq,cfg['tcal_path'],ctx['beam'],n_t=n_t,n_t_cal=n_t_cal,
                             remove_crafts_cal=remove_cal)
    pack['info'].update(reference_source=source, gain_method=SCI_TSYS_GAIN_TRANSFER,
                        cal_timing='crafts_high_cadence')
    return pack


def reference_bounds(ctx,cfg):
    check_reference_file(ctx)
    if Path(ctx['reference']).is_file():
        with fixed_table(ctx['reference'],extension=2,random_access=True) as (table,_):
            return float(table['MJD'][0]),float(table['MJD'][-1])
    entries=cal_index(cfg['extracted_cal_root'],ctx['scan'],ctx['beam'])
    with fits.open(entries[0][1],memmap=False) as h:lo=float(h[2].data['MJD'][0])
    with fits.open(entries[-1][1],memmap=False) as h:hi=float(h[2].data['MJD'][-1])
    return lo,hi

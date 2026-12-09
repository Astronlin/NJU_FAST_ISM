"""Reusable spectral-backend CAL acquisition adapter.

Promotes the verified alternating-cadence spectral-backend diode procedure
into an explicitly configured adapter independent of scan pattern (OTF vs
drift). Produces contract-validated PairedCalInput records, science-row
selections, and JSON-serializable receipts.
"""
from dataclasses import dataclass, asdict
import json
from pathlib import Path
import re
from typing import Mapping, Optional, Union

from astropy.io import fits
import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter

from fastfish.calibration.direct import write_cal_reference
from fastfish.calibration.inputs import PairedCalInput
from fastfish.io.fits_stream import fixed_table

SUPPORTED_SCHEDULES = ('alternating_1to1',)
DIODE_MODES = ('auto', 'low', 'high')


@dataclass(frozen=True)
class SpectralCalConfig:
    """Explicit backend/injection configuration (independent of scan pattern)."""
    schedule: str = 'alternating_1to1'
    phase: Optional[int] = None
    diode_mode: str = 'auto'
    fit_band_mhz: tuple = (1416.25, 1424.60)
    wing_exclude_mhz: tuple = (1418.9, 1421.9)
    coarse_channels: int = 32
    min_phase_contrast: float = 0.008
    mode_split_relative: float = 0.20
    low_relative_bounds: tuple = (0.018, 0.15)
    high_relative_bounds: tuple = (0.32, 0.90)
    transition_guard_s: float = 2.0
    max_cadence_jitter_s: float = 0.005
    max_exposure_rtol: float = 1e-6
    normalize_by_exposure: bool = False
    time_reference: str = 'start'
    min_stable_pulses: int = 2
    tcal_smooth: bool = False
    tcal_median_size: int = 9
    tcal_gaussian_sigma: float = 10.0

    def __post_init__(self):
        if self.schedule not in SUPPORTED_SCHEDULES:
            raise ValueError('Unsupported CAL schedule: ' + str(self.schedule))
        if self.phase not in (None, 0, 1):
            raise ValueError('CAL phase must be None, 0, or 1')
        if self.diode_mode not in DIODE_MODES:
            raise ValueError('diode_mode must be auto, low, or high')
        if self.time_reference not in ('start', 'midpoint'):
            raise ValueError('time_reference must be start or midpoint')
        if isinstance(self.coarse_channels, bool) or int(self.coarse_channels) < 1:
            raise ValueError('coarse_channels must be a positive integer')
        if self.fit_band_mhz[0] >= self.fit_band_mhz[1]:
            raise ValueError('fit_band_mhz must be (low, high) with low < high')
        if self.wing_exclude_mhz[0] >= self.wing_exclude_mhz[1]:
            raise ValueError('wing_exclude_mhz must be (low, high) with low < high')
        if self.min_phase_contrast <= 0 or self.transition_guard_s < 0 or self.max_cadence_jitter_s <= 0:
            raise ValueError('Contrast, guard, and cadence jitter thresholds must be valid positive/nonnegative numbers')
        if self.min_stable_pulses < 2:
            raise ValueError('min_stable_pulses must be at least 2 to satisfy PairedCalInput time-axis contract')


@dataclass(frozen=True)
class ModeCalResult:
    """Validated paired CAL output and science-row mapping for one diode mode."""
    mode: str
    paired: PairedCalInput
    on_row_ids: np.ndarray
    science_row_ids: np.ndarray
    science_mjd: np.ndarray
    supported_interval_mjd: tuple
    tcal_source: dict
    relative_step_percentiles: list


@dataclass(frozen=True)
class SpectralCalResult:
    """Complete adapter output across active diode modes plus full provenance receipt."""
    modes: dict
    science_row_ids: np.ndarray
    science_mjd: np.ndarray
    excluded_transition_row_ids: np.ndarray
    phase: int
    contrast: tuple
    receipt: dict


def load_tcal_spectrum(
    tcal_path: Union[str, Path],
    beam: int,
    frequency_mhz: np.ndarray,
    *,
    smooth: bool = False,
    median_size: int = 9,
    gaussian_sigma: float = 10.0,
):
    """Load FAST CAL.*.fits Tcal for 1-based beam and interpolate to frequency_mhz.

    Returns (tcal_2xf_K, receipt_dict) with shape (2, len(frequency_mhz)) in AA, BB order.
    """
    path = Path(tcal_path)
    freq = np.asarray(frequency_mhz, dtype=float)
    if beam < 1:
        raise ValueError('beam must be a 1-based positive integer')
    if freq.ndim != 1 or len(freq) < 2 or not np.isfinite(freq).all():
        raise ValueError('frequency_mhz must be a finite 1D array with at least 2 channels')
    with fits.open(path, memmap=True) as hdus:
        data = hdus[1].data
        ref_f = np.asarray(data['FREQ'][0], dtype=float)
        tcal_all = np.asarray(data['TCAL'][0], dtype=float)
        if beam > tcal_all.shape[0]:
            raise ValueError(f'Requested beam M{beam:02d} exceeds Tcal table beam count {tcal_all.shape[0]}')
        ref_t = tcal_all[beam - 1]
    band = (ref_f > freq.min() - 0.6) & (ref_f < freq.max() + 0.6)
    ref_f, ref_t = ref_f[band], ref_t[band]
    if len(ref_f) < 2 or not (ref_f[0] <= freq.min() and freq.max() <= ref_f[-1]):
        raise ValueError(f'Tcal {path} does not cover requested band [{freq.min():.3f}, {freq.max():.3f}] MHz')
    if smooth:
        ref_t = gaussian_filter1d(median_filter(ref_t, size=(int(median_size), 1)), float(gaussian_sigma), axis=0)
    interp = np.stack([np.interp(freq, ref_f, ref_t[:, pol]) for pol in range(2)], axis=0)
    if not np.isfinite(interp).all() or np.any(interp <= 0):
        raise ValueError(f'Interpolated Tcal from {path} contains non-finite or non-positive values')
    receipt = dict(
        path=str(path),
        beam=int(beam),
        frequency_range_mhz=[float(freq[0]), float(freq[-1])],
        smoothed=bool(smooth),
        median_size=int(median_size) if smooth else None,
        gaussian_sigma=float(gaussian_sigma) if smooth else None,
    )
    return interp, receipt


def _detect_phase(power, min_contrast, explicit_phase):
    """Detect alternating ON/OFF phase from second-half wing contrast."""
    pairs = len(power) // 2
    if pairs < 2:
        raise ValueError('Need at least 4 rows (2 ON/OFF pairs) for alternating CAL schedule')
    even = power[:2 * pairs:2]
    odd = power[1:2 * pairs:2]
    half = pairs // 2
    denom = 0.5 * (even[half:] + odd[half:])
    if np.any(denom <= 0) or not np.isfinite(denom).all():
        raise ValueError('Non-positive or non-finite wing power prevents CAL phase detection')
    contrast = np.median((even[half:] - odd[half:]) / denom, axis=0)
    if explicit_phase is not None:
        return int(explicit_phase), (float(contrast[0]), float(contrast[1]))
    if (not np.isfinite(contrast).all()
            or np.min(np.abs(contrast)) < min_contrast
            or contrast[0] * contrast[1] <= 0):
        raise ValueError(f'Ambiguous alternating CAL phase: contrast={contrast.tolist()}')
    phase = 0 if contrast[0] > 0 else 1
    return int(phase), (float(contrast[0]), float(contrast[1]))


def _resolve_tcal(tcal_entry, frequency_mhz, beam, config, native_frequency_mhz=None):
    """Accept either a (2, nchan) K array or a path to a FAST Tcal FITS file."""
    if isinstance(tcal_entry, (str, Path)):
        if beam is None:
            raise ValueError('beam is required when loading Tcal from a FITS path')
        return load_tcal_spectrum(
            tcal_entry,
            beam,
            frequency_mhz,
            smooth=config.tcal_smooth,
            median_size=config.tcal_median_size,
            gaussian_sigma=config.tcal_gaussian_sigma,
        )
    arr = np.asarray(tcal_entry, dtype=float)
    if arr.ndim == 2 and arr.shape[1] == 2 and arr.shape[0] != 2:
        arr = arr.T
    if arr.ndim != 2 or arr.shape[0] != 2:
        raise ValueError('Tcal array must have shape (2, nfreq) or (nfreq, 2) in K')
    if arr.shape[1] != len(frequency_mhz):
        if native_frequency_mhz is not None and arr.shape[1] == len(native_frequency_mhz):
            arr = np.stack([np.interp(frequency_mhz, native_frequency_mhz, arr[pol]) for pol in range(2)], axis=0)
        else:
            raise ValueError('Tcal array frequency length must match coarse or native frequency grid')
    if not np.isfinite(arr).all() or np.any(arr <= 0):
        raise ValueError('Tcal array must contain finite strictly positive K values')
    receipt = dict(
        path=None,
        beam=int(beam) if beam is not None else None,
        frequency_range_mhz=[float(frequency_mhz[0]), float(frequency_mhz[-1])],
        smoothed=False,
        source='in_memory_array',
    )
    return arr, receipt


def adapt_spectral_arrays(
    mjd: np.ndarray,
    frequency_mhz: np.ndarray,
    data: np.ndarray,
    exposure_s: np.ndarray,
    *,
    tcal_by_mode: Mapping[str, Union[str, Path, np.ndarray]],
    config: Optional[SpectralCalConfig] = None,
    beam: Optional[int] = None,
    source_path: Optional[Union[str, Path]] = None,
    row_ids: Optional[np.ndarray] = None,
) -> SpectralCalResult:
    """Adapt alternating spectral-backend arrays into validated PairedCalInput records.

    Parameters
    ----------
    mjd : (nrows,) UTC midpoint MJD
    frequency_mhz : (nchan,) ascending uniform MHz centers
    data : (nrows, nchan, 2) AA, BB counts
    exposure_s : (nrows,) integration time per row in seconds
    tcal_by_mode : mapping {'low': ..., 'high': ...} with array or FITS path
    """
    cfg = config or SpectralCalConfig()
    times = np.asarray(mjd, dtype=float)
    freq = np.asarray(frequency_mhz, dtype=float)
    spec = np.asarray(data, dtype=float)
    exp = np.asarray(exposure_s, dtype=float)

    if times.ndim != 1 or len(times) < 4 or not np.isfinite(times).all():
        raise ValueError('Spectral CAL adapter requires at least 4 finite UTC midpoint MJD timestamps')
    if freq.ndim != 1 or len(freq) < 2 or not np.isfinite(freq).all():
        raise ValueError('Spectral CAL adapter requires finite ascending frequency_mhz')
    fstep = np.diff(freq)
    if np.any(fstep <= 0) or not np.allclose(fstep, fstep[0], rtol=1e-6, atol=1e-10):
        raise ValueError('Spectral CAL adapter requires a strictly increasing uniform MHz frequency grid')
    if spec.ndim != 3 or spec.shape != (len(times), len(freq), 2):
        raise ValueError('Spectral data must have shape (nrows, nchan, 2) in AA, BB order')
    if exp.shape != (len(times),) or not np.isfinite(exp).all() or np.any(exp <= 0):
        raise ValueError('exposure_s must be finite and strictly positive for every row')

    ids = np.arange(len(times), dtype=int) if row_ids is None else np.asarray(row_ids, dtype=int)
    if ids.shape != (len(times),):
        raise ValueError('row_ids length must match nrows')

    dt_s = np.diff(times) * 86400.0
    if np.any(dt_s <= 0):
        raise ValueError('Timestamps must be strictly increasing')
    cadence_s = float(np.median(dt_s))
    if np.any(np.abs(dt_s - cadence_s) > cfg.max_cadence_jitter_s):
        raise ValueError(f'Non-contiguous raw timestamps exceed jitter limit {cfg.max_cadence_jitter_s} s')

    exp_ref = float(np.median(exp))
    if cfg.normalize_by_exposure:
        scale_factor = exp_ref / exp
        spec = spec * scale_factor[:, None, None]
        norm_desc = 'exposure_scaled_to_median'
    else:
        if not np.allclose(exp, exp_ref, rtol=cfg.max_exposure_rtol, atol=0.0):
            raise ValueError('Varying EXPOSURE across rows requires normalize_by_exposure=True')
        norm_desc = 'uniform_exposure_verified'

    # Coarsen frequency axis if requested
    c = int(cfg.coarse_channels)
    if c > 1:
        usable_ch = (len(freq) // c) * c
        if usable_ch < 2 * c:
            raise ValueError('Too few channels for configured coarse_channels')
        coarse = spec[:, :usable_ch, :].reshape(len(times), -1, c, 2).mean(axis=2)
        cf = freq[:usable_ch].reshape(-1, c).mean(axis=1)
    else:
        coarse = spec
        cf = freq

    wing = (cf < cfg.wing_exclude_mhz[0]) | (cf > cfg.wing_exclude_mhz[1])
    if not np.any(wing):
        raise ValueError('Wing mask is empty; adjust fit_band_mhz or wing_exclude_mhz')

    power = np.median(coarse[:, wing, :], axis=1)
    phase, contrast = _detect_phase(power, cfg.min_phase_contrast, cfg.phase)

    on_idx = np.arange(phase, len(times), 2)
    off_idx = np.arange(1 - phase, len(times), 2)
    bracketed = on_idx[(on_idx > 0) & (on_idx + 1 < len(times))]
    if len(bracketed) < cfg.min_stable_pulses:
        raise ValueError('Too few bracketed ON rows for paired CAL estimation')

    off_at_on = 0.5 * (coarse[bracketed - 1] + coarse[bracketed + 1])
    on_vals = coarse[bracketed]
    delta = on_vals - off_at_on
    wing_off = np.median(off_at_on[:, wing, :], axis=1)
    if np.any(wing_off <= 0) or not np.isfinite(wing_off).all():
        raise ValueError('Non-positive or non-finite bracketed OFF wing power')
    relative = np.median(delta[:, wing, :], axis=1) / wing_off

    is_high = np.all(relative > cfg.mode_split_relative, axis=1)
    is_low = np.all(relative <= cfg.mode_split_relative, axis=1)
    mixed_mode = ~(is_high | is_low)

    low_lo, low_hi = cfg.low_relative_bounds
    high_lo, high_hi = cfg.high_relative_bounds
    stable_by_mode = {
        'high': is_high & np.all((relative > high_lo) & (relative < high_hi), axis=1),
        'low': is_low & np.all((relative > low_lo) & (relative < low_hi), axis=1),
    }

    any_stable = stable_by_mode['high'] | stable_by_mode['low']
    unstable_mask = ~any_stable | mixed_mode
    excluded_transition_row_ids = ids[bracketed[unstable_mask]]
    unstable_times = times[bracketed[unstable_mask]]

    target_modes = ('high', 'low') if cfg.diode_mode == 'auto' else (cfg.diode_mode,)
    mode_results = {}
    all_sci_rows = []
    all_sci_times = []

    off_times = times[off_idx]
    off_finite = np.isfinite(coarse[off_idx]).all(axis=(1, 2))

    for mode_name in target_modes:
        stable = stable_by_mode[mode_name]
        if int(stable.sum()) < cfg.min_stable_pulses:
            continue
        if mode_name not in tcal_by_mode:
            raise ValueError(f'Missing Tcal reference for detected diode mode "{mode_name}"')
        tcal_2xf, tcal_receipt = _resolve_tcal(tcal_by_mode[mode_name], cf, beam, cfg, native_frequency_mhz=freq)

        mode_on_pos = bracketed[stable]
        mode_on_mjd = times[mode_on_pos]
        # Transpose (time, freq, 2) -> (time, 2, freq) for PairedCalInput contract
        paired = PairedCalInput(
            mjd=mode_on_mjd,
            frequency_ghz=cf / 1000.0,
            on=on_vals[stable].transpose(0, 2, 1),
            off=off_at_on[stable].transpose(0, 2, 1),
            tcal_K=np.broadcast_to(tcal_2xf[None, :, :], (int(stable.sum()), 2, len(cf))).copy(),
        )

        # Supported OFF science rows: within mode time support and outside transition guard
        t_start = float(mode_on_mjd[0]) - cadence_s / 86400.0
        t_end = float(mode_on_mjd[-1]) + cadence_s / 86400.0
        ok = off_finite & (off_times >= t_start - 1e-9) & (off_times <= t_end + 1e-9)

        # Exclude OFF rows near opposite-mode or unstable transition ON pulses
        other_times_parts = [unstable_times]
        other_mode = 'low' if mode_name == 'high' else 'high'
        if np.any(stable_by_mode[other_mode]):
            other_times_parts.append(times[bracketed[stable_by_mode[other_mode]]])
        guard_times = np.sort(np.concatenate([p for p in other_times_parts if len(p)])) if any(len(p) for p in other_times_parts) else np.array([], dtype=float)
        if len(guard_times) and cfg.transition_guard_s > 0:
            j = np.searchsorted(guard_times, off_times)
            left = np.abs(off_times - guard_times[np.clip(j - 1, 0, len(guard_times) - 1)])
            right = np.abs(off_times - guard_times[np.clip(j, 0, len(guard_times) - 1)])
            ok &= np.minimum(left, right) * 86400.0 > cfg.transition_guard_s

        sel_off_idx = off_idx[ok]
        sel_ids = ids[sel_off_idx]
        sel_mjd = times[sel_off_idx]

        q = np.percentile(relative[stable], [5, 50, 95], axis=0).round(5).tolist()
        mode_results[mode_name] = ModeCalResult(
            mode=mode_name,
            paired=paired,
            on_row_ids=ids[mode_on_pos],
            science_row_ids=sel_ids,
            science_mjd=sel_mjd,
            supported_interval_mjd=(float(mode_on_mjd[0]), float(mode_on_mjd[-1])),
            tcal_source=tcal_receipt,
            relative_step_percentiles=q,
        )
        all_sci_rows.append(sel_ids)
        all_sci_times.append(sel_mjd)

    if not mode_results:
        raise ValueError('No diode mode satisfied stability and minimum pulse count requirements')

    combined_ids = np.concatenate(all_sci_rows) if all_sci_rows else np.array([], dtype=int)
    combined_mjd = np.concatenate(all_sci_times) if all_sci_times else np.array([], dtype=float)
    if len(combined_ids):
        order = np.argsort(combined_ids)
        combined_ids = combined_ids[order]
        combined_mjd = combined_mjd[order]
        if np.any(np.diff(combined_ids) <= 0):
            raise ValueError('Duplicate science rows selected across diode modes')

    receipt = dict(
        adapter='spectral_backend_cal',
        schema_version=1,
        source_path=str(source_path) if source_path is not None else None,
        beam=int(beam) if beam is not None else None,
        schedule=cfg.schedule,
        phase=int(phase),
        phase_contrast_aa_bb=[float(contrast[0]), float(contrast[1])],
        cadence_s=cadence_s,
        exposure_reference_s=exp_ref,
        exposure_normalization=norm_desc,
        pairing='off_at_on_time',
        frequency_grid_mhz=dict(
            start=float(cf[0]),
            stop=float(cf[-1]),
            step=float(cf[1] - cf[0]),
            channels=int(len(cf)),
            coarse_factor=c,
        ),
        raw_rows=int(len(times)),
        total_off_rows=int(len(off_idx)),
        accepted_science_rows=int(len(combined_ids)),
        excluded_transition_on_rows=int(len(excluded_transition_row_ids)),
        transition_guard_s=float(cfg.transition_guard_s),
        config=asdict(cfg),
        modes={
            name: dict(
                stable_on_pulses=int(len(mr.on_row_ids)),
                accepted_science_rows=int(len(mr.science_row_ids)),
                supported_interval_mjd=list(mr.supported_interval_mjd),
                relative_step_q05_q50_q95=mr.relative_step_percentiles,
                tcal_source=mr.tcal_source,
            )
            for name, mr in mode_results.items()
        },
    )

    return SpectralCalResult(
        modes=mode_results,
        science_row_ids=combined_ids,
        science_mjd=combined_mjd,
        excluded_transition_row_ids=excluded_transition_row_ids,
        phase=int(phase),
        contrast=contrast,
        receipt=receipt,
    )


def adapt_spectral_fits(
    path: Union[str, Path],
    *,
    tcal_by_mode: Mapping[str, Union[str, Path, np.ndarray]],
    beam: Optional[int] = None,
    config: Optional[SpectralCalConfig] = None,
    max_rows: Optional[int] = None,
) -> SpectralCalResult:
    """Stream an uncompressed FAST SINGLE DISH FITS file and adapt its CAL states."""
    cfg = config or SpectralCalConfig()
    fpath = Path(path)
    if beam is None:
        match = re.search(r'-M(\d{2})_', fpath.name)
        if match:
            beam = int(match.group(1))
    with fixed_table(fpath, extension=1, sequential_access=True) as (table, hdus):
        hdu = hdus[1]
        if hdu.header.get('EXTNAME') != 'SINGLE DISH':
            raise ValueError(f'Unrecognized science table EXTNAME in {fpath}')
        nrows = min(int(max_rows), len(table)) if max_rows is not None else len(table)
        if nrows < 4:
            raise ValueError(f'Too few rows ({nrows}) in {fpath}')
        f0 = float(table['FREQ'][0])
        df = float(table['CHAN_BW'][0])
        nchan = int(table['NCHAN'][0])
        if df <= 0 or nchan < 2:
            raise ValueError(f'Invalid frequency grid metadata in {fpath}')
        c = int(cfg.coarse_channels)
        lo = int(np.floor((cfg.fit_band_mhz[0] - f0) / df / c)) * c
        hi = int(np.ceil((cfg.fit_band_mhz[1] - f0) / df / c)) * c
        if not (0 <= lo < hi <= nchan):
            raise ValueError(f'Requested fit_band_mhz {cfg.fit_band_mhz} outside coverage of {fpath}')
        sub = table[:nrows]
        if (np.any(sub['FREQ'] != f0) or np.any(sub['NCHAN'] != nchan) or np.any(sub['CHAN_BW'] != df)):
            raise ValueError(f'Changing channel grid within {fpath}')
        exp = sub['EXPOSURE'].astype(float)
        utobs = sub['UTOBS'].astype(float)
        mjd = utobs + exp / (2.0 * 86400.0) if cfg.time_reference == 'start' else utobs
        data = sub['DATA'][:, lo:hi, :2].astype(float)
        frequency_mhz = f0 + df * np.arange(lo, hi, dtype=float)

    return adapt_spectral_arrays(
        mjd=mjd,
        frequency_mhz=frequency_mhz,
        data=data,
        exposure_s=exp,
        tcal_by_mode=tcal_by_mode,
        config=cfg,
        beam=beam,
        source_path=fpath,
        row_ids=np.arange(nrows, dtype=int),
    )


def write_mode_reference(
    mode_result: ModeCalResult,
    output_path: Union[str, Path],
    receipt: Optional[dict] = None,
    receipt_path: Optional[Union[str, Path]] = None,
) -> Path:
    """Write a contract-validated Tsys.fits + CAL_INPUTS for one diode mode."""
    out = Path(output_path)
    p = mode_result.paired
    write_cal_reference(out, p.mjd, p.frequency_ghz * 1000.0, p.on, p.off, p.tcal_K)
    if receipt is not None and receipt_path is not None:
        rpath = Path(receipt_path)
        payload = dict(
            receipt,
            written_mode=mode_result.mode,
            reference_fits=str(out),
            on_row_ids=mode_result.on_row_ids.tolist(),
            science_row_ids=mode_result.science_row_ids.tolist(),
        )
        rpath.write_text(json.dumps(payload, indent=2), encoding='utf-8')
    return out

"""Optional final CAL-gain curve; frequencies are GHz, gains are counts/K."""
import numpy as np
from fastfish.processing.spectral import channel_edges


def log_cubic_gain(samples, frequency, science_frequency, excluded_ranges, rest_frequency):
    """Fit independent time/AA/BB log gains, without smoothing science spectra.

    Samples have shape (time, frequency, 2). Excluded channel edges cannot
    anchor the fit. Four 4-MAD iterations reject remaining gain outliers.
    Preserve the input median K/count conversion within +/-0.125 MHz of H I,
    as in the bounded IC443 shape comparison; this is not a new flux standard.
    """
    samples = np.asarray(samples, dtype=float)
    frequency = np.asarray(frequency, dtype=float)
    science_frequency = np.asarray(science_frequency, dtype=float)
    edges = channel_edges(frequency)
    channel_edges(science_frequency)
    if samples.ndim != 3 or samples.shape[1:] != (len(frequency), 2):
        raise ValueError('CAL gain must have shape (time, frequency, 2)')
    tolerance = 8*np.finfo(float).eps*max(1., abs(frequency[0]), abs(frequency[-1]))
    if science_frequency[0] < frequency[0]-tolerance or science_frequency[-1] > frequency[-1]+tolerance:
        raise ValueError('CAL gain does not cover science frequency centers')
    allowed = np.ones(len(frequency), dtype=bool)
    for lower, upper in excluded_ranges:
        if lower > upper:
            raise ValueError('Excluded frequency intervals must increase')
        allowed &= ~((edges[:-1] <= upper) & (edges[1:] >= lower))
    midpoint = (science_frequency[0]+science_frequency[-1])/2
    halfspan = (science_frequency[-1]-science_frequency[0])/2
    x = (frequency-midpoint)/halfspan
    pivot = abs(frequency-rest_frequency) < .000125
    if not pivot.any():
        raise ValueError('No CAL channels within 0.125 MHz of H I for gain normalization')
    coefficients = np.empty((len(samples), 2, 4))
    used = np.zeros_like(samples, dtype=bool)
    normalization = np.empty((len(samples), 2))
    for row in range(len(samples)):
        for pol in range(2):
            gain = samples[row, :, pol]
            good = allowed & np.isfinite(gain) & (gain > 0)
            if good.sum() < 6:
                raise ValueError(f'Insufficient positive CAL gain anchors at row {row}, pol {pol}')
            for iteration in range(4):
                coeff = np.polynomial.polynomial.polyfit(x[good], np.log(gain[good]), 3)
                residual = np.log(gain[good])-np.polynomial.polynomial.polyval(x[good], coeff)
                center = np.median(residual)
                scatter = 1.4826*np.median(abs(residual-center))
                if iteration == 3 or scatter < 1e-12:
                    break
                keep = abs(residual-center) <= 4*scatter
                if keep.all() or keep.sum() < 6:
                    break
                good[np.flatnonzero(good)[~keep]] = False
            if x[good].min() >= 0 or x[good].max() <= 0:
                raise ValueError('CAL gain anchors must span the science band center')
            if not np.isfinite(gain[pivot]).all() or np.any(gain[pivot] <= 0):
                raise ValueError('Invalid CAL gain in the normalization window')
            fitted_gain = np.exp(np.polynomial.polynomial.polyval(x[pivot], coeff))
            conversion_multiplier = np.median(1/gain[pivot])/np.median(1/fitted_gain)
            if not np.isfinite(conversion_multiplier) or conversion_multiplier <= 0:
                raise ValueError('Invalid CAL gain normalization')
            coeff[0] -= np.log(conversion_multiplier)
            coefficients[row, pol] = coeff
            used[row, :, pol] = good
            normalization[row, pol] = conversion_multiplier
    return dict(coefficients=coefficients,
                reference_edges_ghz=[float(frequency[0]), float(frequency[-1])],
                anchor_frequency_ghz=frequency, candidate_gain=samples,
                used_anchors=used, eligible_channels=allowed, used_anchors_available=True,
                conversion_multiplier=normalization, degree=3,
                model='CAL-derived log-cubic; input conversion median preserved within +/-0.125 MHz of HI')

"""Explicit quantity and axis contracts at the calibration input boundary.

Existing FITS reference arrays keep (time, polarization, frequency) order.
Science arrays use a different order; they are not silently transposed here.
"""
from dataclasses import dataclass
import numpy as np
from scipy.interpolate import interp1d

TEMPERATURE = 'reference_temperature'
GAIN = 'gain_samples'
UNITS = {TEMPERATURE: 'K', GAIN: 'count/K'}
AXIS_ORDER = 'time,polarization,frequency'
TIME_REFERENCE = 'utc_midpoint'
POLARIZATIONS = ('AA', 'BB')
METADATA_KEYS = ('input_schema_version', 'input_kind', 'input_units',
                 'input_axis_order', 'input_polarizations', 'input_time_reference',
                 'input_frequency_units')


def validate_axes(mjd, frequency_ghz, values):
    """Validate independent reference axes; no resampling or array mutation."""
    times = np.asarray(mjd)
    frequency = np.asarray(frequency_ghz)
    data = np.asarray(values)
    if times.dtype.kind not in 'fiu' or times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise ValueError('Calibration input needs at least two strictly increasing finite UTC midpoint MJD values')
    if frequency.dtype.kind not in 'fiu' or frequency.ndim != 1 or len(frequency) < 2 or not np.isfinite(frequency).all() or np.any(frequency <= 0):
        raise ValueError('Calibration input needs positive finite GHz frequency centers')
    step = np.diff(frequency)
    if np.any(step <= 0) or not np.allclose(step, step[0], rtol=1e-6, atol=1e-12):
        raise ValueError('Calibration input frequency centers must increase uniformly')
    if data.shape != (len(times), 2, len(frequency)):
        raise ValueError('Calibration input shape must be (time, 2, frequency), AA then BB')
    if data.dtype.kind not in 'fiu' or np.isinf(data).any():
        raise ValueError('Calibration input values must be real numeric arrays without infinities')


@dataclass(frozen=True)
class CalibrationSeries:
    """Temperature or gain, explicitly distinguished even for identical shapes."""
    kind: str
    units: str
    mjd: np.ndarray
    frequency_ghz: np.ndarray
    values: np.ndarray
    axis_order: str = AXIS_ORDER
    polarizations: tuple = POLARIZATIONS
    time_reference: str = TIME_REFERENCE
    frequency_units: str = 'GHz'
    legacy_inferred: bool = False

    def __post_init__(self):
        for name in ('mjd', 'frequency_ghz', 'values'):
            object.__setattr__(self, name, np.asarray(getattr(self, name)))
        if self.kind not in UNITS or self.units != UNITS[self.kind]:
            raise ValueError('Calibration input kind/units must be reference_temperature/K or gain_samples/count/K')
        if self.axis_order != AXIS_ORDER or tuple(self.polarizations) != POLARIZATIONS:
            raise ValueError('Calibration input axes must be time,polarization,frequency with AA,BB order')
        if self.time_reference != TIME_REFERENCE or self.frequency_units != 'GHz':
            raise ValueError('Calibration input axes must use UTC midpoint MJD and GHz')
        validate_axes(self.mjd, self.frequency_ghz, self.values)
        if self.kind == GAIN and (not np.isfinite(self.values).all() or np.any(self.values <= 0)):
            raise ValueError('Gain samples must be finite and strictly positive count/K')

    @property
    def valid(self):
        """Usable positive finite samples; invalid temperature samples remain in place."""
        return np.isfinite(self.values) & (self.values > 0)

    def metadata(self):
        return dict(input_schema_version=1, input_kind=self.kind, input_units=self.units,
                    input_axis_order=self.axis_order, input_polarizations=list(self.polarizations),
                    input_time_reference=self.time_reference, input_frequency_units=self.frequency_units,
                    input_legacy_inferred=bool(self.legacy_inferred))

    def interpolator(self):
        return interp1d(self.mjd, self.values, axis=0, bounds_error=True)

    @classmethod
    def from_reference(cls, pack):
        """One compatibility boundary for old untyped dictionaries/NPZ records.

        Current readers declare all metadata. Legacy files infer kind only here;
        partially specified or contradictory new metadata fails explicitly.
        """
        missing_axes = {'mjd', 'frequency_ghz'} - set(pack)
        if missing_axes:
            raise ValueError('Calibration input is missing axes: ' + ', '.join(sorted(missing_axes)))
        declared = set(METADATA_KEYS).intersection(pack)
        if declared and declared != set(METADATA_KEYS):
            raise ValueError('Incomplete calibration input metadata: ' + ', '.join(sorted(set(METADATA_KEYS)-declared)))
        if not declared:
            kind = GAIN if 'gain' in pack else TEMPERATURE
            key = 'gain' if kind == GAIN else 'smoothed'
            if key not in pack:
                raise ValueError('Legacy calibration input is missing quantity array: ' + key)
            return cls(kind, UNITS[kind], pack['mjd'], pack['frequency_ghz'],
                       pack[key], legacy_inferred=True)
        version = np.asarray(pack['input_schema_version']).item()
        if isinstance(version, bool) or not isinstance(version, int) or version != 1:
            raise ValueError('Unsupported calibration input schema version')
        kind = str(np.asarray(pack['input_kind']).item())
        if kind not in UNITS or (kind == TEMPERATURE and 'gain' in pack):
            raise ValueError('Calibration input kind contradicts its saved quantity')
        key = 'gain' if kind == GAIN else 'smoothed'
        if key not in pack:
            raise ValueError('Calibration input is missing quantity array: ' + key)
        return cls(kind, str(np.asarray(pack['input_units']).item()), pack['mjd'], pack['frequency_ghz'], pack[key],
                   axis_order=str(np.asarray(pack['input_axis_order']).item()),
                   polarizations=tuple(np.asarray(pack['input_polarizations']).tolist()),
                   time_reference=str(np.asarray(pack['input_time_reference']).item()),
                   frequency_units=str(np.asarray(pack['input_frequency_units']).item()),
                   legacy_inferred=bool(np.asarray(pack.get('input_legacy_inferred', False)).item()))


def declare_reference(pack, kind, *, legacy_inferred=False):
    """Tag a reader result after its physical quantity has been established."""
    series = CalibrationSeries(kind, UNITS[kind], pack['mjd'], pack['frequency_ghz'],
                               pack['gain' if kind == GAIN else 'smoothed'], legacy_inferred=legacy_inferred)
    pack.update(series.metadata())
    pack.setdefault('info', {})['calibration_input'] = series.metadata()
    return pack


@dataclass(frozen=True)
class PairedCalInput:
    """Matched normalized ON/OFF at ON times; pairing is the adapter's responsibility.

    These declarations validate an adapter's exchange arrays, not the physical
    correctness of its state identification or matching algorithm.
    """
    mjd: np.ndarray
    frequency_ghz: np.ndarray
    on: np.ndarray
    off: np.ndarray
    tcal_K: np.ndarray
    pairing: str = 'off_at_on_time'
    normalization: str = 'matched_integration_scale'
    polarizations: tuple = POLARIZATIONS
    time_reference: str = TIME_REFERENCE
    count_units: str = 'count'
    tcal_units: str = 'K'
    frequency_units: str = 'GHz'
    axis_order: str = AXIS_ORDER

    def __post_init__(self):
        for name in ('mjd', 'frequency_ghz', 'on', 'off', 'tcal_K'):
            object.__setattr__(self, name, np.asarray(getattr(self, name)))
        if self.count_units != 'count' or self.tcal_units != 'K' or self.frequency_units != 'GHz' or self.axis_order != AXIS_ORDER:
            raise ValueError('Paired CAL needs count ON/OFF, K Tcal, GHz and time,polarization,frequency axes')
        if self.pairing != 'off_at_on_time' or self.normalization != 'matched_integration_scale':
            raise ValueError('Paired CAL requires OFF matched to ON time and a common integration/count scale')
        if tuple(self.polarizations) != POLARIZATIONS or self.time_reference != TIME_REFERENCE:
            raise ValueError('Paired CAL requires AA,BB and UTC midpoint times')
        validate_axes(self.mjd, self.frequency_ghz, self.on)
        validate_axes(self.mjd, self.frequency_ghz, self.off)
        if not np.isfinite(self.on).all() or not np.isfinite(self.off).all():
            raise ValueError('Paired CAL ON/OFF must be finite counts')
        tcal = np.broadcast_to(self.tcal_K, np.shape(self.on))
        if not np.isfinite(tcal).all() or np.any(tcal <= 0):
            raise ValueError('Paired CAL Tcal must be finite and strictly positive K')


def write_fits_contract(header, kind):
    header['CALSCHEM'] = 1
    header['CALKIND'] = kind
    header['CALAXIS'] = AXIS_ORDER
    header['CALPOLS'] = 'AA,BB'
    header['CALTIME'] = TIME_REFERENCE
    header['CALFUNIT'] = 'MHz'
    if kind == 'paired_cal':
        header['CALPAIR'] = 'off_at_on_time'
        header['CALNORM'] = 'matched_integration_scale'


def validate_fits_contract(header, kind):
    """Old files may omit the contract; declared contracts must be complete."""
    expected = dict(CALSCHEM=1, CALKIND=kind, CALAXIS=AXIS_ORDER,
                    CALPOLS='AA,BB', CALTIME=TIME_REFERENCE, CALFUNIT='MHz')
    if kind == 'paired_cal':
        expected.update(CALPAIR='off_at_on_time', CALNORM='matched_integration_scale')
    declared = set(expected).intersection(header)
    invalid_version = isinstance(header.get('CALSCHEM'), bool) or not isinstance(header.get('CALSCHEM'), int)
    if declared and (invalid_version or declared != set(expected) or any(header[k] != v for k,v in expected.items())):
        raise ValueError('Invalid FITS calibration kind, schema, units or axes; expected ' + kind)
    return bool(declared)

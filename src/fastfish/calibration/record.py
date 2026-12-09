"""Standard saved gain record with explicit model, units, support, and legacy compatibility.

Preview, batch application, and QA diagnostics reconstruct calibrated spectra
and applied gain curves through this single validated boundary.
"""
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Union

import numpy as np

from fastfish.calibration.direct import gain_model, gain_settings
from fastfish.calibration.gain import reconstruct_calibrated

SCHEMA_VERSION = 1
QUANTITY = 'gain'
UNITS = 'count/K'
POLARIZATIONS = ('AA', 'BB')
FREQUENCY_UNITS = 'GHz'
DEFAULT_TIME_INTERPOLATION = 'linear_bounded'

SCHEMA_KEYS = (
    'gain_record_schema_version',
    'gain_quantity',
    'gain_units',
    'gain_representation',
    'gain_frequency_normalization',
    'gain_frequency_units',
    'gain_polarizations',
    'gain_time_interpolation',
)


def _scalar_str(value):
    return str(np.asarray(value).item())


def _representation_for(method, model):
    if method == 'cal_onoff_direct':
        return 'log_cubic' if model == 'log_cubic' else 'sampled_linear'
    return 'log_polynomial'


def _normalization_for(representation):
    if representation == 'sampled_linear':
        return 'none_sampled_grid'
    return 'science_band_midpoint_halfspan'


@dataclass(frozen=True)
class SavedGainRecord:
    """Validated saved gain representation for batch reconstruction and QA."""
    gain_method: str
    cal_gain_model: str
    representation: str
    coefficients: np.ndarray
    reference_edges_ghz: np.ndarray
    frequency_normalization: str
    time_interpolation: str = DEFAULT_TIME_INTERPOLATION
    quantity: str = QUANTITY
    units: str = UNITS
    frequency_units: str = FREQUENCY_UNITS
    polarizations: tuple = POLARIZATIONS
    frequency_scale: Optional[np.ndarray] = None
    mean_cal_K: Optional[np.ndarray] = None
    legacy_inferred: bool = False

    def __post_init__(self):
        object.__setattr__(self, 'coefficients', np.asarray(self.coefficients, dtype=float))
        object.__setattr__(self, 'reference_edges_ghz', np.asarray(self.reference_edges_ghz, dtype=float))
        if self.frequency_scale is not None:
            object.__setattr__(self, 'frequency_scale', np.asarray(self.frequency_scale, dtype=float))
        if self.mean_cal_K is not None:
            object.__setattr__(self, 'mean_cal_K', np.asarray(self.mean_cal_K, dtype=float))

        # Validate method & model
        gain_settings({'gain_method': self.gain_method, 'cal_gain_model': self.cal_gain_model})
        expected_rep = _representation_for(self.gain_method, self.cal_gain_model)
        if self.representation != expected_rep:
            raise ValueError(f'Gain representation {self.representation!r} contradicts {self.gain_method}/{self.cal_gain_model}')
        expected_norm = _normalization_for(self.representation)
        if self.frequency_normalization != expected_norm:
            raise ValueError(f'Frequency normalization {self.frequency_normalization!r} contradicts representation {self.representation!r}')
        if self.quantity != QUANTITY or self.units != UNITS:
            raise ValueError('Saved gain record quantity/units must be gain / count/K')
        if self.frequency_units != FREQUENCY_UNITS or tuple(self.polarizations) != POLARIZATIONS:
            raise ValueError('Saved gain record requires GHz frequency units and AA,BB polarizations')
        if not self.time_interpolation:
            raise ValueError('Saved gain record requires an explicit time_interpolation policy')

        # Validate array shapes
        c = self.coefficients
        e = self.reference_edges_ghz
        if c.ndim != 3 or c.shape[0] < 1:
            raise ValueError('Saved gain coefficients must be a non-empty 3D array')
        if e.ndim != 1 or not np.isfinite(e).all():
            raise ValueError('reference_edges_ghz must be a finite 1D array')
        if self.representation == 'sampled_linear':
            if c.shape[2] != 2 or len(e) != c.shape[1] or len(e) < 2 or np.any(np.diff(e) <= 0):
                raise ValueError('Sampled direct gain requires shape (rows, nref, 2) matching increasing reference_edges_ghz')
        else:
            if c.shape[1] != 2 or len(e) != 2 or e[0] >= e[1]:
                raise ValueError('Polynomial gain requires shape (rows, 2, ncoeff) and increasing [low, high] reference_edges_ghz')
            if self.representation == 'log_cubic' and c.shape[2] != 4:
                raise ValueError('log_cubic gain record requires 4 polynomial coefficients')
        if self.frequency_scale is not None and self.frequency_scale.shape != (c.shape[0],):
            raise ValueError('frequency_scale length must match saved gain row count')

    @classmethod
    def from_fit(
        cls,
        coefficients,
        reference_edges_ghz,
        cfg,
        *,
        frequency_scale=None,
        mean_cal_K=None,
        time_interpolation=DEFAULT_TIME_INTERPOLATION,
    ):
        method = gain_settings(cfg)[0]
        model = gain_model(cfg)
        rep = _representation_for(method, model)
        return cls(
            gain_method=method,
            cal_gain_model=model,
            representation=rep,
            coefficients=coefficients,
            reference_edges_ghz=reference_edges_ghz,
            frequency_normalization=_normalization_for(rep),
            time_interpolation=time_interpolation,
            frequency_scale=frequency_scale,
            mean_cal_K=mean_cal_K,
            legacy_inferred=False,
        )

    @classmethod
    def from_mapping(cls, mapping):
        """Load from an NPZ or dict; infers legacy untyped records explicitly."""
        keys = set(mapping.files) if hasattr(mapping, 'files') else set(mapping.keys())
        for req in ('coefficients', 'reference_edges_ghz'):
            if req not in keys:
                raise ValueError('Saved gain record is missing required array: ' + req)

        declared = set(SCHEMA_KEYS).intersection(keys)
        if declared and declared != set(SCHEMA_KEYS):
            raise ValueError('Incomplete saved gain record metadata: ' + ', '.join(sorted(set(SCHEMA_KEYS) - declared)))

        method = _scalar_str(mapping['gain_method']) if 'gain_method' in keys else 'sci_tsys_gain_transfer'
        model = _scalar_str(mapping['cal_gain_model']) if 'cal_gain_model' in keys else 'interpolate'
        freq_scale = mapping['frequency_scale'] if 'frequency_scale' in keys else None
        mean_cal = mapping['mean_cal_K'] if 'mean_cal_K' in keys else None

        if not declared:
            rep = _representation_for(method, model)
            return cls(
                gain_method=method,
                cal_gain_model=model,
                representation=rep,
                coefficients=mapping['coefficients'],
                reference_edges_ghz=mapping['reference_edges_ghz'],
                frequency_normalization=_normalization_for(rep),
                time_interpolation=DEFAULT_TIME_INTERPOLATION,
                frequency_scale=freq_scale,
                mean_cal_K=mean_cal,
                legacy_inferred=True,
            )

        version = np.asarray(mapping['gain_record_schema_version']).item()
        if isinstance(version, bool) or not isinstance(version, int) or version != SCHEMA_VERSION:
            raise ValueError('Unsupported saved gain record schema version')

        return cls(
            gain_method=method,
            cal_gain_model=model,
            representation=_scalar_str(mapping['gain_representation']),
            coefficients=mapping['coefficients'],
            reference_edges_ghz=mapping['reference_edges_ghz'],
            frequency_normalization=_scalar_str(mapping['gain_frequency_normalization']),
            time_interpolation=_scalar_str(mapping['gain_time_interpolation']),
            quantity=_scalar_str(mapping['gain_quantity']),
            units=_scalar_str(mapping['gain_units']),
            frequency_units=_scalar_str(mapping['gain_frequency_units']),
            polarizations=tuple(np.asarray(mapping['gain_polarizations']).tolist()),
            frequency_scale=freq_scale,
            mean_cal_K=mean_cal,
            legacy_inferred=bool(np.asarray(mapping['gain_legacy_inferred']).item()) if 'gain_legacy_inferred' in keys else False,
        )

    @classmethod
    def from_npz(cls, path: Union[str, Path]):
        with np.load(path) as data:
            return cls.from_mapping({k: data[k] for k in data.files})

    def to_npz_dict(self):
        """Non-pickled array/scalar dict preserving all legacy keys."""
        out = dict(
            gain_record_schema_version=SCHEMA_VERSION,
            gain_quantity=self.quantity,
            gain_units=self.units,
            gain_representation=self.representation,
            gain_frequency_normalization=self.frequency_normalization,
            gain_frequency_units=self.frequency_units,
            gain_polarizations=np.asarray(self.polarizations),
            gain_time_interpolation=self.time_interpolation,
            gain_legacy_inferred=bool(self.legacy_inferred),
            gain_method=self.gain_method,
            cal_gain_model=self.cal_gain_model,
            coefficients=self.coefficients,
            reference_edges_ghz=self.reference_edges_ghz,
        )
        if self.frequency_scale is not None:
            out['frequency_scale'] = self.frequency_scale
        if self.mean_cal_K is not None:
            out['mean_cal_K'] = self.mean_cal_K
        return out

    def save_npz(self, path: Union[str, Path]):
        np.savez_compressed(path, **self.to_npz_dict())

    def validate_against_cfg(self, cfg, *, expect_mean_cal: Optional[bool] = None):
        if self.gain_method != gain_settings(cfg)[0]:
            raise ValueError('Saved gain representation has a different calibration method')
        if self.gain_method == 'cal_onoff_direct' and self.cal_gain_model != gain_model(cfg):
            raise ValueError('Saved gain representation has a different CAL gain model')
        if expect_mean_cal is not None and (self.mean_cal_K is not None) != bool(expect_mean_cal):
            raise ValueError('Saved gains have a different CAL subtraction setting')

    def _model_cfg(self, cfg=None):
        base = dict(cfg or {})
        base['gain_method'] = self.gain_method
        base['cal_gain_model'] = self.cal_gain_model
        return base

    def reconstruct(self, raw, f, rows=None, cfg=None, *, apply_mean_cal: bool = True):
        """Reconstruct calibrated temperature (K) from raw counts using this saved record."""
        coeffs = self.coefficients if rows is None else self.coefficients[rows]
        mean_cal = self.mean_cal_K if apply_mean_cal else None
        return reconstruct_calibrated(raw, f, coeffs, self.reference_edges_ghz, self._model_cfg(cfg), mean_cal_K=mean_cal)

    def evaluate_gain(self, f, rows=None, cfg=None):
        """Evaluate applied gain curve (count/K) on native science frequencies f (GHz)."""
        coeffs = self.coefficients if rows is None else self.coefficients[rows]
        ones = np.ones((len(coeffs), len(f), 2), dtype=float)
        return 1.0 / reconstruct_calibrated(ones, f, coeffs, self.reference_edges_ghz, self._model_cfg(cfg), mean_cal_K=None)

# Calibration input contract

FISH distinguishes **reference temperature**, **paired CAL measurements**, and **gain samples**. They can have the same array shape while representing different physical quantities. The current implementation validates this boundary before interpolation and batch reconstruction.

This is the first consolidation step. Existing calibration equations and default settings are retained. Backend-specific raw state identification and the general science-row selection interface remain separate work.

## Quantities and axes

| Input | Type / quantity | Units | Origin |
| --- | --- | --- | --- |
| Reference temperature | `CalibrationSeries(kind="reference_temperature")` | `K` | Extracted PSRFITS CAL or an externally supplied temperature reference |
| Gain samples | `CalibrationSeries(kind="gain_samples")` | `count/K` | Direct paired-CAL reader after configured frequency/time processing |
| Paired measurements | `PairedCalInput` | ON/OFF `count`; Tcal `K` | Acquisition adapter with explicit pairing and common integration/count normalization |

The reference boundary uses `(time, polarization, frequency)`, with exactly **AA, BB**. Science arrays still use `(time, frequency, polarization)`; no automatic axis-order guessing is performed.

- Times are finite, strictly increasing UTC MJD integration midpoints; at least two reference times are required.
- In-memory reference frequencies are positive, finite, ascending uniform **GHz** centers, with at least two channels.
- The existing reference FITS frequency headers remain **MHz**; the reader explicitly converts them to GHz.
- Reference and SCI time grids may differ. Existing interpolation bounds continue to enforce temporal support.
- Gain samples must be finite and strictly positive. Temperature references can retain NaN or nonpositive invalid samples; `.valid` marks positive finite values without deleting or reordering rows. Existing gain-anchor rules determine their use.
- Infinite or nonnumeric values, inconsistent shapes and contradictory declared metadata fail explicitly.

The type distinguishes the physical quantity. It cannot prove that an external temperature reference is scientifically appropriate or that an adapter identified the correct CAL state.

## In-memory Python interface

```python
from fastfish.calibration.inputs import CalibrationSeries, PairedCalInput

reference = CalibrationSeries(
    kind="reference_temperature",
    units="K",
    mjd=reference_mjd,
    frequency_ghz=reference_frequency_ghz,
    values=reference_temperature_K,   # time, 2, frequency; AA then BB
)
reference_at_science_times = reference.interpolator()(science_mjd)
usable = reference.valid

pairs = PairedCalInput(
    mjd=cal_on_midpoint_mjd,
    frequency_ghz=cal_frequency_ghz,
    on=normalized_on,
    off=off_matched_to_on_time,
    tcal_K=diode_temperature_K,        # broadcastable to the ON/OFF shape
)
```

`PairedCalInput` declares `pairing="off_at_on_time"` and `normalization="matched_integration_scale"`. These are the adapter's commitments; the class validates their declarations and arrays, rather than inferring a pairing algorithm from a scan label. Keep the original row associations, exposure normalization and injection-schedule evidence with the acquisition adapter.

The existing `write_tsys_reference(...)` and `write_cal_reference(...)` APIs continue to accept arrays. The paired writer now validates them through `PairedCalInput` before writing. `gain_samples` is currently the internal direct-reader representation, not a new standalone gain-FITS import command.

## Saved reference metadata

New `temperature_reference.npz` stage files include the following non-pickled scalar/string metadata alongside their existing arrays:

| Field | Value |
| --- | --- |
| `input_schema_version` | `1` |
| `input_kind` | `reference_temperature` or `gain_samples` |
| `input_units` | `K` or `count/K`, matching the kind |
| `input_axis_order` | `time,polarization,frequency` |
| `input_polarizations` | `AA`, `BB` |
| `input_time_reference` | `utc_midpoint` |
| `input_frequency_units` | `GHz` |
| `input_legacy_inferred` | Whether the reader/compatibility boundary inferred the legacy conventions |

The same descriptor appears in reference provenance. The historical filename and array names remain compatible: `smoothed` is the temperature array, and `gain` is the direct-gain array. An explicit temperature kind accompanied by a contradictory gain representation is rejected. A direct-gain record may also retain temperature arrays for diagnostics; its declared kind determines the interpolation quantity.

`CalibrationSeries.from_reference(pack)` is the compatibility boundary. It validates declared metadata and handles wholly untyped historical dictionaries/NPZ records, recording the inference. Partially specified new metadata or an unknown schema version produces an error. Batch loading checks the declared quantity against the selected gain method.

The historical `temperature_interpolator` function remains callable. Internally it validates `CalibrationSeries` and interpolates the declared quantity: K for a temperature reference, count/K for direct gain. Mean CAL temperature addition is permitted only for a temperature reference.

## FITS declarations

New reference files declare the following header fields:

| Keyword | Value |
| --- | --- |
| `CALSCHEM` | Integer `1` |
| `CALKIND` | `reference_temperature` in the primary header; `paired_cal` in the CAL_INPUTS extension |
| `CALAXIS` | `time,polarization,frequency` |
| `CALPOLS` | `AA,BB` |
| `CALTIME` | `utc_midpoint` |
| `CALFUNIT` | `MHz` for the existing FITS frequency convention |
| `CALPAIR` | `off_at_on_time`, paired extension only |
| `CALNORM` | `matched_integration_scale`, paired extension only |

Existing table columns and numeric precision are retained. Declared `TSYS_PSR` and `TCAL` units must be K; declared CAL count columns must use count; declared MJD units must be days. CAL_INPUTS time-row count and axis shapes must match the temperature table.

Historical files without these declarations remain readable under their existing FISH conventions, and inference is recorded. New declarations must be complete and internally consistent. This does not reinterpret old count scales, add a duty correction, change Tcal smoothing, or infer injection timing.

## What was checked

The regression tests cover kinds/units, axis and polarization mistakes, invalid times/shapes/values, typed and legacy NPZ/FITS loading, explicit pairing declarations, and actual reference/batch paths. Matched pre-edit versus current reader tests found bitwise-identical temperature/gain arrays and interpolation for time windows 1 and 10, including direct-gain Gaussian sigma 0 and 0.5 MHz on bounded fixtures.

These checks establish boundary behavior and unchanged fixture arithmetic. They are not a complete validation of every FAST acquisition scheme or a new IC443/Sun17 science reduction.

## Source and next step

- [Input types and validation](../src/fastfish/calibration/inputs.py)
- [Temperature reference reader/writer](../src/fastfish/calibration/reference.py)
- [Paired CAL writer and direct reader](../src/fastfish/calibration/direct.py)
- [Extracted-reference adapter/interpolation](../src/fastfish/calibration/extracted.py)
- [Stage serialization and loading](../src/fastfish/processing/stages.py)
- [Regression tests](../tests/test_calibration_inputs.py)

Next, implement a reusable acquisition adapter for the verified spectral-backend injection scheme, with explicit source row/state/transition receipts. Its output should satisfy this contract while the shared downstream equations remain independent of OTF versus drift scanning.

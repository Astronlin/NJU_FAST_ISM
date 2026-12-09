# Parameters and technical reference

Use the [Chinese user guide](user_guide_zh.md) for the complete workflow, or the
[real-data example](../examples/minimal_calibration/README.md) for a small first run.
This reference explains units, models, viewer behavior and processing limits.

For exact syntax, defaults and accepted values, use the [complete command reference](command_reference.md).

## Command names

| In FISH (`fish>`) | Internal stage | Saved result |
| --- | --- | --- |
| `tsyscal run` | reference | Temperature references |
| `applycal run` | calibration | Gain coefficients and detected RFI |
| `baseline run` | baseline | Per-polarization baseline fits |
| `table run` | resample | Spectral table and coordinates |
| `xy_map run --validate` | cube | Cube, diagnostic maps and validation |

Use `wait` after each stage. Preview commands without `run` inspect the current
selection; batch commands save results for the loaded selection.


## Time and temperature references

| Setting or quantity | Meaning |
| --- | --- |
| `science_timestamp_reference = "start"` | Raw SCI `UTOBS` marks the integration start; use `UTOBS + EXPOSURE/2` |
| `science_timestamp_reference = "midpoint"` | Raw SCI timestamps already mark integration centres |
| `n_t_cal` | Time smoothing of ON−OFF while constructing the temperature reference |
| `n_t_apply` | Separate time smoothing of Tsys before interpolation to SCI times |
| `remove_crafts_cal = false` | Optional mean CAL subtraction using extracted CRAFTS CAL and matched `Tcal` |

The pointing model follows the telescope trajectory and cabin telemetry. The
calibration reference follows the recorded CAL backend and sampling convention.
An OTF scan with the CRAFTS high-cadence PSRFITS layout and timing can use
the same extractor as a drift scan. Both extracted PSRFITS CAL and imported
Tsys FITS feed the main package's SCI/Tsys gain transfer. The reference stage
records the selected source and gain method in its provenance.

Calibration, pointing and Doppler correction use the same effective SCI time.
Original FITS timestamps stay unchanged. Coordinate records and cube keywords
`SCITIME`, `RAWTIME` and `TIMEOFF` record the convention.

When enabled, `remove_crafts_cal` adds duty-cycle-weighted Tcal at each
frequency to the interpolated PSR OFF temperature used to fit the spectral
gain, then subtracts the same mean CAL spectrum from the calibrated native
channels. This assumes the standard CRAFTS 5/12 duty cycle (ON/OFF clock
counts 20480/28672) and an additive diode signal. The existing 1.2 correction
to the extracted ON−OFF remains part of the PSR temperature reference.
Random noise from the diode is still part of the recorded integration.
The reference and gain records retain the term used, and cube headers record
`CALSUB` and `CALDUTY`.

### External temperature references

For an observation with its own diode recording and timing, determine
`P_ON` and the time-matched `P_OFF` according to that acquisition mode.
Normalize them to a common power scale first. For a linear detector at the
same gain, the diode response gives
`Tsys_OFF = Tcal × P_OFF / (P_ON − P_OFF)`.
Use the diode temperature for the corresponding feed, polarization, frequency,
and high or low setting. The CRAFTS PSRFITS duty correction belongs to its
own extractor convention. The `TSYS_PSR` FITS column name is used for all
compatible temperature references.

FISH reads `<tsys_root>/<SCAN>/<Mxx>/Tsys.fits` after `set tsys_root DIRECTORY`
and `go where`. To build a file from arrays, use
`fastfish.calibration.reference.write_tsys_reference(path, mjd, frequency_mhz, temperature_K)`.

| Field | Convention |
| --- | --- |
| `MJD` in HDU 2 | Strictly increasing UTC MJD integration midpoints that bracket SCI times |
| `TSYS_PSR` in HDU 2 | Kelvin, ordered (time, polarization, frequency), AA first and BB second. NaN marks invalid reference data |
| `OBSNCHAN`, `OBSFREQ`, `OBSBW` in HDU 0 and `CHAN_BW` in HDU 1 | Uniform, ascending topocentric grid in MHz. The first channel center is `OBSFREQ − OBSBW/2` in this format |

The supplied reference must be appropriate for FISH's spectral gain transfer,
which uses SCI power divided by the reference temperature outside excluded
channels. If the spectrometer records distinct ON/OFF samples and you derive a direct gain from them,
applying that gain directly is a separate calibration strategy. Feeding its
OFF temperatures back into gain transfer can change the result. The SCI
file selection defines the science rows. For an alternating diode series
that uses OFF-only science, supply the selected OFF spectra with their
midpoint times and normal SCI frequency metadata.

The reference stage uses `n_t_apply` on the supplied temperature series.
The gain fit uses positive reference values after smoothing.
`n_t_cal` applies when generating a temperature series from extracted CRAFTS
CAL. Reference metadata and diagnostics record the imported file and its
modification time and size. Baseline, table generation and gridding are
the same as for an internally derived reference.

## Baseline components

In **Processing workflow → Baseline**, click **+ Add component**, choose its function
and range, then click **Apply settings** to refresh the spectrum viewer. Components fit the residual left by preceding
components, in list order. AA and BB are fitted independently.

| Field | Values and units |
| --- | --- |
| Function | `sin/cos` or `polynomial` |
| Range | `full`, or `min:max` in LSRK km/s, for example `-1500:1500` |
| Polynomial degree | 0 constant, 1 linear, 2 quadratic; supported through degree 20 |
| Sin/cos period | `auto`, a fixed MHz value such as `1.09`, or a MHz interval such as `1.04:1.14` |

A range limits both fitting and subtraction; outside it, the component contributes
zero. Protected H I, detected RFI and extra exclusions are removed from fitting
anchors. The model is still evaluated beneath H I inside its application range.
Sin/cos includes a constant; polynomial fitting uses a stable Chebyshev basis.
Periods are shared within a short time chunk/polarization, while amplitudes are
fitted separately for each spectrum. Up to 16 components are supported.

For example, in FISH:

```text
set baseline_components [{"function":"sincos","range_kms":null,"period_MHz":null},{"function":"polynomial","degree":2,"range_kms":[-1500,1500]}]
baseline
```

This previews full-band sin/cos followed by a local quadratic. An empty list
applies no correction. Settings without an explicit list are presented as the
editable sin/cos plus degree-1 starting model.

**Period at limit** means an automatic search reached its allowed boundary.
Open **Details…** for the component, polarization, period and search interval.
Compare residuals and alternative models before selecting settings.

The historical ±1000 versus ±1500 km/s sensitivity statistic is not defined for
arbitrary component lists. Such results mark this diagnostic unavailable using
NaN and a missing-fraction map. This does not mean zero baseline uncertainty.

## Viewer: choose, edit and preview

1. Choose **Stage**; **Next step** follows Footprint, Tsys, Apply calibration,
   Baseline and Table. Scan, beam and raw row identify the selected spectrum.
2. Open **Processing workflow** to edit the processing parameters for the selected stage.
3. Click **Apply settings** to save the parameters and refresh the spectrum viewer.
4. Run the stage in **Processing workflow**, or use **Copy commands** to run it in FISH.

The spectrum window handles selection, display and previews. The separate workflow
window holds the processing settings and batch actions.

## Viewer: zoom and display

| Control | Effect |
| --- | --- |
| Z | Select horizontal zoom range |
| Shift+Z | Select horizontal and vertical zoom ranges |
| B / F / Escape | Previous view / full extent / cancel selection |
| View → Plot ranges… | Exact horizontal and independent upper/lower vertical limits |
| View → Display tools | Spectrum style, display averaging, image and color controls |
| Centered steps / Lines | Change spectrum rendering; fitted models remain smooth |
| Display mean points = 1 | Show native channels |
| Scan colors → Show scan legend | Stable scan colors and counts in a separate legend window |

Display limits and averaging affect plots. Table's **Output velocity**, `n_b` and
`n_g` instead affect saved spectral products. The two spectral panels share their
horizontal axis but have independent vertical ranges.

On **Apply calibration**, the upper panel shows raw SCI counts and the lower panel
shows calibrated kelvin for the same time and channels. On **Baseline**, inspect
each model, the sum and the residual. On **Table**, inspect the output response.

## RFI catalogues and display

| Band | Meaning |
| --- | --- |
| Red | Detected RFI candidates, with interval count |
| Purple | Additional baseline-only exclusions |
| Gray | Protected H I |

Catalogue entries guide searches; observed detections supply fitting exclusions.
Zero detected intervals means none were found by this detector. Science channels
are retained. Time plots on the Tsys page do not use this spectral key.

In **Processing workflow → Apply calibration**, use **Load catalogue** to load
a package-format JSON and optional profile. In a remote viewer the path is on the server. `packaged` selects the
shared catalogue. In FISH:

```text
catalog /data/PROJECT/rfi_catalog.json --profile IC443_2021
catalog packaged
catalog
```

Catalogues use topocentric MHz and schema version 1. FISH validates and freezes
them under the session's `fish_runs/rfi_catalogues/`. A new catalogue selects new
configuration fingerprints for future previews and runs. Active jobs must finish
before changing it. See [RFI catalogue and observed-spectrum detection](#rfi-catalogue-and-observed-spectrum-detection) for detection and
historical reference details.

## Cube frame and footprint

Set `coordinate_frame` to `icrs` (default) or `galactic` in the project configuration. With `header=null`, `go where` derives a TAN footprint from valid pointings in that frame, handles longitude wrapping, and includes the actual Gaussian kernel support before rounding to pixel edges. An explicit header retains user-specified geometry. Gridding and its independent validation transform ICRS pointings consistently; Doppler calculations continue to use ICRS. Internal footprint gaps can remain blank. Choose the frame before preparing a new session.

After a compatible spectral table is complete, `xy_map run --validate --cell-arcmin 0.5`
builds an automatically sized TAN grid at 0.5 arcmin per pixel in the session's
coordinate frame. The cube stage fingerprints the requested cell size, saves
the resulting WCS and records the table source in `table_source.json`.
Without the option, `xy_map run` uses the prepared header, including explicit
field boundaries. The 1.5 arcmin FWHM Gaussian stays the same.

The release's `data/cube_table_compatibility.txt` pairs the prior and current source
hashes tested for table reuse. FISH verifies the complete table fingerprint
against the same inputs, selection, catalogue and processing settings. Other
revisions follow the usual source compatibility check.

## Worker limits and I/O

Worker count is an upper limit. The scheduler admits workers according to available memory, up to the configured ceiling (maximum 64). One pilot task measures peak memory before scaling up. Scheduling uses MemAvailable and visible cgroup headroom, reserves at least 2 GiB or 10% of total RAM, and limits estimated task memory to 60% of total RAM (or configured memory_budget_gib). New tasks pause under pressure; no-admission timeout defaults to 300 s. No idle heavy worker pool is retained. Gridding runs independent scan/channel blocks with one CPU thread per task and float64 spherical Gaussian weights, and combination remains serial/block-bounded. This is conservative admission, not a hard memory limit. Scheduler JSON records active workers and estimates. All caches and generated products belong under the data project’s fish_runs directory; source snapshots for a documented comparison may also be stored there.

I/O-heavy stages also have an independent concurrency limit: io_workers defaults to 4 for reference, calibration, baseline, resampling, reduction and gridding; stage_io_workers can override individual stages. The global worker ceiling remains 64, and memory admission may lower concurrency further. Scheduler status/logs show both limits. Contiguous SCI row selections use sequential read-ahead; sparse rows and timestamp-only metadata retain random-access behavior. More threads do not bypass storage throughput limits.

## Historical downstream comparison

A downstream comparison can reuse frozen calibration with `python3 -m fastfish.correction --source-run SOURCE --run-root COMPARISON --stage baseline`, then `--stage resample`, then `--stage cube`. It requires the source run's reference-quality audit; this is the reviewed Sun17 comparison workflow, not a general automatic repair. Original products remain immutable. The comparison detects RFI separately in AA/BB, conditionally fits a 1.04–1.14 MHz ripple using withheld frequency blocks, and excludes spectra whose calibration reference has fewer than 90 percent positive finite gain anchors. Rejected rows are recorded separately from RFI and removed consistently from coordinates and table arrays. New cube headers record the ripple/quality policy. Protected H I never anchors the ripple; fit-window sensitivity is not an absolute baseline uncertainty.

The downstream correction keeps the primary ±1500 km/s fit strict. If the alternative ±1000 km/s sensitivity fit has fewer than eight clean anchors on either side, its coefficients are marked unavailable for that row. The final baseline_sensitivity.fits is NaN wherever an unavailable diagnostic contributes; baseline_sensitivity_missing_fraction.fits records that geometric weighted fraction. Science spectra and coverage are retained when the primary fit is valid. A separate resume amendment records compatible diagnostic-only source changes and hashes reused products.

## Performance measurements

Batch calibration saves fitted coefficients without constructing unused native gain/calibrated arrays. Batch baseline fitting omits preview model/residual stacks, and batches the coarse sine/cosine period search; independent AA/BB fits, masks, clipping and nonlinear refinement remain. Four real Sun17 chunks gave identical coefficients/reconstructed spectra, with measured calibration/baseline computation about 1.7x/1.6x faster and process peak RSS 714 to 380 MiB. These are bounded checks, not whole-run benchmarks.

Viewer response: each page now requests only its own stage. Tsys preview reads the reference without SCI calibration; Apply calibration skips baseline/resampling; Baseline skips product resampling. Local worker replies use lossless uncompressed NPZ; SSH uses fast lossless compression. Raw SCI counts are reused when smoothing changes, and region previews reconstruct only selected rows while retaining the original whole-chunk period fits. Oversized entries no longer flush useful small caches. The worker cache remains 128 MiB and the display cache is limited to 32 MiB/12 entries; these budgets do not include transient fitting/CAL allocations or other library caches.

On the same Sun17 spectrum on a test server, three-request median warm end-to-end timings including transfer/decoding improved from 0.77 to 0.19 s for Baseline, 0.72 to 0.06 s for Apply calibration, and 0.79 to 0.20 s for Table. Cached Tsys replies take about 0.003 s. First-time calibration/fitting of a new chunk still takes several seconds. All compared native/calibrated/component/resampled arrays were exactly equal; 48 rendering comparisons and rapid stage-switch tests passed. Plot redraw median improved from 76 to 27 ms in the offscreen test. These are bounded server checks, not whole-observation benchmarks.

## Related guides

Published RFI references: see [RFI catalogue and observed-spectrum detection](#rfi-catalogue-and-observed-spectrum-detection). The shared catalog now links the verified 5001-row CC0 FAST statistics, selected official site bands, epoch-qualified harmonic patterns and explicit IC443 comparisons. Published statistics remain advisory and include Galactic H I; no automatic masks or historical products are changed.

## Data extraction, examples and source changes

- [CAL extraction](user_guide_zh.md#4-从原始-psrfits-提取-cal): raw PSRFITS to generated `org_cal`.
- [Real-data example](../examples/minimal_calibration/README.md): calibration through a teaching cube made from one short beam track.
- [Optional GPU / CUDA backend](#optional-gpu--cuda-backend): backend switch, tested operations and numerical limitations.
- [Developer guide](../src/README.md): module map, cache keys and stage fingerprints.

The historical downstream comparison above preserves a specific reviewed Sun17
model. The normal viewer uses the ordered-component interface; these are distinct
workflows. A performance-only change should retain the chosen scientific model.


## Pointing from FAST feed telemetry

`go where` and the batch pipeline interpolate the FAST telemetry to each science
integration midpoint. With `SDP_PhaPos_X/Y/Z`, `SDP_AngleM`, and
`SDP_SwtDPose_Y/P/R`, the default `cabin_pose` model rotates each feed's
physical offset by the mechanical angle, then by the cabin pose, and
transforms the resulting pointing from AltAz to ICRS. Models using complete
pose use nominal radio-refraction conditions of 925 hPa, 15 °C and 80%
relative humidity.

For comparison, `set full_cabin false` before `go where` with complete
telemetry uses `spherical_pose`. It places the original FISH angular offsets
on great circles from M01 and orients the pattern using the projected
M01-to-M02 axis. When all three pose columns are absent, the default uses
`spherical_legacy`, which approximates sky rotation with the mechanical
angle. Use the complete spreadsheet if only some pose columns are present.
Use `set full_cabin true` to require complete pose telemetry or leave it
unset (`null`) for automatic selection. Python callers can pass the same
setting to `reconstruct_pointing`.

The scan-level model is recorded in `selection.json` under `pointing_models`
and in the cube FITS keyword `PTGMODE`. Coordinate cache keys include the
pointing setting, code and telemetry fingerprints. To recompute a previous observation,
start a new session and run `go where`.

[FISH implementation](../src/fastfish/pointing/coordinates.py)

---

## Direct CAL gain and bandpass diagnostics

FISH supports two gain methods selected by available calibration inputs and injection schedule (independent of scan pattern):

| `gain_method` | Formula | Required input |
| --- | --- | --- |
| `sci_tsys_gain_transfer` (default) | Log-polynomial gain fit to `SCI / Tsys_ref` | Extracted PSRFITS CAL or external `Tsys.fits` |
| `cal_onoff_direct` | `G = smooth(ON − OFF) / smooth(Tcal)`, then `Ta = SCI_OFF / G` | `Tsys.fits` with paired `CAL_INPUTS` extension (CPU only) |

- **Explicit pairing (`PairedCalInput`):** An acquisition adapter (e.g. `fastfish.calibration.spectral_adapter` for alternating spectral-backend injections) identifies CAL states, excludes diode transitions/guards, matches OFF to ON times (`off_at_on_time`), normalizes integration scale, and writes `Tsys.fits` + float64 `CAL_INPUTS` (`CAL_DELTA`, `CAL_OFF`, `TCAL`) via `write_cal_reference(...)` or `fish-cal-reference`. Science inputs must contain only CAL-OFF rows.
- **Frequency & time smoothing:** `gain_sigma_mhz` (Gaussian σ in MHz; default `0` disables smoothing) smooths `ON − OFF` and `Tcal` separately before division. `n_t_cal` smooths `ON − OFF` in time; `n_t_apply` smooths the derived gain in time.
- **Final CAL gain curve (`cal_gain_model`):**
  - `interpolate` (default): interpolates the smoothed CAL gain directly onto native science channels.
  - `log_cubic`: fits `G = exp(c0 + c1·x + c2·x² + c3·x³)` per timestamp and polarization on H I/RFI-excluded positive anchors (up to four 4-MAD clipping iterations; requires ≥6 anchors on both sides of band center), preserving the median input `1/G` within ±0.125 MHz of H I rest frequency. Science spectra are never frequency-smoothed by this step.
- **~1.1 MHz bandpass residuals (IC 443 findings):** Both measured `D = ON − OFF` and reference `Tcal` can carry ~1.09 MHz ripple whose amplitude and phase do not always match (occasionally nearly antiphase, e.g. M18 BB). Direct division can retain or amplify ~1.1 MHz residuals, while σ = 0.50 MHz Gaussian smoothing reduces off-line wing asymmetry but attenuates real 1–2 MHz gain structure (~0.7% transmission at 1 MHz, ~29% at 2 MHz). Independent 3C138/NVSS point-source checks confirmed both overestimation in unsmoothed diode ratios and weak (~0.13%) real bandpass structure. Do not smooth `Tcal` solely because it has ripples; compare `D`, `Tcal`, and `D / Tcal` first and test weak-line sensitivity.

---

## RFI catalogue and observed-spectrum detection

FISH uses an advisory catalogue to decide **where to search** for interference; a frequency becomes a baseline exclusion only after a positive high-pass feature is detected in the observed spectrum (`max(0.15 K-equivalent, 6 × robust scatter)`).

- **Select a catalogue:** `catalog packaged`, `catalog /path/to/rfi_catalog.json --profile NAME`, or **Workflow → RFI catalogue…** in Qt. Frequencies use topocentric MHz (`schema_version = 1`).
- **Published priors:** Includes FAST ScienceDB V2 statistics (`fast_rfi_statistics_zhang2022.json`, 5001 bins at 0.1 MHz, ~300 h in Jul–Sep 2021, CC0) and empirical profiles in `src/fastfish/data/rfi_catalog.json`. High occupancy near 1420.5 MHz includes Galactic H I; detection and padding always respect the configured H I protection window.
- **Display legend:** Red = detected RFI (excluded from baseline anchors, channels retained); Gray = protected H I; Purple = user-specified baseline-only exclusions. Zero detections means the detector found none, not proof of clean data.

---

## Optional GPU / CUDA backend

GPU processing is **off by default** (`set gpu false`); the CPU NumPy/SciPy path works without PyTorch. Enable with `set gpu true` (or **GPU (CUDA)** in Qt) only on an NVIDIA CUDA data host when measured workload timings justify it.

- **Accelerated stages:** Float64 batched gain fits/application (default transfer path only; `cal_onoff_direct` is CPU-only), float64 ordered baseline component fitting/subtraction, and spherical Gaussian gridding (1.5 arcmin FWHM, strict 3-sigma support, float64 accumulation). FITS I/O, reference construction, RFI decisions, sinusoidal period search, and independent CPU direct-grid validation remain on CPU.
- **Resource & provenance rules:** Capped at one active GPU worker per device with a same-user device lock and `gpu_memory_fraction` allocator limit (default `0.5`, max `0.8`). Stage fingerprints separate CPU and GPU products; GPU cube headers record `GPU=true` and `COMPUTE=TORCH-CUDA-FP64`. No silent CPU fallback occurs on CUDA failure.
- **Benchmark caveat:** Bounded IC 443 pilots showed speedups on gain application (~7.7×) and ordered baseline fit/application (~2.6×–6.9× per task), while gain fitting and gridding were faster on CPU in those samples. Always keep `--validate` enabled and verify with `python -m unittest discover -s tests -p test_gpu_backend.py -v`.

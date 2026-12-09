# Developer guide: read and modify FISH

Start here when you want to understand an implementation or make a code change.
For operation commands, use the [user guide](../docs/user_guide_zh.md).
Read the module map, follow one spectrum through the execution flow, then use
“Where to make common changes” to find the relevant files.

`fastfish` is divided by responsibility. The installed `fish`, `fish-viewer`,
`fastfish`, and `fastfish-interactive` commands remain the public entry points.

| Directory | Responsibility |
| --- | --- |
| `fastfish/acceleration/` | Optional CUDA runtime, spectral numerics and gridding. |
| `fastfish/commands/` | The CLASS-like shell and command-line preparation tools. |
| `fastfish/viewer/` | Qt/web interfaces, display helpers and the persistent preview worker. |
| `fastfish/processing/` | Shared preview/batch execution, spectral resampling and cube production. |
| `fastfish/calibration/` | ON/OFF temperature calibration and science reference handling. |
| `fastfish/baseline/` | Masked polynomial, sine/cosine and standing-wave baseline models. |
| `fastfish/rfi/` | Shared advisory catalog and observed-spectrum RFI detection. |
| `fastfish/pointing/` | Telemetry, coordinates, Doppler corrections and time references. |
| `fastfish/io/` | FITS readers and observation-project discovery. |
| `fastfish/diagnostics/` | Calibration/product diagnostics and the synthetic self-check. |
| `fastfish/data/` | Shared RFI JSON references and the IERS FITS table. |
| `fastfish/_compat.py` | Single-file meta-path shim for former flat module names; no scientific implementation. |

The shell and viewers launch and inspect stages through `processing/jobs.py`.
`processing/stages.py` runs each stage and saves its products. Batch and preview
both use `calibration/gain.py`, `baseline/` and `processing/spectral.py` for the
science calculations. `processing/pipeline.py` handles cube geometry, gridding,
combination and validation. It also contains the standalone `fastfish` runner.
The Qt interface is `viewer/qt_viewer.py`; `viewer/worker.py` performs the previews
locally or over SSH. Calibration, baseline, RFI, pointing and FITS algorithms live
in their corresponding directories. New code should use those organized imports.

For example, import `fit_components` from `fastfish.baseline.components`.
The older `fastfish.baseline_components` import and `python -m fastfish.qt_viewer`
still work through compatibility aliases. These aliases point to the same module
objects, rather than maintaining duplicate implementations.

`_paths.py` resolves packaged resources centrally. The noise-diode reference remains
in the package's external `Tcal/` directory. Observation inputs, sessions, caches
and cubes belong to each data project's `fish_runs/`, outside this source tree.

The directory reorganization changes source fingerprints. Completed products are
preserved; existing source-fingerprint safeguards continue to apply to new batch
work. It does not authorize reusing products with incompatible fingerprints.

## Developer quick start

Run these commands from the package root (the directory containing `pyproject.toml`,
not from `src/`). Use the same Python environment for installation and execution:

```bash
python3 -m pip install -e '.[qt]'
python3 -c "import fastfish; print(fastfish.__file__)"
fish --help
```

Editable installation loads your source edits directly. Reopen the shell/viewer
and restart preview workers after editing; an existing process retains imported
code and cached results. For a separate development checkout, use a separate
Python environment so its `fish` command cannot replace a colleague's installation.
The Qt extra is for the desktop viewer; the web interface uses the separate
`interactive` extra. See `pyproject.toml` for dependencies and entry points.

## Read the code in this order

1. `commands/shell.py` and `processing/jobs.py` translate commands into session
   edits or stage jobs. Qt uses `processing/workflow.py` to call the same workflow.
2. `processing/settings.py` defines defaults, validation and stage dependencies.
   `processing/session.py` manages session JSON, revision checks and catalogues.
3. `processing/preview.py`: `PreviewDataset` and shared calibration, baseline and
   resampling helpers. This is the bridge between selected input rows and science.
4. `processing/stages.py`: `fingerprint`, `run_group`, `run_batch`; restartable
   per-scan/beam records, upstream dependencies and multiprocessing. Start at
   `run_group` to follow reference building, gain fitting, baseline fitting or
   resampling to the files written by that stage.
5. `processing/pipeline.py`: cube geometry, gridding, weighted combination,
   validation, configuration helpers and source hashing.
6. `viewer/worker.py`, then `viewer/qt_viewer.py`: preview requests/results and
   their presentation. `viewer/usability.py` owns guided stages, draft feedback,
   plot-range dialogs, fit details and copyable run commands.

Normal interactive flow:

```text
project / file in -> metadata -> go where -> selection + pointing cache
                             -> tsyscal -> applycal -> baseline -> table -> xy_map
Qt controls -> preview worker -> PreviewDataset -> shared science helpers -> plots
FISH stage run -> frozen recipe -> stage workers -> compact records/disk arrays
                                                    -> cube -> validation
```

`file in` starts from file metadata, rather than loading every native spectrum.
`go where` calculates/reuses coordinates. The public stage names differ from the
internal batch names: `tsyscal` is `reference`, `applycal` is `calibration`,
`table` is `resample`, and `xy_map` is `cube`.
`processing/correction.py` is a separate, provenance-controlled downstream
comparison path; it is not the normal configurable-component viewer workflow.

## Where to make common changes

| Desired change | Start here | Also check |
| --- | --- | --- |
| Add a terminal command | `commands/shell.py`, `FishShell.do_*` | Help text, errors and command-file behavior. |
| Change labels, layout, dialogs or guidance | `viewer/qt_viewer.py`, `viewer/usability.py` | Small windows, detached settings, both themes. |
| Change zoom keys or footprint selection | `viewer/keyboard.py`, `viewer/footprint.py` | Rectangle/polygon selection and large point sets. |
| Add a preview result or array | `viewer/worker.py::preview_arrays` | Qt receiver, stage-specific requests and transport size. |
| Add a processing parameter | `processing/settings.py` | UI draft/sync, worker application, cache keys and stage fingerprints. |
| Change gain estimation | `calibration/gain.py`, `processing/spectral.py::frequency_gain` | Compact saved coefficients and reconstruction. |
| Change ON/OFF or Tpsr smoothing | `calibration/reference.py`, `calibration/extracted.py`, `calibration/tsys.py` | Distinct `n_t_cal` and `n_t_apply` controls and timestamp boundaries. |
| Add a baseline function | `baseline/components.py` | Normalization, basis, reconstruction, records and UI editor. |
| Change RFI search | `rfi/detection.py`, `rfi/catalog.py` | Protected H I, absent priors, AA/BB and mask propagation. |
| Change spectral output | `processing/spectral.py`, preview `output_grid` / `resample` | Doppler scales, channel edges, coverage and RFI fractions. |
| Change cube bounds/frame/kernel | `processing/pipeline.py` | Pointing support, WCS, memory estimates and direct/merge validation. |
| Change input discovery or time handling | `io/`, `pointing/` | SCI midpoints, CAL times, telemetry and cache invalidation. |
| Change worker admission | `processing/scheduler.py` | Per-worker memory, I/O limits and extra output fields. |

Before editing a function, search its callers, including reconstruction and batch
paths. For example, from the package root:

```bash
rg -n 'fit_components|reconstruct_components' src/fastfish
rg -n 'n_t_apply|n_t_cal' src/fastfish
rg -n 'fingerprint|source_hash' src/fastfish/processing
```

## Example: customize the baseline without changing Python

The existing component interface already supports ordered sin/cos and polynomial
functions. In FISH, after opening a session:

```text
set baseline_components [{"function":"sincos","range_kms":null,"period_MHz":null},{"function":"polynomial","degree":2,"range_kms":[-1500,1500]}]
baseline
```

This previews an automatic-period sine/cosine followed by a quadratic residual.
Use `baseline run` only when ready to process the loaded selection. The Qt
component table edits the same parameter. A range is both the fitting and
subtraction domain; components do not extrapolate outside it. H I protection,
detected RFI and extra exclusions remove fit anchors, while the model can still
be evaluated inside the protected interval. Components fit sequentially.

To add a genuinely new function in Python, update all of:

- `normalize_components`: validate and serialize the new specification.
- `_basis` and fitting logic: define units, normalization and support requirements.
- `evaluate_record` / reconstruction: reproduce the fitted result from records.
- Qt component editor and its parameter serialization: expose valid controls.
- Tests for known signals, insufficient support and protected-line invariance.

Avoid fitting in the GUI itself. Preview and batch must call the same science
implementation; saved records must reconstruct the model after the fit process
has exited.

## Example: add a parameter safely

Suppose a new baseline option changes science results. Add its default and type/
range checks in `processing/settings.py`, including its stage parameter list.
Carry it through the session configuration and expose it on the corresponding
page in `viewer/workflow_ui.py`.
Include it in relevant preview cache keys and the baseline/downstream stage
fingerprints in `processing/stages.py`. Check any separate correction path that
also uses it. A UI-only display option should stay out of science parameters.

The workflow dialog saves validated parameters through **Apply settings** or the
stage run button. Its settings token detects external parameter changes, while
session revision checks guard the actual write. Selecting a different spectrum
does not change the settings token. The plot window reads the saved parameters.

## Data and scientific contracts to preserve

- Native frequencies in the science helpers are generally **GHz**; catalogue and
  sinusoidal-period fields use **MHz**; velocities use **km/s**. Check each API
  before converting. Pointing angles are degrees and internal times commonly MJD.
- Typical native polarization arrays are `(timestamps, channels, 2)` for AA/BB.
  Baselines are fitted independently per polarization before their final average.
  Inspect the called reader/helper before assuming an array orientation.
- Science integration midpoints are `UTOBS + EXPOSURE/2`. CAL timestamps already
  represent midpoints. Pointing, interpolation and Doppler use consistent times.
- `n_t_cal` smooths ON−OFF for temperature derivation; `n_t_apply` smooths the
  temperature reference before application. Display averaging changes plots only.
- RFI catalogues provide search priors. Only observed detections become baseline
  exclusions; a catalogue entry alone is not a flag. Preserve protected H I.
  Quality-rejected spectra and RFI flags are separate concepts.
- `n_b` controls overlap rebinning. `n_g` is a target Gaussian FWHM in native-channel
  units; extra smoothing accounts for the assumed native response. Interpolation,
  smoothing and rebinning must not be substituted without checking the response.
- Compact calibration/baseline records are intentional. Reconstruct only needed
  chunks; do not retain full native arrays for an entire observation.
- Unsupported diagnostics must remain explicitly unavailable, not silently zero.
  Arithmetic cube validation does not prove baseline truth or absolute calibration.

## Caches, provenance and memory

Observation inputs live under project `org_spec/`, `org_cal/`, `feed_info/`.
Generated sessions, coordinate caches, stage records and cubes belong inside that
project's `fish_runs/`. Do not write observation caches into this source package.
Use `_paths.py` for packaged resources rather than hard-coded machine paths.

Stage paths include fingerprints of source/settings/input/catalogue information.
Never bypass a mismatch or rename old products to make them appear compatible.
For an intentional reuse, document exactly which records remain compatible and
verify their provenance. Preserve completed reference products during comparisons.
`processing/pipeline.py::source_hash` currently hashes `.py`, `.fits` and `.json`
files beneath the Python package. This README is outside that hash scope; editing
it alone does not invalidate scientific stage fingerprints. Inspect the hash
implementation before changing its scope or resuming a modified recipe.

Process spectra in bounded chunks. Worker count is a ceiling, not a guarantee that
all workers launch: scheduler admission considers memory and I/O limits. When
adding arrays/fields, update memory estimates and propagation through gridding,
combination and validation. Keep Qt callbacks short; expensive work belongs in the
preview worker. Reuse cached reads only when input, parameters and masks match.

## Verification before sharing a change

For a development environment with dependencies installed:

```bash
python3 -m compileall -q src/fastfish
python3 -m fastfish.diagnostics.selfcheck
```

The synthetic self-check covers selected numerical routines; it does not fully
exercise every viewer feature or component-list configuration. Add checks suited
to the changed behavior rather than relying on this alone:

1. Compare a small real chunk before/after, AA and BB separately; verify masks,
   coefficients, reconstruction and spectral output. For performance-only changes,
   require equal outputs or a justified numerical tolerance.
2. For baseline changes, inject a known line/ripple and vary protected H I while
   holding masks fixed. Check recovery, fit support and held-out channels.
3. For UI changes, test navigation, draft/reset, delayed replies, error recovery,
   narrow windows and detached settings. `QT_QPA_PLATFORM=offscreen` can support
   automated Qt checks, but also inspect rendered screenshots.
4. For cube changes, compare weighted merging with direct gridding on a bounded
   selection, then check coverage, finite support, RFI bounds, WCS and missingness.
5. Confirm existing observation files and completed products remain untouched.

Commit/deploy source and relevant reference data only. Keep temporary previews,
benchmarks and large generated test data outside the software package. Verify the
installed import path and file hashes on each destination; restart old processes.
Do not change code underneath an active science run. Keep a recoverable previous
version and describe changed behavior, validation and remaining limitations.


## Runnable minimal calibration example

The [real-data example](../examples/minimal_calibration/README.md) provides the
Sun17_A_01/M01 inputs and README commands for the four spectral
stages. The example is included in the source distribution.

Its `reference_context_max_rows` limit is enforced by parameter validation and
reference reads. The bundled example can also generate a small cube from its
saved pointing track. The recipe marks it as a teaching example, and the FITS
header records `TEACHING=T`. Older bundled sessions are recognized from their
saved original-row provenance and can reuse a compatible spectral table. Older
`preview_only` sessions retain their stricter batch guard. Ordinary configurations
without these optional flags retain the full workflow. The scheduler detects
macOS available pages using vm_stat because SC_AVPHYS_PAGES is unavailable there;
non-Linux job ownership uses ps command/recipe identity, not PID existence alone.

## CUDA backend development

`fastfish/acceleration/runtime.py` owns lazy PyTorch initialization, same-user
device locking, allocator limits and gridding block admission. `numerics.py`
implements float64 batched gain fits and ordered component fitting/reconstruction.
`gridding.py` implements the circular Gaussian CUDA accumulator. CPU branches
remain in their existing modules and must work without importing torch.

The public switch is boolean `gpu`, default false, in shell/session parameters
and the Qt draft controls. `processing/stages.py` fingerprints it and passes
merged session/config settings to workers. Preview cache keys include it.
The scheduler caps CUDA numerical stages at one worker, preserving host-memory
admission. Keep the nonlinear period optimizer, masks, robust iteration counts,
local application windows, kernel and output conventions consistent with CPU.
Do not turn off independent CPU direct gridding validation when changing CUDA
code. See [Technical reference](../docs/technical_notes.md#optional-gpu--cuda-backend) for GPU details and hardware limitations.


## Raw PSRFITS batch entry

`fastfish/io/extract_cal_batch.py` provides discovery, metadata planning, scan/feed
association, isolated single-file execution, automatic CAL directories and verified
resume receipts. `scan_names` uses SCI/telemetry only; `plan` does not need org_cal.
`extract_crafts_cal.py` still owns the numerical OFF/ON calculation. A dry run
creates no project directories. No source spectra or original products are changed.
The wrapper rejects the legacy extractor's unsupported 4k+2 subintegration tail
rather than altering its grouping silently. Test directory creation from scratch,
2/4-polarization legacy equality, odd tails, ambiguous names and changed inputs
with `python -m unittest discover -s tests -p test_cal_extract_batch.py -v`.

## Regression tests

See [tests/README.md](../tests/README.md) for the purpose and requirements of the
maintained tests. Test age alone does not establish that a regression is obsolete.

`fastfish/calibration/direct.py`：显式配对的谱线 CAL ON/OFF 交换格式、直接增益、MHz 频率平滑和参考文件生成；默认增益转移路径仍在 `gain.py` / `extracted.py`。

处理结果可通过 `diagnostics --samples 8` 导出独立步骤 PDF 和合并 QA 文档；见 `fastfish/reporting/diagnostics.py` 与 `docs/user_guide_zh.md`。

### Final CAL gain curve

`calibration/curve.py` fits the optional CAL-derived log-cubic gain after reference construction/time interpolation. `calibration/gain.py` chooses the curve and applies it to native science channels; it also reconstructs saved coefficients. `calibration/direct.py` owns `cal_gain_model` validation/defaults. Acquisition pairing and reference smoothing remain separate.

For `gain_method=cal_onoff_direct`, choose `cal_gain_model=interpolate` (default) or `log_cubic` in the FISH shell or workflow GUI. The fit uses H I/RFI-excluded positive anchors and preserves the input median K/count conversion within +/-0.125 MHz of H I. It does not smooth science spectra. SCI/Tsys gain transfer is unchanged. Details: [Technical reference](../docs/technical_notes.md#direct-cal-gain-and-bandpass-diagnostics).

### Calibration input boundary

`calibration/inputs.py` defines `CalibrationSeries` (`reference_temperature` in `K` vs. `gain_samples` in `count/K`), `PairedCalInput` (`pairing="off_at_on_time"`, `normalization="matched_integration_scale"`), axis/unit validation, FITS declarations (`CALSCHEM=1`, `CALKIND`, `CALAXIS`, `CALPOLS`, `CALTIME`, `CALFUNIT`, `CALPAIR`, `CALNORM`), and the compatibility boundary for old dictionaries/NPZ records. Reference arrays retain `(time, polarization, frequency)` and AA/BB; SCI arrays retain `(time, frequency, polarization)`. `calibration/spectral_adapter.py` adapts alternating spectral-backend FITS/arrays into validated `PairedCalInput` records and science-row receipts.

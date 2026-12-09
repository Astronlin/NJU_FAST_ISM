# FISH command and parameter reference

This reference describes the current development package, checked against its command parsers and settings on **2026-12-08**. A tagged release may expose fewer options. Use the installed program's `--help` to check its terminal interface.

- [1. Command conventions](#1-command-conventions)
- [2. System-terminal programs](#2-system-terminal-programs)
- [3. Commands at the FISH prompt](#3-commands-at-the-fish-prompt)
- [4. Processing settings](#4-processing-settings)
- [5. Project setup settings](#5-project-setup-settings)
- [6. Baseline component parameters](#6-baseline-component-parameters)
- [7. Configuration-file parameters](#7-configuration-file-parameters)
- [8. Complete command examples](#8-complete-command-examples)
- [9. Saved products and parameter changes](#9-saved-products-and-parameter-changes)
- [10. GUI equivalents and source map](#10-gui-equivalents-and-source-map)

## 1. Command conventions

**System terminal** means your operating-system shell. **FISH prompt** means the `fish>` prompt started by the installed FISH program. Examples omit `fish>` so they can be copied into a command file. All paths below are illustrative.

| Notation | Meaning |
| --- | --- |
| `PATH`, `DIRECTORY`, `VALUE` | Replace with your own value |
| `[OPTION]` | Optional argument; omit the square brackets |
| `A \| B` | Choose one alternative |
| `FILE [FILE ...]` | One or more files |
| `--name VALUE` | A system-terminal or command-specific argument |
| `/workers N`, `/list FILE` | Literal FISH command syntax, including the slash |

Use quotes around paths containing spaces. Within FISH, file patterns such as `org_spec/SCAN/*/*_N_0002.fits` are expanded by FISH. In a system terminal, quote patterns when you want the program rather than the shell to expand them.

`set KEY VALUE` accepts JSON: numbers, `true`, `false`, `null`, arrays and objects. String values may be quoted with double quotes. The keys `spectral_mode`, `coordinate_frame`, `tcal_path`, `tsys_root`, `gain_method` and `cal_gain_model` also accept unquoted strings.

```text
set n_t_cal 10
set baseline true
set velocity_range_kms [-250,250]
set gain_method cal_onoff_direct
set tsys_root "/data/observation/references"
```

Defaults in this reference describe a **new project**. A loaded configuration or saved session supplies its own values; `settings` displays the effective values.

## 2. System-terminal programs

The package installs seven programs. Each accepts `-h` / `--help`.

### `fish`: start the FISH prompt or execute a command file

```bash
fish [--viewer qt|browser|none] [--port PORT] [--execute FILE]
```

| Argument | Default | Meaning |
| --- | --- | --- |
| `--viewer` | `qt` | Native Qt viewer, browser viewer, or no plot windows |
| `--port` | `8767` | Browser-preview TCP port, integer 1–65535; relevant to `browser` |
| `--execute FILE` | Interactive prompt | Read FISH commands from a text file, in order; blank lines and lines beginning with `#` are skipped |

```bash
fish --viewer none --execute reduction.fish
```

A command-file error stops execution with a nonzero exit status. Put `wait` between stages that depend on each other. Closing the prompt leaves an already launched science stage running.

### `fish-viewer`: native graphical workspace

```bash
fish-viewer [--session-state FILE] [--view VIEW]
fish-viewer --remote USER@HOST --session-state /data/run/fish_session.json \
  --remote-python /path/to/python [--remote-source /path/to/package/src] [--view VIEW]
```

| Argument | Default | Meaning |
| --- | --- | --- |
| `--session-state FILE` | No session | Open a saved FISH session; without it the workflow can create/open a session |
| `--view VIEW` | `where` | Initial page: `where`, `reference`, `calibration`, `baseline`, `resample`, `cube` |
| `--remote USER@HOST` | Local worker | Run the data/computation worker through SSH; display the GUI locally |
| `--remote-python PATH` | `/usr/bin/python3` remotely | Absolute path to remote Python with FISH/dependencies available |
| `--remote-source PATH` | None with explicit remote Python | Optional remote `src` directory supplied through `PYTHONPATH` |

When both remote Python and remote source are omitted, the current code supplies a legacy server-specific source location. For a portable installation, specify `--remote-python`, and `--remote-source` when using a source checkout. Remote paths refer to the data host. Local mode uses the Python that launched the viewer. SSH uses BatchMode, so key-based access should already work.

### `fish-extract-cal`: extract high-cadence PSRFITS CAL

```bash
fish-extract-cal INPUT [INPUT ...] --project DIRECTORY \
  [--scan SCAN] [--beam Mxx ...] [--dry-run]
```

| Argument | Default | Meaning |
| --- | --- | --- |
| `INPUT` | Required | Raw PSRFITS files or directories; multiple inputs accepted |
| `--project DIRECTORY` | Required | Observation project; output is organized under `org_cal` |
| `--scan SCAN` | Inferred association | Override the scan name for these inputs |
| `--beam Mxx` | All discovered feeds | Select a feed, `M01`–`M19`; repeat the flag for multiple feeds |
| `--dry-run` | Off | Print the extraction plan and destinations without generating files |

```bash
fish-extract-cal /data/raw_psr --project /data/observation --dry-run
fish-extract-cal /data/raw_psr --project /data/observation --scan SCAN --beam M01 --beam M02
```

The extractor implements the CRAFTS high-cadence PSRFITS ON/OFF convention. Its applicability follows the backend layout and injection timing, independently of whether the telescope drifts or scans OTF. See [the extraction workflow](user_guide_zh.md).

### `fish-cal-reference`: import explicitly paired CAL measurements

```bash
fish-cal-reference PAIRED_CAL.fits OUTPUT_TSYS.fits
```

Both arguments are required. The output parent directory must exist. The input contains:

| Location | Required data |
| --- | --- |
| Primary header | `OBSNCHAN`, `OBSFREQ`, `OBSBW` in the standard reference convention; frequencies in MHz |
| HDU 1 header | `CHAN_BW`, MHz |
| HDU 2 table | `MJD`, `CAL_ON`, `CAL_OFF`, `TCAL` |
| Array order | `(time, 2, frequency)`, AA then BB |

ON/OFF have matching count normalization and integration scale; OFF is matched to ON time. `TCAL` is kelvin, and `MJD` is UTC integration midpoint. The resulting Tsys reference also retains float64 `CAL_INPUTS` for direct CAL-gain calibration. Pair identification belongs to the acquisition adapter. See [Direct CAL gain and bandpass diagnostics](technical_notes.md#direct-cal-gain-and-bandpass-diagnostics).

### `fish-diagnostics`: export or merge diagnostic PDFs

```bash
fish-diagnostics SESSION.json --output DIRECTORY [--samples N] \
  [--reference-root DIRECTORY] [--calibration-root DIRECTORY] \
  [--baseline-root DIRECTORY] [--resample-root DIRECTORY] [--cube-root DIRECTORY]

fish-diagnostics merge OUTPUT.pdf INPUT.pdf [INPUT.pdf ...]
```

| Argument | Default | Meaning |
| --- | --- | --- |
| `SESSION.json` | Required for export | Saved session identifying the data and settings |
| `--output DIRECTORY` | Required for export | Report directory |
| `--samples N` | `8` | Positive maximum representative spectra; available scans/feeds may yield fewer |
| Each `--STAGE-root` | Resolve compatible saved stage | Explicit directory containing that stage's saved products |
| `merge OUTPUT INPUT...` | Separate operation | Concatenate existing PDFs in the supplied order |

Install the `qa` extra for this feature: `python -m pip install -e '.[qa]'`. Export reads saved products; missing stages appear as unavailable rather than launching a fit. Explicit stage roots are useful when inspecting historical runs. See [中文操作指南 · 诊断报告](user_guide_zh.md#附处理诊断与-qa-pdfdiagnostics).

### `fastfish`: configuration-driven batch engine

```bash
fastfish STAGE --config CONFIG.json
```

`--config` is required. `STAGE` is one of:

| Stage | Operation |
| --- | --- |
| `inventory` | Inventory configured input files |
| `pointing` | Calculate coordinates and selection/grid |
| `rfi` | Identify RFI intervals |
| `reduce` | Calibrate, subtract baseline and produce resampled spectra |
| `grid` | Grid spectral blocks by scan |
| `combine` | Combine weighted scan products into the final cube/maps |
| `validate` | Check saved cube arithmetic and diagnostic maps |
| `all` | Run the seven stages above in order |

This is a separate configuration-driven interface: its `reduce` combines work exposed as several commands in the FISH prompt. It currently accepts the SCI/Tsys transfer path; direct CAL gain uses the prompt/Qt workflow. Supply a complete configuration; this interface does not populate all project defaults. Configuration and source are pinned in `output_dir`, so a changed configuration/source uses a new output directory.

### `fastfish-interactive`: browser preview

```bash
fastfish-interactive --session-state SESSION.json [--port PORT]
fastfish-interactive --config CONFIG.json --selection SELECTION.json \
  --run-root DIRECTORY [--port PORT]
```

| Argument | Default | Meaning |
| --- | --- | --- |
| `--session-state FILE` | None | Shared FISH session; changes synchronize with it |
| `--config FILE` | None | Configuration for the explicit three-path form |
| `--selection FILE` | None | Prepared selection for the three-path form |
| `--run-root DIRECTORY` | None | Run directory for the three-path form |
| `--port PORT` | `8765` | Local browser server port |

Use either the session form or all three explicit paths. The server binds to `127.0.0.1`; SSH port forwarding makes a remote preview accessible locally. Install the `interactive` extra. The native Qt workspace exposes the maintained processing workflow; browser and Qt controls are not identical.

## 3. Commands at the FISH prompt

### Help and session commands

| Command | Arguments and effect |
| --- | --- |
| `help` | List available commands; `help COMMAND` shows a command's built-in description |
| `guide` | Print the next workflow steps for the current session |
| `project DIRECTORY` | Choose the project containing `org_spec`, `org_cal` and `feed_info`; then load SCI files |
| `example OUTPUT_DIRECTORY` | Prepare and open the bundled Sun17_A_01/M01 example in a new output directory |
| `save FILE.json` | Save the current paths, parameters and selected spectrum to a small session JSON |
| `restore FILE.json` | Restore those settings and the original run directory; also accepts a run's `fish_session.json` |
| `exit` | Close this prompt and its plot service; an active science stage continues |
| `quit` | Alias of `exit` |
| Ctrl-D / `EOF` | End-of-input alias of `exit` |

`save` records references to data and outputs; it does not copy the observation. `restore` resumes the same run location rather than creating an independent reduction.

### `file in`: choose input science files or a configuration

```text
file in FITS [FITS ...] [--run-root DIRECTORY]
file in /list LISTFILE [--config CONFIG.json] [--selection FILE] [--run-root DIRECTORY]
file in FITS [FITS ...] --config CONFIG.json [--selection FILE] [--run-root DIRECTORY]
file in CONFIG.json [--selection FILE] [--run-root DIRECTORY]
```

| Argument | Meaning |
| --- | --- |
| `FITS` | Files or patterns; use uncompressed `.fits` or `.fit` with the current SCI streaming reader |
| `/list LISTFILE` | Read one path/pattern per nonblank, non-comment line; entries resolve relative to the list file |
| `--config CONFIG.json` | Associate selected files with an existing observation configuration |
| `--selection FILE` | Prepared selection for configuration-based imports |
| `--run-root DIRECTORY` | Choose the output run directory |

After `project DIRECTORY`, files/patterns resolve relative to that project. A project import writes metadata immediately; `go where` calculates pointings and references. It uses the full supported footprint. Configuration-based imports can reuse their prepared selection. Project-file imports use `go where` rather than `--selection`.

Compressed SCI input is rejected early with a decompression instruction. For gzip, create an uncompressed copy using `gzip -dc INPUT.fits.gz > OUTPUT.fits`, then select `OUTPUT.fits`. This leaves the original gzip file intact. Extracted CAL gzip reading uses a separate supported path.

Without an explicit run root, project imports create a new directory under `fish_runs/file_subsets`; configuration imports follow their configured/default run root. Explicit subset-import roots must be empty. For a known run, use `restore`.

```text
project /data/observation
file in org_spec/SCAN/*/*_N_0002.fits --run-root /data/observation/fish_runs/scan_test
list
```

### `list`, `prepare`, `go where`, `get`

| Command | Parameters / operation |
| --- | --- |
| `list` | Print SCI file metadata: times, channels, frequencies, rows and size |
| `prepare` | Build inventory/pointing/selection for a configuration-based session lacking a selection |
| `go where [/workers N]` | Prepare pending project-file pointing and open its footprint; optional pointing-worker override, 1–64 |
| `get INDEX` | Select a zero-based spectrum index in the loaded selection |
| `get next` | Select the following spectrum |
| `get previous` | Select the preceding spectrum |

`go where` uses `pointing_workers` (default 2) when calculating pending project pointing. Its `/workers` override applies to this calculation. If pointing is already prepared, the command opens the existing footprint. `get` changes the preview selection, not the files included in batch processing.

### `settings`, `set`, `catalog`

```text
settings
set KEY VALUE
catalog
catalog packaged
catalog CATALOG.json [--profile NAME]
```

`settings` prints the session, effective processing parameters, calibration source/method and project settings. `set` changes one supported session or setup key; sections 4–7 identify where each key is accepted.

`catalog` shows the current RFI catalogue. Loading `packaged` or a JSON file changes future preview/search inputs; `--profile NAME` selects a catalogue profile. Catalogue entries are search priors. Observed detections, rather than every listed frequency, supply fit exclusions. Scientific channels are retained. The [Technical Reference](technical_notes.md#rfi-catalogue-and-observed-spectrum-detection) specifies the JSON format.

### Processing and preview commands

| Preview | Batch command | Stage and saved result |
| --- | --- | --- |
| `tsyscal` | `tsyscal run` | `reference`: smoothed temperature or direct CAL-gain references |
| `applycal` | `applycal run` | `calibration`: gain representation and detected RFI intervals |
| `baseline` | `baseline run` | `baseline`: independent AA/BB component fits |
| `table` | `table run` | `resample`: final `(AA+BB)/2` spectral tables and coordinates |
| `xy_map` | `xy_map run [--validate] [--cell-arcmin SIZE]` | `cube`: weighted gridding and combination |

The first four commands alone open their preview; adding `run` processes the loaded selection. A preview may calculate a bounded chunk in memory. It does not replace batch products.

`tsyscal N_CAL N_APPLY` also sets the two integer time-smoothing windows before opening the preview. It is equivalent to `set n_t_cal N_CAL`, `set n_t_apply N_APPLY`, then `tsyscal`.

`xy_map` alone reports the current cube directory and status. It does not regrid. Parameters for `xy_map run`:

| Argument | Default | Meaning |
| --- | --- | --- |
| `--validate` | Off in the prompt parser | Request the saved-cube arithmetic/fraction/missingness checks; included in the examples below |
| `--cell-arcmin SIZE` | Prepared grid cell; bundled short example defaults to 0.5 arcmin | Positive finite output pixel size in arcminutes; creates a corresponding grid/footprint for this cube |

A new `xy_map run` without `--cell-arcmin` uses the prepared-grid default, not the override of an earlier command. Cell size is pixel sampling, distinct from the Gaussian gridding kernel and final angular resolution. The current Gaussian gridding kernel has FWHM 1.5 arcmin and support out to 3 sigma; changing the cell size does not change that kernel. RA and Dec scans contribute to the same weighted combination. The processing workflow provides cell-size and validation controls too.

### Job control

| Command | Default / effect |
| --- | --- |
| `status` | Print current stage completion, progress, log and output paths |
| `wait` | Wait for the active stage, then check actual completion/validation |
| `wait SECONDS` | Return after this elapsed time if still running; does not stop the job |
| Ctrl-C during `wait` | Return to the prompt while the stage continues |
| `stop` | Request termination of the identified active science job in this run |

Stages run in the background. Wait for each prerequisite before launching its dependent stage. A summary file alone does not establish a successful validated stage.

### Diagnostic reports

```text
diagnostics [--samples N] [--output DIRECTORY] [--reference-root DIRECTORY] [--calibration-root DIRECTORY] [--baseline-root DIRECTORY] [--resample-root DIRECTORY] [--cube-root DIRECTORY]
diagnostics merge OUTPUT.pdf INPUT.pdf [INPUT.pdf ...]
```

Parameters are the same as `fish-diagnostics`, except the current session is implicit and `--output` defaults to `RUN/diagnostics/UTC_TIMESTAMP`. `--samples` defaults to 8. Merge uses the supplied order. Reports describe saved processing and do not rerun science fits.

## 4. Processing settings

These keys are accepted by `set` in an open session and appear in the relevant Qt workflow page. Changes affect future previews/stage fingerprints. Use `settings` to inspect loaded values.

### Gain and reference

| Key | New-project default | Type / units / meaning |
| --- | --- | --- |
| `gain_method` | `sci_tsys_gain_transfer` | `sci_tsys_gain_transfer` fits SCI/reference-temperature gain; `cal_onoff_direct` uses independent paired CAL gain |
| `gain_sigma_mhz` | `0.0` | Nonnegative Gaussian **sigma** in MHz; 0 disables CAL frequency smoothing. Direct method separately smooths ON−OFF and Tcal before division |
| `cal_gain_model` | `interpolate` | Direct CAL final curve: `interpolate` or `log_cubic`; SCI/Tsys transfer keeps its existing log-polynomial fit |
| `n_t_cal` | `10` | Positive integer timestamps smoothing ON−OFF; relevant to extracted CAL and paired direct-CAL input |
| `n_t_apply` | `10` | Positive integer timestamps smoothing reference temperature for transfer, or gain for direct calibration |
| `remove_crafts_cal` | `false` | Boolean optional mean injected-CAL correction, using extracted CRAFTS CAL, matching Tcal and its duty convention |
| `gpu` | `false` | Boolean CUDA switch; requires a working CUDA/PyTorch environment. Direct CAL currently requires `false` |

Time smoothing is measured in **rows of the reference series**, not SCI spectra or seconds. For ordinary externally supplied Tsys, `n_t_apply` controls temperature smoothing; no ON−OFF is available for `n_t_cal`. A bundled reference can limit the maximum window to its available context.

`cal_onoff_direct` requires `tsys_root` references with explicit `CAL_INPUTS`, selected CAL-OFF science rows, and `remove_crafts_cal=false`. An ordinary temperature-only Tsys file supports SCI/Tsys transfer.

The optional log-cubic model is `G = exp(c0 + c1*x + c2*x² + c3*x³)`. It fits each time and AA/BB independently, using the existing H I ±700 km/s gain mask, observed RFI exclusions and at most four 4-MAD fitting iterations. At least six positive finite anchors spanning the science-band center are required. It preserves the input median `1/G` within ±0.125 MHz of rest H I. This normalization preserves the input scale, not an independent absolute calibration. Native SCI spectra are divided channel by channel; fitting the gain does not convolve them. See [Direct CAL gain and bandpass diagnostics](technical_notes.md#direct-cal-gain-and-bandpass-diagnostics).

### Baseline

| Key | New-project default | Type / units / meaning |
| --- | --- | --- |
| `baseline` | `true` | Boolean: apply configured components or leave the calibrated spectrum unchanged |
| `baseline_components` | Full-band sin/cos followed by degree-1 polynomial within ±1500 km/s | Ordered list of component objects; full schema in section 6; `[]` applies no components |
| `protect_kms` | `250.0` | Nonnegative H I protected half-width, LSRK km/s; removed from baseline fitting anchors |
| `baseline_exclusions_kms` | `[]` | Up to 64 finite increasing `[minimum,maximum]` LSRK intervals excluded from baseline fitting; overlaps are merged |
| `local_fit_kms` | `1500.0` | Legacy local half-width used to construct the initial component list when a configuration has no explicit list |

Changing `protect_kms` also changes the RFI search feeding calibration. Rerun `applycal run` with the new width before rebuilding dependent baseline/table/cube products; the reference stage can be reused when its inputs/settings match.

After a session has an explicit `baseline_components` list, edit its `range_kms` values to change ranges. `local_fit_kms` does not override that list. Fit masks protect anchors; the fitted component can still be evaluated beneath H I in its application range.

### Spectral table

| Key | New-project default | Type / units / meaning |
| --- | --- | --- |
| `spectral_mode` | `rebin` | `rebin` or `gaussian` |
| `n_b` | `2` | Positive integer native channels per output bin; active in `rebin` mode |
| `n_g` | `2.0` | Gaussian target FWHM in native channel widths; also sets output frequency spacing in Gaussian mode |
| `native_fwhm_chan` | `1.0` | Assumed native instrumental FWHM in channel widths; positive; `n_g` must be at least this value |
| `velocity_range_kms` | `[-250.0,250.0]` | Increasing finite output velocity limits, LSRK km/s |

Rebinning averages channel overlap. Gaussian mode smooths to the specified target FWHM and resamples. These settings change saved spectra. Display averaging and plot ranges only change their presentation. The upper velocity boundary need not coincide exactly with a channel center.

## 5. Project setup settings

Set these **after `project` and `file in`, before the first `go where`**. They update the new project's configuration. Existing configuration-based runs set them in their configuration before opening/preparing it.

| Key | Default / discovery | Values / meaning |
| --- | --- | --- |
| `tcal_path` | Auto-select only when exactly one packaged Tcal candidate is found | Existing Tcal FITS file; relative path resolved against the project |
| `tsys_root` | `null` | Existing reference directory, or `null` to use the extracted-CAL source; relative to project |
| `full_cabin` | `null` (automatic) | `null`: prefer full cabin pose when available; `true`: require full cabin; `false`: spherical beam offsets using the telemetry-derived sky orientation |
| `coordinate_frame` | `icrs` | `icrs` (RA/Dec) or `galactic` (longitude/latitude) for the map |
| `workers` | `64` | Integer 1–64 processing-worker ceiling; scheduler/memory admission may admit fewer |
| `io_workers` | `4` | Integer 1–64 configured I/O ceiling; implementation can impose tighter admission |
| `pointing_workers` | `2` | Integer 1–64 pointing-worker ceiling; `go where /workers N` overrides this calculation |

External references follow `REFERENCES/SCAN/Mxx/Tsys.fits`. With cabin pose, full-cabin and spherical-offset pointing use the telemetry orientation. Without pose, automatic selection falls back to `spherical_legacy`, which approximates sky orientation using the mechanical angle; `full_cabin true` requires the full pose. A mechanical angle is not itself a sky position angle. See [pointing details](technical_notes.md).

```text
set tcal_path "/data/calibration/Tcal.fits"
set workers 4
set io_workers 4
set pointing_workers 2
set coordinate_frame galactic
set full_cabin true
go where
```

## 6. Baseline component parameters

```text
set baseline_components [{"function":"sincos","range_kms":null,"period_MHz":null},{"function":"polynomial","degree":1,"range_kms":[-1500,1500]}]
```

Components fit in list order, each using the preceding residual. AA and BB have independent coefficients. Up to 16 entries are supported. A range is both the fitting domain and subtraction domain; its component is zero outside that range.

| Field | Default if omitted | Values / meaning |
| --- | --- | --- |
| `function` | `polynomial` | `polynomial` or `sincos` |
| `range_kms` | `null` | Full native band, or finite increasing `[minimum,maximum]` LSRK km/s |
| `degree` | `1` | Polynomial degree, integer 0–20; polynomial components only; evaluated in a stable Chebyshev basis |
| `period_MHz` | `null` | Positive fixed frequency period in MHz, or automatic search for sin/cos |
| `period_range_MHz` | Automatic interval | Positive increasing `[minimum,maximum]` MHz search interval for sin/cos; alternative to a fixed period |

Automatic sin/cos search defaults to periods from one quarter to four times the native frequency span. The component includes a constant plus sine and cosine. Periods are shared within a short chunk/polarization; linear coefficients vary by spectrum. Fit-anchor sampling must resolve a proposed period; FISH reports an error for an undersampled fit. A result at the search boundary is marked for inspection.

```text
# Full-band quadratic only
set baseline_components [{"function":"polynomial","degree":2,"range_kms":null}]

# Sin/cos with a bounded period search, followed by local linear subtraction
set baseline_components [{"function":"sincos","range_kms":null,"period_range_MHz":[1.04,1.14]},{"function":"polynomial","degree":1,"range_kms":[-1500,1500]}]

# Extra intervals excluded from fitting
set baseline_exclusions_kms [[-900,-820],[600,660]]
```

The bounded-period example is valid only with sufficiently fine fitting anchors and enough clean channels. It is an example of syntax, not a recommended period for every observation.

## 7. Configuration-file parameters

`set` exposes the keys in sections 4 and 5, not arbitrary JSON fields. The following additional controls belong to `config.json` and are relevant when preparing a configuration or developing an adapter. The generated project configuration is a starting point; configuration-driven `fastfish` needs its required observation fields explicitly supplied.

| Key / group | New-project value or requirement | Purpose |
| --- | --- | --- |
| `name` | Project name | Product naming, including cube filename |
| `project_root` | Project directory | Project discovery base |
| `input_root` | `PROJECT/org_spec` | Organized science-data root |
| `inputs` | Filled by association | Objects containing `scan`, `beam`, `reference`, `files`; binds SCI files to their reference |
| `scans`, `beams` | Observation-dependent | Scan/feed selection for configured inventory |
| `extracted_cal_root` | `PROJECT/org_cal` | Extracted PSRFITS CAL source |
| `pointing` | Filled by association | Map of scan names to telemetry files |
| `science_timestamp_reference` | `start` | `start` uses UTOBS + EXPOSURE/2; `midpoint` uses already-centered SCI times |
| `rest_freq_ghz` | `1.420405751768` | H I rest frequency, GHz |
| `native_df_hz` | `476.837158203125` initially; replaced by imported file metadata | Native channel spacing, Hz |
| `gain_degree` | `3` | Polynomial degree for SCI/Tsys log-gain transfer; separate from baseline polynomial degree |
| `chunk_rows` | `32` | Native time rows per processing chunk; configured batch engine validates 1–32 |
| `baseline_fit_bin` | `128` | Native channels per ordered-baseline fitting anchor |
| `alternative_fit_kms` | `1000.0` | Legacy alternative-window sensitivity diagnostic; not general uncertainty for arbitrary components |
| `pixel_arcmin` | `1.0` | Prepared automatic spatial-grid pixel size; use `xy_map --cell-arcmin` for a cube-time override |
| `header` | `null` for automatic footprint | Explicit FITS spatial WCS, or automatic grid from selected coordinates |
| `spatial_margin_pixels` | `1.910974050648043` | Configured selection margin around an explicit spatial grid |
| `grid_channel_block` | `64` | Spectral channels in a gridding block |
| `grid_row_block` | `256` | Input rows streamed into a gridding operation |
| `rfi_catalog` | `packaged` | Catalogue path or packaged catalogue; prompt `catalog` is the user-facing loader |
| `rfi_profile` | `null` | Optional catalogue profile name |
| `output_frequency_origin_ghz` | Derived from output velocity boundary | Optional phase/origin of the output channel grid |
| `gpu_device` | `0` | Nonnegative CUDA device index |
| `gpu_memory_fraction` | `0.5` | Per-process allocator fraction, greater than 0 and at most 0.8; not a reserved allocation |
| `output_dir` | Engine default `output`, relative to configuration | Configuration-driven batch output; source/settings are pinned here |
| `fish_run_root` | Path-dependent | Prompt's configured default run location |
| `interactive_selection` | Path-dependent | Existing prepared selection for opening a configuration |
| `omit_gridding` | `false` when absent | Configuration-specific gridding omission; bundled example has its own small-cube path |
| `reference_context_max_rows` | No limit when absent | Adapter/example context limit on reference smoothing |
| `max_workers` | `workers` when absent | Advanced scheduler override of the processing-worker ceiling |
| `stage_io_workers` | `{}` | Optional per-stage I/O limits, e.g. `{"reference":2,"resample":4}`; falls back to `io_workers` |
| `memory_budget_gib` | Host memory when absent, subject to admission limits | Optional scheduler memory budget in GiB; the scheduler also caps its budget at 60% of host total and retains system headroom |
| `memory_wait_seconds` | `300` | Scheduler wait timeout in seconds when tasks cannot be admitted for memory |
| `reference_worker_gib` | `1.5` | Estimated memory per reference worker, GiB, used for admission rather than a hard allocation |

Generated hashes, coordinate paths, scheduler state, recipes and provenance records are output metadata. The tables above describe public commands and user-facing/scientific configuration controls; internal cache and compatibility fields are maintained by the code. [The developer guide](../src/README.md) maps those internals.

## 8. Complete command examples

### Own scans, extracted PSRFITS CAL, Galactic cube

System terminal:

```bash
fish-extract-cal /data/raw_psr --project /data/observation --dry-run
fish-extract-cal /data/raw_psr --project /data/observation
fish --viewer none
```

FISH prompt:

```text
project /data/observation
file in org_spec/SCAN/*/*_N_0002.fits --run-root /data/observation/fish_runs/reduction_01
set tcal_path "/data/calibration/Tcal.fits"
set workers 4
set io_workers 4
set coordinate_frame galactic
go where
set n_t_cal 10
set n_t_apply 10
tsyscal run
wait
applycal run
wait
baseline run
wait
table run
wait
xy_map run --cell-arcmin 1 --validate
wait
status
diagnostics --samples 8
save /data/observation/session_01.json
```

### Own CAL-OFF scans with paired references and optional log-cubic gain

First create `references/SCAN/Mxx/Tsys.fits` with explicit paired CAL inputs for each selected scan/feed, and prepare matching CAL-OFF science files/coordinates. Then:

```text
project /data/observation
file in org_spec/SCAN/*/*_N_0002.fits --run-root /data/observation/fish_runs/direct_01
set tsys_root "references"
set workers 4
set io_workers 4
set gpu false
set gain_method cal_onoff_direct
set cal_gain_model log_cubic
set gain_sigma_mhz 0.5
set n_t_cal 1
set n_t_apply 1
go where
tsyscal run
wait
applycal run
wait
baseline run
wait
table run
wait
xy_map run --cell-arcmin 1 --validate
wait
```

Here 0.5 MHz is an explicit experimental Gaussian sigma, not the default or a universal recommendation. Use `cal_gain_model interpolate` to retain the input gain curve. A flat residual alone is not an absolute-calibration check.

### Bundled example and local/remote inspection

```text
example /data/working/fish_example
settings
tsyscal
applycal
baseline
table
```

The commands above preview the example. Add `run` and `wait` to save each stage, then use `xy_map run --validate` for its small cube. In another system terminal:

```bash
fish-viewer --session-state /data/working/fish_example/fish_session.json --view calibration
fish-viewer --remote user@host --remote-python /path/to/python \
  --session-state /data/working/run/fish_session.json --view calibration
```

## 9. Saved products and parameter changes

`status` prints the actual paths. The prompt workflow generally stores:

| Location within a run | Contents |
| --- | --- |
| `fish_session.json`, `config.json` or configured input snapshot | Session and observation setup |
| `selection.json`, coordinate products | Selected SCI row identifiers, pointings and times |
| `stages/reference/FINGERPRINT/` | References and their provenance |
| `stages/calibration/FINGERPRINT/` | Saved gain coefficients or samples, frequency support and RFI intervals |
| `stages/baseline/FINGERPRINT/` | Per-polarization baseline component records |
| `stages/resample/FINGERPRINT/` | Disk-backed final spectral arrays and coordinates |
| `table_manifest.json` | Current gridding-table location and spectral axis |
| `stages/cube/FINGERPRINT/` | `NAME_cube.fits`, `coverage.fits`, `rfi_contribution_fraction.fits`, sensitivity and missing-fraction maps, summaries/validation |
| Stage log / scheduler / run status | Actual completion, progress and failures |

The directory fingerprint incorporates relevant settings, inputs, source and catalogue. Changed settings can select new stage directories while old results remain. Use matching current upstream products when running a dependent stage. `get INDEX` only changes the previewed spectrum; a batch stage processes the loaded selection.

Coverage describes gridding weights/support. RFI fraction is the weighted contribution of marked samples, not RFI amplitude or contamination probability. Baseline sensitivity is a comparison diagnostic where defined; unavailable values are NaN with a separate missing-fraction map. Arithmetic validation checks computation, not baseline truth or absolute calibration.

## 10. GUI equivalents and source map

| FISH / terminal operation | Qt location |
| --- | --- |
| `project`, `file in`, `restore`, `example` | Processing workflow → Open data |
| `fish-extract-cal` | Extract PSRFITS CAL |
| Setup keys and `go where` | Footprint |
| Reference settings and `tsyscal run` | Tsys calibration |
| Gain source/model, catalogue and `applycal run` | Apply calibration; Gain… inspects the chosen gain |
| Components, masks and `baseline run` | Baseline |
| Spectral output settings and `table run` | Table |
| Cell, validation and `xy_map run` | Cube (xy_map) |
| Plot ranges, rendering, display averaging | Spectrum window → View; display-only |

**Apply settings** saves processing parameters and refreshes preview. **Run** executes the chosen batch stage. The workflow's equivalent-command panel shows the settings/command for that page. A diagnostic export also has its standalone terminal command; not every terminal utility is a GUI button.

For maintainers, update this reference alongside changes to:

- [`commands/shell.py`](../src/fastfish/commands/shell.py): FISH syntax and aliases.
- [`processing/settings.py`](../src/fastfish/processing/settings.py): defaults, setup keys and stage parameters.
- [`calibration/direct.py`](../src/fastfish/calibration/direct.py), [`calibration/curve.py`](../src/fastfish/calibration/curve.py): direct-gain choices and model normalization.
- [`baseline/components.py`](../src/fastfish/baseline/components.py): component schema and fitting domains.
- [`viewer/workflow_ui.py`](../src/fastfish/viewer/workflow_ui.py): GUI controls and equivalent commands.
- [`pyproject.toml`](../pyproject.toml): installed terminal entry points.

Related reading: [Chinese workflow](user_guide_zh.md) · [technical explanations](technical_notes.md) · [bilingual agent guide](../let_agent_read.md).

Calibration input kinds, units/axes, FITS declarations and saved-reference compatibility are specified in the [Developer Guide](../src/README.md#calibration-input-boundary). No additional command-line switch is needed for the schema.

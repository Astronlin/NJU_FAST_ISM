# FISH consolidation audit and proposed calibration interface

**Date:** 2026-12-08. **Scope:** the Mac development working tree, including untracked additions. This is an implementation audit and design proposal, not a new release or a new reduction. No scientific source, settings or observation products were modified by this audit.

## 1. Baseline and present state

The local release tag is named **`v.0.1.0`**, at commit `8225858d153e6c96924e20ee3b79e931dce3ea6c`. The current HEAD is `64d2cb02bc86434e1c59d2e47b6c88055360dbf1`, plus substantial uncommitted work. Calling HEAD alone “the tested version” would omit that work.

At audit collection, comparison against the tag found **46 changed tracked files and 12 untracked files**. The tracked diff was 2,436 additions / 778 deletions; untracked files are additional and are explicitly included in the audit inventory. Those counts precede this audit document. Local tags are not evidence of the present GitHub release state; remote deployments/publication were not checked.

The maintained regression suite ran **44 tests: 43 passed, one CUDA class was skipped because PyTorch was unavailable**. Passing that suite does not establish whole-workflow or arbitrary-backend compatibility. Two additional bounded checks below reproduce defects absent from the suite.

Evidence saved with this audit consists of a per-file SHA256 inventory, current function locations, the regression log, and two small reproduction scripts/results. No full observation was rerun or downloaded.

## 2. What has changed since v0.1.0

| Area | Current implementation | Consolidation decision |
| --- | --- | --- |
| Beam coordinates | Full cabin pose preferred; original angular offsets retained with spherical application and telemetry orientation where available; model-aware coordinate caching and midpoint times | Keep as maintained functionality; retain provenance of actual model and approximation limits |
| Gridding | Exact spherical Gaussian CPU implementation, optional CUDA implementation, weighted scan combination and arithmetic checks | Keep; preserve kernel definition and add independently computed geometry coverage to end-to-end acceptance |
| Input/reference selection | Imported Tsys association, immutable file-stat checks, extracted CAL source selection independent of scan labels | Keep; make the quantity/type explicit rather than inferring it from dictionary fields |
| CAL direct gain | Explicit paired CAL writer/reader, separate input smoothing, channelwise gain application | Keep as an optional path with a clearly bounded input contract; it is not yet an arbitrary raw spectral-CAL extractor |
| Final CAL gain model | Interpolation default; optional log-cubic fit, masking, near-HI normalization and saved representation | Keep optional; document that the controlled IC443 experiment does not validate all possible frequencies/times/masks |
| Mean CRAFTS CAL subtraction | Optional duty-weighted correction, default false, source/timing safeguards and tests | Keep experimental and explicitly tied to its injection timing, not scan pattern |
| Calibration/processing organization | Shared gain helpers, settings/defaults, stage recipes, completion checks, preview cache and job control | Keep; resolve the verified cache defect and reduce parallel execution paths incrementally |
| Gain display and QA | Qt applied-gain/anchor plots; saved-product diagnostic PDFs and merging | Keep; distinguish saved fit evidence from recomputed/eligible masks and avoid hidden science reruns |
| CPU/GPU controls | Explicit optional GPU use, allocator cap and numerical-stage serialization | Keep opt-in; current audit has no CUDA execution evidence |
| Legacy/corrective paths | Separate correction runner with frozen-fit reuse, quality exclusions and conditional ripple assumptions | Keep out of the general default workflow; inspect representation compatibility before advertising it for new gain types |
| Historical routines | Some unused functions retained as commented reference code; compatibility wrappers remain | Do not remove as part of this audit; establish caller/compatibility coverage before cleanup |
| Documentation | Command reference, CAL/bandpass notes, diagnostics and developer/agent guides | Keep; clearly identify development-only features versus released behavior |

The baseline component system and GUI workflow already existed in v0.1.0; they are not all new features introduced by this work. The actual delta includes refactoring and reliability work beyond the two originally prioritized changes of pointing and gridding. That broader scope must be visible when preparing a release.

## 3. Actual processing paths today

### A. Extracted high-cadence PSRFITS CAL → SCI/Tsys transfer

```text
io/extract_cal_batch.py → io/extract_crafts_cal.py
    raw supported PSRFITS layout → extracted CAL ON/OFF
calibration/extracted.py: rebuild_reference
    timing-specific 1.2 normalization → ON-OFF time smoothing
    matched, 16-channel-smoothed Tcal → OFF-equivalent reference temperature
    reference time smoothing
calibration/extracted.py: temperature_interpolator
    reference temperature at effective SCI midpoint times
calibration/gain.py: calibrate → processing/spectral.py: frequency_gain
    SCI/reference-temperature candidates → masked log-polynomial gain
    native SCI counts / fitted gain → AA/BB kelvin spectra
```

The hard-coded high-cadence duty convention belongs to this adapter. It is not a property of drift versus OTF scanning. Optional mean-CAL removal modifies the corresponding reference/application consistently and remains off by default.

### B. External temperature reference → SCI/Tsys transfer

```text
external method → SCAN/Mxx/Tsys.fits
    HDU 2 MJD + TSYS_PSR (K), time / AA-BB / frequency
reference.py: reference_data → smoothing and time interpolation
gain.py: calibrate → same SCI/Tsys transfer and native application as A
```

A temperature-only file cannot recover the independent diode gain. The source reference must be appropriate for the subsequent gain-transfer estimator; any externally derived temperature is not automatically physically interchangeable.

### C. Explicit paired spectral CAL → direct gain

```text
acquisition adapter identifies states, normalization and paired OFF-at-ON
calibration/direct.py: write_cal_reference
    Tsys.fits + CAL_INPUTS (CAL_DELTA, CAL_OFF, TCAL)
calibration/direct.py: read_direct_reference
    ON-OFF time smoothing
    optional separate frequency smoothing of ON-OFF and Tcal
    gain = smoothed difference / smoothed Tcal
    gain time smoothing and interpolation to SCI times
calibration/gain.py + calibration/curve.py
    keep/interpolate gain, or optional masked log-cubic final curve
    selected SCI_OFF / gain → AA/BB kelvin spectra
```

The package supplies the paired-input exchange and writer. It does **not** yet supply a general raw spectral-backend state/phase decoder. Current IC443 experiments had their own pairing/calibration scripts outside the package. The standard input requires the caller to supply CAL-OFF science rows; current generic ingestion does not independently prove that those rows are OFF.

### Shared downstream path

```text
calibrated native AA/BB spectra in K
  → ordered baseline components, masks and fit records
  → common LSRK spectral grid, final (AA+BB)/2 and diagnostic fields
  → per-scan weighted gridding
  → weighted combination of all scans
  → arithmetic/support/fraction/missingness validation
```

`processing/stages.py` is the prompt/Qt execution path; `preview.py` reuses the gain/baseline calculations on bounded chunks. RA versus Dec scanning does not require a separate gridding formula.

## 4. Confirmed issues and integration limits

### F1 — Stale gain preview after changing H I protection (high priority)

**Evidence:** `calibration/gain.py:calibrate` passes `protect_kms` to RFI detection, but `processing/preview.py:PreviewDataset.calibrated` does not include it in the calibration cache key. The bounded reproduction requested 250 then 300 km/s and observed the original 250 km/s result; the calculation was called only once.

**Consequence:** a preview after changing this parameter can retain old RFI/gain decisions while a fresh batch calculation sees the new value. This is a cache-correctness defect; the test isolates the key rather than asserting a specific observed RFI feature.

**Next fix:** derive the preview calibration cache dependency set from effective calculation inputs, add a regression that changes a relevant setting, and compare fresh/cached results. Keep scientific defaults unchanged.

### F2 — Compressed SCI input accepted but unsupported by raw streaming reads (high priority)

**Evidence:** `io/file_input.py:native_name` accepts `.fits.gz`. `io/fits_stream.py:spectral_metadata` reads physical bytes using decompressed-HDU offsets. A two-row fixture succeeded as ordinary FITS but failed as `.fits.gz` with `TypeError: buffer is too small for requested array`. The same raw mmap approach also needs an explicit compressed-input policy.

**Consequence:** filename acceptance overstates working SCI input support. Extracted CAL gzip reading is a separate Astropy-based path and must not be conflated with this issue.

**Next fix:** initially reject compressed SCI early with an actionable conversion instruction, or implement explicit bounded decompression/cache with provenance. Choose one policy and test both metadata and spectral reads. Do not silently reinterpret compressed bytes.

### F3 — Raw spectral CAL ingestion is an adapter gap

`direct.py` validates paired arrays but assumes the caller already identified injection states, switching transitions, temporal matching and count normalization. These assumptions are not yet a structured, enforceable science-selection contract. A file reading successfully does not establish valid CAL pairing.

**Next step:** implement adapter output metadata and selection receipts before adding another observation-name switch. Provide one verified adapter for the actual IC443 injection schedule, independently of whether the telescope scans OTF.

### F4 — Reference quantity is implicit in some shared names

`temperature_interpolator` returns gain rather than temperature when the reference dictionary contains `gain`. `temperature_reference.npz` can consequently contain either reference temperature or direct-gain data. Current guards distinguish the branches, but the names and implicit key dispatch make extensions error-prone.

**Next step:** add an explicit representation kind/units contract at the boundary, keeping current adapters through compatibility conversion. Do not rewrite the numerical algorithms just to rename an array.

### F5 — Two batch execution paths have different capability boundaries

`processing/pipeline.py:run_stage` rejects `cal_onoff_direct`; the prompt/Qt `processing/stages.py` path supports it. The older `fastfish reduce` and new staged workflow also do not expose identical baseline paths/settings. User-facing terminal and GUI commands therefore do not yet imply one universal batch engine.

**Next step:** use the prompt/Qt stage implementation as the shared target. First document the legacy engine as bounded compatibility, then route common operations through one tested path in small changes. Preserve existing saved recipes.

### F6 — Portability and pointing approximation need visible contracts

The Qt remote launcher still has a server-specific source fallback when remote Python/source are omitted. Project discovery expects organized filenames and one matching `.xlsx` telemetry file per scan. These are real input conventions, not general FAST metadata discovery.

With no cabin pose columns, automatic pointing selects `spherical_legacy`, which approximates sky rotation using the mechanical angle. Full cabin and pose-oriented spherical offsets are not the same evidence level as this legacy fallback.

**Next step:** use explicit install/adapter discovery, record actual pointing model in QA, and surface approximation status. Preserve the existing explicit `full_cabin=true` requirement option.

### F7 — Numerical validation is layered, not universal science validation

Production `validate` compares direct accumulation with merged output through the same grid implementation at sampled channels. It is valuable for arithmetic/support/partitioning, but is not an independent proof of every geometry calculation. `test_cpu_grid.py` provides separate brute-force checks on small fixtures. CUDA tests were skipped here.

The new log-cubic package option also uses the existing ±700 km/s gain mask and per-time gains; the IC443 experiment used a file-level estimator and fixed common controls. Its favorable statistics do not certify every use of the general option. The preservation of input conversion near H I is an explicit modeling choice.

**Next step:** retain analytic/brute-force checks and add small end-to-end fixtures for every supported adapter and gain representation. Check line response and metadata as well as residual flatness.

### F8 — Some fixed assumptions still bound “most FAST observations”

Current ingestion expects fixed-width unscaled numeric FITS columns, a known DATA layout and AA/BB ordering. Processing groups 128 native channels into gain/baseline anchors. The calibration RFI search in `gain.py` currently uses a spectrum averaged over time and AA/BB; a general per-polarization union is not established by that code path.

**Next step:** declare supported layouts/polarizations and anchor-resolution constraints in preflight. Treat any change to detector behavior as a scientific change with separate tests, not incidental refactoring.

## 5. What belongs in the package, and what remains experimental

**Maintained core:** telemetry/coordinate calculation, explicit reference association, the common stage runner, scientific gain application, baseline components, spectral table, exact-sphere gridding/combination, completion checks and saved-product diagnostics.

**Optional scientific choices:** direct versus transferred gain, input frequency smoothing, final log-cubic curve, baseline function lists, and timing-specific mean CAL removal. Retain explicit settings/defaults and provenance. An experimental option can be part of the package without becoming the default.

**Outside the generic production core:** one-off IC443 calibration/rebuild scripts, point-source bandpass trials, the 1.1-MHz residual investigations and the dataset-specific correction policy. Keep their scientific evidence and reproducibility receipts under experiment workspaces. Promote only the reusable interface/math that has an independently stated contract and tests.

**Compatibility code:** retain wrappers and frozen-run readers until a documented migration/reconstruction test covers removal. Commented historical code is not counted as a supported callable feature.

## 6. Proposed adapter → shared-core interface (not yet implemented)

Use one explicit boundary with typed quantity metadata, not a large hierarchy of observation-mode classes. Scan pattern and CAL acquisition are separate metadata.

### Science block

| Field | Proposed contract |
| --- | --- |
| `counts` | Numeric `(time, frequency, polarization)` array; AA/BB explicitly named |
| `frequency_ghz` | Topocentric channel centers; direction/uniformity validated; preserve exact axis definition |
| `mjd_utc_midpoint` | Effective integration midpoint for every selected row |
| `exposure_s` | Positive exposure for each row; raw timestamp convention recorded |
| `row_id`, `source_file` | Lossless mapping back to original rows |
| `science_state` | OFF, mixed duty, or externally defined; unknown status requires an explicit handling choice |
| `validity` | Separate finite-data, CAL-transition, reference-quality and RFI flags; flags do not silently delete/reorder rows |
| `pointing` | Matched RA/Dec or reconstructable telemetry, with frame/model and actual selected row IDs |

### Calibration input

| Representation | Required quantity and provenance |
| --- | --- |
| `reference_temperature` | OFF-equivalent reference K, independent time/frequency axes, AA/BB labels, validity/support and derivation provenance |
| `paired_cal` | Normalized ON/OFF, OFF-at-ON pairing relation, difference, Tcal K, exposure normalization, diode level, injection timing/phase, transition exclusions |
| Future externally derived `gain_samples` | Positive count/K gain plus axes, uncertainty/quality/support and derivation; separate from a temperature reference |

Allow independent CAL and SCI file boundaries/cadences. One SCI file need not map to one CAL file. The adapter should identify all required temporal support once per scan/feed and supply bounded reads to the common estimator. Reuse should follow actual dependencies, not filenames alone.

**Temperature references and gains must never be interchangeable just because their arrays have the same shape.** Each boundary declares kind, units, axis order, frequency/time conventions and valid support. Existing `(time, polarization, frequency)` FITS reference arrays can be adapted explicitly; do not silently change their on-disk convention.

### Final gain and calibrated output

The estimator returns a `GainRecord` containing source/estimator, model kind, coefficients or samples, explicit frequency normalization/pivot, native support, actual fit masks when available, time interpolation policy, input receipts and scientific settings. If GPU fit membership is unavailable, record that rather than inventing anchors.

Application is common: evaluate gain on native SCI centers, divide counts by count/K gain, apply only the explicitly configured additive-CAL term, and return `(time, frequency, AA/BB)` K plus propagated validity and original row IDs. This stage does not impose baseline subtraction or table smoothing.

Baseline, table and gridding then consume this same calibrated representation, independent of the acquisition adapter. Main-beam conversion or beam homogenization would be separate explicit operations, not hidden here.

## 7. Consolidation sequence and acceptance

1. **Reliability fixes first:** fix F1/F2 with their reproductions promoted into regression coverage. Keep production defaults and existing valid-input outputs unchanged.
2. **Declare the boundary:** explicit reference/gain kinds, axis/unit/state/row-selection metadata and preflight validation. Keep adapters to today's saved files.
3. **One supported spectral-CAL adapter:** implement the known IC443 schedule/state convention and document its limits; preserve extracted PSRFITS as a separate adapter.
4. **Shared execution:** incrementally route terminal and Qt stage requests through the same recipes/calculation functions; keep old entry points as clearly bounded compatibility.
5. **Bounded end-to-end matrix:** extracted PSRFITS → transferred gain; external temperature → transferred gain; paired spectral CAL → direct interpolation; paired spectral CAL → log-cubic. Verify reference→gain→baseline→table→cube, actual spawned worker configuration, saved reconstruction, row/coordinate agreement, missingness and independent small-map geometry.
6. **Documentation and packaging:** test installed console scripts, source/wheel contents, bundled example and Python/dependency support; align command/Chinese/website docs. A runtime or example packaging failure is distinct from a numerical failure.
7. **Distribution:** commit a reviewable verified build, then synchronize requested installations. Publication/release remains a separate explicit action.

Acceptance includes unchanged default results on matched supported inputs; protected weak-line response; explicit rejected/unsupported input behavior; deterministic saved reconstruction; equivalent CLI/Qt recipes; bounded worker/memory/I/O behavior; correct completion status; and linked provenance/QA. A flatter baseline alone is not sufficient.

**Immediate next implementation task:** repair the two reproduced reliability defects before changing the calibration architecture. This audit is ready for that work; it does not declare the consolidation or broad FAST compatibility complete.

## 8. Code and documentation entry points

- [Command reference](command_reference.md): supported commands, flags and configuration controls.
- [Developer guide](../src/README.md): module organization.
- [Calibration sources](../src/fastfish/calibration/extracted.py), [paired CAL inputs](../src/fastfish/calibration/direct.py), [final curve](../src/fastfish/calibration/curve.py), [application](../src/fastfish/calibration/gain.py).
- [Stage execution](../src/fastfish/processing/stages.py), [preview/cache](../src/fastfish/processing/preview.py), [legacy engine](../src/fastfish/processing/pipeline.py).
- [SCI reader](../src/fastfish/io/fits_stream.py), [file discovery](../src/fastfish/io/file_input.py), [project association](../src/fastfish/io/project_input.py).
- [Coordinates](../src/fastfish/pointing/coordinates.py), [gridding](../src/fastfish/acceleration/gridding.py), [worker GUI protocol](../src/fastfish/viewer/worker.py).


## 9. Fix follow-up — 2026-12-08

F1 and F2 were subsequently fixed in the Mac development working tree; the audit above preserves the original evidence.

- **F1:** calibration preview cache keys now include `protect_kms`, gain degree and rest frequency. Identical settings still reuse the cached result. A nondefault protection width also changes the batch calibration fingerprint, while the default-width historical fingerprint layout remains compatible. Reference-stage fingerprints stay unchanged by a protection-only edit. Changing protection can therefore require rerunning `applycal run` before baseline/table/cube.
- **F2:** file selection, SCI metadata and fixed-table streaming reject compressed inputs with a `ValueError` explaining how to decompress a copy. Detection checks both suffix and compression signatures, including renamed gzip input. The Astropy-based extracted-CAL gzip path is unchanged. No automatic decompression, source deletion or product conversion was introduced.
- **Regression coverage:** `tests/test_input_and_cache.py` checks real calibration cache behavior, fresh-versus-cached numerical agreement, reuse under baseline-only edits, batch dependencies, direct/glob/list compressed selections, direct low-level access, renamed compression, unchanged uncompressed times/data and preservation of input bytes.

These are reliability fixes, not a change to the scientific gain/baseline equations or default parameters. The adapter/interface and execution-path work in sections 6–7 remains pending.


## 10. Input-contract follow-up — 2026-12-08

The first boundary implementation is now present: explicit reference-temperature and gain types, a paired-input validator, units/axis/time checks, FITS declarations, metadata-preserving stage serialization, and a compatibility boundary for untyped historical records. The former implicit gain-versus-temperature choice in interpolation is validated by the declared quantity; the historical function name remains compatible. Details and implementation limits are in the [calibration input contract](calibration_input_contract.md).

This addresses the representation ambiguity at the reference boundary. It does not implement raw spectral-CAL state identification, prove external reference validity, unify the two batch engines, or complete the end-to-end adapter matrix. Those remain the next consolidation tasks.

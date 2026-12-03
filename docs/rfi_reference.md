# RFI catalogue: search priors and observed flags

FISH uses a catalogue to decide **where to search** for interference.
A frequency becomes a baseline exclusion only after a feature is detected in the
observed spectrum. A catalogue entry can be absent in a particular observation.

## Choose a catalogue

In the Qt viewer, open **Workflow → RFI catalogue…**. Select a package-format JSON
and, optionally, an observation profile. In a remote viewer the path is on the
data server. In FISH:

```text
catalog packaged
catalog /data/PROJECT/rfi_catalog.json --profile IC443_2021
catalog
```

The last command displays the current choice. A blank profile uses published
search priors without an empirical observation profile. A named profile must cover
the loaded scans. FISH validates and copies the catalogue and its declared
published table into the session's `fish_runs/rfi_catalogues/`.
The selected catalogue applies to subsequent previews and stage runs.

Use [rfi_catalog.json](../src/fastfish/data/rfi_catalog.json) as the format example:
`schema_version` is 1 and frequencies are **topocentric MHz**. If it declares
`published_statistics`, provide the associated statistics JSON as well.
A catalogue change selects new stage fingerprints; run required dependencies
under the new settings.

## How to read the flags

| Display | Meaning |
| --- | --- |
| Red | Detected RFI candidates; excluded as baseline anchors, channels retained |
| Gray | Protected astronomical H I interval |
| Purple | User-specified baseline-only exclusions |
| Zero detected intervals | This detector found none; other interference may remain |

The detection uses positive high-pass peaks in short time chunks. A candidate
must exceed `max(0.15 K-equivalent, 6 × robust scatter)`. Empirical seeds allow
0.8 MHz drift; positive-intensity published bins are searched within 0.1 MHz.
Absent or weak candidates create no fallback mask. Detection and padding respect
the configured protected H I interval. Inspect AA/BB and time/beam consistency,
especially for weak, narrow, transient or uncatalogued interference.

## What the published references contain

| Reference | Coverage and interpretation |
| --- | --- |
| FAST statistics, ScienceDB V2 | 5001 bins, 0.1 MHz sampling, about 300 hours during 29 July–11 September 2021; threshold about 0.324 K |
| Official July 2021 tower-site bands | Separate monitoring-antenna measurements; not a complete receiver-interference inventory |
| HiFAST III, section 6.1 | Historical harmonic patterns with epoch and feed/polarization qualifications |

The statistics include Galactic H I around 1420.5 MHz. High occupancy there can
be astronomical. IC443's January/February 2021 observations predate this table;
a matching bin supports historical frequency co-location, not an emitter identity.
Zero recorded intensity also does not establish clean data.

The 8.1/16.2 MHz compressor pattern was reported before shielding in late July 2021.
The 0.5 MHz ADC pattern depends on feed/polarization. The 0.37 MHz L-band pattern
was reported for a few days in late November 2022. These descriptions do not
provide universal masking frequencies.

## Files, provenance and programmatic lookup

- [Packaged catalogue](../src/fastfish/data/rfi_catalog.json): source references, profiles and IC443 comparisons.
- [Published table](../src/fastfish/data/fast_rfi_statistics_zhang2022.json): all numeric rows, source URLs and checksums.
- The preserved source `rfi_statis.txt` has 275335 bytes and MD5 `514051d82b50c92bdef040ba206c5826`.
- The source DOI redirects to `10.57760/sciencedb.j00001.00313`; the dataset is CC0.

Use `load_published_statistics(catalog, base_dir)` and
`lookup_published_statistics(frequency_MHz, catalog, base_dir)` from
`fastfish.rfi.catalog` for advisory lookups. Updating reference files changes
future processing; already-saved masks remain those of their original run.

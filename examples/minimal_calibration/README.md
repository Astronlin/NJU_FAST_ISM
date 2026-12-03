# Minimal FISH example

Use 32 real Sun17_A_01 / M01 spectra to build a spectral table on a common LSRK velocity grid.

## 1. Prepare the session

From the repository root, in your system terminal, install and launch FISH. Choose a fresh path if `~/fish-example` already contains files.

```bash
python -m pip install -e '.[qt]'
fish --viewer qt
```

For terminal-only use, start with `fish --viewer none`.

## 2. Run the stages in FISH

At the `fish>` prompt, create the session and run the stages below. Continue after each `wait` reports completion.

```text
example ~/fish-example
tsyscal run
wait
applycal run
wait
baseline run
wait
table run
wait
status
```

These stages build the temperature reference, calibrate SCI, subtract the baseline and resample the spectra. The default result has **32 × 2485** samples and is indexed by `~/fish-example/table_manifest.json`. Inspect the residual and resampled spectrum in the viewer. Use full scan data to build a spatial cube.

## Files

| File | Purpose |
| --- | --- |
| README.md | Commands for the complete example. |
| data/science.fits | 32 real SCI integrations from Sun17_A_01 / M01. |
| data/on_off.fits | Extracted noise-diode ON/OFF CAL. |
| data/tcal_reference.fits | FITS noise-diode temperature reference. |
| data/pointings.npz | Saved pointings, timestamps and LSRK correction factors. |
| data/provenance.json | Input sources, checksums and original CAL filename. |

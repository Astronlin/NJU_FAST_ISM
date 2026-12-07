# Minimal FISH example

Use 32 real Sun17_A_01 / M01 spectra to build a spectral table and a small teaching cube on a common LSRK velocity grid.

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
xy_map run --validate
wait
xy_map
```

These stages build the temperature reference, calibrate SCI, subtract the baseline and resample the spectra. The default result has **32 × 2485** samples and is indexed by `~/fish-example/table_manifest.json`. The final command prints the directory containing `Sun17_A_01_M01_teaching_cube.fits`,
`coverage.fits` and `validation.json`. The default teaching cell size is 0.5 arcmin.
Check `passed: true` in the validation report.

In Qt, complete **Table → Save spectral table**, then open **Cube (xy_map)** in
**Processing workflow**, keep **Validate cube** selected, and click **Build cube**.
Choose a channel and click **Show channel from saved cube** when processing finishes.

**Teaching cube.** The 32 integrations lie along one short M01 track. Use the cube
to practise gridding, validation and channel inspection. Use scans that cover the
target field for scientific mapping.

## Files

| File | Purpose |
| --- | --- |
| README.md | Commands for the complete example. |
| data/science.fits | 32 real SCI integrations from Sun17_A_01 / M01. |
| data/on_off.fits | Extracted noise-diode ON/OFF CAL. |
| data/tcal_reference.fits | Noise-diode temperature reference for the example. [Choose a reference for your own data](../../Tcal/README.md). |
| data/pointings.npz | Saved pointings, timestamps and LSRK correction factors. |
| data/provenance.json | Input sources, checksums and original CAL filename. |

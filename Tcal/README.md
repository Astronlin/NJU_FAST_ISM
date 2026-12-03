# Tcal: noise-diode temperature reference

Tcal gives the injected noise-diode temperature as a function of frequency,
feed and polarization. FISH combines it with extracted ON/OFF CAL data to build
the temperature reference used to calibrate SCI.

## Choose a file

After importing SCI, set the observation's Tcal FITS path in the FISH prompt before
running `go where`:

```text
set tcal_path "/opt/FISH/Tcal/observation.fits"
```

Choose the reference by observation date, receiver, feed, polarization and frequency
coverage. A file being present in this folder does not establish that it suits a
new observation. Project discovery selects a packaged FITS automatically only
when this folder contains exactly one candidate; inspect that choice before use.

## File included here

`CAL.20201014.low.W.fits` is retained from the original example. Its internal
`FROM` field names `lowcal_20201014_W_tny.npz`. The original provider and applicability
to other observations have not been independently established. The bundled
Sun17 example uses its own compact Tcal extract, with provenance under
`examples/minimal_calibration/data/`.

Already-built temperature references incorporate their chosen diode calibration.
Tcal is needed when building temperature references from extracted CAL.
See the [data preparation guide](../docs/user_guide_zh.md#3-准备自己的观测)
for the current input layout and processing steps.

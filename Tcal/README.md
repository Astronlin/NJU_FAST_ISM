# Tcal noise-diode temperature reference

FISH combines `Tcal`, the injected noise-diode temperature in kelvin, with
CAL ON/OFF data to build the temperature reference used to calibrate the science spectra.

## Choose a reference for your observation

1. Use the observation log to identify the receiver and the noise level (low or high).
   Choose a calibration measured close to your observation and check that it covers
   the recorded frequency band, feeds and polarizations. [FAST noise-diode calibration reports](https://fast.bao.ac.cn/cms/category/telescope_performance/noise_diode_calibration_report/)
2. FISH reads a FITS table with `FREQ` in MHz and `TCAL` in K. The official
   high/low archives contain text tables. Ready-to-use FITS conversions are
   available for several dates. [Tcal FITS archives](https://github.com/jyingjie/hifast-tcal-data/releases)
3. After `file in` and before `go where`, point FISH to the extracted FITS file.
   In the graphical interface, use **Processing workflow → Footprint → Tcal FITS file**.

   ```text
   set tcal_path "/data/PROJECT/tcal/observation.fits"
   ```

## Bundled Sun17 example

The example includes a compact extract of the October 14, 2020 low-noise W-band
reference for the bundled Sun17 spectra. [Sun17 example](../examples/minimal_calibration/README.md)

An existing Tsys temperature reference already incorporates its selected Tcal.

[Data preparation guide](../docs/user_guide_zh.md#处理自己的观测)

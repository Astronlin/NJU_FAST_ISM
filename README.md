<p>
  <img src="docs/branding/fish-logo-stand-v2.png" alt="FISH — FAST Interstellar HI" width="520">
</p>

# FISH

FISH (**FAST Interstellar HI**) is a Python pipeline for FAST spectral-line data. It provides noise-diode
CAL extraction, pointing, temperature calibration, RFI identification, baseline
subtraction, spectral resampling and cube gridding. Use the command line for
processing and the Qt viewer to inspect spectra and adjust parameters.

[GitHub project](https://github.com/Astronlin/NJU_FAST_ISM)

## Installation

From the repository root, in an activated Python environment:

```bash
python -m pip install -e '.[qt]'
fish --viewer qt
```

## Built-in example

The [Sun17_A_01 / M01 example](examples/minimal_calibration/README.md) is in
`examples/minimal_calibration/`. It includes 32 real science integrations,
AA/BB polarizations, matching CAL, Tcal and pointings. The example demonstrates
calibration, baseline subtraction and resampling to a spectral table.

```bash
python examples/minimal_calibration/run_workflow.py --output "$HOME/fish-example"
fish-viewer --session-state "$HOME/fish-example/fish_session.json"
```

## Documentation

- [中文简明指南（PDF）](docs/FISH_原始数据到立方体_中文简明指南.pdf)
- [Local documentation](docs/README.md)
- [Quick start](https://astronlin.github.io/tutorials/fish-calibration/)
- [Detailed tutorial](https://astronlin.github.io/tutorials/fish-calibration/detailed.html)
- [AI assistant guide · 中文 / English](let_agent_read.md)
- [Developer guide and source map](src/README.md)
- [RFI catalogue](RFI_REFERENCE.md) · [GPU options](GPU.md) · [Technical notes](docs/technical_notes.md)

## License

[GNU GPL v3](LICENSE).

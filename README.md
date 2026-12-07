<p>
  <img src="docs/branding/fish-logo-stand-v3.png" alt="FISH — FAST Interstellar HI" width="520">
</p>

# FISH

**FISH (FAST Interstellar HI)** is a Python pipeline for FAST spectral-line observations.
It covers CAL extraction, temperature calibration, RFI identification, baseline
subtraction, spectral resampling and cube gridding. Run each stage from the FISH
prompt or the Qt **Processing workflow**. The workflow shows the equivalent
commands alongside its settings.

[GitHub](https://github.com/Astronlin/NJU_FAST_ISM) ·
[Releases](https://github.com/Astronlin/NJU_FAST_ISM/releases) ·
[中文操作指南](docs/user_guide_zh.md) ·
[Online quick start](https://astronlin.github.io/tutorials/fish-calibration/)

## Install

In a system terminal (Python 3.8 or newer):

```bash
git clone https://github.com/Astronlin/NJU_FAST_ISM.git
cd NJU_FAST_ISM
python3 -m venv .fish-venv
source .fish-venv/bin/activate
python -m pip install -e '.[qt]'
```

For command-line-only servers, install with `python -m pip install -e .`
and start `fish --viewer none`.

Start the graphical workflow with `fish-viewer`.

## Try the bundled real-data example

Run from the repository root, using a new output directory:

Follow the [example README](examples/minimal_calibration/README.md) to prepare the session and run the stages at the FISH prompt or in the Qt workflow.

The [Sun17_A_01/M01 example](examples/minimal_calibration/README.md) includes 32
real SCI integrations, CAL, Tcal and measured pointings. It runs calibration,
baseline subtraction, resampling to a 32×2485 spectral table and gridding to a
small teaching cube. The cube shows one short beam track and is for practice.

## Find the right guide

- [Documentation index](docs/README.md): user, parameter and developer guides.
- [Choose and download a Tcal reference](Tcal/README.md) for your observation.
- [中文简明指南 PDF](docs/FISH_原始数据到立方体_中文简明指南.pdf): a short printable workflow.
- [Detailed online tutorial](https://astronlin.github.io/tutorials/fish-calibration/detailed.html): step-by-step viewer and terminal use.
- [AI assistant guide · 中文 / English](let_agent_read.md): task setup, commands and source map.
- [Developer guide](src/README.md): where to read and change the code.

## License

[GNU GPL v3](LICENSE).

<p>
  <img src="docs/branding/fish-logo-stand-v3.png" alt="FISH — FAST Interstellar HI" width="520">
</p>

# FISH — FAST Interstellar HI

**FISH** is a Python pipeline for FAST spectral-line observations. It covers CAL extraction, temperature calibration, RFI identification, baseline subtraction, Doppler-aligned spectral resampling, and FITS cube gridding.

Run every stage either from the interactive `fish>` prompt or from the Qt **Processing workflow** (which displays the equivalent commands alongside each setting).

[Online Quick Start](https://astronlin.github.io/tutorials/fish-calibration/) ·
[Detailed Online Guide](https://astronlin.github.io/tutorials/fish-calibration/detailed.html) ·
[中文操作指南](docs/user_guide_zh.md) ·
[Documentation Index](docs/README.md) ·
[Releases](https://github.com/Astronlin/NJU_FAST_ISM/releases)

---

## Install

Requires Python 3.8 or newer. Run in a system terminal:

```bash
git clone https://github.com/Astronlin/NJU_FAST_ISM.git
cd NJU_FAST_ISM
python3 -m venv .fish-venv
source .fish-venv/bin/activate
python -m pip install -e '.[qt]'
```

- **Desktop (with Qt viewer):** install `.[qt]` above, then launch `fish-viewer` or `fish --viewer qt`.
- **Headless server (CLI only):** install with `python -m pip install -e .` and run `fish --viewer none`.

---

## Try the bundled real-data example

The repository includes a compact real dataset from `Sun17_A_01 / M01` (32 SCI integrations, extracted CAL, Tcal, and measured pointings). It runs through calibration, baseline subtraction, resampling (32 × 2485 spectral table), and gridding to a small teaching cube.

Follow the [example README](examples/minimal_calibration/README.md) to create a session and run the stages in `fish>` or Qt.

---

## Documentation

Browse the full [Documentation Index](docs/README.md), or jump directly by role:

### For Users
- **Start here:** [中文操作指南](docs/user_guide_zh.md) · [中文简明指南 (PDF)](docs/FISH_原始数据到立方体_中文简明指南.pdf) · [Online Quick Start](https://astronlin.github.io/tutorials/fish-calibration/)
- **Command & parameter lookup:** [Complete Command Reference](docs/command_reference.md) · [Technical Reference](docs/technical_notes.md)
- **Calibration & QA:** [Tcal Reference Guide](Tcal/README.md) · [Direct CAL & Gain Options (中文)](docs/direct_cal_gain_zh.md) · [Diagnostic Reports (中文)](docs/diagnostic_reports_zh.md)
- **RFI & GPU:** [RFI Reference](docs/rfi_reference.md) · [GPU / CUDA Guide](docs/gpu.md)

### For Developers & AI Assistants
- **Codebase & architecture:** [Developer Guide](src/README.md) · [Calibration Input Contract](docs/calibration_input_contract.md)
- **AI assistant guide (中文 / English):** [let_agent_read.md](let_agent_read.md)

---

## License

[GNU GPL v3](LICENSE).

# FISH Documentation / 文档导航

Start with one workflow guide, then use the reference and topic guides when you need specific parameters, calibration details, or code pointers.  
先选一份操作指南上手，遇到具体问题再查阅命令参数、定标专题或代码说明。

> **Conventions / 约定：**
> - Commands labelled **system terminal** run in your OS shell.
> - Commands labelled **FISH** run at the `fish>` prompt.
> - Example paths show a directory layout — replace them with your own paths.

---

## 1. Getting Started / 快速上手

| Guide / 文档 | Best for / 适用场景 |
| --- | --- |
| [Online Quick Start](https://astronlin.github.io/tutorials/fish-calibration/) · [Detailed Guide](https://astronlin.github.io/tutorials/fish-calibration/detailed.html) | Interactive English web tutorials (screenshots, Qt viewer walkthrough, CLI workflow) |
| [中文操作指南](user_guide_zh.md) | 完整的中文安装、数据处理、定标、基线与成图流程 |
| [中文简明指南 (PDF)](FISH_原始数据到立方体_中文简明指南.pdf) | 适合打印或速查的简短流程图与步骤 |
| [Bundled Sun17 Example](../examples/minimal_calibration/README.md) | Run a 5-minute real-data test (`Sun17_A_01/M01`) locally |

---

## 2. Command & Parameter Reference / 命令与参数参考

| Guide / 文档 | Best for / 适用场景 |
| --- | --- |
| [Complete Command Reference](command_reference.md) | Every terminal command, `fish>` prompt command, session setting, default, and example |
| [Technical Reference](technical_notes.md) | Underlying equations, parameter behavior, pointing models, and viewer controls |
| [Tcal Reference Guide](../Tcal/README.md) | Selecting and downloading the right noise-diode `Tcal` file for your observation |
| [RFI Reference](rfi_reference.md) | Configuring the advisory RFI catalogue and observed-spectrum detection |
| [GPU / CUDA Guide](gpu.md) | Hardware requirements, measured benchmarks, and when to enable `gpu` |

---

## 3. Calibration & Diagnostics / 定标与诊断专题

| Guide / 文档 | Best for / 适用场景 |
| --- | --- |
| [直接 CAL 增益与曲线选项 (中文)](direct_cal_gain_zh.md) | 使用 `cal_onoff_direct` 及可选 `log_cubic` 增益模型的说明与适用条件 |
| [诊断报告与 QA 导出 (中文)](diagnostic_reports_zh.md) | 使用 `diagnostics` 导出各阶段 PDF 诊断图与合并 QA 报告 |
| [频带定标诊断记录 (中文)](calibration_bandpass_zh.md) | 理解 CAL 差谱、`Tcal` 温标形状差异与约 1.1 MHz 残差 |

---

## 4. Developer & Internal Notes / 开发者与架构

| Guide / 文档 | Best for / 适用场景 |
| --- | --- |
| [Developer Guide](../src/README.md) | Module map, execution flow, data contracts, and how to add features safely |
| [Calibration Input Contract](calibration_input_contract.md) | Typed `CalibrationSeries` / `PairedCalInput` boundary, units, axes, and FITS headers |
| [Bilingual AI Assistant Guide](../let_agent_read.md) | Concise task setup, commands, and source map for AI coding assistants (中文 / English) |
| [Development Audit (2026-12-08)](consolidation_audit_20261208.md) | Consolidation scope, changes since `v0.1.0`, and integration notes |
| [Branding & Logos](branding/README.md) | Official FISH logo assets and usage |

---

## Archive

Historical PDFs live in `archive/`, and earlier [design and presentation materials](archive/design/README.md) live in `archive/design/`. The Markdown guides above describe the current package.

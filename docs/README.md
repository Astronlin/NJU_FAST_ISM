# FISH Documentation / 文档导航

Start with one workflow guide, then use the command or technical reference for specific parameters, calibration details, or code pointers.  
先选一份操作指南上手，遇到具体问题再查阅命令参考、技术说明或开发者指南。

> **Conventions / 约定：**
> - Commands labelled **system terminal** run in your OS shell.
> - Commands labelled **FISH** run at the `fish>` prompt.
> - Example paths show a directory layout — replace them with your own paths.

---

## 1. Getting Started / 快速上手

| Guide / 文档 | Best for / 适用场景 |
| --- | --- |
| [Online Quick Start](https://astronlin.github.io/tutorials/fish-calibration/) · [Detailed Guide](https://astronlin.github.io/tutorials/fish-calibration/detailed.html) | Interactive English web tutorials (screenshots, Qt viewer walkthrough, CLI workflow) |
| [中文操作指南](user_guide_zh.md) | 完整的中文安装、数据处理、定标、基线、诊断报告与成图流程 |
| [中文简明指南 (PDF)](FISH_原始数据到立方体_中文简明指南.pdf) | 适合打印或速查的简短流程图与步骤 |
| [Bundled Sun17 Example](../examples/minimal_calibration/README.md) | Run a 5-minute real-data test (`Sun17_A_01/M01`) locally |

---

## 2. Reference / 命令与技术参考

| Guide / 文档 | Best for / 适用场景 |
| --- | --- |
| [Complete Command Reference](command_reference.md) | Every terminal command, `fish>` prompt command, session setting, default, and example |
| [Technical Reference](technical_notes.md) | Equations, direct CAL / `log_cubic` & ~1.1 MHz bandpass diagnostics, RFI, pointing, gridding, and optional GPU/CUDA |
| [Tcal Reference Guide](../Tcal/README.md) | Selecting and downloading the right noise-diode `Tcal` file for your observation |

---

## 3. Developers & AI Assistants / 开发者与 AI 助手

| Guide / 文档 | Best for / 适用场景 |
| --- | --- |
| [Developer Guide](../src/README.md) | Module map, execution flow, calibration input contract, and how to modify code safely |
| [Bilingual AI Assistant Guide](../let_agent_read.md) | Concise task setup, commands, and source map for AI coding assistants (中文 / English) |
| [Branding & Logos](branding/README.md) | Official FISH logo assets and usage |

# 处理诊断与 QA PDF

安装绘图与 PDF 合并依赖：

```bash
python -m pip install -e '.[qt,qa]'
```

在 FISH 中完成处理后运行：

```text
diagnostics --samples 8
```

或在系统终端指定会话和输出目录：

```bash
fish-diagnostics /path/to/run/fish_session.json --samples 8 --output /path/to/run/diagnostics/check01
```

输出目录需为空。每次导出使用独立目录，原处理结果保持原样。

## 文件

| PDF | 内容 |
| --- | --- |
| `00_run_overview.pdf` | 选择范围、处理参数及阶段统计 |
| `01_pointing.pdf` | 完整选择范围的稀疏指向图 |
| `02_cal_reference.pdf` | 参考温度随时间和频率的变化；有 extracted CRAFTS CAL 时叠加 ON−OFF 与 Tcal 的相对形状 |
| `03_applied_gain.pdf` | 保存系数对应的增益曲线、候选增益及相对残差 |
| `04_baseline.pdf` | 定标谱、已保存的总基线/驻波模型及扣除后的谱 |
| `05_spectral_table.pdf` | 原生扣基线谱与磁盘光谱表的对照 |
| `06_cube_quality.pdf` | 已保存的数值验证、coverage、RFI fraction、不可用基线诊断比例 |
| `07_report_scope.pdf` | 抽样范围和缺失诊断 |
| `diagnostic_report.pdf` | 按上述顺序合并的完整报告 |

`diagnostic_manifest.json` 保存输入摘要、参数、报告源码哈希、文件大小与修改时间、代表谱位置及缺失信息。
默认按均匀分布的 scan 选择 M02/M18，使用中间文件的中间谱；若缺少这两个馈源，使用可用馈源。
`--samples` 控制代表谱总数（1–52）。这不是每条光谱的全量质量认证。

报告只读取原始计数和已保存参考、增益、基线与光谱表，重建模型，不重新拟合。
历史记录没有保存最后的增益 sigma-clipping 成员时，图中只标明“可进入拟合”的候选频道。
缺少产物时生成明确的缺失页；生成 PDF 本身不代表 QA 通过。

外部历史工作区可通过 `--reference-root`、`--calibration-root`、`--baseline-root`、`--resample-root`、`--cube-root` 明确指定阶段目录；调用者需选择属于同一科学流程的产物，报告会记录这些路径。
数字验证通过表示其检查范围内算术一致；基线真值、绝对温标和 RFI 残留仍需结合图和科学依据判断。

## 只合并已有 PDF

按提供的顺序合并，不再读取观测数据：

```text
diagnostics merge QA.pdf 00_run_overview.pdf 01_pointing.pdf 02_cal_reference.pdf
```

系统终端也可用 `fish-diagnostics merge QA.pdf 文件1.pdf 文件2.pdf ...`。
基线页的灰线为原生频道，红线为仅供显示的 128 频道均值；放大的纵轴可能裁去 H I 峰与原生噪声峰，完整线形见光谱表页。

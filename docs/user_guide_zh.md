# FISH 中文操作指南

所有命令、参数、默认值及示例见[完整命令参考（英文）](command_reference.md)。

FISH（FAST Interstellar HI）将 FAST 光谱处理成公共 LSRK 速度轴上的光谱表和 FITS 立方体。安装后，可直接[处理自己的观测](#处理自己的观测)，也可以[跟做内置 Sun17 示例](#运行内置-sun17-示例)。两条路线都可以使用 FISH 命令行或 Qt。

## 安装 FISH

在系统终端安装 FISH。

```bash
git clone https://github.com/Astronlin/NJU_FAST_ISM.git
cd NJU_FAST_ISM
python3 -m venv .fish-venv
source .fish-venv/bin/activate
python -m pip install -e '.[qt]'
fish --help
```

软件要求 Python 3.8 或更新版本。具体依赖见 `pyproject.toml`。桌面环境安装 `[qt]`。
服务器只跑命令行时可用 `python -m pip install -e .`，然后执行 `fish --viewer none`。
每次打开新终端，先激活安装 FISH 的 Python 环境。

## 处理自己的观测

把命令中的 `/data/PROJECT`、SCI 匹配式和 Tcal FITS 路径换成自己的数据位置。

### 准备数据

```text
/data/PROJECT/
  raw_psr/                         需要提取 CAL 时存放原始脉冲星终端 PSRFITS
  org_spec/SCAN/DATE/*_N_*.fits     光谱终端 SCI
  feed_info/SCAN_YYYY_MM_DD_*.xlsx 馈源遥测
  org_cal/SCAN/M01/*_cal.fits       提取后生成的 CAL
  fish_runs/                      会话、缓存和处理结果
```

准备 SCI、时间覆盖匹配的遥测和温度参考。扫描方式（如漂移或 OTF）决定指向和覆盖。
定标入口由 CAL 的记录后端、开关时序和可用参考决定。打开 SCI 后，可用 `settings`
查看 `calibration.reference_sources` 和 `calibration.gain_method`。

如果脉冲星终端使用与 CRAFTS 相同的高频开关时序和采样相位，可从 PSRFITS 提取
CAL，再配合 Tcal 生成温度参考。已有匹配的 `org_cal` 可以直接使用。
也可导入为 SCI 增益转移准备好的 `Tsys.fits`。

噪声二极管温标 `Tcal` 可按观测日期选取。先查观测日志里的接收机和噪声强度（low 或 high），
再选测量日期接近、覆盖所需频带、波束和偏振的温标。[FAST 官网噪声标定报告](https://fast.bao.ac.cn/cms/category/telescope_performance/noise_diode_calibration_report/)

官网压缩包内是原始文本表，FISH 读取 FITS。也可从已转换的版本下载匹配的 FITS。
在 `file in` 之后、`go where` 之前用 `set tcal_path` 指定文件，也可在图形界面的
**Footprint → Tcal FITS file** 选择。内置 Sun17 示例附有对应温标。[Tcal FITS 下载](https://github.com/jyingjie/hifast-tcal-data/releases)

当前流程读取 FITS 格式 Tcal 温标，结合提取的 CAL 建立温度参考，
再对 SCI 进行温度标定。重采样阶段根据输出设置和 Doppler 修正生成公共 LSRK 速度轴。

### 从高频注入的 PSRFITS 提取 CAL

在系统终端先查看匹配计划，再执行提取。

```bash
fish-extract-cal /data/PROJECT/raw_psr --project /data/PROJECT --dry-run
fish-extract-cal /data/PROJECT/raw_psr --project /data/PROJECT
```

命令根据 SCI、遥测和原始文件名关联扫描与馈源，自动生成 `org_cal/SCAN/Mxx/`。
扫描名有歧义时用 `--scan SCAN`。只提取一个馈源时加 `--beam M01`。
日志和完成记录在 `fish_runs/cal_extract/`，再次执行会复用输入校验一致的已完成文件。
用 `fish-extract-cal --help` 查看全部选项。

提取器使用 CRAFTS 的高频 ON/OFF 分组约定。请从实际观测记录确认二极管开关时序
和采样相位。采用同一约定的 OTF 观测也走这个入口。
[技术参考](technical_notes.md)说明时间约定和温标计算。

使用这套 CRAFTS CAL 和匹配的 `Tcal` 时，可用 `set remove_crafts_cal true`
比较显式扣除平均 CAL 的结果。图形界面选项位于 **Tsys calibration → Subtract mean CAL (CRAFTS timing)**。
开关默认关闭。切换后从 `tsyscal run` 重新运行后续阶段，两套结果保存在不同的阶段目录。

### 使用已有的 Tsys

如果采用其他注入时序，可以先按本次观测的后端和采样方式提取 CAL ON/OFF，再用匹配的
噪声二极管温标 `Tcal` 生成温度参考。按巡扫和馈源保存为
`/data/PROJECT/tsys/SCAN/M01/Tsys.fits`。格式见 [Tsys 接口](technical_notes.md#external-temperature-references)。

在 `file in` 之后、`go where` 之前执行：

```text
set tsys_root /data/PROJECT/tsys
go where
```

在图形界面的 **Footprint** 页可用 **Existing Tsys folder** 指定同一目录。
之后继续用本指南的 `tsyscal run`、`applycal run`、`baseline run`、
`table run` 和 `xy_map run --validate`。每条已选巡扫和馈源需要一份覆盖
所选 SCI 时刻的温度参考。`n_t_apply` 仍负责温度参考的时间平滑。

### 打开 SCI 并计算指向

在系统终端执行 `fish --viewer qt`。无桌面的服务器可用 `fish --viewer none`。然后在 `fish>` 提示符输入项目路径和 SCI 文件匹配式。

```text
project /data/PROJECT
file in org_spec/SCAN/DATE/*_N_*.fits --run-root /data/PROJECT/fish_runs/run01
list
```

将 `SCAN`、`DATE` 和文件匹配式换成实际数据，并为本次处理选择一个空的输出目录。多个扫描可以把各自的文件匹配式放在同一条 `file in` 命令里。在同一个 `fish>` 中设置本次观测的参数。

```text
set tcal_path "/opt/FISH/Tcal/observation.fits"
set workers 4
set io_workers 4
set pointing_workers 4
set coordinate_frame icrs
settings
go where
```

`workers` 是处理并发上限，`io_workers` 是读写并发上限，`pointing_workers` 用于指向计算。
`coordinate_frame` 可设为 `icrs`（赤经、赤纬）或 `galactic`（银经、银纬）。
请在 `go where` 之前完成这些项目设置。Tcal 路径可写绝对路径或相对观测项目的路径。

`go where` 用遥测计算指向及可用数据选择。原始时间戳数与选中的光谱数可能不同，
以 `selection.json` 和当前状态为准。自动立方体边界包含有效指向和网格核支撑范围。

使用原始 `feed_info/*.xlsx`。遥测含偏航、俯仰和滚转三列时，FISH 默认用完整舱姿态模型
（`cabin_pose`）。每个波束的三维偏移随接收机和平台一起旋转，然后转换为天球指向。

旧遥测缺少全部三列时，FISH 自动使用球面近似（`spherical_legacy`），用原有波束偏移表和机械转角
计算各波束的位置。只有部分姿态列时，请使用完整的遥测表。
若要用完整遥测比较固定波束间距的球面近似，在 `go where` 前输入
`set full_cabin false`，或在 **Footprint** 页选择 **Spherical offsets**。
FISH 将机械角和平台姿态投影成天空上的方向角，再沿球面放置原有波束偏移。
`set full_cabin true` 要求遥测提供完整舱姿态，`set full_cabin null` 恢复自动选择。
各扫描采用的模型记录在 `selection.json` 的 `pointing_models` 中。重算已有观测时，新建会话并运行 `go where`。
这次指向修正的来由见[意外发现](#意外发现)。

#### 机械转角和天空转角

`SDP_AngleM` 记录接收机相对机械零位的转角。按 FISH 采用的指向约定，机械零位时
M01 → M02 沿平台局部的 −X 轴。FISH 先从 −X 轴转过机械角，再结合平台的偏航、俯仰
和滚转，把波束轴投到天空。天空转角以 M01 处的等赤纬线为参考，从天球正东向北为正。
[HiFAST 指向源码中的局部轴约定](https://github.com/Code-Sample-Collection/hifast/blob/main/hifast/core/kypara2radec.py)

把机械转角直接当成天空转角，相当于假设机械零位投到天空后正好指向天球正东。
这个近似的误差随望远镜指向和平台姿态变化。同样的角度误差对离 M01 较远的波束影响更大。
使用固定波束间距的球面近似时，球面公式根据已知方向和角距离计算位置，波束轴的方向仍由机械转角和平台姿态决定。

观测计划中填写的转角也要结合观测模式理解。例如带角度跟踪启用像场旋转补偿时，
设定的角度是在补偿之后施加的。望远镜按该设置规划转台运动，遥测记录转台实际转了多少。
[FAST 观测模式手册 V2.12，§2.2.2](https://fast.bao.ac.cn/static/uploadfiles/FAST_help/FAST%E6%9C%9B%E8%BF%9C%E9%95%9C%E8%A7%82%E6%B5%8B%E6%A8%A1%E5%BC%8F%E8%AF%B4%E6%98%8E%28V2.12%29.pdf#page=7)

### 从标定生成立方体

在 `fish>` 里按顺序运行以下阶段。每次看到 `Complete` 再进入下一步。使用 Qt 时，在 **Processing workflow** 里按同一顺序点击运行按钮。

```text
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

| 命令 | 内部目录 | 结果 |
| --- | --- | --- |
| tsyscal | reference | 从 CAL 和 Tcal 生成温度参考 |
| applycal | calibration | 增益拟合、检出的 RFI 区间 |
| baseline | baseline | AA/BB 基线系数和拟合报告 |
| table | resample | 公共 LSRK 速度轴光谱、指向和诊断字段 |
| xy_map | cube | 光谱立方体、覆盖和验证 |

运行日志、阶段摘要和 `status` 给出进度与错误。阶段目录通常位于
`fish_runs/run01/stages/<stage>/<fingerprint>/`。指纹区分输入、参数和软件版本。

## 运行内置 Sun17 示例

内置示例包含 Sun17_A_01 的 M01 波束上连续 32 次真实积分，随软件提供已提取的 CAL、Tcal 和指向。在系统终端启动 `fish --viewer qt`。无桌面的服务器可以用 `fish --viewer none`。随后在 `fish>` 中用一个新的目录创建会话。

```text
example ~/fish-suna01-session
```

接着执行[从标定生成立方体](#从标定生成立方体)中的阶段命令。用图形界面时，也可以在 **Open data** 中选 **Bundled example**，创建会话后在 **Processing workflow** 逐步运行。

默认光谱表为 **32 行 × 2,485 通道**，立方体采用 **0.5 角分**像素。32 个指向只覆盖 M01 的一小段轨迹，这个立方体用于练习网格化、检查覆盖和查看通道图。[内置示例说明](../examples/minimal_calibration/README.md)

## 在 Qt 中预览和运行

在安装了 Qt 的环境中运行 `fish-viewer`，或在已有查看器里打开 **Workflow → Processing workflow…**。在光谱窗口选择积分并查看图形。在处理窗口设置参数和运行阶段，右栏的 **Copy commands** 可复制等效命令。

先按需在 **Extract CAL** 提取 CAL。然后在 **Open data** 选择观测目录、SCI 文件和新的输出目录，或打开已有会话。

| 阶段 | 在处理窗口操作 | 在光谱窗口或结果页查看 |
| --- | --- | --- |
| Footprint | 选择 Tcal、坐标系和并发数，计算指向 | 检查扫描覆盖，点击位置选择光谱 |
| Tsys calibration | 查看温度参考来源，设置适用的平滑窗口，运行温度参考 | 橙色竖线标记选中 SCI 积分的中点 MJD |
| Apply calibration | 按需加载 RFI 目录，运行标定 | 上图是原始 SCI 计数，下图是标定温度。分别查看 AA 和 BB |
| Baseline | 添加和排序拟合分量，设置范围、阶数或周期，以及保护区和排除区 | 对照拟合模型和残差。红色为检出的 RFI，灰色为 H I 保护区，紫色为额外排除区 |
| Table | 设置重采样方式和速度范围，点击 **Save spectral table** | 单图逐通道显示重采样后的 `(AA + BB) / 2`。标题标出方法、通道数和速度间距 |
| Cube (xy_map) | 需要时设置像素大小，勾选 **Validate cube**，点击 **Build cube** | 完成后选择通道，点击 **Show channel from saved cube** |

**Apply settings** 保存参数并刷新所选积分的预览。Table 的预览在内存中计算，点击 **Save spectral table** 才会批量保存光谱数组。

在光谱窗口，按 **Z** 缩放水平范围，**Shift+Z** 同时缩放纵轴，**B** 返回，**F** 恢复全范围。用 **View → Plot ranges…** 输入精确坐标范围，或用 **View → Display tools** 选择阶梯线、普通线和扫描配色。

## 查看输出和恢复会话

用 `xy_map` 查看当前立方体的输出目录。光谱表完成后，可在网格化时指定空间像素大小。下面的命令使用 0.5 角分（30 角秒）像素。

```text
xy_map run --validate --cell-arcmin 0.5
wait
xy_map
```

FISH 按已有指向生成新的空间 WCS，并复用兼容的光谱表。不同像素大小的 cube
保存在各自的目录。省略 `--cell-arcmin` 时使用会话保存的空间网格。省略该参数也会保留会话中的自定义地图边界。空间高斯卷积核仍为 1.5 角分 FWHM。


用 `summary.json` 查看立方体形状和处理数量，并在同一个目录检查以下产品。

- `*_cube.fits` 保存光谱立方体。
- `coverage.fits` 可用来检查网格权重覆盖。
- `rfi_contribution_fraction.fits` 记录检出 RFI 的加权贡献比例。
- `baseline_sensitivity.fits` 保存可用的基线方法敏感性估计。
- `baseline_sensitivity_missing_fraction.fits` 记录无法估计敏感性的加权比例。
- `validation.json` 记录数值一致性、覆盖和诊断字段检查。确认 `passed: true`。

基线敏感性字段用 NaN 标记缺失估计。结合通道图、覆盖和真实光谱检查基线质量与温标。

### 恢复会话

下次启动 FISH 后，用上次的会话路径恢复运行。

```text
restore /data/PROJECT/fish_runs/run01/fish_session.json
status
```

### 从本机查看服务器数据

远程使用时，在本机启动查看器。示例中的 Python 和会话路径位于数据服务器。本机和服务器应使用相同版本的 FISH。

```bash
fish-viewer --remote USER@HOST \
  --remote-python /opt/fish-venv/bin/python \
  --session-state /data/PROJECT/fish_runs/run01/fish_session.json
```

## 常用参数和重跑顺序

用 `settings` 查看本次会话的默认值。在批处理前，可用 `set` 修改需要的值。下面是一组起点，按自己的观测调整。

```text
set n_t_cal 10
set n_t_apply 10
set protect_kms 250
set n_b 2
set velocity_range_kms [-250,250]
settings
```

列表参数使用 JSON，例如 `set velocity_range_kms [-150,150]`。图形界面里的 **Apply settings** 也会保存参数。
改过设置后，`status` 显示与当前参数匹配的结果。按提示补跑所需阶段。

下表列出 Sun17 示例的初始设置。处理完整观测时，根据谱形和元数据调整。

| 参数 | 含义 |
| --- | --- |
| n_t_cal = 10 | ON−OFF 参考的时间平滑窗口 |
| n_t_apply = 10 | 应用定标前的 Tsys 时间平滑窗口 |
| protect_kms = 250 | 基线锚点排除 H I 的 ±250 km/s 范围 |
| baseline_components | 按列表顺序拟合，各分量应用于自己的速度范围 |
| sin/cos period | 原始频率轴周期，单位 MHz。auto、固定值或 min:max |
| polynomial degree | 0 为常数，1 为直线，2 为二次多项式 |
| spectral_mode, n_b | rebin 模式及重采样因子。示例 n_b = 2 |
| n_g | Gaussian 模式下的目标 FWHM，也是输出通道间距，以原始通道宽为单位 |
| velocity_range_kms | 输出 LSRK 速度范围。示例 [-250,250] |
| workers, io_workers | 处理和 I/O 并发上限，实际数量由内存准入共同决定 |

H I 保护区和检出 RFI 决定哪些通道用于拟合。模型仍应用到保护区内线下的基线。
看到 **Period at search limit** 时，打开 **Details** 确认分量、偏振和周期，再查看残差。
RFI 目录提供搜索先验，只有观测中检出后才形成拟合排除区。
显示平均只影响图像，n_b/n_g 会改变输出的光谱响应。

| 改动 | 从哪一步重跑 |
| --- | --- |
| 两个时间平滑窗口 | 从温度参考开始，按顺序重跑后续阶段 |
| RFI 目录、基线分量、保护区或排除区 | 通过 `status` 检查依赖，完成对应的标定或基线阶段后重跑 Table 和 cube |
| 重采样方式、参数或输出速度范围 | 保存新的光谱表，再重建 cube |
| 空间像素大小 | 用新的 `--cell-arcmin` 重新运行 `xy_map`，复用兼容的光谱表 |

## 故障排查

| 现象 | 检查入口 |
| --- | --- |
| 找不到 fish 命令 | 激活安装时的环境，执行 python -m pip show fastfish |
| SCI 无法关联 CAL/遥测 | 扫描名、馈源、日期和时间覆盖。提取计划和 config.json |
| 预览参数没变化 | 在 **Processing workflow** 点击 **Apply settings**，并确认打开的是当前会话 |
| 基线拟合失败 | 当前日志、有效锚点数、保护区、RFI 和组件范围 |
| GPU 错误或更慢 | 使用默认 CPU。参见 [Technical Reference · GPU](technical_notes.md#optional-gpu--cuda-backend) 的适用范围和测试证据 |
| 网格化验证失败 | 保留日志和结果，检查实际后端、覆盖及数值误差后决定修正 |

继续阅读：[示例](../examples/minimal_calibration/README.md) ·
[参数与技术参考](technical_notes.md) · [开发者入口](../src/README.md) ·
[AI 助手入口](../let_agent_read.md)。

## 意外发现

### 从校准源发现问题

处理 IC443 的多波束 OTF 数据时，我们用同时段的 3C138 观测核对温度标定。这组校准观测让
19 个波束依次对准同一个已知位置的源。用旧版 FISH 的指向选取样本时，M01 能靠近源中心，
M09 和 M19 的计算轨迹上却没有落在源中心 0.6′ 内的样本。这个现象让我们先检查外波束的指向。

我们用 HiFAST 的完整舱姿态变换，在同一批遥测中加入平台的偏航、俯仰和滚转，重算了
4 次校准观测的全部 19 个波束。在抽样比较中，2022 年 8 月 8 日的 M09 计算指向到
3C138 的最近距离从 1.05′ 降到 0.015′。
按新坐标在实际数据中选取源附近的样本，可以看到强的连续谱响应。这里的距离来自轨迹计算，
连续谱响应来自实际观测，两项共同用于核对指向。

### 查明转角用错了参考方向

旧版 FISH 从天球正东开始应用遥测中的机械转角，相当于把机械零位的投影方向固定为正东。
这条零位轴的投影会随望远镜指向和平台姿态改变。我们核查过的早期漂移扫描中，零位轴接近正东，
外波束的误差相对波束宽度较小，在合成图中不易察觉。后续对三批可访问观测的 22 份 KY
遥测进行抽样，也说明了需要按观测时段判断零位方向。整份遥测可能包含观测前的转台动作，
或离开目标天区后的记录。

Jiang 等人的 Fig. 7 容易让人把水平的波束轴理解为机械零位。图的横纵轴是相对 M01 的
赤经和赤纬偏移，水平排列表示图中的波束轴在天球上接近东西向。判断当时的机械读数，
还需要相应的遥测或观测记录。CRAFTS 的 23.4° 则是其漂移扫描用来安排波束覆盖的观测角度。
[Jiang 等，Fig. 7 和 §2.2.3](https://fast.bao.ac.cn/static/uploadfiles/FAST_peformance.pdf#page=9) ·
[CRAFTS 官方观测模式](https://groups.bao.ac.cn/ism/CRAFTS/202203/t20220311_684507.html)

### 在 FISH 中如何处理

我们先用正确的天空转角配合原有波束偏移表，在球面上计算各波束位置，验证了转角修正
能消除大部分相对指向差异。这种近似保持各波束到 M01 的角距离。FISH 现默认使用完整舱姿态
逐波束计算三维指向，球面近似保留作比较和旧遥测的备选。实际使用方式见[打开 SCI 并计算指向](#打开-sci-并计算指向)。

直接 CAL 增益的参数与输入格式见下方“直接 CAL 增益与频带残差自检”及 [Technical Reference](technical_notes.md#direct-cal-gain-and-bandpass-diagnostics)。

## 附：直接 CAL 增益与频带残差自检

FISH 提供两种增益方法，选择取决于可用的定标数据与噪声注入方式（而非扫描模式）：

- `gain_method = sci_tsys_gain_transfer`（默认）：用科学计数与参考温度谱之比拟合对数多项式增益，适用于原有 extracted PSRFITS CAL 或外部 `Tsys.fits`。
- `gain_method = cal_onoff_direct`：使用含配对 `CAL_INPUTS` 扩展的 `Tsys.fits`，按 `G = smooth(ON − OFF) / smooth(Tcal)` 与 `Ta = SCI_OFF / G` 定标（目前使用 CPU；`cal_gain_model` 默认为 `interpolate`，可选 `log_cubic` 拟合对数三次曲线并在 H I ±0.125 MHz 保持输入温标中位数）。

```text
set tsys_root references
set gpu false
set gain_method cal_onoff_direct
set gain_sigma_mhz 0.0
set cal_gain_model interpolate
set n_t_cal 1
set n_t_apply 1
```

> **频带与 ~1.1 MHz 残差提示**：不要仅因 `Tcal` 存在周期起伏就盲目平滑。应先对比实测差谱 `D = ON − OFF`、`Tcal` 与比值 `D / Tcal` 的振幅、相位及时间重复性；`gain_sigma_mhz`（高斯 σ，单位 MHz）平滑会同时衰减 1–2 MHz 尺度的真实增益结构，线外更平本身不证明绝对温标或弱线保真度。详细定量分析与点源验证见 [Technical Reference](technical_notes.md#direct-cal-gain-and-bandpass-diagnostics)。

## 附：处理诊断与 QA PDF（`diagnostics`）

安装绘图与 PDF 合并依赖（`python -m pip install -e '.[qt,qa]'`）后，可在 FISH 提示符或系统终端导出只读诊断报告（读取原始计数与已保存产物，不重新拟合）：

```text
# FISH 提示符
diagnostics --samples 8

# 或系统终端
fish-diagnostics /path/to/run/fish_session.json --samples 8 --output /path/to/run/diagnostics/check01
```

输出目录需为空，包含 `00_run_overview.pdf` 至 `07_report_scope.pdf`、按顺序合并的 `diagnostic_report.pdf` 以及 `diagnostic_manifest.json`。如需仅合并已有 PDF，可运行 `diagnostics merge QA.pdf 00_run_overview.pdf 01_pointing.pdf ...`。

定标输入在代码接口中明确区分参考温度（K）、直接增益（count/K）和配对 CAL（ON/OFF counts、Tcal K），旧格式仍按既有约定兼容读取；开发者接口细节见 [Developer Guide](../src/README.md)。

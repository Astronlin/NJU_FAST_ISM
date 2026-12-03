# FISH 用户指南

FISH（FAST Interstellar HI）将 FAST 光谱数据处理成公共速度轴光谱表或三维立方体。
处理步骤可以在 FISH 命令行或 Qt 的 **Processing workflow** 面板中运行。

本文中的 `/data/PROJECT` 是观测目录示例，`/opt/FISH` 是软件目录示例；请换成自己的位置。

## 1. 安装

在系统终端执行：

```bash
git clone https://github.com/Astronlin/NJU_FAST_ISM.git
cd NJU_FAST_ISM
python3 -m venv .fish-venv
source .fish-venv/bin/activate
python -m pip install -e '.[qt]'
fish --help
```

软件要求 Python 3.8 或更新版本；具体依赖见 `pyproject.toml`。桌面环境安装 `[qt]`。
服务器只跑命令行时可用 `python -m pip install -e .`，然后执行 `fish --viewer none`。
每次打开新终端，先激活安装 FISH 的 Python 环境。

## 2. 先运行内置示例

从[示例 README](../examples/minimal_calibration/README.md)复制命令，准备会话后，在 `fish>` 或图形界面中运行各阶段。

输出目录应为新的空目录。示例包含真实 Sun17_A_01/M01 的 32 个积分，
依次完成温度参考、应用标定、基线扣除和重采样，得到 32×2485 光谱表。
光谱表完成后，运行 `xy_map run --validate`、`wait`、`xy_map`，或在 **Processing workflow → Cube (xy_map)** 点击 **Build cube**。
教学 cube 默认 cell 为 0.5 角分，只覆盖 M01 的一小段扫描轨迹，供练习网格化、验证和查看通道。科学制图需要覆盖目标区域的扫描数据。
[示例说明](../examples/minimal_calibration/README.md)介绍输入、结果和可调整参数。

## 3. 准备自己的观测

```text
/data/PROJECT/
  raw_psr/                         原始脉冲星终端 PSRFITS
  org_spec/SCAN/DATE/*_N_*.fits     光谱终端 SCI
  feed_info/SCAN_YYYY_MM_DD_*.xlsx 馈源遥测
  org_cal/SCAN/M01/*_cal.fits       提取后生成的 CAL
  fish_runs/                      会话、缓存和处理结果
```

每个扫描需要时间覆盖匹配的 SCI、CAL 和遥测，以及适用于观测的 Tcal 温标。
`org_cal` 由下一步生成。软件目录存代码和示例；观测目录存输入和本次处理结果。

当前流程读取 FITS 格式 Tcal 温标，结合提取的 CAL 建立温度参考，
再对 SCI 进行温度标定。重采样阶段根据输出设置和 Doppler 修正生成公共 LSRK 速度轴。

## 4. 从原始 PSRFITS 提取 CAL

在系统终端先查看匹配计划，再执行：

```bash
fish-extract-cal /data/PROJECT/raw_psr --project /data/PROJECT --dry-run
fish-extract-cal /data/PROJECT/raw_psr --project /data/PROJECT
```

命令根据 SCI、遥测和原始文件名关联扫描与馈源，自动生成 `org_cal/SCAN/Mxx/`。
扫描名有歧义时用 `--scan SCAN`；只演示一个馈源时加 `--beam M01`。
日志和完成记录在 `fish_runs/cal_extract/`，再次执行会复用输入校验一致的已完成文件。
查看全部选项：`fish-extract-cal --help`。

提取器使用 CRAFTS 的 ON/OFF 分组约定。观测的二极管开关时序和采样方式应与之匹配；
[技术参考](technical_notes.md)说明时间约定和温标计算。

## 5. 打开 SCI 并计算指向

在系统终端执行 `fish --viewer qt`，然后在 `fish>` 提示符输入：

```text
project /data/PROJECT
file in org_spec/SCAN/DATE/*_N_*.fits --run-root /data/PROJECT/fish_runs/run01
list
```

将 `SCAN`、`DATE` 和文件匹配式换成实际数据。在同一个 `fish>` 中设置本次观测：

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

## 6. 在图形界面运行

在安装了 Qt 的环境中运行 `fish-viewer`，或在已有查看器里打开
**Workflow → Processing workflow…**。左栏选步骤，中间调参数并运行，右栏用
**Copy commands** 复制等效命令。右栏会标明命令应在系统终端还是 `fish>` 里执行。
每一步显示完成状态后，再进入下一步。

| 步骤 | 在界面中操作 |
| --- | --- |
| Open data | 选择观测目录、SCI 文件和新的输出目录，或打开已有会话、创建内置示例 |
| Extract CAL | 选择原始 PSRFITS，可指定扫描和馈源。先预览匹配计划，再提取 |
| Footprint | 选择 Tcal、坐标系和并发数，计算指向 |
| Tsys calibration / Apply calibration | 设置平滑窗口，按需加载 RFI 目录，依次运行温度参考和标定 |
| Baseline | 添加并排序拟合分量，设置每个分量的速度范围、阶数或周期，以及保护区和排除区 |
| Table | 选择重采样方法、参数和速度范围，保存光谱表 |
| Cube (xy_map) | 需要时指定 cell（角分），选择是否验证，点击 **Build cube**；完成后选择通道，点击 **Show channel from saved cube** |

远程使用时，在本机启动查看器。示例中的 Python 和会话路径位于数据服务器；本机和服务器应使用相同版本的 FISH。

```bash
fish-viewer --remote USER@HOST \
  --remote-python /opt/fish-venv/bin/python \
  --session-state /data/PROJECT/fish_runs/run01/fish_session.json
```

## 7. 在交互界面检查

通过 Stage 依次查看：

| 页面 | 查看内容 |
| --- | --- |
| Footprint | 扫描覆盖、位置、扫描/馈源和选中的光谱 |
| Tsys calibration | CAL 导出的温度参考及其时间变化，竖线标记当前选中 SCI 积分的中点 MJD |
| Apply calibration | 上图原始 SCI 计数，下图标定后的 K 温度 |
| Baseline | 基线分量、总模型、残差和拟合排除区 |
| Table | 逐通道显示重采样后的 平均谱（(AA + BB) / 2），标题标注方法、输出通道数和速度间距 |

选位置或用 Previous/Next 切换光谱；分别检查 AA、BB。
处理参数集中在 **Processing workflow**。在右边点击 **Apply settings** 会保存参数并刷新左边的图。完成检查后，在右边点击对应的运行按钮保存批处理结果。

- 缩放：Z 选水平范围，Shift+Z 同时选水平和垂直范围；B 返回，F 恢复全范围。
- 精确坐标范围：**View → Plot ranges…**。这是显示范围；Table 的 Output velocity 决定输出范围。
- 显示样式：**View → Display tools** 中选择 Centered steps 或 Lines、显示平均和扫描配色。
- RFI：在 **Processing workflow → Apply calibration** 加载目录；红色是检出候选区，灰色是 H I 保护区，紫色是额外基线排除区。

## 8. 逐步保存结果

用 `settings` 查看本次会话的默认值。在批处理前，可用 `set` 修改需要的值。以下是示例起点，按自己的观测调整：

```text
set n_t_cal 10
set n_t_apply 10
set protect_kms 250
set n_b 2
set velocity_range_kms [-250,250]
settings
```

列表参数使用 JSON，例如 `set velocity_range_kms [-150,150]`。图形界面里的 **Apply settings** 也会保存参数。
改过设置后，`status` 显示与当前参数匹配的结果；按提示补跑所需阶段。

在 `fish>` 中执行，每个阶段结束后再进入下一步：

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
status
```

| 命令 | 内部目录 | 结果 |
| --- | --- | --- |
| tsyscal | reference | 从 CAL 和 Tcal 生成温度参考 |
| applycal | calibration | 增益拟合、检出的 RFI 区间 |
| baseline | baseline | AA/BB 基线系数和拟合报告 |
| table | resample | 公共速度轴光谱、坐标和诊断字段 |
| xy_map | cube | 光谱立方体、覆盖和验证 |

运行日志、阶段摘要和 `status` 给出进度与错误。阶段目录通常位于
`fish_runs/run01/stages/<stage>/<fingerprint>/`；指纹区分输入、参数和软件版本。

## 9. 常用参数

下表是教学示例的起点；完整观测根据谱形和元数据选取。

| 参数 | 含义 |
| --- | --- |
| n_t_cal = 10 | ON−OFF 参考的时间平滑窗口 |
| n_t_apply = 10 | 应用标定前的 Tpsr 时间平滑窗口 |
| protect_kms = 250 | 基线锚点排除 H I 的 ±250 km/s 范围 |
| baseline_components | 按列表顺序拟合；各分量只在自己的范围内拟合和扣除 |
| sin/cos period | 原始频率轴周期，单位 MHz；auto、固定值或 min:max |
| polynomial degree | 0 为常数，1 为直线，2 为二次多项式 |
| spectral_mode, n_b | rebin 模式及重采样因子；示例 n_b = 2 |
| n_g | Gaussian 模式下的目标 FWHM，也是输出通道间距，以原始通道宽为单位 |
| velocity_range_kms | 输出 LSRK 速度范围；示例 [-250,250] |
| workers, io_workers | 处理和 I/O 并发上限，实际数量由内存准入共同决定 |

H I 保护区和检出 RFI 决定哪些通道用于拟合。模型仍应用到保护区内线下的基线。
“period at limit” 表示自动周期搜索到达允许边界；查看 Details 并比较模型和残差。
RFI 目录提供搜索先验，只有观测中检出后才形成拟合排除区。
显示平均只影响图像，n_b/n_g 会改变输出的光谱响应。

## 10. 找到立方体并恢复会话

完整扫描的 `table run` 完成后，可直接在网格化时选择空间像素大小。例如，生成
0.5 角分（30 角秒）像素的 cube：

```text
xy_map run --validate --cell-arcmin 0.5
wait
xy_map
```

FISH 按已有指向生成新的空间 WCS，并复用兼容的光谱表。不同像素大小的 cube
保存在各自的目录。省略 `--cell-arcmin` 时使用会话保存的空间网格。如果设定了
自定义地图边界，省略此参数即可按该边界输出。空间高斯卷积核仍为 1.5 角分 FWHM。


在当前 cube 阶段目录查看 `summary.json` 给出的实际文件位置。常见产品：

- `*_cube.fits`：光谱立方体。
- `coverage.fits`：网格权重覆盖。
- `rfi_contribution_fraction.fits`：检出 RFI 的加权贡献比例。
- `baseline_sensitivity.fits`：可用时的基线方法敏感性诊断。
- `baseline_sensitivity_missing_fraction.fits`：敏感性诊断不可用的贡献比例。
- `validation.json`：运算一致性、覆盖和诊断字段检查。

任意基线组件列表未定义通用的敏感性估计时，该诊断为 NaN，并有缺失比例记录。
NaN 表示没有这个估计。数值验证说明运算是否一致；基线质量和绝对温标需结合真实光谱评估。

下次在系统终端启动 FISH 后，恢复会话：

```text
restore /data/PROJECT/fish_runs/run01/fish_session.json
status
```

## 11. 遇到问题先查看什么

| 现象 | 检查入口 |
| --- | --- |
| 找不到 fish 命令 | 激活安装时的环境，执行 python -m pip show fastfish |
| SCI 无法关联 CAL/遥测 | 扫描名、馈源、日期和时间覆盖；提取计划和 config.json |
| 预览参数没变化 | 在 **Processing workflow** 点击 **Apply settings**，并确认打开的是当前会话 |
| 基线拟合失败 | 当前日志、有效锚点数、保护区、RFI 和组件范围 |
| GPU 错误或更慢 | 使用默认 CPU；参见 [GPU 指南](gpu.md) 的适用范围和测试证据 |
| 网格化验证失败 | 保留日志和结果，检查实际后端、覆盖及数值误差后决定修正 |

继续阅读：[示例](../examples/minimal_calibration/README.md) ·
[参数与技术参考](technical_notes.md) · [开发者入口](../src/README.md) ·
[AI 助手入口](../let_agent_read.md)。

# 谱线终端 CAL ON/OFF 直接增益定标

FISH 提供两种增益方法，选择依据是可用的定标数据与噪声注入方式，而不是扫描模式。

| `gain_method` | 计算方法 | 输入 |
| --- | --- | --- |
| `sci_tsys_gain_transfer`（默认） | 用科学计数与参考温度谱之比拟合对数多项式增益 | 原有 extracted PSRFITS CAL 或外部 Tsys |
| `cal_onoff_direct` | `G = smooth(ON−OFF) / smooth(Tcal)`，随后 `Ta = SCI_OFF / G` | 含配对 CAL 输入的 Tsys.fits |

直接法目前使用 CPU。`cal_gain_model` 选择最后应用的 CAL 增益曲线：默认 `interpolate` 保留输入曲线并插值，`log_cubic` 拟合对数三次多项式。后续 baseline、table、xy_map 共用已有代码。

## 1. 准备配对数据

采集适配器负责识别 CAL 状态、排除切换边界，并把邻近 OFF 匹配到 ON 的时间。
ON 与 OFF 应使用相同计数归一化；积分时间不同的输入先转换到相同积分尺度。
Tcal 使用该馈源 AA/BB 的二极管温度曲线，频率轴是观测者坐标系 MHz。
科学输入应只选择 CAL-OFF 行，指向表使用同一批行；本功能不会自动从交替 ON/OFF 的原始文件推断科学行。

适配器可调用：

```python
from fastfish.calibration.direct import write_cal_reference

write_cal_reference(
    "references/SCAN/M01/Tsys.fits",
    mjd,                  # 严格递增的 UTC MJD 积分中点
    frequency_mhz,        # 递增、等间距频道中心
    on, off, tcal_K,      # (时间, 2, 频道)，AA 然后 BB；Tcal 可广播
)
```

输出保存参考温度，以及 float64 的原始配对差值、OFF、Tcal。每个 scan/feed 一个文件。

已有标准化配对 FITS 时也可使用终端命令：

```bash
fish-cal-reference paired_cal.fits references/SCAN/M01/Tsys.fits
```

配对 FITS 的主头包含 `OBSNCHAN`、`OBSFREQ`、`OBSBW`（MHz）；HDU 1 头包含 `CHAN_BW`（MHz）；HDU 2 包含 `MJD`、`CAL_ON`、`CAL_OFF`、`TCAL`。
后三列形状均为 `(时间, 2, 频道)`，ON/OFF 单位为归一化 counts，TCAL 单位为 K。
这是采集适配器的交换格式，原始谱线 FITS 需先按实际噪声时序配对。

## 2. 在 FISH 中运行

打开项目并导入所选 CAL-OFF 科学文件后，在 `go where` 之前指定参考目录：

```text
set tsys_root references
set gpu false
set gain_method cal_onoff_direct
set gain_sigma_mhz 0.5
set cal_gain_model log_cubic
set n_t_cal 1
set n_t_apply 1
go where
tsyscal run
wait
applycal run
wait
```

`gain_sigma_mhz` 是 Gaussian **σ**，不是 FWHM；0 关闭频率平滑。默认值为 0，0.5 只是可试验的设置。
分别平滑 ON−OFF 与 Tcal，再相除。宽度应根据 CAL 信噪比和真实 bandpass 结构检查；平滑后谱更平本身不证明定标准确。
`n_t_cal` 沿时间平滑 ON−OFF；`n_t_apply` 沿时间平滑所得直接增益。
本路径不应用 CRAFTS 的 1.2 计数因子或平均 CAL 扣除，适配器已经明确处理 ON/OFF 归一化。

Qt 的 Processing workflow → Tsys calibration / Apply calibration 提供同名方法与宽度选项，右侧显示对应 FISH 命令。
Apply settings 保存参数；Run 执行该步骤。改变方法或宽度会生成新的处理指纹，预览缓存也按参数区分。

## 3. 检查结果

参考阶段的 `reference_provenance.json` 记录方法、平滑宽度、输入路径、增益范围与公式。
定标记录保存频道增益及频率轴，后续使用相同增益重建光谱。
普通 Tsys.fits 只有温度信息时，需使用默认转移方法；直接增益需要 `CAL_INPUTS` 中的独立配对差值与 Tcal。
建议比较相同谱的线外 RMS、红蓝翼差，并测试弱线注入的线深、线宽和积分保真。

## 查看最终增益

Qt → **Apply calibration → Gain…** 打开所选光谱的增益诊断。
上图显示候选增益与最终应用曲线；下图显示 `候选 / 应用增益 − 1`（%）。
默认转移方法以彩色点标出最终参与 CPU 拟合的频道，灰色叉号表示未采用的频道，包括 H I/RFI 掩膜与离群点。
横轴为观测者坐标系频率（MHz），增益单位为 counts/K。
选择新的 footprint 点或 AA/BB 时同步刷新；选择极化均值时分别显示 AA、BB 的增益。
CUDA 预览没有返回最终迭代剔除的逐频道标记，因此仅显示候选样本与模型，并明确提示该限制。

## 最终 CAL 增益曲线

```text
set gain_method cal_onoff_direct
set cal_gain_model log_cubic
applycal run
wait
```

- `interpolate`（默认）：保留已完成频率/时间平滑的 CAL 增益，插值到原生科学频道。
- `log_cubic`：对同一输入增益拟合 `G = exp(c0 + c1*x + c2*x² + c3*x³)`，逐时间、AA/BB 独立处理。`x` 是以科学频段中点和半宽归一化的频率。

拟合使用既有 H I ±700 km/s 增益保护区与观测到的 RFI 掩膜，之后最多四次 4-MAD 剔除。至少需要 6 个正值、有限的有效频道，且它们应分布在科学频段中点两侧。条件不满足时明确报错。
拟合后保持 H I 静止频率 ±0.125 MHz 内输入 `1/G` 的中位数，再逐频道执行 `Ta = SCI_OFF/G`。这一归一化保留输入温标，不提供新的绝对定标；该窗口无 CAL 频道或数值无效时会报错。

`gain_sigma_mhz` 仍控制拟合前分别对 ON−OFF 和 Tcal 的频率平滑；`cal_gain_model` 只决定最终曲线。科学光谱本身不因此被频率平滑。此选项仅作用于 `cal_onoff_direct`；默认 SCI/Tsys 转移方法继续使用原有 `gain_degree` 对数多项式。

Qt → Processing workflow → Apply calibration → **Final CAL gain curve** 可选择同样两项，右侧显示命令。Apply settings 更新预览；Run 生成当前选择的定标结果。Gain… 显示输入增益、最终曲线、H I/RFI 排除区和最终参与拟合的点。
保存的定标文件包含 `cal_gain_model` 和相应系数/频率支持；新旧曲线使用不同指纹和预览缓存。后续 baseline、table 与 cube 重建时检查表示是否匹配。

IC443 的有限样本测试表明，相对原始方法该拟合可降低相干残差；相对 0.5 MHz 平滑方法，AA/BB 均值的收益较小且不一致。谱更平并不证明绝对定标或弱线恢复更准确，因此默认仍为 `interpolate`。

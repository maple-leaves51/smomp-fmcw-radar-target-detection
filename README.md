# SMOMP-based FMCW Radar Target Detection

基于 MATLAB 的 FMCW 雷达目标检测仿真项目，对比传统 FFT、OMP、SOMP 与改进 SMOMP 方法在距离–多普勒重构、二维 CA-CFAR 检测和到达角（AoA）估计中的表现。

项目重点验证：在多传感器、多天线的统一稀疏约束下，SMOMP 在保持检测性能的同时，可通过可分离重构与分块内存优化降低计算和存储开销。

## 主要功能

- 多目标、多传感器 FMCW 回波与复高斯白噪声生成
- 距离维与多普勒维降采样
- FFT、OMP、SOMP、SMOMP 四种处理链对比
- 距离–多普勒二维谱重构与非相干积累
- 二维 CA-CFAR 目标检测
- 基于波束空间谱的 AoA 估计
- 不同 SNR 下的检测概率蒙特卡洛实验
- 网格规模与天线/通道规模的运行时间、内存开销实验

## 处理流程

```text
FMCW 参数与目标配置
        ↓
多传感器 ADC 回波生成 + 噪声
        ↓
距离/多普勒维降采样
        ↓
FFT / OMP / SOMP / SMOMP 重构
        ↓
非相干积累 + 2D CA-CFAR
        ↓
距离、速度与 AoA 参数估计
```

## 环境要求

- MATLAB R2020b 或更高版本（代码使用 `pagemtimes`）
- Signal Processing Toolbox（代码使用 `dftmtx`）
- 建议在 Windows 上运行内存扩展实验；其中部分统计使用 Windows 的 `memory` 接口

本项目的计算量和内存占用随采样网格、天线数及传感器数显著增长。首次运行建议保留默认参数。

## 快速开始

克隆仓库并在 MATLAB 中切换到项目根目录：

```matlab
Radar_Sim_for_cfar_n_4_SMOMP
```

该脚本执行 SMOMP 主流程，包括信号生成、稀疏重构、CA-CFAR 检测和角度估计。

运行四种方法的统一对比：

```matlab
Radar_Sim_for_cfar_n_4_AllCS
```

## 实验入口

| 脚本 | 用途 |
| --- | --- |
| `Radar_Sim_for_cfar_n_4_SMOMP.m` | SMOMP 快速仿真主入口 |
| `Radar_Sim_for_cfar_n_4_AllCS.m` | FFT、OMP、SOMP、SMOMP 统一对比 |
| `Experiment_Pd_SNR.m` | 不同 SNR 下检测概率对比 |
| `Experiment_Grid.m` | 不同距离–多普勒网格规模的时间与内存测试 |
| `Experiment_Antenna_Scalability_mem.m` | 天线/通道规模扩展实验 |

`Experiment_Pd_SNR.m` 使用蒙特卡洛统计。正式比较时建议将重复次数设置为不少于 100 次，并固定随机种子以获得可复现实验结果。

## 代码结构

- `Radar_Sim_*.m`：完整仿真与算法对比入口
- `SMOMP_FMCW_Radar4_mem.m`：分块、内存优化的 SMOMP 实现
- `SOMP_FMCW_Radar.m`、`OMP_FMCW_Radar.m`：稀疏重构基线
- `adcDataGenerate_for_Multi_Sensor.m`：多传感器 FMCW 回波生成
- `Get_subsampled_ADC_Data.m`：距离/多普勒维降采样
- `ca_cfar_2d_n.m`：二维 CA-CFAR 检测
- `Range_Doppler_info_Extraction_*.m`：目标距离与速度提取
- `Get_Angle_estimation_*.m`：AoA 估计与波束空间谱处理
- `plot_*.m`：结果可视化
- `Experiment_*.m`：性能和可扩展性实验

## 输出说明

运行脚本会生成频谱图、检测图、角度估计图及性能对比数据。仓库默认忽略 PDF、MAT、FIG 和常见图片格式等可再生成输出，以保持源码仓库简洁。

如需保存论文图表，建议在本地建立 `results/` 目录。该目录不会被 Git 跟踪。

## 说明

本仓库用于 FMCW 雷达稀疏重构与目标检测研究、课程实验和算法复现。参数设置为仿真配置，不应直接视为实际雷达系统标定结果。

本项目当前未附带开源许可证。除法律允许的情形外，未经作者许可不得复制、修改或再分发代码。

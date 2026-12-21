# Euclid VIS astrometry of Gaia source 1440788221583803008

## 单源的 Euclid 位置能否检验 Gaia 外推？

[中文研究报告](study.pdf) · [原项目代码](Gaia1440788221583803008_Euclid/fit.py)

编号 1440788221583803008 的旧笔记记录七个象限文件中六个含目标，im5642 被排除。同次访问的多张图共享误差。

历史数字来自 Gaia1440788221583803008_Euclid 数据说明。本版未重新拟合观测。

### 数据准备

先核对 exposures.csv、AL.txt、positions.txt 的单位和时刻。按 WCS 确认源位置并检查每个 SCI 图像的掩膜及局部背景。

### 方法与对照

从参考星构造局部仿射变换，目标不参与配准。依次移除高杠杆参考星，用留出残差估计位置协方差和共同误差底。

### 验收标准

比较仅 Gaia 预测与 Euclid 二维位置的马氏距离。逐曝光和逐访问各算一次，若共同误差占优，以访问级结果为准。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Gaia1440788221583803008_Euclid/fit.py](Gaia1440788221583803008_Euclid/fit.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia1440788221583803008_Euclid](Gaia1440788221583803008_Euclid/) | [README.txt](Gaia1440788221583803008_Euclid/README.txt), [fit.py](Gaia1440788221583803008_Euclid/fit.py), [get.sh](Gaia1440788221583803008_Euclid/get.sh), [prep.py](Gaia1440788221583803008_Euclid/prep.py), [measure.py](Gaia1440788221583803008_Euclid/measure.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

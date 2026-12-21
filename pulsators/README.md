# Selection of pulsating stars for timing studies

## 哪些脉动星适合独立验证轨道？

[中文研究报告](study.pdf) · [原项目代码](Gaia_DR4_pulsator_selection/fetch.py)

原清单有 237 颗候选，另列 32 颗部分轨道目标。候选代表计时可行性，尚未证明存在伴星。

历史数字来自 Gaia_DR4_pulsator_selection 选样说明和 fetch.py。本版未重新拟合观测。

### 数据准备

按 fetch.py 的相对路径先建 pulsators/raw，下载四组 VizieR 表。检查每表是否达到 10000 行上限，按坐标历元和源号去重。

### 方法与对照

分季测量稳定频率的相位，将相位差除以角频率得到时延。分别比较共同时间延迟与各模式独立频漂，排查近频拍频。

### 验收标准

用已知计时双星校验时延正负号，遮住末季预测。按模式一致性、时间跨度和 Gaia 可测振幅给候选排序。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Gaia_DR4_pulsator_selection/fetch.py](Gaia_DR4_pulsator_selection/fetch.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_DR4_pulsator_selection](Gaia_DR4_pulsator_selection/) | [fetch.py](Gaia_DR4_pulsator_selection/fetch.py), [README.txt](Gaia_DR4_pulsator_selection/results/README.txt), [common.py](Gaia_DR4_pulsator_selection/common.py), [getpapers.py](Gaia_DR4_pulsator_selection/getpapers.py), [more.py](Gaia_DR4_pulsator_selection/more.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

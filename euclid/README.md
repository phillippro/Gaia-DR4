# Cross-match Gaia targets with Euclid imaging

## Euclid 曝光足迹内有多少可用目标？

[中文研究报告](study.pdf) · [原项目代码](Gaia_Euclid_pilot/fetch.py)

旧表中 166 个源落在曝光外边界内。芯片间隙、饱和以及未传播的视差均可能改变可用数。

历史数字来自 Gaia_Euclid_pilot 和 fetch.py。本版未重新拟合观测。

### 数据准备

从 fetch.py 的 nearby.csv 和 frames.csv 开始。记录 60000 帧查询上限与分区范围。把 source_id 和 object_id 读成文本。

### 方法与对照

先按自行传播到每帧中点，再加入年视差并在像素平面检查有效区。比较短曝光与常规曝光的峰值、邻源污染和参考星数。

### 验收标准

输出几何命中、有效像素、可测质心、可跨历元配准四级计数。随机抽查被拒目标，确认足迹边界没有系统漏选。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Gaia_Euclid_pilot/fetch.py](Gaia_Euclid_pilot/fetch.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_Euclid_pilot](Gaia_Euclid_pilot/) | [README.md](Gaia_Euclid_pilot/README.md), [fetch.py](Gaia_Euclid_pilot/fetch.py), [query.py](Gaia_Euclid_pilot/query.py), [check.py](Gaia_Euclid_pilot/check.py), [check20.py](Gaia_Euclid_pilot/check20.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

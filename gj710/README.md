# Joint radial velocity and astrometric fits

## 123 天与约 201 天哪个更能预测新 RV？

[中文研究报告](study.pdf) · [原项目代码](GJ710_Bayesian_DR4/run.py)

旧报告在周期、偏心率和噪声自由时无法区分两组解。GJ 710 的近遇轨迹还要求可靠的质心速度。

历史数字来自 GJ710_DR4_CN.pdf 和 GJ710_Bayesian_DR4。本版未重新拟合观测。

### 数据准备

按 nightly.csv 核实 BJD、速度及误差的 m/s 单位与仪器编号。检查 run.py 已减去的 2458700 零点，避免重复扣除。

### 方法与对照

比较无行星、两个独立周期窗口与自由周期模型，保留同样的活动项。计算采样窗并把两个模型投影到未来可观测日期。

### 验收标准

留出整季比较预测误差，按预测速度差除以合并误差排序后随。把活动指标同步变化及质心速度偏差单列。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [GJ710_Bayesian_DR4/run.py](GJ710_Bayesian_DR4/run.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [GJ710_Bayesian_DR4](GJ710_Bayesian_DR4/) | [README.md](GJ710_Bayesian_DR4/README.md), [run.py](GJ710_Bayesian_DR4/run.py), [fit.py](GJ710_Bayesian_DR4/inputs/fit.py), [detect.py](GJ710_Bayesian_DR4/detect.py), [model.cpp](GJ710_Bayesian_DR4/model.cpp) |
| [GJ710_DR4_supplement](GJ710_DR4_supplement/) | [README.txt](GJ710_DR4_supplement/README.txt), [query.py](GJ710_DR4_supplement/query.py), [eccentric.py](GJ710_DR4_supplement/eccentric.py), [lin.py](GJ710_DR4_supplement/lin.py) |
| [GJ710_RV_Gaia_DR4](GJ710_RV_Gaia_DR4/) | [README.md](GJ710_RV_Gaia_DR4/README.md), [fit.py](GJ710_RV_Gaia_DR4/fit.py), [fit.py](GJ710_RV_Gaia_DR4/noNEID/fit.py), [checks.py](GJ710_RV_Gaia_DR4/checks.py), [conditional.py](GJ710_RV_Gaia_DR4/conditional.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

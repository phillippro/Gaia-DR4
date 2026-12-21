# Stellar passages near the Solar System

## 隐藏伴星能否改变太阳近遇排序？

[中文研究报告](study.pdf) · [原项目代码](Solar_Encounters_DR4/fetch.py)

40 星清单是直线筛选起点。主样本最近距离小于 1 pc，另用 1 至 5 pc 系统测试轨道偏差。

历史数字来自 Solar_Encounters_DR4_CN.pdf 与 Solar_Encounters_DR4。本版未重新拟合观测。

### 数据准备

核对 targets40.csv 的源号、RV 出处和历元。保留缺失速度标志，比邻星等补录值需记录来源。负时间代表过去。

### 方法与对照

同一单位下取 t = −(r·v)/(v·v)，最近距离为模长 norm(r+vt)。抽样六维误差和质心速度，比较直线近似与银河势积分。

### 验收标准

列出进入 1 pc 的概率、时间分位数及对 RV 偏移的响应。按近遇判定可能翻转的概率挑选后随对象。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Solar_Encounters_DR4/fetch.py](Solar_Encounters_DR4/fetch.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Solar_Encounters_DR4](Solar_Encounters_DR4/) | [README.txt](Solar_Encounters_DR4/README.txt), [fetch.py](Solar_Encounters_DR4/fetch.py), [get.py](Solar_Encounters_DR4/get.py), [check.py](Solar_Encounters_DR4/check.py), [epoch.py](Solar_Encounters_DR4/epoch.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

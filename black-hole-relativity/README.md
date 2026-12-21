# Relativistic orbit tests and injection experiments

## 怎样区分近心点进动和轨道误差？

[中文研究报告](study.pdf) · [原项目代码](Gaia_BH_1PN/fit.py)

历史方案优先测试 BH22 的长期速度稳定性及 BH4 的偏心率。近圆轨道的近心点方向难以识别，单独拟合进动率容易高估信息量。

历史数字来自 Gaia_BH_Relativity_CN.pdf 和 Gaia_BH_1PN。本版未重新拟合观测。

### 数据准备

在 Gaia_BH_1PN 副本先运行 prep.py，依原说明编译 qk.cpp。核对 BH1、BH22、BH4 的天测和 RV 数组及仪器标签。

### 方法与对照

同一采样下比较牛顿和一阶后牛顿轨道，重新拟合初始相位、周期、仪器零点和额外噪声。近圆轨道用偏心率矢量表示。

### 验收标准

逐年增加观测季，分别模拟零进动和理论进动，绘制误报率及检出率。把固定精度下的所需年数标为观测设计预测。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Gaia_BH_1PN/fit.py](Gaia_BH_1PN/fit.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_BH_1PN](Gaia_BH_1PN/) | [README.txt](Gaia_BH_1PN/README.txt), [fit.py](Gaia_BH_1PN/fit.py), [prep.py](Gaia_BH_1PN/prep.py), [run.py](Gaia_BH_1PN/run.py), [alt.sh](Gaia_BH_1PN/alt.sh) |
| [Gaia_BH_GR_pilot](Gaia_BH_GR_pilot/) | [README.md](Gaia_BH_GR_pilot/README.md), [pilot.py](Gaia_BH_GR_pilot/pilot.py), [schedule.py](Gaia_BH_GR_pilot/schedule.py) |
| [Gaia_BH_Injection](Gaia_BH_Injection/) | [README.txt](Gaia_BH_Injection/README.txt), [nonlinear.py](Gaia_BH_Injection/nonlinear.py), [plot.py](Gaia_BH_Injection/plot.py), [qk.cpp](Gaia_BH_Injection/qk.cpp), [runnl.sh](Gaia_BH_Injection/runnl.sh) |
| [Gaia_BH_student](Gaia_BH_student/) | [README.md](Gaia_BH_student/README.md), [fetch.py](Gaia_BH_student/fetch.py), [audit.py](Gaia_BH_student/audit.py), [pilot.py](Gaia_BH_student/pilot.py), [schedule.py](Gaia_BH_student/schedule.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

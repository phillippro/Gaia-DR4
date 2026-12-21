# Local reference calibration and RV tests of Proxima c

## 约五年的信号能否跨数据集预测？

[中文研究报告](study.pdf) · [原项目代码](Proxima_DR4_RV/fit.py)

旧报告记录 722 条 RV，RV 单独没有支持比邻星 c。参考星校正曾用 23 颗邻星训练，复验要避免在目标信号上调整校正强度。

历史数字来自 Proxima_c_DR4_RV_Report.pdf 修订版及 Proxima_DR4_RV。本版未重新拟合观测。

### 数据准备

核对 al.txt、rv.txt 的列序与 fit.py，另存参考星编号和观测时段。按星划分标定和验证样本，按季划分目标留出数据。

### 方法与对照

比较同一噪声模型下有无行星的预测似然。先用邻星估计共同项，再冻结校正预测目标。分别在校正之前和之后注入五年轨道。

### 验收标准

同时提交校正衰减率、留季残差和 RV 相位预测。若证据随协方差设定翻转，保留候选状态，不能将条件质量中位数写成测量。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Proxima_DR4_RV/fit.py](Proxima_DR4_RV/fit.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Proxima_DR4_RV](Proxima_DR4_RV/) | [README.md](Proxima_DR4_RV/README.md), [fit.py](Proxima_DR4_RV/fit.py), [prep.py](Proxima_DR4_RV/prep.py), [modern.py](Proxima_DR4_RV/modern.py), [new.py](Proxima_DR4_RV/new.py) |
| [Proxima_DR4_Validation](Proxima_DR4_Validation/) | [README.md](Proxima_DR4_Validation/README.md), [query.py](Proxima_DR4_Validation/query.py), [run.sh](Proxima_DR4_Validation/run.sh), [assess.py](Proxima_DR4_Validation/assess.py), [block.py](Proxima_DR4_Validation/block.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

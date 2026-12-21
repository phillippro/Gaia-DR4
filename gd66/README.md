# GD 66 pulsation timing and astrometric constraints

## GD 66 的计时变化是否来自共同光行时？

[中文研究报告](study.pdf) · [原项目代码](GD66-Gaia-DR4/get.py)

旧程序保留 430 个沿扫描 CCD，合并为 49 次穿越。GD 133 可作为独立的模式稳定性检验，两星分别拟合。

历史数字来自 GD66_GD133_Timing_Gaia_DR4_CN.pdf 和 GD66-Gaia-DR4。本版未重新拟合观测。

### 数据准备

核实源号 3446909137068558464、GD66.xml 和各季 O−C 秒数。记录从论文图中读取的误差与原时间标准，标明脉动模式。

### 方法与对照

每个模式独立拟合常数、线性和二次漂移，叠加共享光行时。用同一轨道投影预测 Gaia AL，比较等权和逆方差穿越。

### 验收标准

留出最后一季预测转折，检查不同模式是否同相。若只在单模式成立，报告内禀相位漂移解释。给出倾角与天测振幅的允许区域。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [GD66-Gaia-DR4/get.py](GD66-Gaia-DR4/get.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [GD66-Gaia-DR4](GD66-Gaia-DR4/) | [GUIDE.md](GD66-Gaia-DR4/GUIDE.md), [README.md](GD66-Gaia-DR4/README.md), [README.txt](GD66-Gaia-DR4/README.txt), [get.py](GD66-Gaia-DR4/get.py), [run.sh](GD66-Gaia-DR4/run.sh) |
| [GD66_DR4](GD66_DR4/) | [README.txt](GD66_DR4/README.txt), [get.py](GD66_DR4/get.py), [analyze.py](GD66_DR4/analyze.py), [check.py](GD66_DR4/check.py), [figure.py](GD66_DR4/figure.py) |
| [GD66_joint](GD66_joint/) | [GUIDE.md](GD66_joint/GUIDE.md), [get.py](GD66_joint/get.py), [extract.py](GD66_joint/extract.py), [joint.py](GD66_joint/joint.py), [multi.py](GD66_joint/multi.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

# Pi Mensae joint orbital fit

## 学生复验任务

[代码检查入口](Pi_Men_Joint_Fit/fit.py) · [报告索引](../README.md)

先复现外伴星的 RV 相位，再加入 Gaia 天测求倾角和节点。按仪器及观测季留出，比较偏心率与质量后验。内行星节点未知时保留完整节点分布，避免把倾角差当成互倾角。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Pi_Men_Joint_Fit/fit.py](Pi_Men_Joint_Fit/fit.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Pi_Men_Joint_Fit](Pi_Men_Joint_Fit/) | [README.md](Pi_Men_Joint_Fit/README.md), [fit.py](Pi_Men_Joint_Fit/fit.py), [run.py](Pi_Men_Joint_Fit/run.py), [checks.py](Pi_Men_Joint_Fit/checks.py), [note.py](Pi_Men_Joint_Fit/note.py) |
| [pi-men-gaia-dr4](pi-men-gaia-dr4/) | [README.md](pi-men-gaia-dr4/README.md), [fit.py](pi-men-gaia-dr4/fit.py), [run.py](pi-men-gaia-dr4/run.py), [DATA.md](pi-men-gaia-dr4/DATA.md), [checks.py](pi-men-gaia-dr4/checks.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

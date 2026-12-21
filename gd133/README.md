# White dwarf timing and astrometric injection tests

## 学生复验任务

[代码检查入口](GD133_DR4_M0_M1/fit.py) · [报告索引](../README.md)

逐模式保存 O−C 时间、参考脉动周期及周期计数。比较独立频漂与共同延迟，留出末季。与 GD 66 采用相同评价统计量、分别拟合两星，检查 Gaia 是否允许相应天测振幅。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [GD133_DR4_M0_M1/fit.py](GD133_DR4_M0_M1/fit.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [GD133_DR4_M0_M1](GD133_DR4_M0_M1/) | [README.txt](GD133_DR4_M0_M1/README.txt), [fit.py](GD133_DR4_M0_M1/fit.py), [NOTES.md](GD133_DR4_M0_M1/NOTES.md), [bound.py](GD133_DR4_M0_M1/bound.py), [residuals.py](GD133_DR4_M0_M1/residuals.py) |
| [GD133_Gaia_DR4](GD133_Gaia_DR4/) | [README.txt](GD133_Gaia_DR4/README.txt) |
| [GD133_Injection](GD133_Injection/) | [README.txt](GD133_Injection/README.txt), [run.py](GD133_Injection/run.py), [plot.py](GD133_Injection/plot.py), [summary.py](GD133_Injection/summary.py), [validate.py](GD133_Injection/validate.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

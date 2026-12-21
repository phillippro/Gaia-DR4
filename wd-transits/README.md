# Search for deep single events in white dwarf photometry

## 学生复验任务

[代码检查入口](Gaia_DR4_WD1000/alias.py) · [报告索引](../README.md)

先核实 1000 个目标中有测光、通过质量筛选和具有多 CCD 覆盖的各级分母。按扫描角复查深降，比较相邻源与同次过境。按持续时间注入短凌星，给天语列出需验证的单次事件。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Gaia_DR4_WD1000/alias.py](Gaia_DR4_WD1000/alias.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_DR4_WD1000](Gaia_DR4_WD1000/) | [README.md](Gaia_DR4_WD1000/README.md), [alias.py](Gaia_DR4_WD1000/alias.py), [angle.py](Gaia_DR4_WD1000/angle.py), [asm.py](Gaia_DR4_WD1000/asm.py), [build.py](Gaia_DR4_WD1000/build.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

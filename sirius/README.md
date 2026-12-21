# Sirius AB multi-mission binary orbit

## 学生复验任务

[代码检查入口](Sirius-AB/Sirius_joint.py) · [报告索引](../README.md)

分别检查天狼星 A 和 B 的有效 CCD、饱和与缺测。HST 相对位置统一为 B 减 A，Hipparcos IAD 保留扫描方向。向两个分量分别注入行星，重新拟合主双星，给出各自的恢复曲线。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Sirius-AB/Sirius_joint.py](Sirius-AB/Sirius_joint.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Sirius-AB](Sirius-AB/) | [README.md](Sirius-AB/README.md), [Sirius_joint.py](Sirius-AB/Sirius_joint.py), [requirements.txt](Sirius-AB/requirements.txt) |
| [Sirius_joint](Sirius_joint/) | [Sirius_joint.py](Sirius_joint/Sirius_joint.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

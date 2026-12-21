# Relative astrometry of the LTT 1445 triple

## 学生复验任务

[代码检查入口](LTT1445_joint/fit.py) · [报告索引](../README.md)

按 HST 与 JWST 的单曝光记录核对 A、B、C 身份和像素方向。保留 BC 内轨道与 A 对 BC 质心的外轨道，分别计算光心修正。逐访问留出，与 Gaia 沿扫描位置进行外推比较。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [LTT1445_joint/fit.py](LTT1445_joint/fit.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [LTT1445_joint](LTT1445_joint/) | [README.md](LTT1445_joint/README.md), [fit.py](LTT1445_joint/fit.py), [prep.py](LTT1445_joint/prep.py), [body.cpp](LTT1445_joint/body.cpp), [figs.py](LTT1445_joint/figs.py) |
| [ltt1445-gaia-dr4](ltt1445-gaia-dr4/) | [README.md](ltt1445-gaia-dr4/README.md), [run.sh](ltt1445-gaia-dr4/run.sh), [fit.py](ltt1445-gaia-dr4/src/fit.py), [prep.py](ltt1445-gaia-dr4/src/prep.py), [requirements.txt](ltt1445-gaia-dr4/requirements.txt) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

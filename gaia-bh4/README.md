# TESS light curves and the astrometric orbit of Gaia BH4

## 学生复验任务

[代码检查入口](BH4_TESS_Gaia/fetch.py) · [报告索引](../README.md)

分扇区检查 TESS 光变质量和污染，保留原始与去趋势两版。用 RV 定义相位，同时拟合基频、二倍频与自转项。跨扇区验证相位稳定性，注入测试去趋势对潮汐振幅的衰减。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [BH4_TESS_Gaia/fetch.py](BH4_TESS_Gaia/fetch.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [BH4_TESS_Gaia](BH4_TESS_Gaia/) | [README.txt](BH4_TESS_Gaia/README.txt), [fetch.py](BH4_TESS_Gaia/fetch.py), [prep.py](BH4_TESS_Gaia/prep.py), [run.sh](BH4_TESS_Gaia/run.sh), [batch.sh](BH4_TESS_Gaia/batch.sh) |
| [Gaia-BH4](Gaia-BH4/) | [README.md](Gaia-BH4/README.md), [README.txt](Gaia-BH4/bh4/README.txt), [README.txt](Gaia-BH4/injection/README.txt), [README.txt](Gaia-BH4/joint/README.txt), [fetch.py](Gaia-BH4/bh4/fetch.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

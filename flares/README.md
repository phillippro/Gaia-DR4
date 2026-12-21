# Photocentre shifts during stellar flares

## 耀斑发生在哪颗星上？

[中文研究报告](study.pdf) · [原项目代码](Gaia_DR4_Flare_Pilot/analyze.py)

历史筛查中 89355 颗耀斑星有 8 颗 VIM 源。两批 25 颗星共 130 次严格事件，旧报告未获得通过统一多重检验的探测。

历史数字来自 Gaia_DR4_Flare_Astrometry_Pilot_CN.pdf 与 pooled_events 表说明。本版未重新拟合观测。

### 数据准备

按文本编号连接 flare_nss.csv、strict.csv 和 ccd.csv。核查 tid、AF 编号及时间零点，保留静态控制穿越和坏像素标记。

### 方法与对照

以增亮通量除以总通量作为自变量，拟合伴星角分离沿扫描方向的投影。用无耀斑穿越和错位时间构造零假设，按星分块。

### 验收标准

在合并事件上统一控制错误发现率，比较 pooled_BH 与批内 BH。提交光心变化对扫描角的图及零检出灵敏度。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Gaia_DR4_Flare_Pilot/analyze.py](Gaia_DR4_Flare_Pilot/analyze.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_DR4_Flare_Pilot](Gaia_DR4_Flare_Pilot/) | [README.txt](Gaia_DR4_Flare_Pilot/README.txt), [analyze.py](Gaia_DR4_Flare_Pilot/analyze.py), [catalog.py](Gaia_DR4_Flare_Pilot/catalog.py), [clean.py](Gaia_DR4_Flare_Pilot/clean.py), [dl.py](Gaia_DR4_Flare_Pilot/dl.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

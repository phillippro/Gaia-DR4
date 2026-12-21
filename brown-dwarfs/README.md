# Resolved brown dwarf companion screening

## 低质量伴星下界能否排除双褐矮星？

[中文研究报告](study.pdf) · [原项目代码](Gaia_DR4_BD_audit/build.py)

旧筛选在主星小于 75 倍木星质量时有 13 个源，5 个伴星下界低于 10 倍木星质量。多颗主星采用同一质量假设，不能据此计算行星发生率。

历史数字来自 Gaia_DR4_BD_Candidates_CN.pdf 和 Gaia_DR4_BD_audit。本版未重新拟合观测。

### 数据准备

从 NSS 质量表按 source_id 与 solution_type 联合匹配。保留 m2_lower、m2_upper 和空值，分别复现严格阈值与 0.075 太阳质量阈值。

### 方法与对照

优先检查 J0835+0548、J0016−4056 的扫描覆盖。对 J2036+1051 同时拟合单源和双褐矮星光谱，改变年龄与光比，预测光心振幅。

### 验收标准

给出逐源的质量假设、光比范围与双星替代模型。下界不能代替点估计。把样本数差异追溯到具体编号和质量单位。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Gaia_DR4_BD_audit/build.py](Gaia_DR4_BD_audit/build.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_DR4_BD_audit](Gaia_DR4_BD_audit/) | [README.txt](Gaia_DR4_BD_audit/README.txt), [build.py](Gaia_DR4_BD_audit/build.py), [queries.adql](Gaia_DR4_BD_audit/queries.adql) |
| [gaia_dr4_bd](gaia_dr4_bd/) | [gaia_dr4_bd.py](gaia_dr4_bd/gaia_dr4_bd.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

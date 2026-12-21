# RV survey matches to astrometric accelerations

## 高精度 RV 能否区分天测加速度来源？

[中文研究报告](study.pdf) · [原项目代码](Gaia_DR4_EPRV/query.sh)

原始链接表允许同一星有多套运动解。跨解的中位视差只用于排序，物理预测必须回到同一解的协方差。

历史数字来自 Gaia_DR4_EPRV 链接表说明及 query.sh。本版未重新拟合观测。

### 数据准备

query.sh 接收一个完整 ADQL 字符串。按 source_id 和 solution_type 连接 DACE 等公开名单，复查别名、角距、观测季和重复速度。

### 方法与对照

把各仪器 RV 拟合为独立零点加共同斜率及曲率，扣除透视加速度。联合天球面分量时对未知视线方向和轨道相位积分。

### 验收标准

以留季斜率稳定性、时间基线、活动相关性排序，列出新增观测能区分的轨道。不能把横向加速度直接写成 RV 斜率。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Gaia_DR4_EPRV/query.sh](Gaia_DR4_EPRV/query.sh) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_DR4_EPRV](Gaia_DR4_EPRV/) | [README.txt](Gaia_DR4_EPRV/README.txt), [query.sh](Gaia_DR4_EPRV/query.sh), [run.py](Gaia_DR4_EPRV/run.py), [fetch_gaia.sh](Gaia_DR4_EPRV/fetch_gaia.sh), [summary.py](Gaia_DR4_EPRV/summary.py) |
| [Gaia_DR4_crossmatch](Gaia_DR4_crossmatch/) | [README_Gaia.txt](Gaia_DR4_crossmatch/README_Gaia.txt), [Gaia_DR4_trends.adql](Gaia_DR4_crossmatch/Gaia_DR4_trends.adql), [screen.py](Gaia_DR4_crossmatch/screen.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

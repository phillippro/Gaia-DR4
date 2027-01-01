# 天测加速度与视向速度 · Astrometric accelerations and RV

## Gaia 视向速度与加速度解的轨道检验 · Forecasting binary orbits

[九页英文报告](acceleration-orbits/Gaia_RV_acceleration.pdf) · [方法与复核代码](acceleration-orbits/) · [汇总数据](acceleration-orbits/results/)

在原样本之外，七参数组的视向速度检验通过数从 729/2,383 增至 744/2,383，改善仍不确定。九参数组在同一批星中恢复两项加速度时间导数后，通过数从 777/2,384 增至 972/2,384。导数能缩小轨道极点的范围，但不少系统仍允许多个周期。独立参考轨道保持盲态。

Run `python3 rv-accelerations/acceleration-orbits/verify.py` from the repository root to check the paired statistics, sample counts and synthetic orbit examples offline.

## 从地面 RV 档案筛选伴星 · RV archive review

[复核说明与代码](rv-archive/) · [15 页英文报告](rv-archive/RV_Gaia_supervised_20261224.pdf) · [89 个周期信号](rv-archive/results/observed/periodic.csv) · [111 个趋势信号](rv-archive/results/observed/trends.csv) · [逐源跟进清单](rv-archive/results/observed/follow_up.csv)

本研究从地面 RV 档案出发，用 Gaia DR4 逐历元天测检验周期信号与长期趋势。1,278 个入选源中，1,274 个保留供复核。两个列表没有重叠，目前没有确认新行星。严格周期筛选只找回了 3,951 个有效注入中的 125 个周期，需保留更宽的候选样本。下方 HipDR4 采用不同的起始样本。

Run `python3 rv-accelerations/rv-archive/verify.py` at the repository root to check the derived tables and simulated recovery rates offline.

## HipDR4 联合轨道拟合

[项目与复算说明](HipDR4/) · [中文报告](HipDR4/Gaia_DR4_Acceleration_CN.pdf) · [10,307 颗星的逐源表](HipDR4/results/Hipparcos_DR4_10307.csv) · [303 个轨道候选](HipDR4/results/union.csv) · [5 个优先观测目标](HipDR4/results/priority_rv.csv)

从 NSS 加速度解出发，联合拟合 Hipparcos 单次扫描、Gaia DR4 逐过境天测和多仪器视向速度，并检验参考架、透视加速度和近等质量双星污染。在仓库根目录运行 `python3 rv-accelerations/HipDR4/start.py` 可离线核查源数及各表对应关系。下方保留早期交叉匹配工作。

## 高精度 RV 能否区分天测加速度来源？

[中文研究报告](study.pdf) · [原项目代码](Gaia_DR4_EPRV/query.sh)

原始链接表允许同一星有多套运动解。跨解的中位视差只用于排序，物理预测必须回到同一解的协方差。

本节的早期数字来自 Gaia_DR4_EPRV 链接表说明及 query.sh。逐历元拟合见上方 HipDR4。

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

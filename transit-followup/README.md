# Transit screening from joint posterior samples

## 哪些凌星窗口值得安排天语观测？

[中文研究报告](study.pdf) · [原项目代码](gaia_followup/gaia_followup.py)

既有筛选器接收等权联合后验。单个星表最优解无法表示跨多个周期积累的时间误差，也可能遗漏升交点的另一分支。

历史数字来自 gaia_followup.adql 和 gaia_followup.py 的输入约定。本版未重新拟合观测。

### 数据准备

在 gaia_followup 下按脚本头部十列准备 draws.csv。统一 BJD_TDB、行星近心点角和半径单位。运行 python gaia_followup.py draws.csv --start 2461400 --end 2461500 试算。

### 方法与对照

每个轨道样本独立搜索下合，保留投影距离小于两星半径和的事件。按样本去重计算每个时间箱的概率，再叠加冷湖夜间、高度与天气约束。

### 验收标准

核查 windows.csv 的 p_any 与 p_mid_in_bin。跨箱概率不可直接相加。交付两套节点假设下的可观测窗口、所需精度及完整进出凌覆盖率。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [gaia_followup/gaia_followup.py](gaia_followup/gaia_followup.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [gaia_followup](gaia_followup/) | [gaia_followup.adql](gaia_followup/gaia_followup.adql), [gaia_followup.py](gaia_followup/gaia_followup.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

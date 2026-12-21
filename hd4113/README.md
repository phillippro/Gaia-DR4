# HD 4113 orbit fitting with separately supplied RV data

## 低倾角轨道是否经得住仪器拆分？

[中文研究报告](study.pdf) · [原项目代码](HD4113_DR4/fit.py)

历史报告在固定 RV 相位后不支持内行星约 6.5 度的低倾角解。外伴星造成的慢变曲率也会改变内轨道估计。

历史数字来自 HD4113_DR4_Student_Report.pdf 第 1 页及 fit.py。本版未重新拟合观测。

### 数据准备

将 epoch.xml 与获授权的 HD4113_PFS.vels 放在工作副本。检查 fit.py 读取的其他 RV 路径和时间零点。没有 PFS 时必须显式移除整组似然与零点。

### 方法与对照

拟合每台仪器的偏置和额外散布。先使用外轨道趋势，再用成像相对位置约束完整外轨道，比较两种处理下内行星的倾角剖面。

### 验收标准

逐仪器留出，报告低倾角解相对最佳解的卡方差及近星点附近残差。若差异仅由某仪器驱动，优先排查光谱混合和零点。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [HD4113_DR4/fit.py](HD4113_DR4/fit.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [HD4113_DR4](HD4113_DR4/) | [fit.py](HD4113_DR4/fit.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

The PFS input requires separate access. Supply epoch.xml and the RV files expected by fit.py locally.

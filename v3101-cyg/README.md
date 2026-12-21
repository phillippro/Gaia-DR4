# V3101 Cyg binary orbital analysis

## 两次紫外访问能否约束爆发前的白矮星？

[中文研究报告](study.pdf) · [原项目代码](V3101_joint/full.py)

V3101 Cyg 旧报告支持 2019 年爆发后的冷却。低温且吸积盘较亮的解仍存在，需要区分质量温度退化与链混合不足。

历史数字来自 V3101_Cyg_Joint_Fit.pdf 和 V3101_joint。本版未重新拟合观测。

### 数据准备

检查 gaia_phot.csv、ps.csv 和 HST 分波段通量。核查 full.py 中 g_obs_time 小于 3479 的筛选与爆发时刻的关系，另存未裁剪光变。

### 方法与对照

令两个历元共享距离、半径与消光，分别拟合温度和吸积盘归一化。对比纯白矮星、含盘及不同消光先验的紫外残差。

### 验收标准

分别报告两历元温差、联合质量温度等高线和各模式权重。若去掉一个紫外波段即失去约束，列出最能区分两解的后随波段。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [V3101_joint/full.py](V3101_joint/full.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [V3101_joint](V3101_joint/) | [README.md](V3101_joint/README.md), [full.py](V3101_joint/full.py), [marginal.py](V3101_joint/marginal.py), [summarize.py](V3101_joint/summarize.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

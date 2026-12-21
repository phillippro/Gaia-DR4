# Forecasts for multi-mission astrometry

## 早期 HST 和未来 CSST 各贡献多少信息？

[中文研究报告](study.pdf) · [原项目代码](Gaia_HST_CSST_forecast/cover.py)

历史 HST 位置可以检验长期外推。CSST 部分是对未来观测的假设，必须与档案中已有有效位置分开。

历史数字来自 Gaia_HST_CSST_forecast 的 Notes.md、forecast.py。本版未重新拟合观测。

### 数据准备

按 cover.py 的相对目录放置 targets.csv，核查自行传播和曝光时间。为每个任务记录独立位置精度、共同误差底和参考系旋转先验。

### 方法与对照

固定一组轨道样本，分别运行 Gaia、加入 HST、再加入模拟 CSST 三种设计。用相同轨道相位比较，改变新历元位置和误差底。

### 验收标准

提交半长轴误差随基线变化图。分别固定和释放框架偏移，若增益消失，优先安排参考系标定。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Gaia_HST_CSST_forecast/cover.py](Gaia_HST_CSST_forecast/cover.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_HST_CSST_forecast](Gaia_HST_CSST_forecast/) | [Notes.md](Gaia_HST_CSST_forecast/Notes.md), [cover.py](Gaia_HST_CSST_forecast/cover.py), [forecast.py](Gaia_HST_CSST_forecast/forecast.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

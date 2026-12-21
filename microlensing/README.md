# Alpha Centauri and Proxima event forecasts

## 2027 至 2035 年哪些近遇会因轨道运动改变？

[中文研究报告](study.pdf) · [原项目代码](Centauri_pilot/Centauri_pilot.py)

半人马座双星和比邻星用于检验透镜轨迹。原脚本给出地心几何初筛，比邻星 b 的相位与方向是敏感性假设。

历史数字来自 Gaia_DR4_Microlensing_Forecasts.pdf 与 Centauri_pilot.py。本版未重新拟合观测。

### 数据准备

先运行 python Centauri_pilot.py 检查基准，再加 --fetch 查询。核实背景源自行缺失值、重复源和极近角距下的交叉识别。

### 方法与对照

分别传播直线模型、周年视差模型、含轨道模型。每条后验轨迹先粗搜再局部极小化角距，记录最近时刻与角距。

### 验收标准

交付逐事件时间分位数、透镜光稀释前后光心偏移与可见性。接近双透镜焦散的情况转交完整双透镜求解。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Centauri_pilot/Centauri_pilot.py](Centauri_pilot/Centauri_pilot.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Centauri_pilot](Centauri_pilot/) | [Centauri_pilot.py](Centauri_pilot/Centauri_pilot.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

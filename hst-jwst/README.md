# HST and JWST target selection and image analysis

## 哪些 HST 与 JWST 图像值得开展重测？

[中文研究报告](study.pdf) · [原项目代码](Gaia_DR4_HST_JWST/code/run.py)

旧报告从 3379678 个源得到 6042 个足迹匹配，常规筛选 3888 个，优先名单 71 个源对应 78 条记录。

历史数字来自 Gaia_DR4_HST_JWST_CN.pdf 和 code/run.py。本版未重新拟合观测。

### 数据准备

核查 run.py 分片下载状态，按 source_id 和 obs_id 连接。target_name 是观测指向，不能替代目标身份。

### 方法与对照

从优先表挑选两任务都有数据的源，传播至曝光历元并逐帧检查芯片、饱和、近邻和参考星。用独立畸变标定拟合每台仪器的相对位置。

### 验收标准

提交逐曝光有效性表和一张带误差椭圆的跨任务残差图。把足迹命中率与可测位置比例分别报告。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Gaia_DR4_HST_JWST/code/run.py](Gaia_DR4_HST_JWST/code/run.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_DR4_HST_JWST](Gaia_DR4_HST_JWST/) | [README.md](Gaia_DR4_HST_JWST/result/README.md), [run.py](Gaia_DR4_HST_JWST/code/run.py), [audit.py](Gaia_DR4_HST_JWST/code/audit.py), [batch.py](Gaia_DR4_HST_JWST/code/batch.py), [catalog.py](Gaia_DR4_HST_JWST/code/catalog.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

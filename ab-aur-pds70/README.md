# Residual imaging of AB Aur and PDS 70

## 盘结构还是点源？

[中文研究报告](study.pdf) · [原项目代码](Gaia_DR4_AB_Aur_PDS_70/check.py)

AB Aur 与 PDS 70 的残差图含通量、误差、观测次数和分割四层。先验证坐标和覆盖，才能解释候选位置的亮斑。

历史数字来自 Gaia_DR4_AB_Aur_PDS_70 与原行星盘研究笔记。本版未重新拟合观测。

### 数据准备

用 check.py 核对两组 102 × 102 FITS。列号增大向东，行号增大向北；若显示时翻转横轴，在图上标记北和东。

### 方法与对照

将外部相对天测传播至 Gaia 历元。在同半径不同方位做空孔径，排除低覆盖与掩膜区，比较点源模板和延展盘弧。

### 验收标准

在多方位注入同亮度点源，重复背景估计并记录通量损失。图像级测试不覆盖上游重建偏差，不能据单个亮斑确认行星。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Gaia_DR4_AB_Aur_PDS_70/check.py](Gaia_DR4_AB_Aur_PDS_70/check.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_DR4_AB_Aur_PDS_70](Gaia_DR4_AB_Aur_PDS_70/) | [README.txt](Gaia_DR4_AB_Aur_PDS_70/README.txt), [check.py](Gaia_DR4_AB_Aur_PDS_70/check.py), [extract.py](Gaia_DR4_AB_Aur_PDS_70/extract.py), [local.py](Gaia_DR4_AB_Aur_PDS_70/local.py), [zoom.py](Gaia_DR4_AB_Aur_PDS_70/zoom.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

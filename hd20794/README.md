# RV and astrometric analysis of HD 20794

## 647.6 天信号能否约束真实质量？

[中文研究报告](study.pdf) · [原项目代码](HD20794_joint/prep.py)

原先的 RV 与天测试算中，质量分位数对倾角先验敏感。先把已知周期的约束与外侧约 3.9 年结构拆开，后者还要通过相关噪声检验。

历史数字来自 HD20794_joint 先导拟合及 chain.py、astro.py、outer.py。本版未重新拟合观测。

### 数据准备

将 ESA 的逐历元 VOTable 存为 epoch.vot，运行 prep.py。用仪器和观测季标记 HARPS、ESPRESSO 的夜均 RV，核实 Hipparcos 输入是星表位置还是 IAD。

### 方法与对照

固定 RV 相位先扫描 cos i 与升交点，再释放周期、偏心率和活动时间尺度。用相同的 m sin i 似然分别生成纯几何先验和加入 AL 数据的质量分布。

### 验收标准

比较两组质量的 95% 分位数。若相近，只报告条件上限；在 3、5、10 au 注入伴星，分别记录趋势吸收率和轨道恢复率。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [HD20794_joint/prep.py](HD20794_joint/prep.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [HD20794_joint](HD20794_joint/) | [README.md](HD20794_joint/README.md), [prep.py](HD20794_joint/prep.py), [astro.py](HD20794_joint/astro.py), [chain.py](HD20794_joint/chain.py), [gaia.sh](HD20794_joint/gaia.sh) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

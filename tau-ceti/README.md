# τ Ceti · Gaia astrometry and direct imaging

**[Open the direct imaging feasibility calculator](https://phillippro.github.io/Gaia-DR4/tau-ceti/)** · [Roman 575 nm example](https://phillippro.github.io/Gaia-DR4/tau-ceti/?mode=wide575&hours=100&year=2027.5) · [Roman 825 nm example](https://phillippro.github.io/Gaia-DR4/tau-ceti/?mode=wide825&hours=100&year=2027.5)

## Annual orbits in Gaia DR4 · 2 January 2027

**[Revision 6 of the Letter](apjl_followup/annual-orbits/output/pdf/Letter.pdf)** · [Editable TeX](apjl_followup/annual-orbits/output/Letter_TeX.zip) · [Analysis and data](apjl_followup/annual-orbits/) · [Observer guide](apjl_followup/annual-orbits/community/) · [中文摘要](apjl_followup/annual-orbits/README.md#中文摘要)

[Appendices A–E](apjl_followup/annual-orbits/output/pdf/Appendices.pdf) · [Download the 11 supporting tables](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Supporting_data.zip) · [Table guide and verification](apjl_followup/annual-orbits/support/README.md)

The full Letter includes the geometry, sample coverage, selection simulations, injection tests and joint fits. To check the headline numbers offline, unzip the supporting tables and run `python3 check_data.py` in `Gaia_AL_support`.

A systematic along-scan offset can mimic a one-year orbit even after fitting parallax. Testing the rotated parallactic ellipse directly gives the same signs as the constant-offset test for all 49 near-annual systems at G < 5. For 29 of 31 bright stars with G < 4 and periods of 310–410 days, the observed displacement has the sign predicted by other stars’ along-scan offsets. The agreement is strongest for the least precise orbits. At 4 ≤ G < 5, the median offset reverses and the orbits split 9–9. [Figure 2](apjl_followup/annual-orbits/source/figures/sample.pdf) and the [selection test](apjl_followup/annual-orbits/extension/Selection.md) explain the limits of this result.

**[Download the Python starter kit](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Gaia_AL_quickstart.zip)** · [Run the examples](apjl_followup/annual-orbits/community/Quickstart.md). Section 7.1 explains how to compare the same orbit with and without a free offset and propagate uncertainty in a validated calibration. The examples use 59 measured visits of τ Ceti and a separate simulated two-gate calibration.

The analysis uses 1,592 comparison stars, 3,123 orbital solutions and 2,445,312 injected orbits. Joint Gaia, Hipparcos and radial velocity fits disfavor a dark companion on the reported 385.2-day orbit of τ Ceti. The long-period imaging hypothesis is a separate question.

## 300–450 day planet candidates

[Catalogue comparison, DR4 transit refits and paired recovery tests](annual-candidates/) · 97 hosts, 8,757 transits and 116,400 injected orbits. The 345–385 day subset contains only 13 hosts. Offset sensitivity alone does not establish a false positive.

## Annual astrometric orbits across the Gaia DR4 magnitude range

**28 December 2026 · Earlier sample** · [Earlier Letter](apjl_followup/Letter.pdf) · [Editable TeX](apjl_followup/across_G/output/Annual_orbits_TeX.zip) · [New reference samples](apjl_followup/across_G/README.md) · [Six-page evidence note](apjl_followup/across_G/output/pdf/Evidence.pdf)

**A near-year orbit can be sensitive to an along-scan error even when that error is too small to explain the orbit.** We checked 1,632 previously unused sources. Of these, 1,033 field stars and 576 published orbital solutions passed the cuts. The orbital solutions were already known from the catalog. The new test uses their actual Gaia scans.

* The earlier bright sample has 28/28 positive projected signs at G < 3.81. At 4 ≤ G < 5, the field offset reverses to +27.3 µas, but the orbits split 9–9. At G ≥ 6, 123/240 near-year main-run orbits in a new sample have the bright-star sign.
* In an exploratory test at 9 ≤ G < 12 and 350–380 days, 40/43 orbits with a semimajor axis below five times its formal error have this sign, versus 47/101 with higher precision. The field correction changes the weaker group's fitted amplitude by a median absolute 0.68% of the published amplitude. The origin of the imbalance remains open.
* For τ Ceti the nominal 385.2-day dark-companion orbit predicts a 45.2 m/s velocity semiamplitude. The scatter over 113 ESPRESSO nights is 0.90 m/s. The longer-period search and imaging forecast below concern a separate hypothesis.

[Joint Gaia, Hipparcos and RV fits, p. 20](apjl_followup/Evidence.pdf#page=20) · [Instrument study](apjl_followup/mechanism/paper/Origin.pdf) · [Interactive orbit viewer](apjl_followup/Inspector.html) · [Data and methods](apjl_followup/README.md)

**26 December 2026 · [Orbit and calibration tests](orbit_geometry/README.md) · [31-page paper](orbit_geometry/Tau_Ceti_Study.pdf) · [Compare 99 stars](orbit_geometry/Compare.html) · [Project an orbit](orbit_geometry/Orbit_explorer.html)**

Fitting parallax absorbs 42.6% of the reported 385.2-day orbit's projected power. A near-year residual can remain. With the 58-star external correction, no 590 µas circular orbit of a dark companion at 310–410 days with a velocity semi-amplitude up to 7 m/s improved predictions for Hipparcos and either Gaia reduction together. A free target offset changes the result for one weighted-CCD example at 365.85 days. Pages 23–31 examine this dependence, recovery of known companions and historical velocity controls. Download the HTML files and open them locally to interact with the plots.

**25 December 2026 · [Bright-star study](independent_validation/README.md) · [Working paper](independent_validation/Tau_Ceti_DR4.pdf) · [Offline viewer](independent_validation/Explore.html)**

An external correction trained on 58 stars improved prediction for 67 of 99 new stars in the original magnitude interval compared with the earlier brightness and colour model. For τ Ceti, adding a 385.2-day orbit increased the held-out error from 335 to 341 µas. Pages 20–21 compare training samples with and without known companions. Download the viewer to open it locally.

**24 December 2026.** The joint Hipparcos, Gaia and radial velocity search shows a weak feature near 16 years. Noise reached this level in 2,871 of 10,000 simulated searches. The calculator asks what we could image **if the signal comes from a planet**. It compares field coverage with reflected brightness and lets you change the year, planet size, albedo, exposure and instrument. Copy a link to share your settings or download the quarterly estimates as CSV.

| Study | Main result |
|---|---|
| [Gaia CCD validation](validation/README.md) and [bright-star calibration](validation/BRIGHT.md) | Neither the 385.2-day nor the 128-day signal passes both reductions. |
| [Hipparcos–Gaia motion](long_baseline/README.md) | The corrected DR4 departure is 0.055 mas/yr. Of 80 comparison stars, 50 show a departure at least this large. |
| [Joint orbital search](long_baseline/results/rv_long/README.md) | The circular search peaks at 15.96 years. The period, mass and inclination remain uncertain. |
| [Direct imaging](long_baseline/results/imaging/README.md) | A Neptune analogue at 5.89 AU has a visible-light flux ratio near 1.1 × 10⁻¹⁰ at half phase. |
| [Roman coronagraph](long_baseline/results/imaging/roman/README.md) | Even at favorable phase and tilt, the best modeled S/N in 100 hours is 1.38 for this analogue. |

The calculator runs entirely in the browser. For offline use, download [the standalone HTML file](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/long_baseline/results/imaging/explore.html) and open it locally. For detailed Roman planning, see the [official exposure-time calculator](https://roman.ipac.caltech.edu/page/etc).

**[打开直接成像可行性计算器](https://phillippro.github.io/Gaia-DR4/tau-ceti/)** · [Roman 望远镜示例](https://phillippro.github.io/Gaia-DR4/tau-ceti/?mode=wide575&hours=100&year=2027.5)

Hipparcos、Gaia 和视向速度的联合搜索在约 16 年处出现一个弱峰。10,000 次无伴星模拟中有 2,871 次达到或超过这一水平。计算器假设这颗行星存在，分别给出进入视场和同时满足亮度要求的轨道比例。即使观测几何条件最有利，假设行星大小和反射光谱与海王星相同，Roman 在 100 小时内的最高模拟信噪比也只有 1.38。宽视场模式的实际表现仍待在轨验证。

**2027 年 1 月 2 日 · [第六版论文与附录](apjl_followup/annual-orbits/output/pdf/Letter.pdf) · [中文摘要与复现步骤](apjl_followup/annual-orbits/README.md#中文摘要) · [逐星检验程序](apjl_followup/annual-orbits/community/)**

在 G < 4 的 31 个近周年轨道中，29 个轨道的位移符号符合参照星给出的预期。第六版收录[附录 A–E](apjl_followup/annual-orbits/output/pdf/Appendices.pdf)，并提供[11 张数据表及独立核验脚本](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Supporting_data.zip)。第 7.1 节给出逐历元拟合、信号损失评估和定标误差传播步骤。可[下载示例程序](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Gaia_AL_quickstart.zip)，用鲸鱼座 τ 星的 59 次实测观测复核结果，再用独立的双门控模拟数据练习导出校正值及完整协方差。

**2026 年 12 月 28 日 · [论文修订稿](apjl_followup/Letter.pdf) · [新增样本和证据](apjl_followup/across_G/output/pdf/Evidence.pdf) · [联合拟合与补充检验](apjl_followup/Evidence.pdf) · [沿扫描方向偏差的成因](apjl_followup/mechanism/paper/Origin.pdf) · [中文摘要](apjl_followup/README.md#中文摘要)**

新增 1,632 个源的实际扫描数据，其中 1,033 颗场星和 576 个轨道解通过筛选。先前 G < 3.81 的 28 个近周年轨道都与负的沿扫描方向偏移同号。在 4 ≤ G < 5，场星偏移中位数变为 +27.3 微角秒，但轨道投影正负各半。在 9 ≤ G < 12、周期 350–380 天的探索性样本中，半长轴小于其形式误差 5 倍的轨道有 40/43 与亮星同号。用场星中位数校正后，这 43 个轨道的拟合振幅变化绝对值中位数仅为公布振幅的 0.68%，偏向的成因仍需研究。τ Ceti 的 385.2 天名义暗伴星轨道与独立视向速度观测不符。

**2026 年 12 月 26 日 · [轨道与定标检验](orbit_geometry/README.md#中文摘要) · [31 页论文](orbit_geometry/Tau_Ceti_Study.pdf) · [比较 99 颗检验星](orbit_geometry/Compare.html) · [轨道交互图](orbit_geometry/Orbit_explorer.html)**

拟合视差只能吸收所报告的 385.2 天轨道投影功率的 42.6%，因此残差中仍可能出现接近一年的信号。采用 58 颗亮星的外部校正，在 310–410 天、视向速度半振幅不超过 7 米每秒的范围内，未找到能同时改善 Hipparcos 和任一种 Gaia 归算预测的 590 微角秒暗伴星圆轨道。若允许单独拟合目标星的零点，加权 CCD 在 365.85 天处出现一个例外。论文第 23–31 页给出检验过程。

**[亮星样本研究](independent_validation/README.md#中文摘要) · [论文草稿](independent_validation/Tau_Ceti_DR4.pdf) · [离线交互图](independent_validation/Explore.html)**

用 58 颗亮星做外部定标后，同星等范围内的 99 颗新增样本中有 67 颗的预测精度得到改善。对鲸鱼座 τ 星，加入 385.2 天轨道后，留出观测的预测误差从 335 增至 341 微角秒。论文第 20–21 页比较了保留或剔除已知伴星系统对定标的影响。

[短周期复核](validation/README.md#中文摘要) · [独立亮星定标](validation/BRIGHT.md#中文摘要) · [长期自行差异](long_baseline/README.md#中文摘要) · [复现步骤](long_baseline/README.md#reproduce-the-imaging-forecast)

## Reference-star systematics around Tau Ceti

The following student guide documents the original pilot study. The [new validation](validation/README.md) tests its proposed follow-up with observed CCDs. The long-period analysis addresses a separate signal.

## 385.2 天的轨道能否与视差分离？

[中文研究报告](study.pdf) · [原项目代码](Tau_Ceti_DR4_pilot/check.py)

旧指南记录 79 次穿越中保留 59 次，522 个有效 AF 天测点配到 521 个测光点。全部使用 Gate 4。合并权重变化会同时改变轨道半长轴和视差。

历史数字来自 Tau_Ceti_DR4_Student_Guide_CN.pdf 第 1 至 5 页及 check.py。本版未重新拟合观测。

### 数据准备

在课题目录运行 python fetch_tau.py，再进入 Tau_Ceti_DR4_pilot 运行 python check.py > rerun.txt。用同视场 20 秒内的参考星，核对六颗邻星及每次匹配数。

### 方法与对照

每次至少保留五个有效 CCD。将位置、自行、视差与四个圆轨道投影列同时拟合。按相邻间隔超过七天分组，删除整组后再拟合，避免把同一次扫描拆入训练与验证集。

### 验收标准

检查第 3、25、26 组的扫描角、视差因子和 AF 权重。比较加常数项与加轨道的留出误差。视差简并且对合并方式敏感时，不将半长轴换算为行星质量。

## 数值复核表

以下摘自 2026 年 12 月 18 日的学生指南。本次没有重新下载并拟合观测。半长轴和预测 RMS 单位为微角秒，视差单位为 mas。

| CCD 合并 | AL 常数项 | 半长轴 | 视差 | 预测 RMS |
|---|---|---:|---:|---:|
| 中位数 | 无 | 493 | 273.568 | 371.2 |
| 中位数 | 有 | 451 | 273.565 | 376.7 |
| 逆方差 | 无 | 281 | 273.787 | 435.6 |
| 逆方差 | 有 | 482 | 273.789 | 444.3 |

中位数五参数基准 RMS 为 384.6。只加 AL 常数项得到 371.3，与只加轨道的 371.2 几乎持平。如果从常数模型再加轨道，误差增至 376.7。不同合并方式改变响应变量，只在同一方式内比较。

## 从干净的课题目录开始

~~~bash
python -m pip install numpy pandas
python fetch_tau.py > download.log
cd Tau_Ceti_DR4_pilot
python check.py > rerun.txt
python ../sensitivity.py transits.csv
~~~

下载器按原笔记的星等、RUWE 和 0.30 度搜索半径取最亮 15 颗，再按局部角距离取最近 6 颗。历史参考星编号未随代码提交，请保留实际编号与下载日志。若接口或产品缺失，核查原始响应，不能用模拟数据补齐。原脚本会重写 transits.csv，请使用单独的工作副本。

新增 sensitivity.csv 中 omitted_group 为 0 表示全样本，其他编号从 1 开始。R_full 是扣除位置和自行后，轨道列重建视差因子的复相关系数。旧报告在 160、365.25、385.2、642 天依次为 0.209、0.99998、0.955、0.163。无常数的 385.2 天解删除一组后的历史范围为 331 至 622 和 203 至 478 微角秒，不能解释为置信区间。

## 下一轮实验

1. 逐一剔除 AF1 至 AF9。按整颗星留出，比较同视场 5、10、20 秒窗口；参考星模板和中心化均需在训练折重算。原 check.py 使用部分全样本信息，只适合内部诊断。
2. 在原始 AL 层向以上四个周期注入 10、30、100、300、600 微角秒的圆轨道。每格至少 200 次，相位与节点均匀、cos i 均匀。每次重新拟合五参数与校正项。
3. 用零信号分组模拟的全频段最大统计量第 99 百分位定盲搜阈值。分别记录固定周期振幅偏差、盲搜检出率和年周期混淆率。仅在外推改善且未明显衰减注入信号时推进 Hipparcos 与 RV 联合拟合。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Tau_Ceti_DR4_pilot/check.py](Tau_Ceti_DR4_pilot/check.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


离线数值自检使用 `python test_sensitivity.py`。注入的 400 微角秒仅测试数学计算。新增下载脚本尚未在真实档案端验证。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Tau_Ceti_DR4_pilot](Tau_Ceti_DR4_pilot/) | [README.md](Tau_Ceti_DR4_pilot/README.md), [check.py](Tau_Ceti_DR4_pilot/check.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

## 23 December 2026 · Validation on observed CCDs

[Validation report](validation/README.md) · [Diagnostic figure](validation/results/diagnostics.png)

**The 385.2-day orbit remains unconfirmed.** A calibration learned from five other bright stars predicts the held-out Gaia observations of τ Ceti about as well as the same calibration plus an orbit. The recovered period and amplitude depend strongly on how CCD measurements are combined.

**复核结论**　用五颗亮星估计沿扫描方向的共同偏移后，τ Ceti 的留组预测误差为 359 μas。再加入 385.2 天圆轨道，误差为 363 μas。现有证据不足以确认这一周期。128 天峰也需要独立核验。[中文摘要与结果](validation/README.md#中文摘要)

From this directory run the following commands in a Python environment with network access to ESA. For an existing cache, replace the fetch command with `python fetch.py --offline`.

~~~bash
python -m pip install -r requirements.txt
cd validation
python fetch.py
python run.py
python figure.py
python -m unittest -v test_validation.py
~~~

The public-data analysis uses Gaia DR4 alone. The optional [RV consistency check](validation/rv_check.py) takes separate local inputs. No velocities are included.

## 23 December 2026 · Independent bright-star calibration

[New study](validation/BRIGHT.md) · [中文摘要](validation/BRIGHT.md#中文摘要) · [Diagnostic figure](validation/results/bright/calibration.png) · [Analysis plan](validation/PROTOCOL.md)

A calibration trained on 58 new stars improved held-out predictions for 21 of 25 test stars. For τ Ceti the error fell by 22.5 μas with the median CCD reduction, with a 95% interval for the change from −102.4 to +44.7 μas. Neither 385.2 days nor 128 days improved predictions in both reductions. We retain the five-parameter baseline.

To repeat this stage after fetching the earlier data, run the following commands in validation/.

~~~bash
python3 bright_archive.py
python3 bright.py
python3 bright_sensitivity.py
python3 bright_figure.py
python3 -m unittest -v test_validation.py test_bright.py
~~~

## 23 December 2026 · Long-period motion of τ Ceti

[Hipparcos–Gaia report](long_baseline/README.md) · [中文摘要](long_baseline/README.md#中文摘要) · [Comparison figure](long_baseline/results/baseline.png) · [Input manifest](long_baseline/inputs.json)

The largest discrepancy is at the Hipparcos-2 endpoint. After accounting for perspective and fitting a large-scale correction with 788 bright stars, the DR4 departure from the motion inferred from the two positions is 0.055 mas/yr. Of 80 held-out stars, 50 show at least as large a departure. The report also tests the original Hipparcos solution and the sensitivity to circular orbits spanning 5–120 years.

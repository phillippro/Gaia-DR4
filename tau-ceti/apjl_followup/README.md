# Systematic Along-scan Offsets Can Mimic One-year Orbits in Gaia DR4 Astrometry of Bright Stars

**2 January 2027 · [Revision 6 of the Letter](annual-orbits/output/pdf/Letter.pdf) · [TeX](annual-orbits/output/Letter_TeX.zip) · [Data and code](annual-orbits/) · [Observer guide](annual-orbits/community/) · [中文摘要](annual-orbits/README.md#中文摘要)**

[Appendices A–E](annual-orbits/output/pdf/Appendices.pdf) · [Download the 11 supporting tables](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Supporting_data.zip) · [Table guide and verification](annual-orbits/support/README.md)

The full Letter includes the geometry, sample coverage, selection simulations, injection tests and joint fits. To check the headline numbers offline, unzip the supporting tables and run `python3 check_data.py` in `Gaia_AL_support`.

An along-scan offset can mimic the projection of a parallactic ellipse rotated by 90°. For periods of 310–410 days the measured offsets predict 29 of 31 displacement signs at G < 4. At 4 ≤ G < 5, the orbits split 9–9. The rotated ellipse gives the same signs as the constant-offset test for all 49 systems. [Figure 2d](annual-orbits/source/figures/sample.pdf) shows how the result depends on orbital precision. The [selection simulations](annual-orbits/extension/Selection.md) compare zero, predicted and sign-reversed offsets at the same 31 observing schedules. They test a mechanism and cannot classify individual companions.

**Apply Section 7.1.** [Download the Python and NumPy examples](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Gaia_AL_quickstart.zip) and [follow the short guide](annual-orbits/community/Quickstart.md). First compare matched fits for τ Ceti, then try a simulated two-gate export. Use an external offset only after checking prediction errors on independent stars.

## Earlier study of 28 December 2026

The files in this parent folder reproduce the earlier sample and its figures. The current analysis is self-contained in [annual-orbits/](annual-orbits/).

### When Does an Along-scan Offset Mimic an Annual Orbit in Gaia DR4?

28 December 2026 · Working draft for scientific review

**[Letter](Letter.pdf)** · [Source](Letter.tex) · [Editable package](across_G/output/Annual_orbits_TeX.zip) · [New reference samples and replay](across_G/README.md) · [中文摘要](#中文摘要)

The direction of a projected orbit and the size of a measured calibration error answer different questions. In Figure 2 the field-star median changes from −136 µas in the original calibration range to +27.3 µas at 4 ≤ G < 5. The orbital signs change from 28/28 positive at G < 3.81 to 9/18 positive at 4 ≤ G < 5. The sign of the field median reverses, while the orbits show no clear preference in that second bin.

| Material | What to look for |
|---|---|
| [New evidence note](across_G/output/pdf/Evidence.pdf) · [Result tables](across_G/results/) | 1,632 additional sources, coverage, signed offsets, two independent 6–7 samples, orbit rotations, sky reassignment and the exploratory 350–380 day test. |
| [Instrument study](mechanism/paper/Origin.pdf) · [Viewer](mechanism/Explore.html) · [Analysis](mechanism/README.md) | Field-of-view dependence, matched CCDs, image clipping, masks and the limits of the proposed instrumental explanation. |
| [49-page evidence supplement](Evidence.pdf) · [Orbit viewer](Inspector.html) | Earlier samples, injections, ExoFit, velocity checks and 18 case studies. The joint τ Ceti fit is on page 20. The page numbers below refer to this PDF. |
| [147 solutions](out/annual_orbits.tsv) · [Table guide](Tables.md) · [Catalog extension](magnitude_extension/README.md) | Earlier bright-star sample and the larger comparison of 19,569 orbital solutions. |
| [Core reproduction guide](Reproduce.md) · [Checks](Checks.md) | Independent numerical tests, software requirements and raw-input provenance. |

For τ Ceti a dark companion with the reported 385.2-day elements predicts a velocity variation absent from the data. For fainter stars the near-year orbits remain sensitive to a constant, but their signs depend on the sample. The targeted comparison at 9 ≤ G < 12 is exploratory. Its results do not establish an instrumental cause for any individual orbit.

## Reading the result

[Holl et al. (2023), p. 19](https://doi.org/10.1051/0004-6361/202245353) already showed in simulations that a constant along-scan offset could give a one-year fit. The [DR4 nearby-star study, Sect. 5.1 and Table A.8](https://arxiv.org/html/2612.03619v2#S5.SS1) flagged τ Ceti and four other stars. Its 385.2-day fit is separate from the DR4 exoplanet catalog.

The present test starts with the **sign** of the apparent orbit after subtracting position, proper motion and parallax. The statistic `C` measures how well the residual orbit lines up with a negative along-scan constant, projected through the same five-parameter fit. A free intercept on the target removes a fraction `C²` of that residual power. An external correction estimates an error from other stars instead.

| Question | Result | Evidence pages |
|---|---|---|
| Does the sign recur? | 28/28 supplementary OrbitalAlternative solutions at G < 3.81 and 310 ≤ P < 410 days have C > 0, including 14/14 after excluding this study’s calibration and control stars, eight velocity case studies and five central bright exoplanet-catalog entries. Only 13 of 24 usable formal covariance tests keep the fifth percentile positive. | 2–4, 11 |
| Why does an annual orbit survive? | A 90° rotation of the parallactic ellipse has nearly constant along-scan projection. A direction and a displacement have different second harmonics. Fitting a synthetic offset gives a median eccentricity of 0.0332, close to the predicted 0.0334. | 4–5 |
| Is an offset measurable elsewhere? | Among 471 usable field stars, the median is −590 µas at G < 2.81, −136 µas in the calibration interval and +7 µas just above it to G = 4. The two fields also differ for closely spaced scans. | 6–7, 41–44 |
| Does an orbit improve prediction? | In the 17 central catalog cases within the magnitude and gate cuts, the fixed orbit helps 17/17 before calibration and 0/17 after the external visit correction. Seven are outside the training color interval. | 6–7 |
| Can calibration erase a physical orbit? | Yes. At 600 µas and 385.2 days the stricter simulated period recovery is 65.5% after external visit correction and 49.1% with a fitted target intercept. The result depends on the simulated noise and offset. | 8–10 |
| Do independent velocities agree? | The five nearby-star examples and three velocity-stable giants show large discrepancies at their reported elements. Two known planet hosts demonstrate why alignment alone cannot classify a companion. | 12–18, 20–37, 49 |
| Is the effect confined to the brightest stars? | Single-star and orbital parallaxes often differ even for fainter stars. At 12 ≤ G < 15 the main-run median normalized absolute difference is 3.55 in the central interval and 1.77 alongside it. The corresponding sky orientation has either sign almost equally often in the central interval. | 45–48 |

### What the added tests establish

* In 13,343 pairs of visits just hours apart, the median difference between the two fields changes sign with magnitude. A displacement shared by the two fields cancels in this test. The result supports an instrumental contribution but does not identify which calibration term is responsible.
* After external correction, transferring each star’s remaining early offset to its later measurements improves only 42 of 128 absolute offsets. The observed spread across stars is a poor basis for assigning each a permanent extra correction.
* Of 475 fainter field stars outside the orbital census, 451 pass the same cuts. The median offset is +0.4 µas at 6 ≤ G < 9 (95% interval −1.7 to +2.8) and −1.4 µas at 9 ≤ G < 12 (−3.2 to +0.6). The intervals widen substantially at the faint end. We did not apply the bright-star model to these stars.
* A [catalog-wide comparison](magnitude_extension/README.md) uses 19,569 orbital solutions from the same class. It distinguishes the two-coordinate orientation `S`, measured on a uniform grid, from `C` computed at actual scan times. We kept the two processing runs separate. The medians describe two correlated fits.

* Using the actual scans of 576 fainter orbits, the near-year subset gives 161/320 positive signs in the equally stratified main sample and 35/56 in the supplementary run. The latter has median `|C|` = 0.885. In that run 42 of the 56 central solutions lie between 350 and 380 days. The strong absolute alignment and the imbalance in signs describe different properties.
* Projecting each orbit onto the parallax term after removing position and motion predicts the sign of the orbital minus single-star parallax change for 310/320 central main-run cases at G ≥ 6. The median absolute prediction error is 17 µas. The median absolute change is 306 µas. Measurement bias and real motion can both produce this coupling.

### Two additional controls

The 58-star model does not cover the 11 stars brighter than G = 2.81. In a separate exploratory test, a median offset from the 21 field stars nearest each target in magnitude leaves three of the 28 central tracks helpful, versus eight of eight in the bright shoulders. Their initial amplitudes differ. The fixed-orbit comparisons use CCD medians. Results also depend on the number of neighbors. See pages 38–39.

One survivor is the spectroscopic binary β Herculis. At the [Gray (2016)](https://doi.org/10.3847/0004-637X/832/1/68) ephemeris, a four-coefficient sky refit with that field offset gives smaller held-out residuals but moves the implied K from 13.30 to 11.07 km/s, farther from the spectroscopic 13.05 ± 0.05 km/s. This motivates reporting both predictive performance and physical sensitivity.

### τ Ceti

* Removing position and proper motion leaves the published track with 291.6 µas rms. Parallax reduces this to 221.0 µas, removing 42.6% of the power. Fitting an additional constant reduces it to 137.2 µas. A different calculation asks how well a circular orbit can reproduce a **synthetic constant**. At this period that fraction is 93.3%.
* For a dark secondary the reported scale and inclination imply 45.2 m/s. With either node allowed, the signed template fits give −0.54 ± 0.28 m/s for 1,091 HARPS and Lick nights and +0.201 ± 0.185 m/s for 113 later ESPRESSO nights. Grouping the latter by five observing seasons gives a 0.359 m/s error estimate. At the ESPRESSO dates the nominal circular dark-companion model would have an rms above 18.85 m/s at every phase for every period from 373.6 to 396.8 days. The observed rms is 0.90 m/s. This comparison fixes the angular size and inclination.
* The visit-corrected common fit at 385.2 days gives K = 0.13 m/s. A nearby joint peak at 363.58 days is driven by velocities. In a [joint test](Joint_null.md), 1,740 of 9,999 randomized data sets admit a physical orbit on the 205-point grid reaching the refined observed gain. A separate velocity-only search gives a seasonal randomization probability of 0.1404. The peak fails the later-season prediction test. See pages 15–17 and 20.
* The common model allows each mission a separate position, proper motion and parallax. It discards the long-baseline proper-motion constraint. The [earlier imaging calculator](https://phillippro.github.io/Gaia-DR4/tau-ceti/) still concerns a hypothetical long-period companion.

## Using the files

Open the supplied [orbit viewer](Inspector.html) locally in a modern browser. It contains its own data and code. Choose **Calibration test** and expand **Compare** for the per-star predictions. The period slider changes the geometric projection only. The 18 detailed fits retain their published ephemerides. Select **HD 33564** for a known companion. Hide the published prediction to see the smaller velocity variations. Expand **Can other stars predict the offset?** to switch between 11, 21 and 41 field stars and both CCD reductions. Select **Inspect β Herculis** for the positive control. The viewer exports catalog subsets, scan projections, measured fits and field-test results as CSV. Read all Gaia source and transit identifiers as text.

To check the [analysis archive](Reproduce.md#checking-the-revision) with Python and NumPy, run `python3 orbit_check.py --label "Tau Ceti"` in this directory. Run `python3 example.py` to repeat the 30 group deletions starting with 522 CCD measurements. [Reproduce.md](Reproduce.md) describes the independent checks, source files, full replay, optional ExoFit stage and the exact input inventory. The repository provides reduced tables and retrieval ledgers. Source observations, private ExoFit code and original journal articles are outside this checkout.

## 中文摘要

[1 月 2 日第六版及中文摘要](annual-orbits/README.md#中文摘要) · [附录 A–E](annual-orbits/output/pdf/Appendices.pdf) · [配套数据及核验脚本](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Supporting_data.zip)。以下保留 12 月 28 日版本的结果。

[修订稿](Letter.pdf) · [新增样本分析](across_G/output/pdf/Evidence.pdf) · [仪器效应研究](mechanism/paper/Origin.pdf)

12 月 28 日的分析把问题扩展到不同星等的恒星。3.81 是以 τ Ceti 星等为中心的定标区间上限，不能据此推断探测器存在物理阈值。新增样本中，4 ≤ G < 5 和 5 ≤ G < 6 两组的偏移中位数分别为 +27.3 和 −10.5 微角秒。在 6 ≤ G < 7 的第一组 96 颗恒星中，64 颗偏移为负，但第二组只有 51/96，未能独立确认第一组的偏移幅度。以下页码指原分析的 49 页补充材料。

**τ Ceti 的 385.2 天名义轨道与独立视向速度数据不相符。** 更有普遍意义的结果是，Gaia DR4 补充处理中的 28 个亮星近周年轨道，在扣除位置、自行和视差后，都与负的沿扫描方向偏移同号。依次剔除本研究的定标与对照样本、8 个视向速度检验对象和 5 个近周年系外行星星表条目，去重后依次排除 10、3、1 颗，余下 14 颗仍然全部同号。这里的 28 个解选自 `OrbitalAlternative`，星等 G < 3.81，周期 310 至 410 天，不含上界。这个比例不能直接解释为行星误报率。

[Holl 等（2023）](https://doi.org/10.1051/0004-6361/202245353) 已在模拟中发现恒定偏移可产生一年周期。本研究解释了为何模拟轨道偏心率接近地球轨道偏心率的两倍，并用实际扫描时刻验证这一预测。在另选的 471 颗可用场星中，2.81 ≤ G ≤ 3.81 的沿扫描偏移中位数为 −136 微角秒。在符合星等和曝光门条件的 17 颗近周年目标中，加入星表给出的固定轨道原本都能降低留出数据的预测误差，采用其他恒星训练的逐次观测校正后，17 颗都不再改善。定标范围、颜色和视场都会影响结论。将任务前半段每颗星校正后的剩余偏移直接用于后半段，仅有 128 颗中的 42 颗得到改善。两视场的近时观测支持存在仪器效应，但尚不能确定饱和是否为直接原因。

暗星的轨道视差与单星视差同样可能有明显差异。以主处理流程中 12 ≤ G < 15 的样本为例，近周年组归一化视差差值的绝对值中位数为 3.55，相邻周期组为 1.77，但近周年组按等时间间隔计算的天球投影只有 50.3% 为正。视差差异本身不能说明存在相同的有向偏移。在 451 颗可用于检验的较暗场星中，6 ≤ G < 9 和 9 ≤ G < 12 两组的沿扫描偏移中位数分别为 +0.4 和 −1.4 微角秒，各星等组的中位数置信区间均包含零。在 576 颗有实际扫描数据的较暗轨道样本中，近周年组沿预期方向的比例在分层抽取的主处理样本中为 161/320，在补充处理样本中为 35/56。后者方向余弦绝对值的中位数仍达 0.885，因此强烈的几何耦合也会出现在暗星上。详见补充材料第 45–48 页。

对 τ Ceti，视差只吸收了公布轨道功率的 42.6%。暗伴星假设下，预期的视向速度半振幅为 45.2 米每秒，固定圆轨道的角半长轴和倾角，即使允许周期在 373.6–396.8 天内变化并遍历所有相位，在 ESPRESSO 的 113 个观测夜上模型的均方根仍超过 18.85 米每秒，实测仅为 0.90 米每秒（第 49 页）。将 Gaia、Hipparcos 和视向速度残差分组随机变号后，9,999 次试验中有 1,740 次能找到与 363.58 天联合峰同样强或更强的物理轨道。[补充材料](Evidence.pdf) 第 15–17 页列出周期搜索、ExoFit 检验和 ESPRESSO 后续观测，第 20 页给出 τ Ceti 的视向速度、Gaia 和 Hipparcos 联合拟合图。HD 33564 的已知伴星说明，单凭这种方向关系不能排除真实轨道。第 38–39 页另用星等最接近的 21 颗场星检验其余亮星。对已知分光双星武仙座 β，校正改善了位置预测，但由天体测量推算的视向速度半振幅反而偏离实测值。

[论文草稿](Letter.pdf) · [离线交互图](Inspector.html) · [逐星数据](out/annual_orbits.tsv) · [直接成像可行性计算器](https://phillippro.github.io/Gaia-DR4/tau-ceti/)

# An orientation asymmetry in Gaia DR4 orbits near one year

26 December 2026 · Draft for scientific review

[Letter](Letter.pdf) · [Evidence and 18 fitted orbits](Evidence.pdf) · [Offline orbit viewer](Inspector.html) · [147 catalog solutions](out/annual_orbits.tsv) · [Table guide](Tables.md) · [Reproduction](Reproduce.md) · [Replay checks](Checks.md) · [中文摘要](#中文摘要)

**The 385.2-day orbit reported for τ Ceti predicts a radial-velocity variation that is absent.** The broader result is an alignment among the brightest published astrometric orbits near one year. The preferred direction is set by the Gaia scanning law and changes across the sky.

## Reading the result

[Holl et al. (2023), p. 19](https://doi.org/10.1051/0004-6361/202245353) already showed in simulations that a constant along-scan offset could give a one-year fit. The [DR4 nearby-star study, Sect. 5.1 and Table A.8](https://arxiv.org/html/2612.03619v2#S5.SS1) flagged τ Ceti and four other stars. Its 385.2-day fit is separate from the DR4 exoplanet catalog.

The present test starts with the **sign** of the apparent orbit after subtracting position, proper motion and parallax. The statistic `C` measures how well the residual orbit lines up with a negative along-scan constant, projected through the same five-parameter fit. A free intercept on the target removes a fraction `C²` of that residual power. An external correction estimates an error from other stars instead.

| Question | Result | Evidence pages |
|---|---|---|
| Does the sign recur? | 28/28 supplementary OrbitalAlternative solutions at G < 3.81 and 310 ≤ P < 410 days have C > 0, including 14/14 outside earlier samples. Only 13 of 24 usable formal covariance tests keep the fifth percentile positive. | 2–4, 11 |
| Why does an annual orbit survive? | A 90° rotation of the parallactic ellipse has nearly constant along-scan projection. A direction and a displacement have different second harmonics. Fitting a synthetic offset gives a median eccentricity of 0.0332, close to the predicted 0.0334. | 4–5 |
| Is an offset measurable elsewhere? | Among 471 usable field stars, the median is −590 µas at G < 2.81, −136 µas in the calibration interval and +7 µas just above it to G = 4. Field of view matters. | 6–7 |
| Does an orbit improve prediction? | In the 17 central catalog cases within the magnitude and gate cuts, the fixed orbit helps 17/17 before calibration and 0/17 after the external visit correction. Seven are outside the training color interval. | 6–7 |
| Can calibration erase a physical orbit? | Yes. At 600 µas and 385.2 days the stricter simulated period recovery is 65.5% after external visit correction and 49.1% with a fitted target intercept. The result depends on the simulated noise and offset. | 8–10 |
| Do independent velocities agree? | The five nearby-star examples and three velocity-stable giants show large discrepancies at their reported elements. Two known planet hosts demonstrate why alignment alone cannot classify a companion. | 12–18, 20–37 |

### Two additional controls

The 58-star model does not cover the 11 stars brighter than G = 2.81. In a separate exploratory test, a median offset from the 21 field stars nearest each target in magnitude leaves three of the 28 central tracks helpful, versus eight of eight in the bright shoulders. Their initial amplitudes differ. The fixed-orbit comparisons use CCD medians. Results also depend on the number of neighbors. See pages 38–39.

One survivor is the spectroscopic binary β Herculis. At the [Gray (2016)](https://doi.org/10.3847/0004-637X/832/1/68) ephemeris, a four-coefficient sky refit with that field offset gives smaller held-out residuals but moves the implied K from 13.30 to 11.07 km/s, farther from the spectroscopic 13.05 ± 0.05 km/s. This motivates reporting both predictive performance and physical sensitivity.

### τ Ceti

* Removing position and proper motion leaves the published track with 291.6 µas rms. Parallax reduces this to 221.0 µas, removing 42.6% of the power. Fitting an additional constant reduces it to 137.2 µas. A different calculation asks how well a circular orbit can reproduce a **synthetic constant**. At this period that fraction is 93.3%.
* For a dark secondary the reported scale and inclination imply 45.2 m/s. With either node allowed, the signed template fits give −0.54 ± 0.28 m/s for 1,091 HARPS and Lick nights and +0.201 ± 0.185 m/s for 113 later ESPRESSO nights. Grouping the latter by five observing seasons gives a 0.359 m/s error estimate.
* The visit-corrected common fit at 385.2 days gives K = 0.13 m/s. A nearby joint peak at 363.58 days is driven by velocities. In a [joint test](Joint_null.md), 1,740 of 9,999 randomized data sets admit a physical orbit on the 205-point grid reaching the refined observed gain. A separate velocity-only search gives a seasonal randomization probability of 0.1404. The peak fails the later-season prediction test. See pages 15–17 and 20.
* The common model allows each mission a separate position, proper motion and parallax. It discards the long-baseline proper-motion constraint. The [earlier imaging calculator](https://phillippro.github.io/Gaia-DR4/tau-ceti/) still concerns a hypothetical long-period companion.

## Using the files

On GitHub, open [Inspector.html](Inspector.html), select **Download raw file**, then open the saved file in a modern browser. It contains its own data and code. Choose **Calibration test** and expand **Compare** for the per-star predictions. The period slider changes the geometric projection only. The 18 detailed fits retain their published ephemerides. Select **HD 33564** for a known companion. Hide the published prediction to see the smaller velocity variations. Expand **Can other stars predict the offset?** to switch between 11, 21 and 41 field stars and both CCD reductions. Select **Inspect β Herculis** for the positive control. The viewer exports catalog subsets, scan projections, measured fits and field-test results as CSV. Read all Gaia source and transit identifiers as text.

To check the [GitHub download](Reproduce.md#checking-a-github-download) with Python and NumPy, run `python3 orbit_check.py --label "Tau Ceti"` in this directory. Run `python3 example.py` to repeat the 30 group deletions starting with 522 CCD measurements. [Reproduce.md](Reproduce.md) describes the independent checks, source files, full replay, optional ExoFit stage and the exact input inventory. The local analysis archive includes public observation snapshots and selected project dependencies for research use. It omits the private ExoFit source and the original journal articles.

## 中文摘要

**τ Ceti 的 385.2 天名义轨道与独立视向速度数据不相符。** 更有普遍意义的结果是，Gaia DR4 补充处理中的 28 个亮星近周年轨道，在扣除位置、自行和视差后，都与负的沿扫描方向偏移同号。其中 14 颗不属于先前检查过的样本。这里的 28 个解选自 `OrbitalAlternative`，星等 G < 3.81，周期 310 至 410 天，不含上界。这个比例不能直接解释为行星误报率。

[Holl 等（2023）](https://doi.org/10.1051/0004-6361/202245353) 已在模拟中发现恒定偏移可产生一年周期。本研究解释了为何模拟轨道偏心率接近地球轨道偏心率的两倍，并用实际扫描时刻验证这一预测。在另选的 471 颗可用场星中，2.81 ≤ G ≤ 3.81 的沿扫描偏移中位数为 −136 微角秒。在符合星等和曝光门条件的 17 颗近周年目标中，加入星表给出的固定轨道原本都能降低留出数据的预测误差，采用其他恒星训练的逐次观测校正后，17 颗都不再改善。定标范围、颜色和视场都会影响结论。

对 τ Ceti，视差只吸收了公布轨道功率的 42.6%。暗伴星假设下，预期的视向速度半振幅为 45.2 米每秒，独立观测远小于它。将 Gaia、Hipparcos 和视向速度残差分组随机变号后，9,999 次试验中有 1,740 次能找到与 363.58 天联合峰同样强或更强的物理轨道。[补充材料](Evidence.pdf) 第 15–17 页列出周期搜索、ExoFit 检验和 ESPRESSO 后续观测，第 20 页给出 τ Ceti 的视向速度、Gaia 和 Hipparcos 联合拟合图。HD 33564 的已知伴星说明，单凭这种方向关系不能排除真实轨道。第 38–39 页另用星等最接近的 21 颗场星检验其余亮星。对已知分光双星武仙座 β，校正改善了位置预测，但由天体测量推算的视向速度半振幅反而偏离实测值。

[论文草稿](Letter.pdf) · [离线交互图](Inspector.html) · [逐星数据](out/annual_orbits.tsv) · [直接成像可行性计算器](https://phillippro.github.io/Gaia-DR4/tau-ceti/)

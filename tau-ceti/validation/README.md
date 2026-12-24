# Can Gaia distinguish a 385.2-day orbit from calibration errors in τ Ceti?

23 December 2026 · HD 10700 · HIP 8102 · Gaia DR4 `2452378776434477184`  
[Project](../README.md) · [Inputs](inputs.json) · [Run metadata](results/summary.json) · [Reproduction](#reproduce-the-analysis)

**Follow-up completed.** [Independent calibration with 83 bright stars](BRIGHT.md) improves predictions for 21 of 25 test stars. The improvement for τ Ceti remains uncertain. [New diagnostic figure](results/bright/calibration.png)

**No reliable orbit emerges from this test.** At 385.2 days the same Gaia observations give a photocentre semimajor axis of 479 μas using the median CCD residual and 278 μas using inverse-variance averaging. A single along-scan (AL) offset learned from five other bright stars brings the held-out RMS error to 359 μas. Adding a circular orbit at 385.2 days gives 363 μas. Neither the calibration gain for τ Ceti nor a companion interpretation is established.

The [Gaia nearest-stars analysis, §5 and Table A.8](https://arxiv.org/html/2612.03619v1) flags τ Ceti and four other bright stars with near-annual periods as potentially affected by saturation. We test that explanation with independent reductions of the same mission data. We do not infer companion masses, inclinations or exclusion limits.

![Group deletion, held-out errors, period searches and simulated recovery for Tau Ceti](results/diagnostics.png)

## 中文摘要

原始 79 次穿越中，59 次有至少 5 个有效 AF 测量。522 个有效 CCD 均为 Gate 4，饱和剔除计数均已达到编码上限（至少 7 个采样）。因此无法直接用这一计数估算饱和程度。19 颗邻星的共同残差也没有稳定改善预测。

五颗亮度和颜色相近的对照星给出 −175 μas 的沿扫描偏移。用它校正后，τ Ceti 的留组预测 RMS 从 388 降至 359 μas，差值的 95% 分组自助区间为 −99 至 +31 μas。再加入 385.2 天轨道，预测误差略有增加。600 μas 的模拟信号在中位数方案下有 407/512 次超过全频段阈值，其中只有 170 次找回正确周期，81 次落到一年附近。

加权方案的 128 天峰对逐组删除较稳定，但拟合沿扫描偏移后，全频段假警概率从 0.76% 升至 5.81%。现阶段保留五参数模型作为基准。应先用未参与本次筛选的极亮星验证定标，再决定是否开展联合轨道拟合。

## What changes when the pilot is rerun?

The upstream [sensitivity script](https://github.com/phillippro/Gaia-DR4/blob/a37a6d788f85a0b8638f4649ac4db1cf5e1e0fb2/tau-ceti/sensitivity.py) independently reproduces all 16 pilot full-sample fits and 60 no-offset group deletions at 385.2 days to within 0.0001 μas. Its companion downloader selects the cosine-scaled reference set labeled `tangent` below. The validation downloader preserves both sets.

The [original script](../Tau_Ceti_DR4_pilot/check.py) runs unchanged on the six reference stars selected by unscaled Euclidean differences in RA and declination. Of 79 raw visits, 59 retain at least five finite AGIS-used AF samples. All 522 accepted CCD uncertainties are finite and positive. There are 59 G magnitudes, 521 finite paired CCD magnitudes and 522 corresponding image windows. The pilot CCD fit gives parallax 273.9445 mas and proper motion (−1721.772, +854.870) mas/yr. These are numerical checkpoints.

The two branches of the original script treat perspective acceleration differently. Its median uses the corrected measurements inside `pack`. Its weighted residual uses the uncorrected global `w` with the same initial solution. The [fixed-period fits](results/fixed.tsv) isolate that difference before changing the time model.

| 385.2-day circular fit, no AL offset | Median (μas) | Inverse variance (μas) |
|---|---:|---:|
| Pilot as distributed | 492.9 | 280.5 |
| Pilot with the same quadratic correction in both branches | 492.9 | 289.5 |
| Barycentric times and perspective scale | 478.9 | 277.9 |

With the revised model, omitting one of 30 time groups and redoing both fits gives **326–610 μas** for the median and **203–470 μas** for inverse variance. Omitting group 3 lowers the median fit to 326 μas but raises the weighted one to 465 μas. Omitting group 25 gives the minimum weighted amplitude. Omitting group 26 gives the maximum median amplitude. Dropping AF1 alone gives 573 and 284 μas respectively. The visit set and scan geometry stay fixed in the AF tests. These ranges describe sensitivity to sampling.

- [CCD weights, image statistics and residuals](results/ccd.tsv) and [visit covariates](results/visits.tsv) use one-based group, FoV and AF numbers. Times are years from J2017.5. Keep identifiers as decimal strings.
- [Group deletion](results/omit_group.tsv), [AF deletion](results/omit_af.tsv) and [the original collapsed-visit deletion check](results/pilot_group.tsv) distinguish refitting from removing a visit after preprocessing. The latter reproduces the pilot ranges 331–622 and 203–478 μas.

## Which corrections predict held-out visits?

We group consecutive visits separated by at most seven days and hold out an entire group at a time. The initial CCD fit, covariate means and final five-parameter regressions use training visits only. The reference-star astrometric fits exclude measurements within seven days of any held-out target visit. The predictions can use simultaneous photometry, images or reference-star residuals when those measurements exist. Each target visit contributes equally to the final RMS.

| Median reduction | RMS (μas) | Change from five parameters (μas) | Paired 95% interval (μas) |
|---|---:|---:|---:|
| Five parameters | 387.7 | 0 | — |
| G magnitude | 394.8 | +7.1 | −19.0 to +28.8 |
| 19 reference stars, 20 s | 392.9 | +5.2 | +0.2 to +12.0 |
| Bright-core asymmetry | 372.8 | −14.9 | −41.6 to +12.6 |
| Fitted AL offset | 371.9 | −15.8 | −89.2 to +46.6 |
| 385.2-day orbit | 371.4 | −16.2 | −79.6 to +34.8 |
| Offset learned from five comparison stars | 359.0 | −28.7 | −99.1 to +30.7 |

Intervals resample 30 groups of paired out-of-fold errors 10,000 times, preserving visit counts within a group. They condition on the fitted folds and the control sample and omit refitting uncertainty. They are descriptive across this set of exploratory comparisons. Compare RMS **within** each CCD reduction because the target measurements differ. See [all model comparisons](results/cv.tsv) and [held-out errors in μas](results/errors.tsv).

### Reference stars, images and external calibration

**Neighbors.** In the pilot's 0.30° cone, take the brightest 15 stars with G between 7 and 14 and RUWE below 1.2, then select six by angular-coordinate differences. At 20 s, 58 visits have three or more same-FoV matches. Scaling RA by cos δ changes one star and reduces that count to 53. Adding the 15 brightest eligible stars in a 1° cone gives 19 unique stars. The wider set matches 55, 59 and 59 visits at 5, 10 and 20 s. Requiring the same CCD row gives 27, 36 and 56. Regressions use the median of the matched residuals, centered on the available training values. Missing matches receive zero after centering. [Star lists](results/references.tsv) and [coverage](results/coverage.tsv).

**Images.** All accepted CCDs use Gate 4. In the second block of ten image flags, bits 3–5 give code 7 throughout, meaning **at least seven discarded samples**. There is no variation to regress on. Following the [Gaia epoch image layout](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html), we unpack each bright AF1 window as 18 × 6 and the other available AF windows as 18 × 12. We count samples at or above 98% of each window maximum, and compute the difference of counts in the second and first nine AL lines divided by the total. We average these per-CCD quantities within a visit. They are proxies for bright-core shape. They do not identify the discarded samples. The asymmetry gain vanishes with inverse variance (+0.5 μas).

**Bright stars.** We selected five additional stars near the target in G and BP−RP from a local Hipparcos–DR3 cross-match, then verified their DR4 positions, magnitudes, colors and gates. Their identifiers are frozen in the [TAP requests](inputs.json). They lie outside the paper's five flagged examples. Their parallaxes are 18–30 mas, so they are imperfect astrophysical controls. No assumption of singleness is needed to compute the offsets. Each control uses barycentric times and a zero radial velocity for the perspective scale because the DR4 velocities are missing.

All ten stars have negative fitted AL constants. For each held-out star we estimated a constant by averaging the other nine stars' fitted offsets with equal weight. This lowered RMS for nine of ten. Restricting the calibration to the five additional comparison stars, excluding the predicted star if applicable, lowered RMS for all ten. The latter check is exploratory. The nine other stars predict −229 μas for τ Ceti, the five comparisons predict −175 μas, and τ Ceti itself gives −166 μas. A constant −175 μas projected through τ Ceti's sampling alone produces a 271 μas apparent orbit at 385.2 days. The orbit coefficients have directions, so scalar amplitudes cannot be subtracted. [Star-level holdouts](results/controls.tsv) and [offset projections and predictions](results/transfer.tsv).

## Blind search and the 128-day peak

The grid spans 100–1,000 days in 721 uniformly spaced frequencies with 121 additional periods at 0.05-day spacing within three days of 365.25. We fit the nuisance terms and four circular-orbit coefficients together. Power is the fractional drop in residual sum of squares. Each reduction has its own 1% threshold from the maxima of 10,000 null searches.

| Visit estimator | AL offset fitted | Peak (days) | Peak power | 1% threshold | Scan-wide p |
|---|---|---:|---:|---:|---:|
| Median | No | 365.20 | 0.275 | 0.314 | 5.69% |
| Median | Yes | 490.80 | 0.181 | 0.227 | 15.73% |
| Inverse variance | No | 128.00 | 0.215 | 0.210 | 0.76% |
| Inverse variance | Yes | 128.00 | 0.154 | 0.180 | 5.81% |

The exact 385.2-day power falls below all four thresholds. The no-offset median fit gives 0.248, exceeded by 16.4% of simulated search maxima. The multiple correlation of the parallax column with the orbital basis after projecting out position and proper motion is 0.955 at 385.2 days and 0.99998 at 365.25 days. At one year the free median fit moves parallax to 303.8 mas and produces a 30.2 mas orbit. This is an ill-conditioned solution.

The 128-day peak deserves an instrumental check. All 30 weighted, no-offset training searches peak between 126.18 and 128.62 days, and all nine single-AF deletions peak within 0.7 days of 128. Repeating period selection inside each training fold lowers weighted RMS by 47.0 μas without an offset. It increases RMS by 2.6 μas when fitting an offset. The four-search Bonferroni p for the strongest peak is 3.04%. This accounts for four specified reductions only. The fixed 128-day comparison is post-selection. [Search statistics](results/search.tsv), [periodograms](results/spectrum.tsv) and [training-fold peaks](results/nested.tsv).

## What the simulations measure

Each period (160, 365.25, 385.2, 642 days) and amplitude (10, 30, 100, 300, 600 μas) has 512 random phases, nodes and uniform cosines of inclination. A seed of 1070026 pairs the draws across reductions. The 10,240 orbit draws are evaluated four ways.

1. **Incremental response.** Add the projected orbit to the observed CCD coordinates before the first fit. Difference the recovered coefficient vectors with and without injection at the true period. At 385.2 days every cell has a 95th-percentile coefficient error below 0.002% of the injected amplitude. The known basis and nearly identical CCD geometry within a transit make this an implementation check. Fixed, externally learned AL offsets cancel in the difference. This experiment leaves the image measurements unchanged.
2. **Blind recovery.** Fit the no-orbit model in each reduction. Multiply the CCD residuals by an independent random sign per time group, add them back to that model, inject a new orbit and rerun the reduction and full search. Count a recovery only when power exceeds the per-search threshold and the highest peak is within 2% of the true period. Count significant unmatched peaks within 2% of one year separately. Zero-injection validation gave 35–53 exceedances out of 5,000 per reduction.

For the **median, no-offset** search at 385.2 days, 300 μas yields 108 threshold crossings, 16 correct periods and 29 annual aliases in 512 trials. At 600 μas these counts are 407, 170 and 81. At 160 days and 600 μas, 465 of 512 periods are recovered. A strong signal can be detectable yet have an ambiguous period. The null assumes group sign symmetry and independence between groups. It preserves some observed systematic structure and cannot calibrate an unknown coherent bias. [Cell counts and gains](results/recovery.tsv) · [Individual draws](results/trials.tsv.gz).

## Reproduce the analysis

Run from this directory with Python 3.9 or newer. The reference environment used Python 3.9.0, NumPy 1.24.4, pandas 2.3.3 and Matplotlib 3.5.1. The [manifest](inputs.json) records the public ESA/Gaia/DPAC queries and digests for all 37 files. The downloader accepts reordering of otherwise identical CSV records. It fails on changed values.

~~~bash
python -m pip install -r ../requirements.txt
python fetch.py
python fetch.py --offline
(cd work && python -W ignore ../../Tau_Ceti_DR4_pilot/check.py > pilot.txt)
python run.py --out work/replay
python figure.py --out work/replay
python -m unittest -v test_validation.py
~~~

Only the first fetch needs network access. The pilot creates its own transits.csv and can emit empty-match warnings. The validation uses the original epoch tables directly. The tests check the bundled summary tables, synthetic recovery, and the actual CCD inputs when cached in work/. Use the default output directory of run.py and figure.py to regenerate the bundled tables and plot.

The [epoch astrometry data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) defines scan angles, focal-plane metadata and TCB times. Following [Gaia DR4 §4.5.1](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html), we add the supplied barycentric correction once for proper motion and orbital phase. We retain Gaia-time matching and the archive parallax factors. The tangent-plane columns are sin ψ, cos ψ, t sin ψ, t cos ψ and the AL parallax factor. The orbit multiplies the first two columns by cosine and sine of orbital phase. The largest singular value of the resulting 2 × 2 coefficient matrix gives the semimajor axis.

For the perspective scale, divide the projected columns by `1 + parallax_rad × (rv_kms × t_years / 4.74047046 − bary_seconds / 499.004784)`. The local HD 10700 PEXO input supplies 273.8097 mas and −16.597 km/s for this small denominator term only. We still fit parallax. This is a fixed-scale approximation. The calculation uses ordinary least squares at the CCD detrending and visit-fitting stages and does not model the full CCD covariance.

### Optional independent RV screen

[rv_check.py](rv_check.py) reads separate preprocessed HD 10700 PEXO files for APF, HARPS before and after the upgrade, Keck and PFS. Run `python rv_check.py /path/to/pexo/results` if those files are available. The local output in work/rv/ includes hashes and a leave-one-instrument-series-out check. The input columns are assumed to be time in days and relative velocities and errors in m/s. Each series has its own intercept and linear trend. All series share a sinusoid with free phase at each tested period. The script adds 0, 1 or 2 m/s in quadrature to the quoted errors.

For comparison, the two singular values of a circular astrometric fit imply a projected velocity amplitude if the photocentre follows the primary around a dark companion. This checks point estimates only. The script does not estimate RV activity, model correlated noise or fit a joint posterior. The velocities are separate from the public Gaia experiment.

## Decision

Retain the five-parameter baseline and report both CCD reductions. The [follow-up experiment](BRIGHT.md) froze brightness, color and Gate 4 selection and predicted offsets from a larger independent sample. The present evidence does not support a Hipparcos–Gaia–RV mass inference for either feature.

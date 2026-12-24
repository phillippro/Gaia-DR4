# τ Ceti · Does bright-star calibration improve orbit predictions?

23 December 2026 · HD 10700 · HIP 8102 · Gaia DR4 2452378776434477184  
[Earlier validation](README.md) · [Analysis plan](PROTOCOL.md) · [Figure](results/bright/calibration.png) · [Reproduction](#reproduce-the-results)

**The calibration helps other bright stars. Its benefit for τ Ceti remains uncertain.** A correction trained on 58 new stars lowered prediction error for 21 of 25 independent test stars. Their median change in RMS was −13.6 μas (95% interval −25.8 to −4.4). For τ Ceti the corresponding change was −22.5 μas (−102.4 to +44.7). The two CCD reductions favor different periods, and neither clears the 1% threshold for the full search.

**Decision.** Keep the five-parameter astrometric fit as the reference for τ Ceti, and report the external calibration as a sensitivity check. Neither 385.2 nor 128 days satisfies the conditions for a joint Hipparcos–Gaia–RV orbit. These data do not establish a companion or a mass limit.

![Training and test measurements, paired changes in prediction errors, and calibrated period searches](results/bright/calibration.png)

## 中文摘要

新选的 93 颗候选星与原来的 10 颗星互不重叠。83 颗通过筛选，58 颗用于定标，25 颗只用于检验。用亮度和颜色预测沿扫描方向的偏移后，21 颗检验星的留组预测误差下降，RMS 变化的中位数为 −13.6 μas，95% 区间为 −25.8 至 −4.4 μas。

对 τ Ceti，中位数方案的 RMS 从 387.7 降至 365.2 μas，但变化量的 95% 区间跨过零。再加 385.2 天轨道只降低 1.8 μas，逆方差方案反而增加 62.9 μas。128 天轨道在两种方案下也给出相反结果。盲搜最高峰分别位于 490.8 和 128.2 天，全频段假警概率均约为 9%。因此保留五参数基准，暂不进行 Hipparcos、Gaia 和视向速度联合轨道拟合。

## Independent bright stars

Of 93 candidates, five lacked the same DR4 source ID, one lacked a proper motion needed for the position check, two failed the DR4 G cut and two failed the color cut. We kept the original assignments and made no replacements. All 83 remaining stars passed the epoch cuts. The largest propagated position difference was about 3.4 mas, well within the one-arcsecond requirement. Of 6,850 visits, 6,122 survived, with 53,716 accepted CCD measurements. All used Gate 4 and 53,712 carried the saturation flag. The flag alone offers little leverage for separating stars in this sample. [Full roster and exclusions](results/bright/roster.tsv)

The primary fitted offset in μas is **−195.94 + 422.08 (G − 3.31) + 45.92 (BP−RP − 1.045)**. We subtract this signed prediction from each visit. The brightness coefficient has a 95% bootstrap interval of +338 to +466 μas per magnitude. The color coefficient is less certain (−30 to +151). The association with brightness does not identify the physical cause. [Coefficients for both reductions](results/bright/model.tsv)

| CCD combination | Correction | Improved | Median paired RMS change (μas) | 95% interval (μas) | Median absolute offset error (μas) |
|---|---|---:|---:|---:|---:|
| Median | **Brightness and color** | **21/25** | **−13.6** | **−25.8 to −4.4** | **34.3** |
| Median | Training median | 20/25 | −14.3 | −31.7 to −3.2 | 56.8 |
| Median | Original five-star mean | 14/25 | −3.9 | −37.2 to +20.1 | 96.7 |
| Inverse variance | Brightness and color | 20/25 | −13.4 | −21.9 to −3.8 | 37.1 |
| Inverse variance | Training median | 19/25 | −13.0 | −32.4 to −1.3 | 64.8 |

Negative numbers mean lower error than the uncorrected five-parameter fit. The primary result has an exact sign-test p of 0.00091. The training median also improves predictions. We find no clear advantage in median RMS for the more complex model over that constant, although it predicts the offsets more accurately. We retained the planned model for τ Ceti. [Scores](results/bright/scores.tsv) · [Individual test stars](results/bright/test_stars.tsv)

**Additional sensitivity checks.** Dropping one training star at a time kept the primary median change between −14.1 and −12.8 μas. The predicted τ Ceti offset ranged from −201.7 to −191.5 μas. Sixty comparison stars lack DR4 radial velocities. Replacing the default zero for all of them with either −100 or +100 km/s shifted the predicted offset by less than 0.06 μas in each reduction. These deliberately extreme scenarios test the perspective correction only. [Sensitivity table](results/bright/stress.tsv)

## τ Ceti observations

The median and inverse-variance fits predict offsets of −196.4 and −202.3 μas, respectively. We evaluated 59 visits in 30 groups. Calibration rows compare against the original five parameters. Each orbit row compares against the calibrated five parameters in the same reduction. Absolute errors across reductions refer to different combinations of CCD measurements.

| Reduction | Change tested | RMS before → after (μas) | Paired change (μas) | 95% interval (μas) |
|---|---|---:|---:|---:|
| Median | Calibration | 387.7 → 365.2 | −22.5 | −102.4 to +44.7 |
| Median | Add 385.2 days | 365.2 → 363.4 | −1.8 | −37.1 to +42.8 |
| Median | Add 128 days | 365.2 → 406.3 | +41.1 | −9.1 to +75.2 |
| Inverse variance | Calibration | 436.9 → 400.8 | −36.1 | −78.5 to +29.8 |
| Inverse variance | Add 385.2 days | 400.8 → 463.7 | +62.9 | +13.6 to +92.9 |
| Inverse variance | Add 128 days | 400.8 → 374.9 | −25.9 | −74.0 to +6.6 |

At 385.2 days, the fitted photocentre semimajor axes are 451 and 233 μas. The corresponding parallaxes are 273.580 and 273.786 mas. The multiple correlation between the parallax column and projected orbit remains 0.955 after accounting for position and proper motion. At 128 days the fitted axes are 252 and 370 μas. Each period worsens prediction in one reduction. [Fits and intervals](results/bright/target.tsv)

| Reduction | Highest peak | Peak power | 1% threshold | Global p at peak | Global p at 385.2 d | Global p at 128 d |
|---|---:|---:|---:|---:|---:|---:|
| Median | 490.8 d | 0.187 | 0.222 | 9.24% | 99.86% | 99.72% |
| Inverse variance | 128.2 d | 0.155 | 0.186 | 9.13% | 100% | 9.28% |

The earlier uncorrected inverse-variance peak near 128 days had a scan-wide p of 0.76%. The calibrated search still peaks nearby, with much weaker evidence. The 128-day period was originally chosen from these observations. The independent stars validate a calibration, without supplying new observations of τ Ceti. [Search statistics](results/bright/search.tsv)

## Injected signals and annual confusion

Across 20 period, amplitude and reduction combinations the median projection onto the injected coefficients was within 0.0001% of unity. A fixed external offset cancels in the coefficient difference, so this check mainly tests implementation. Finding the period without prior knowledge is much harder. Each row below has 512 simulated orbits for each reduction. Counts give **threshold crossings / correct periods / annual aliases**. Correct periods and annual aliases are separate subsets of the crossings.

| Period | Injected axis | Median | Inverse variance |
|---|---:|---:|---:|
| 385.2 days | 300 μas | 262 / 52 / 64 | 251 / 43 / 70 |
| 385.2 days | 600 μas | 482 / 260 / 53 | 487 / 186 / 105 |
| 128 days | 300 μas | 295 / 206 / 1 | 272 / 157 / 2 |
| 128 days | 600 μas | 511 / 498 / 2 | 509 / 478 / 4 |

At 385.2 days and 300 μas both reductions produced more annual aliases than correct recoveries. The separate zero-signal simulations crossed the nominal 1% threshold 52 and 59 times out of 5,000. The simulations test the observed scan geometry and a particular noise model. They cannot exclude planets at amplitudes that these tests rarely recover.

## How this test was run

**Selection.** We froze the [candidate list](candidates.tsv) and [analysis plan](PROTOCOL.md) locally before inspecting the new along-scan residuals. We already knew the results for τ Ceti and the earlier ten-star sample. Only the new comparison stars are independent of that exploration. The initial list comes from a Hipparcos–Gaia DR3 crossmatch, with |G − 3.31| ≤ 0.50 and |BP−RP − 1.045| ≤ 0.50 mag. [select_controls.py](select_controls.py) removes all ten earlier stars and assigns candidates by a hash within 0.1 mag bins. The supplied list is sufficient to reproduce the analysis without that local crossmatch.

We checked the DR4 source ID, the position propagated from DR3 to J2017.5, and both DR4 magnitude cuts. A visit needs five finite AF measurements used by AGIS. We required ≥30 visits, ≥15 groups separated by gaps over seven days and ≥95% of the retained CCDs on Gate 4. We kept stars with large RUWE or large residuals. Leave source and transit identifiers as strings when reading the tables. The [archive manifest](bright_inputs.json) records one TAP query, eleven [Gaia DataLink](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_DataLink.html) requests, file timestamps and table hashes. The verifier checks the normalized tables, allowing changes in archive compression and row order.

**Predictions.** We used the [same time and perspective conventions](README.md#reproduce-the-analysis) for both CCD reductions. See the [Gaia epoch astrometry fields](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) and [Gaia time model](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html). The comparison stars use DR4 parallax and radial velocity for the perspective scale. For τ Ceti we retained the existing fixed scale and fitted parallax. Inverse variance determines the CCD combination within a visit. Each retained visit has equal weight in the final regressions.

Each training star supplied a constant along-scan offset fitted jointly with its five astrometric parameters. We fitted those offsets with a Huber regression on G and BP−RP centered at 3.31 and 1.045 mag. We saved the coefficients before measuring the test-star offsets. For each held-out group we refitted both the initial CCD solution and the final astrometry using only the other visits. The externally predicted offset is subtracted from the reduced visit values. The primary statistic is the median of the individual stars’ paired changes in prediction RMS. It can differ from the difference of two sample medians.

For the 95% intervals we resampled training stars and refitted the calibration 10,000 times. Each draw resampled the test stars or the 30 groups of out-of-fold errors for τ Ceti, pairing the same observations across models. These intervals condition on the existing fitted folds. They omit uncertainty from systematic correlations across stars and groups. The sign test is two-sided, with exact ties excluded.

**Period search and simulations.** Each search used the same 842 trial periods from 100 to 1,000 days and the same four projected circular-orbit columns as in the first study. We estimated the 99th percentile of maximum power with 10,000 sign reversals of the CCD residuals by group, then checked it using 5,000 separate draws per reduction. Reported probabilities refer to the maximum over a single search, conditional on the fixed calibration, group independence and sign symmetry. The two reductions share measurements. The statistics do not correct for earlier exploration of the same target.

We injected each signal before the CCD fit using the original geometry and fixed stellar calibration. We paired the same 512 phases, nodes and isotropic inclinations between reductions in each period and amplitude cell. Coefficient transfer compares fitted vectors with and without the injection at the true period. Blind recovery instead uses the maximum power from a new search on sign-resampled noise plus the orbit. A recovery requires exceeding the threshold and landing within 2% of the injected period. A significant unmatched peak within 2% of 365.25 days counts as an annual alias. Raw images and saturation do not change in these simulations.

[Periodograms](results/bright/spectrum.tsv) · [Simulation counts](results/bright/recovery.tsv) · [Individual trials](results/bright/trials.tsv.gz) · [Held-out target errors](results/bright/target_errors.tsv) · [Seeds, checksums and decision tests](results/bright/summary.json)

## Reproduce the results

Run from `tau-ceti/validation` in a Python environment with access to ESA. The 37 earlier Gaia files and the new DR4 requests are checked against the manifests. Use `--offline` on both download commands if those files are already cached. To write a separate copy, pass the same `--out work/replay_bright` to the three analysis and plotting scripts.

~~~bash
python3 -m pip install -r ../requirements.txt
python3 fetch.py
python3 bright_archive.py
python3 bright.py
python3 bright_sensitivity.py
python3 bright_figure.py
python3 -m unittest -v test_validation.py test_bright.py
~~~

The optional [RV comparison](calibrated_rv.py) takes five separately supplied, binned HD 10700 series. Run `python3 calibrated_rv.py /path/to/pexo/results` after the Gaia analysis. It writes to the ignored work/rv/ directory. No velocity file or derived RV table is needed to reproduce the public results.

# τ Ceti · Can parallax hide a 385.2-day orbit?

26 December 2026 · Working paper and reproducible supplement · [中文摘要](#中文摘要)

**[Read the 31-page study](Tau_Ceti_Study.pdf)** · [Compare bright-star corrections](Compare.html) · [Change the orbit](Orbit_explorer.html) · [Read the nine-page supplement](Orbit_check.pdf) · [Derivations and data tables](Methods.md)

The first 22 pages contain the [bright-star study](../independent_validation/README.md), including Gaia, Hipparcos and radial velocity fits. Pages 23–31 add tests of the near-year orbit, target-specific calibration and historical control stars. The original [284-star viewer](../independent_validation/Explore.html) is also included. Extract the entire archive before opening the HTML pages. Computation and display work offline.

## What changes the interpretation?

**A residual near a year is possible even after fitting parallax.** The parallax amplitude is free, but the shape and timing are fixed by the observation geometry. A four-coefficient 385.2-day orbit can match as much as 91.2% of the squared parallax signal after removing position and proper motion. In the other direction, fitting parallax removes 42.6% of the power of the specific published orbit at the actual τ Ceti scans. Its predicted along-scan RMS falls from 291.6 to 221.0 µas. A residual alone does not establish a planet.

**The reported companion is disfavoured.** The [Gaia study, Table A.8](https://arxiv.org/pdf/2612.03619v2#page=35) flags this case as likely spurious. The reported 590 µas circular reflex orbit at 48° implies a 45.2 m/s velocity semi-amplitude for a dark companion. Our conditional pointwise 95% upper bound from the public Lick data is 2.20 m/s at 385.2 days in the standard reduction.

| Group prediction test | Median CCDs | Weighted CCDs |
|---|---:|---:|
| Five astrometric parameters with external correction | 335.1 µas | 385.3 µas |
| Add four freely fitted 385.2-day orbit coefficients | 340.9 µas | 453.6 µas |
| Subtract the full published track and refit the five parameters | 409.1 µas | 477.9 µas |

Lower RMS is better. These are 59 visits in 30 held-out time groups. The two CCD reductions reuse the same scans. The [NADC mirror](https://nadc.china-vo.org/res/r103471/) and ESA supplied identical typed values in 79 transits × 37 fields before quality cuts. We count each observation once.

The narrow search reached its short-period edge, so we also tested **310–410 days**. With the reference correction, no circular 590 µas orbit with velocity semi-amplitude at most 7 m/s improved the grouped Hipparcos prediction and either Gaia prediction together. A 365.85-day example helps weighted Gaia and Hipparcos if a free target offset is allowed. The same orbit worsens both reference Gaia scores. The [worked examples](band_examples.tsv) give the sign and size of these effects.

The tests leave smaller amplitudes, eccentric or luminous companions and other periods open. They give no posterior probability of a planet. The simulations on 373.6–396.8 days do not calibrate the wider search. A separate 15.96-year peak remains tentative. The [offline Roman imaging calculator](../long_baseline/results/imaging/explore.html) and [online calculator](https://phillippro.github.io/Gaia-DR4/tau-ceti/) assume a long-period planet exists.

## Which correction should we use?

Keep the external visit correction trained on all 58 stars within its tested range. It predicts a signed along-scan bias from magnitude, colour, field of view, detector row, time and scan variables. τ Ceti has no influence on these coefficients.

- Compared with the earlier magnitude and colour model, median-CCD predictions improved for 67 of 99 new stars, including 15 of 18 with catalogue orbits. The median gain was 16.8 µas with a 95% interval of 8.6–27.2 µas. The weighted gain of 5.5 µas has an interval spanning zero.
- [Removing all nine training stars with DR4 non-single-star matches](nss_tests.tsv) improved only 32 of 99 median and 16 of 99 weighted predictions relative to retaining all 58. Requiring agreement with earlier companion screens also gave no compelling improvement.
- A fitted target offset can remove real orbital power. A modified estimator protects the four 385.2-day columns. Its [median gains on the 99 stars](preserve_tests.tsv) are −0.16 and +0.39 µas, with both intervals spanning zero. We keep it as a sensitivity check.
- The [known companion tests](known_hosts.tsv) recover β Pic c and υ And d. HIP 112724 alone among [eight historically RV-stable, screened stars](stable_stars.tsv) improves at 385.2 days under both reductions. Stability during an earlier observing campaign cannot prove the absence of companions. The [three DR4 catalogue cases](nss_orbits.tsv) and [their sensitivity to calibration](nss_sensitivity.tsv) show why full amplitudes and contemporary velocities matter.

The [main study](../independent_validation/README.md) gives the magnitude, colour and gate restrictions. In particular, extrapolating to fainter stars can create near-year power. Review the [source records](../independent_validation/Sources.md) before reusing a sample.

## Apply the correction

Run these commands from this directory with the sibling `independent_validation` folder present. The first command applies the recommended correction. The second tests the experimental period-preserving offset with weighted CCDs.

```sh
python3 apply_offset.py tau_visits.tsv --method median --mode external > my_visits.tsv
python3 apply_offset.py tau_visits.tsv --method weighted --mode preserve > my_weighted_visits.tsv
```

Use the [example input](tau_visits.tsv) as a template for one star. Keep `source_id` and unique `transit_id` values as exact decimal strings. Supply uncorrected signed along-scan `median` or `weighted` visits in µas, `G`, `color` (BP−RP), `year_offset` in Julian years from J2017.5, `fov`, `row`, `ac_rate` and `zeta` in the [input convention](../independent_validation/README.md#apply-the-correction-to-a-visit-table). The design columns `east`, `north`, `mu_e`, `mu_n` and `pf` project position, proper motion and parallax onto the scan. `group` labels related visits.

- `corrected_uas` is the raw response minus the external bias. `final_uas` also subtracts any selected target offset. The five-parameter fit then gives `residual5_uas`. Never correct the output a second time.
- `--mode partial` and `--mode preserve` use learned fractions. `--mode free` estimates a full target offset. The estimator in `preserve` includes four sinusoidal columns when estimating the offset only. The final refit still uses five parameters.
- By default these are fits to all visits. `--omit-group 1` excludes group 1 from the target fits only. For an independent forecast, first regenerate the input CCD reduction using the training groups alone. The [fold test](check_application.py) shows this step.
- For a calibration star the external coefficients omit that star. The experimental fractions in the command-line tool use all 58 calibrators. Check `star_used_to_learn_fraction` before interpreting a result. The [historical tests](host_validation.py) use a second omission when learning fractions for a training star.

## Check or rebuild an offline copy

The combined research ZIP includes both study folders, the calculator, the inputs needed by the default run and the precomputed results. Keep an untouched copy. For a source-only checkout, run `python3 restore_inputs.py /path/to/combined.zip` **in each of the two study folders** with the matching local manifests before proceeding. The restorers refuse to replace changed files.

Use Python 3.9 with the [tested numerical environment](../independent_validation/requirements.txt). Node.js runs the optional JavaScript tests. The PDF build uses pdfLaTeX with newtx, Source Sans Pro, microtype, booktabs, fancyhdr and hyperref. PyMuPDF is needed to combine and check the PDFs.

```sh
python3 -m pip install -r ../independent_validation/requirements.txt
python3 verify.py --archive
python3 check_training.py
node check_explorer.js && node check_compare.js
```

Use `--archive` before writing new outputs. The [direct training check](check_training.py) refits each held group in the original sample and 32 selected resamples using the same external calibration fitter. It minimizes the loss numerically without the stored prediction matrices. The JavaScript tests exercise a simulated DOM.

Rebuild in a working copy. The scripts read the frozen results of the [main study](../independent_validation/README.md#reproduce-the-analysis) by default. To regenerate those as well, first follow its instructions, including the optional ExoFit step if you have the original archive. No external ExoFit installation is required for the default run.

```sh
python3 reproduce.py --combine --check-js
python3 verify.py
```

- The [driver](reproduce.py) goes through `geometry`, `training`, `evaluation` and `products` in order. Use `--stage products` to rebuild only the figures and viewers from existing tables. Use `--paper` for the supplement alone or `--combine` for both PDFs.
- A full run repeats the nested resampling of the 58 calibration stars with 10,000 draws. For a faster run, `python3 reproduce.py --reuse-training --combine --check-js` first checks the six saved training tables against `Orbit.sha256` at the training stage and reuses them. It still repeats the geometry, point fits, evaluation and product generation.
- Plain `python3 verify.py` runs numerical tests after rebuilding. Fresh PDFs can have different creation metadata. The original file checksums are for the distributed copy. Keep the folders together or set `TAU_STUDY` to the full path of the main study.
- The [methods](Methods.md) explain the bounds, signs, assumptions and archive links. The paper is a working draft. The period extensions and diagnostic choices are exploratory.

## 中文摘要

**建议保留用全部 58 颗亮星训练的外部校正。** 与只用星等和颜色的旧模型相比，使用 CCD 中位数时，99 颗新增检验星中有 67 颗的预测误差减小，其中包括有已知轨道的 18 颗星中的 15 颗。剔除 Gaia DR4 中有非单星记录的 9 颗定标星，或额外拟合每颗星的零点，都未带来稳定改进。历史视向速度稳定也不能证明恒星没有伴星。

**385.2 天的信号仍未得到确认。** 视差的相位和投影方向由观测几何决定。对于所报告的轨道，拟合视差只能吸收约 42.6% 的投影功率，因此残差中仍可能看到接近一年的周期。加入自由拟合的 385.2 天圆轨道后，留出观测的预测误差反而从 335.1 增至 340.9 微角秒，加权 CCD 的结果从 385.3 增至 453.6 微角秒。

在 310–410 天范围内，采用外部校正并允许视向速度半振幅最高达 7 米每秒时，没有找到一条半长轴为 590 微角秒的暗伴星圆轨道，能够同时改善 Hipparcos 和任一种 Gaia 归算的分组预测。若另行拟合目标星的沿扫描方向零点，365.85 天的一个例子可以同时改善加权 Gaia 和 Hipparcos 的预测。这个差别说明结论对零点处理敏感。更小的轨道、偏心轨道及更长周期仍有研究空间。

[论文与补充分析](Tau_Ceti_Study.pdf) 的第 23–31 页为此次新增内容。解压整个研究包后，可离线使用[定标比较工具](Compare.html)、[轨道交互图](Orbit_explorer.html)和[直接成像计算器](../long_baseline/results/imaging/explore.html)。计算器假定长周期伴星存在，目前尚无可靠的成像星历。

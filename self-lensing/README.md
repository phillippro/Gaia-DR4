# 双星自透镜 · Gaia DR4 and TESS

[项目总表](../README.md) · [中文研究报告](study.pdf) · [复算指南](survey/) · [逐源表](survey/results/catalogue.csv) · [逐解筛选表](survey/results/vetting.csv)

## Gaia DR4 中子星候选双星的自透镜检验

[中文报告](ns/Gaia_DR4_NS_Self_Lensing_CN.pdf) · [分析与复算](ns/) · [845 个系统](ns/results/systems.csv) · [逐历元轨道](ns/results/epoch_fit.csv) · [TIC 119830871 天语窗口](ns/tic/results/nights.csv)

2026 年 12 月 30 日。在暗伴星质量为 1.2–2.5 个太阳质量的候选样本中，尚无确证的中子星自透镜事件。150 个系统有足够的 Gaia 径向速度用于本次联合重拟合。TIC 52869343 的地面增亮超过模型预期，需独立验证。TIC 119830871 可优先安排 2027 年 8 月 17 日晚测光。

## TIC 63082902 的 HST 与天语观测

[模拟与档案查询](pair/mass_radius/observing/) · [两年观测日历](pair/mass_radius/observing/results/TIC63082902_Windows_2027_2028.csv) · [联合判别功效](pair/mass_radius/observing/results/combined.csv)

没有找到覆盖次食的 HST、Swift/UVOT 或 GALEX 曝光。建议 HST 先用 F150LP 三轨，再用 F225W 三轨。若额外紫外光被遮比例未知但跨访问稳定，与冷湖后四晚合用时，指定半径模型的 3σ 功效约 95.4%，保留后验宽度约 93.8%。以上为预测，实际调度需 APT 复核。新报告前八页给出假设、功效及时间窗口。

## TIC 63082902 的质量和半径

[联合分析与代码](pair/mass_radius/) · [分位数](pair/mass_radius/results/intervals.csv) · [遮挡与引力强度检验](pair/mass_radius/results/lens_only.csv) · [同窗比较](pair/mass_radius/activity/paired.csv)

报告第二部分给出 TIC 63082902 的物理解释。主解质量为 1.097 个太阳质量，半径为 0.910 个地球半径，依赖主星质量和远紫外辐射的归属。仅用脉冲约束遮挡半径时，得到的是条件性上限。下文保留原双目标分析及其输入。

## TIC 63082902 与 TIC 52869343 的联合分析

[双目标复算](pair/) · [天语窗口](pair/results/conjunctions.csv) · [像素核验](pair/pix3/README_zh.md) · [紫外和光谱](pair/uv3/)

联合 178 次 Gaia 天测过境、103 次径向速度和全部 14 个可用 TESS 扇区的像素测光，在真实像素上进行 8,000 次后验注入。TIC 63082902 有大质量白矮星的多重证据，但实测增亮强于预报。TIC 52869343 仍需排除邻星，现有测光无法区分中子星和大质量白矮星。双目标初次复核见报告第三部分。

The two-target follow-up uses new aperture extractions, joint orbital posteriors and image-level injection tests. The 57-event schedule is in Beijing time. TIC 52869343 culminates at just 18.4 degrees from Lenghu.

## 2026-12-23 系统搜索

Gaia DR4 NSS、单线光谱补充样本与 OpenOrbit 共提供 9,763 组轨道解，按源号合并为 **5,807 个系统**。在轨道误差允许净增亮的 1,161 个系统中，全部有逐 CCD 的 Gaia AF 测光，976 个有可用的 TESS 光变。1,007 个系统有模板命中观测，其中 632 个能够检验跨合相重复性。

**未发现新的可靠自透镜候选体。** 9 个系统通过重复信号统计筛选，其中 8 个显示更强的变暗和过大的振幅，余下一个是已知的 SLB6。按已发表星历复核还恢复了样本外的 SLB5。TIC 63082902 和 TIC 52869343 两个已有公开报告的候选体仍值得后随。Gaia 在后者一次合相附近与 TESS 同时曝光，单次增亮证据很弱。详见 [逐次事件](survey/results/reported_events.csv)、[同时曝光](survey/results/overlap.csv) 和 [孤立增亮核查](survey/results/single_visit.csv)。

We searched Gaia AF CCD photometry and TESS light curves using draws from correlated orbital solutions. Among 5,807 selected systems, 1,007 have sampled positive-pulse templates. The only survivor of the repeatability, amplitude and inverted-signal checks is the known SLB6. Two previously reported systems show positive TESS pulses on fixed ephemerides. Neither has an independent Gaia detection. The conditional injection results measure sensitivity on available cadences. The parent selection is incomplete and mass classes are provisional.

For a quick check, run `python -m pip install -r survey/requirements.txt` and `python survey/verify.py --tables-only` from this directory. See [survey](survey/) for offline replay and archive queries. The original timing pilot remains reproducible below.

## 三星覆盖率先导分析

[先导说明](README_zh.md) · [覆盖率结果](results/coverage.csv) · [前景与背景星的微引力透镜项目](../microlensing/)

This pilot checks whether Gaia observed a binary during a predicted self-lensing pulse. It uses the actual DR4 G-band visit times, two published white dwarf binaries and 30,000 orbital draws for TIC 119830871. The three systems illustrate selection effects. The results give sampling probabilities and ideal signal-to-noise estimates only. No new detection is claimed.

### Run the pilot offline

All example inputs are included. From the repository root, use Python 3.12 in a virtual environment.

```bash
cd self-lensing
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python test_pilot.py
python check_windows.py
```

The test runs in a temporary directory and compares all five generated tables with the committed reference tables. The last command regenerates the CSV files in `results/`. Keep Gaia source and transit IDs as integers or strings.

### What the pilot found

| Target | Gaia G records | Closest visit relative to predicted pulse centre | Full pulse duration | Interpretation |
| --- | ---: | ---: | ---: | --- |
| [TIC 119830871](results/TIC119830871_visits.csv) | 141 | −0.98 h | 2.09 h | 38.42% joint probability of a crossing and a sampled pulse under the Gaia orbit posterior |
| [SLB5 · TIC 272090787](results/SLB5_visits.csv) | 84 | −38.23 h | 4.78 h | No visit inside the nominal pulse |
| [SLB6 · TIC 382044802](results/SLB6_visits.csv) | 82 | −12.42 h | 5.80 h | No visit inside the nominal pulse |

The first row uses the Gaia astrometry and radial velocity posterior, with duration conditional on a disk crossing. The corresponding probability conditional on crossing is 52.02%. Reweighting by the five-pixel TESS photometry gives a joint probability of 6.18%. This alternative is sensitive to photometry extraction. The two controls use one published ephemeris each. Their nominal windows provide a timing check.

The [nine AF samples](results/TIC119830871_nearest_AF.csv) from the closest TIC 119830871 visit span about 39 seconds. Count them as one visit. A real event search also needs photometric quality filtering, activity and blending models, exposure-level signal injections and control ephemerides.

## Continue the analysis

- [check_windows.py](check_windows.py) converts the Gaia times to BJD TDB minus 2,457,000 and projects each orbit onto the measured epochs. The RVS data check the sign of the conjunction for SLB5 and SLB6.
- [data/targets.csv](data/targets.csv) identifies the input files, nominal orbit parameters and Gaia DR4 G-band error adjustments. The posterior file takes precedence over the placeholder orbital columns for TIC 119830871.
- [Input schema, limitations and credits](README_zh.md) cover the DataLink products, the ESA/Gaia/DPAC error tables, the orbital draws and the adopted literature ephemerides.

Observations from ESA/Gaia/DPAC are subject to the [Gaia data licence](https://www.cosmos.esa.int/web/gaia-users/license). The SLB5 and SLB6 reference solutions come from [Kawahara et al. 2026](https://arxiv.org/abs/2612.16695) and their [analysis repository](https://github.com/HajimeKawahara/GaiaTessSLB).

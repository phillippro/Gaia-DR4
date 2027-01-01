# Gaia 视向速度与天测加速度能约束轨道吗？

[九页英文报告](Gaia_RV_acceleration.pdf) · [方法与数据说明](METHODS.md) · [汇总表](results/) · [复核脚本](verify.py)

在原样本之外的 7,200 颗交叉匹配星中，七参数组有 2,383 颗满足视向速度检验条件。加入两项天测加速度后，通过数从 729 增至 744，变化为 +0.63 个百分点，配对 95% 区间为 −0.25 至 +1.55。现有数据无法确定这项改善。

九参数组在同一批 2,384 颗星上保留扫描模型，先去掉、再恢复两项加速度时间导数。通过数从 777 增至 972，变化为 +8.18 个百分点，配对 95% 区间为 +6.04 至 +10.32。两个组的入选条件不同。七参数组中，59 颗星对全部保留轨道都通过了视向速度和天测检验，其中 56 颗仍有两条通过检验的轨道，其轨道极点相差超过 35°。独立参考轨道保持盲态。

在 2,386 颗可拟合的九参数扩展样本星中，恢复导数后，允许重新拟合时存在超过 15° 极点备选解的星数从 2,385 降为 888。仍有 2,075 颗存在周期比至少为 1.10 的备选解。仅 245 颗未找到这两类备选解。把光心运动幅度的假设放宽到标称值的 95% 和 80% 后，其中 68 颗出现了新的备选解。

## Can Gaia accelerations pin down an orbit?

The clearest improvement in later radial-velocity prediction comes from the two time derivatives of acceleration in the nine-parameter product. The primary seven-parameter test leaves a gain uncertain. A good forecast can coexist with very different orbital planes.

| Extension RV test | Stars | Passes | Gains / losses | Change in percentage points, paired 95% interval |
|---|---:|---:|---:|---:|
| Seven parameters, add acceleration to RVs | 2,383 | 729 → 744 | 67 / 52 | +0.63 (−0.25 to +1.55) |
| Nine parameters, restore both derivatives | 2,384 | 777 → 972 | 448 / 253 | +8.18 (+6.04 to +10.32) |

![Rival incidence on the same nine-parameter extension stars, with derivatives masked and included](orbit_constraints.svg)

## What changed in the follow-up?

* On the **same 2,240 stars** with coverage in two later RV windows, 459 masked and 602 full fits passed in both windows. The paired change was +6.38 percentage points (95% interval +4.46 to +8.30).
* Across 2,386 trained nine-parameter extension stars, a fixed-velocity search found no full-model pole rival beyond 15° within nine extra cost units. Allowing the entire curve to move found one for **888** stars. A rival differing in period by a factor of at least 1.10 remained for **2,075** stars.
* After extending the RV baseline, 857 of 2,141 flagged stars moved past at least one of those thresholds. Only 10 of 245 unflagged stars did. Of the latter 245, 173 passed both original forecast channels and all 173 stayed within the thresholds. The longer fits share early measurements.
* Repeating the search at the nominal scale found no new rival in those 245 stars. Allowing 95% and 80% of the nominal photocentre motion revealed rivals for **68 of 245** relative to the original cost. Nine had a rival that also passed the forecasts. With the allowance measured from the lowest cost found across scales, 23 original points fell outside it, 39 had a rival inside it and 183 had neither outcome. The light ratios are unknown.

The [seven-parameter search](results/seven.csv) is a separate experiment. A total of 443 of 2,383 returned points passed the joint test. Requiring success for every retained alternative left 59 stars. For 56 of these, two solutions with poles over 35° apart still passed. These counts illustrate why a forecast alone cannot establish the three-dimensional orbit.

The comparison uses a catalogue-selected sample of single-lined binaries. A prior period label selects systems of at least one year. The independent orbit reference remained sealed and the fits used no spectroscopic catalogue elements. The seven-parameter RV test was prespecified. Further analyses are exploratory. The study cannot establish true orbital elements or the occurrence rate of companions.

## Check the results offline

From this directory, install the dependencies in [requirements.txt](requirements.txt) if needed. Then run

```sh
python3 verify.py
python3 make_report.py
```

The first command checks the [aggregate tables](results/), recalculates the paired changes, bootstrap intervals and exact tests, and runs synthetic checks of the [orbit code](orbit_checks.py). The second produces `recreated_Gaia_RV_acceleration.pdf` and `recreated_orbit_constraints.svg` from the tables. Run `python3 orbit_checks.py` to test just the geometry, covariance and scoring routines.

[Methods and table guide](METHODS.md) describes each denominator, the time and phase cuts, the fixed-curve inversion, the constrained searches, and the later stability checks. The package supports verification of the published statistics and reconstruction of the report. Repeating the original survey fits requires the epoch observations, crossmatch, commanded scan geometry, covariance products and research pipeline. Source-level inputs, identifiers, private run logs and the independent orbit reference are excluded.

# How unusual are Jupiter and Saturn?

[Methods](METHODS.md) · [Data and sources](DATA.md) · [Target IDs](inputs/sources.csv) · [Results by model](tables/results.csv) · [Host intervals](tables/orbit_posteriors.csv) · [Offline viewer](output/Solar-comparison.html)

**The alignment question remains open.** At the larger of Jupiter's and Saturn's eccentricities, both fitted models allow more than 5% of detected pairs to be at least as closely aligned. Their medians fall below 5%. When we include eccentricity in the comparison and fix the angular momentum weights to those of Jupiter and Saturn, the pair falls near the first percentile of total orbital excitation in both models.

The distinction matters. A pair can have nearly parallel orbits and still have a large angular momentum deficit because one orbit is eccentric. The two statistics answer different questions.

## What the 82 pairs tell us

One designated pair per star contributes to the likelihood. The underlying orbit fits combine 9,592 radial-velocity instrument-nights with 6,425 Gaia DR4 epoch transits. They use calibrated Hipparcos positions for 59 stars. The analysis retains multiple possible orbital orientations and the two eccentricities jointly.

| Quantity for the selected pairs | Two Fisher components | Half-normal |
|---|---:|---:|
| Fraction with tilt ≤ 1.2519° at Solar maximum eccentricity | 1.40% [0.43, 17.03] | 3.92% [2.17, 9.04] |
| Change in fraction below 15° as maximum eccentricity rises from 0.10 to 0.40 | +13.49 pp [−11.06, +49.74] | +31.07 pp [−8.78, +63.07] |
| Held-out log score gain over a constant tilt law, with paired standard error | +0.66 ± 0.56 | +0.42 ± 1.27 |
| Fraction with total deficit ≤ Jupiter–Saturn's at fixed Solar weights | 0.98% [0.30, 3.17] | 0.88% [0.40, 2.25] |

Brackets give equal-tailed 95% posterior intervals. Changes are in percentage points (pp). The first row conditions on a specific eccentricity. The last integrates over both eccentricities and the tilt. See the [trend fits](tables/results.csv), [deficit comparison](tables/total_deficit.csv) and [other model assumptions](tables/profile_summary.csv).

![Alignment predictions across eccentricity and sensitivity to the choice of angular model](assets/fig_eccentricity.png)

Both change intervals include zero. A model trained on a 15-host subset loses predictive accuracy on the remaining 67 hosts under both angular laws. See the [held-out scores](tables/transfer.csv). A reliable trend with eccentricity has yet to be established.

### Limits on interpretation

- **Selection.** These are comparisons among previously detected pairs. Historical discovery and follow-up probabilities are incomplete. The [injection tests](tables/pair_recovery.csv) and [power bounds](tables/angle_power_bounds.csv) describe specified experiments. They cannot establish the intrinsic occurrence of Solar analogues.
- **Sample and convergence.** The primary set includes 12 systems with a listed mass or minimum mass above 13 Jupiter masses. A [70-host comparison](tables/cases.csv) applies this ceiling. The primary results retain warnings for HD 133131 A and HD 34445. See the [orbit checks](tables/orbit_checks.csv) and [denser fits](tables/dense_audit.csv).
- **Scope.** This snapshot keeps the 82-host fit fixed. The [Hipparcos scan checks](tables/hip_java_summary.csv) and [14 Her imaging and RV tests](tables/wide14_summary.csv) are separate sensitivity analyses. They have not been combined into a new population fit. No inference about the entire eight-planet Solar System follows from this two-planet comparison.

## Explore or reproduce the comparison

Download [Solar-comparison.html](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/mutual-inclinations/solar-system-coplanarity/eccentricity/output/Solar-comparison.html) and open the saved HTML file in a browser. The interactive plots and tables work offline. GitHub's file preview does not run the controls.

Run the following from this directory with Python 3.9 or later. These commands use the standard library, report stored intervals, recompute the Solar reference and power bounds, and test the tables.

```sh
python3 code/compare.py --host HD145675
python3 code/compare.py --case checked_catalogue
python3 code/power.py
python3 tests/test_snapshot.py -v
shasum -a 256 -c SHA256SUMS
```

On Linux, `sha256sum -c SHA256SUMS` is equivalent. For numerical checks and population fits, install NumPy, SciPy and pandas in a virtual environment. The likelihood evaluator builds a small shared library with a C99 compiler (`cc` or `CC`) on macOS or Linux.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -m unittest discover -s tests -v
python3 code/deficit.py
python3 code/inference.py checked_forecast --quick
```

The quick run tests the software with a small integration budget. Discard its estimates. The full calculation starts from the archived per-host likelihood grids and writes to `tmp/replay/`. Use a compute node for the production fits.

```sh
python3 code/inference.py checked --verbose
python3 code/check_replay.py checked
python3 code/deficit.py --from-fit
python3 code/inference.py checked_mass checked_catalogue
```

The [data guide](DATA.md) lists all 12 supported cases, optional checks and the boundary between reproducible fits and archived diagnostics. The public files exclude the original observing series, individual orbit chains and manuscript drafts.

## 中文摘要

研究涵盖 82 个已发现多颗伴星的系统，每颗恒星仅选取一对伴星。按木星和土星中较大的偏心率计算，两种模型给出的共面程度至少与木星和土星相当的比例中位数分别为 1.40% 和 3.92%，但 95% 可信区间都跨过 5%。把偏心率和互倾角合并为总角动量亏损，并固定木星和土星的角动量权重后，两者约处于第 1 百分位。由于发现与跟踪观测的选择效应尚未完全确定，目前还不能据此判定整个太阳系是否异常。

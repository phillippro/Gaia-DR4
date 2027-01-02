# Luhman 16 AB · Planet mass limits from 10 to 400 days

**Gaia DR4 and HST F814W + F606W · 2 January 2027** · [All 1,008 periods](results/grid.tsv) · [Period bands](results/bands.tsv) · [Methods](METHODS.md) · [Reproduction and table guide](REPRODUCE.md)

**There is no significant planet detection on either component.** The two-filter data exclude a 0.179275-Jupiter-mass companion at 214.48 days around either A or B under the tested assumptions. Sensitivity falls substantially at shorter periods. At 10 days even the more sensitive component B has a 95% upper limit of about 0.67–0.83 Jupiter masses using the full search.

We test one dark companion at a time. The primary results average over random phase and isotropic orientation on circular orbits. The ranges in the first table span two noise laws, grouped residual signs and draws from the fitted mixture. The [per-law table](results/limits.tsv) reports separate 95% Monte Carlo intervals. For a stricter assessment use the [conservative limits](#conservative-limits-across-models) that passed all eight model choices under both noise laws.

## How massive a planet could have escaped this search?

All masses are in **Jupiter masses**. These are nominal 95% estimates at selected injection periods. Full-search upper limits compare the strongest simulated peak anywhere in the two-host search with the measured maximum, subject to a minimum-power floor. Correct recovery also requires clearing a 1% global false-alarm threshold and locating the right component and frequency.

| Period (days) | A · 95% upper limit | B · 95% upper limit | A · 95% recovery | B · 95% recovery |
|---:|---:|---:|---:|---:|
| 10 | 0.827–0.997 | 0.669–0.833 | 1.973–2.194 | 1.802–1.990 |
| 20 | 0.513–0.576 | 0.448–0.514 | 1.170–1.362 | 1.061–1.206 |
| 40 | 0.319–0.363 | 0.277–0.325 | 0.708–0.784 | 0.637–0.709 |
| 45.91 | 0.432–0.550 | 0.396–0.490 | 1.016–1.072 | 0.891–0.964 |
| 60 | 0.241–0.278 | 0.216–0.252 | 0.541–0.606 | 0.490–0.533 |
| 100 | 0.165–0.199 | 0.142–0.173 | 0.401–0.458 | 0.347–0.413 |
| 150 | 0.128–0.143 | 0.112–0.130 | 0.303–0.333 | 0.276–0.297 |
| **214.48** | **0.107–0.127** | **0.093–0.112** | **0.221–0.261** | **0.198–0.229** |
| 300 | 0.078–0.092 | 0.069–0.080 | 0.185–0.199 | 0.168–0.177 |
| 365.25 | 0.070–0.078 | 0.061–0.072 | 0.186–0.218 | 0.176–0.188 |
| 400 | 0.064–0.075 | 0.055–0.068 | 0.162–0.180 | 0.141–0.160 |

![Full-search upper limits, masses required for correct recovery and the fraction recovered at 0.179275 Jupiter masses](results/mass_limits.png)

At fixed mass the angular displacement grows as $P^{2/3}$, helping the experiment at longer periods. B has the smaller fitted host mass, so the same companion usually produces a larger reflex motion there. The detailed shape also depends on sampling, the fitted binary, viewing angle, correlations and peaks in the observations.

## Conservative limits across models

We ran **45,238,000 additional injections** across all periods and both hosts. The **all-model mass** is the lowest tested mass that passes the full-search exclusion test in six circular scenarios and two with eccentricity 0.5, each under both noise laws. We test a fixed list of masses in descending order and stop when one fails. A mass has to pass in **all 16 combinations** at that level and at every higher level on the list. We account for simulation error across both hosts and the entire tested grid. [Model checks](results/envelope.tsv) · [Statistical derivation](METHODS.md#blind-limits-across-all-eight-model-choices)

| Period (days) | A · conservative mass | B · conservative mass |
|---:|---:|---:|
| 10 | 1.4462 | 1.2085 |
| 20 | 0.8357 | 0.6677 |
| 40 | 0.4725 | 0.4719 |
| 45.91 | 0.7973 | 0.8087 |
| 60 | 0.4026 | 0.3660 |
| 100 | 0.2589 | 0.2254 |
| 150 | 0.1856 | 0.1692 |
| 182.625 | 0.1986 | 0.1789 |
| **214.48** | **0.1651** | **0.1456** |
| 300 | 0.1201 | 0.1040 |
| 365.25 | 0.1126 | 0.0940 |
| 400 | 0.1091 | 0.0882 |

Values are in Jupiter masses. They reflect the model choices, the allowance for simulation error and the spacing of the tested masses. The difference from the nominal limits cannot be attributed solely to the choice of noise model or eccentricity.

The 0.179275-Jupiter-mass benchmark passes the all-model check at every sampled period from **194.42 to 400 days on A** (51 periods) and from **130.12 to 400 days on B** (83 periods). On B it also passes at 128.42 days and is inconclusive at 130.00 days. These are results at specific grid points. The last inconclusive period on A is 190.66 days.

The same mass can be strongly constrained at one period and uncertain nearby. At **182.625 days**, the primary circular analysis alone would exclude the benchmark around A. With all models included, the lowest passing mass rises to **0.1986** on A and the evidence at 0.179275 becomes inconclusive. On B the benchmark still passes, with a lowest passing mass of **0.17895**. At **214.48 days**, the corresponding values are **0.1651 on A and 0.1456 on B**, and the benchmark passes on both.

![Full-search conservative mass across all 16 combinations and the higher primary upper limit, with an expanded view around the benchmark](results/conservative.png)

The [grid](results/grid.tsv) distinguishes two conservative calculations. Use `robust_blind_mj` for the all-model full-search value. Use `guard_mj` to require both the specified-period and blind tests in the primary circular model. They use different mass grids. Neither supplies a continuous confidence band or rules out every orientation. A benchmark marked `unreached` lies below a higher mass that already failed the ordered check. An `inconclusive` benchmark was directly tested and failed to meet the criterion.

The primary `guard_mj` check excludes the benchmark at all **56 sampled periods from 182.625 to 400 days on A** and all **88 from 125 to 400 days on B**. There are earlier isolated passes and failures. The last primary failures are at 180.18 and 123.58 days respectively. The additional model checks can move these boundaries.

## Where the data are less constraining

The least constraining full-search upper limits occur near **10.7 days**. Taking the larger estimate across the two noise laws gives 1.227 on A at 10.719 days and 1.152 on B at 10.778 days. Other local losses of sensitivity include 28.31 and 45.91 days. At one year the estimates remain below 0.08 for both hosts, though the mass required for 95% correct recovery increases relative to nearby periods. See the [worst constraints in each period band](results/bands.tsv).

The primary blind search peaks at **45.91 days on B** with $2\Delta\ln L=16.34$. In the absence of a planet, 41.5% of grouped trials and 73.8% of mixture trials have a peak at least this high. The global 1% cutoffs are 23.40 and 30.64. Held-out global false-alarm rates are 0.92% and 0.90%. Low single-period tail probabilities found by inspecting a large scan do not constitute a detection. [Calibration and observed scores](results/calibration.tsv)

When the period is known in advance, compare the stronger of the two exact-period scores at that period. This statistic can give a much tighter limit when the observed signal is small. It can also give a **weaker** limit near a measured peak. For example, the specified-period limit for A is 0.134–0.150 at 40 days and 0.725–0.726 at 45.91 days. A result at one period should not be extrapolated across the range.

![Observed signal improvements and relative sensitivity of the specified-period and full-search tests](results/specified.png)

## The proposed 214.48-day companion

The **specified-period** 95% estimates are 0.074–0.076 on A and 0.066–0.067 on B. In independent injections of 0.179275 Jupiter masses, the exact-period scores were stronger than the data in all 2,000 trials per host and noise law. The full-search maximum was as weak as observed in at most 4 of 2,000 trials in any primary cell. Yet correct blind recovery was only 62–82% on A and 76–90% on B. A simulated planet can produce a stronger peak than observed while still failing the detection or identification criterion.

All 12 [Monte Carlo interval comparisons](results/reference_214.tsv) overlap the [dedicated 214.48-day analysis](../README.md). That experiment used more trials at this particular period and includes individual HST visit omissions, fixed-mass physical fits and unfavorable orientations. Use it for the most precise assessment of that single hypothesis.

## Effect of the second filter and model choices

Compared at the same 16 periods, both hosts and both noise laws, all 64 estimates of the full-search upper limit decrease from the [F814W study](../../refit/README.md). The median decrease is **30.9%**. The mass required for 95% correct recovery decreases by a median of **9.9%**. These are paired comparisons of analyses that share most measurements. [Comparison table](results/comparison_f814w.tsv)

![Paired comparison of mass limits and correct-recovery thresholds from the two-filter and F814W studies](results/comparison.png)

At the 20 reference periods, we repeat the fit with no common HST shift, separate filter drifts, 50% correlation of quoted HST errors, drift plus correlation and stricter Gaia selection. The correlation-only variant increases the median full-search limit by 4.4% relative to the primary analysis. Injecting eccentricity 0.5 into the primary model while retaining the circular search increases the median limit by 12.2%. The relative changes vary with period. [Sensitivity table](results/sensitivity.tsv) · [Inclination tests](results/orientation.tsv)

At 214.48 days we can also require both the specified-period and full-search tests in each of the eight detailed mass grids. The largest conservative values then reach **0.1734 on A and 0.1530 on B**. Both are below the proposed mass. This additional comparison of the two statistics across all models is available at the 20 reference periods. The separate all-model blind check covers all 1,008 periods.

![Limits across six circular models and two eccentric injection checks at 20 periods](results/sensitivity.png)

## How reliable are the limits?

The main experiment used 93,082,400 training injections, 17,728,000 independent checks at tested periods and 4,833,600 injections at all 1,007 midpoints in frequency. All 4,592 host, law, period and model combinations had bracketed mass estimates. The averages below weight each primary host, law and period equally. At midpoints we tested the mean of the two neighboring nominal estimates, and the larger neighbor for the conservative mass.

| Validation measure | At the 1,008 periods | At the 1,007 midpoints |
|---|---:|---:|
| Full-search success at the nominal 95% upper limit | 94.89% | 94.86% |
| Correct identification at the nominal 95% recovery mass | 94.98% | 95.01% |
| Full-search success at the conservative primary mass | 99.24% | 99.38% |

**A nominal 95% estimate can fall short at a particular period.** We selected 40 cases with the highest initial miss rates across separate tests, hosts and noise laws. We repeated each using 10,000 new injections, keeping all estimates fixed. In the weakest full-search repeat, at 16.94 days on A with mixture errors, only 91.50% exceeded the observed reference at the nominal limit. In the repeats testing the conservative primary masses, the lowest full-search success was 97.07% on the grid and 98.02% at midpoints. [Validation summary](results/validation_summary.tsv) · [Repeat counts and intervals](results/spotcheck.tsv)

We also tested coverage by treating an injected 0.179275-Jupiter-mass companion as an unknown observation and recomputing the nominal upper limit. For 100–400 days, full-search limits included the injected mass in 95.04% of trials on average across grid cells. The lowest repeated coverage was 91.58% at 72.54 days on A. At short periods coverage can reach 100% simply because the experiment cannot exclude a companion this light. Use the conservative tables for decisions sensitive to Monte Carlo uncertainty. [Coverage and benchmark tests](results/benchmark.tsv) · [Limits expected without a planet](results/expected.tsv)

## What was refitted?

We use the [same observed sample and labels](../METHODS.md#data-and-labels) as the preceding two-filter study. Gaia contributes 155 component transits, including 70 simultaneous pairs. The 36 HST exposures span **12 visits**. F814W and F606W have separate offsets, jitter and outlier probabilities, with a possible common displacement at each visit. For every injection we add the signal at the original CCD and exposure times, reconstruct the measurements, and refit the binary orbit, parallax, motion, frames, active variances and contamination weights under each hypothesis. [Fit audit](results/audit.tsv) · [Refitted parameters](results/nuisance.tsv) · [Numerical checks](METHODS.md#optimizer-and-candidate-list-checks)

## Using the data

For a quick lookup use [grid.tsv](results/grid.tsv). For individual noise laws, extra model choices and uncertainty intervals use [limits.tsv](results/limits.tsv). The full [mass-by-mass trial counts](results/curves.tsv.gz) are compressed tab-separated text.

From this directory the following commands verify the published tables without the observations and build a self-contained viewer. Open `work/period-limits.html` in a browser to inspect the nearest tested period. See [reproduction instructions](REPRODUCE.md) for the simulation stages and table definitions.

~~~bash
python3 verify.py --checksums
python3 explore.py
~~~

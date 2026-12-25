# Does the concentration follow stellar mass?

[Three-page report](output/pdf/Snowline_host_mass_EN.pdf) · [Catalogue and simulation tables](results/) · [Period recovery](../recovery/README.md) · [Eccentricities](../eccentricity/README.md)

**23 December 2026.** The detected orbits concentrate near the same period across stellar masses. A physical pile-up moving with the nominal water snow line is **not established**. The survey can suppress the outer side of a moving peak, especially around the highest-mass hosts. These are two separate conclusions.

## Where are the detected peaks?

We use the [project’s 22 December candidate extract](https://github.com/phillippro/Gaia-DR4/tree/90359cd1e0169e15730e90cedb4ce2149b37d736/gold/snowline). The primary selection contains 461 OpenOrbit v2.4 hosts with inferred dark companions from 5 to below 20 Jupiter masses, 0.6–1.4 solar-mass primaries, distance up to 500 pc, the archived quality and contamination screens and zero warning bits. All reported peak locations are maxima of a **density per logarithmic interval**. The broader 0.8–23 analysis uses the mass limits in [Gilbert et al.](https://arxiv.org/pdf/2612.37650).

| Host mass in solar units | Hosts | Detected period peak in days | Nominal snow-line peak in days | Peak in a / snow line | In central band | Expected from shuffles |
|---|---:|---:|---:|---:|---:|---:|
| 0.6 to <0.8 | 210 | 1,377 (1,318–1,435) | 1,159 | 1.11 | 110 (52.4%) | 107.1 (96–119) |
| 0.8 to <1.0 | 163 | 1,406 (1,343–1,462) | 1,429 | 0.98 | 109 (66.9%) | 104.0 (94–114) |
| 1.0 to 1.4 | 88 | 1,413 (1,318–1,493) | 1,832 | 0.84 | 37 (42.0%) | 37.0 (29–45) |

The high-to-low period peak ratio is 1.026 (95% host bootstrap 0.946–1.102). Assigning every orbit its host’s nominal snow-line radius gives 1.581. The peak in normalized semimajor axis shifts inward, with a high-to-low ratio of 0.752 (0.711–0.800). The median detected periods also change little at 1,345, 1,363 and 1,370 days. Their corresponding snow-line medians are 1,156, 1,428 and 1,820 days. A mode of ratios differs from a ratio of modes.

The high-to-low peak period ratio is 1.012 for the 638-host broader sample, 1.007 for the 257 primary hosts outside GOLD, 1.023 for the primary sample split at the stellar-mass terciles and 1.035 for 247 hosts in a common mass-ratio interval. The original three bands at 0.8 and 1.0 solar masses are the primary comparison. The [0.1 solar-mass bins](results/fine_bins.tsv) show the trend and sparse coverage in the upper range. There are 55 unflagged candidates below the adopted host range and only one above it in the same extract and companion-mass cut. These two counts are descriptive controls. We do not extrapolate the test to either group.

## Is the excess unusual?

For host mass M in solar units, companion mass m in Jupiter units and period P in days, a³ = (P/365.25)² (M + m/1047.35) in au³. The nominal snow line s = 2.7 M au corresponds to P_s = 365.25 × [s³/(M + m/1047.35)]^(1/2) days. This is the project’s linear proxy. No snow line has been measured for an individual system here.

- We use the original lower-inclusive boundaries −0.225, −0.075, +0.075 and +0.225 dex in log10(a/s). The primary counts are 92 inner, 256 central, 74 outer and 39 outside these three bands. The fractions use all selected hosts in a mass group.
- We reassign periods among detected systems within companion-mass and distance strata, leaving both masses fixed on each target. The primary mass split is 10 Jupiter masses. The wider range uses 4 and 10. Distance splits are 100 and 200 pc. The exact expectation averages each target’s central membership over all periods in its stratum. The table’s final intervals are the central 95% of 10,000 random reassignments, including draws where a host keeps its own period. They are reference ranges for exchangeable periods, excluding selection and orbit errors.
- The total of 256 falls inside 232–264 around an expectation of 248.1. Without GOLD, 145 fall in the centre versus 146.2 expected. For the 10–20 subset, 70 are central versus 70.0 expected. For 0.8–23, 358 are central versus 351.2 expected. These are overlapping comparisons. The global shuffle also gives 244.2 expected for the primary selection, consistent with the prior unstratified study. No tail fraction measures the significance of a physical occurrence peak.

## Predicting withheld stellar masses

Hold out each complete stellar-mass group. For each model use the training median of its residual in log10 period as a free offset. This lets the normalization adjust to the detected systems in the other two groups. Test error is the mean absolute log10 period difference, pooled over the three test sets with one vote per star.

| Selection | n | Fixed period | Linear scaling | Linear minus fixed, 95% bootstrap |
|---|---:|---:|---:|---:|
| Primary | 461 | 0.121 | 0.154 | +0.033 (+0.019 to +0.050) |
| 0.8–23 Jupiter masses | 638 | 0.113 | 0.153 | +0.040 (+0.027 to +0.053) |
| Outside GOLD | 257 | 0.112 | 0.163 | +0.051 (+0.034 to +0.068) |
| 10–20 Jupiter masses | 150 | 0.158 | 0.181 | +0.022 (−0.007 to +0.047) |
| GOLD working list | 447 | 0.161 | 0.172 | +0.010 (−0.004 to +0.022) |
| GOLD proxy flag | 156 | 0.190 | 0.180 | −0.009 (−0.033 to +0.017) |

The same test gives 0.135 dex for a fixed radius and 0.283 dex for quadratic scaling in the primary sample. Fixed period gives a smaller error than linear scaling in 13 of the 14 overlapping checks. These comparisons describe the location of the selected distribution and reuse many of the same hosts. The broader density score compares the entire conditional distributions. In the primary sample the linear score is 0.209 nats per star below the fixed-period score at the main bandwidth.

- The fixed-period model uses a constant P. The other predictions have log P equal to 1.5 α log M − 0.5 log(M + m/1047.35) plus the learned intercept, with α = 0, 1 or 2. Fixed period uses the exact period, avoiding the small total-mass approximation.
- The Gaussian kernel width is 0.075 dex in log10(a/s) or 0.1125 dex in log10 P. The grid step for finding the global maximum is 0.001 dex in the plotted quantity. Using 0.04 and 0.10 dex in radius gives high-to-low period ratios of 1.033 and 1.023. For density prediction we fit the kernel to residuals in the two training groups with the same widths and evaluate log density per log10 P on the withheld group. All three folds are held out by stellar mass.
- Intervals use 2.5th and 97.5th percentiles. Peak estimates use 2,000 multinomial resamples by stellar-mass group (seed 122307). Peak intervals cover the primary width and the four specified samples in the mode tables. Median summaries use 10,000 host resamples (seed 261230798, or 1223 for narrow bins). Predictive error differences use 2,000 resamples within groups with all three training offsets re-estimated (seed 37650). The global and stratified shuffles use 1222 and 30798, respectively. These diagnostics condition on the detected stars and adopted cuts.

## Checks on the host masses

- Stellar tercile boundaries for the 461 primary stars are 0.758 and 0.907 solar masses. The common interval in q = m/(1047.35 M) spans 5/(1047.35 × 0.6) to below 20/(1047.35 × 1.4). This interval lies within the companion-mass limits for every host in the adopted range.
- On the 204 primary stars shared with GOLD, substituting the working-list host mass changes the stellar bin for 43 stars and the central-band membership for 22. Twelve enter and ten leave. This changes 111 central detections to 113. We fix the period, companion mass and identities to isolate the host-mass calculation. The experiment does not refit companions or sample a stellar mass posterior.
- The 309 paired hosts meet both pipelines’ mass and quality criteria and the archived agreement test. Using OpenOrbit and then NSS fits yields linear minus fixed errors of +0.032 and +0.031 dex. They use shared Gaia data.
- The full GOLD working-list check keeps all 447 systems at 5–20 Jupiter masses. Distance is absent for 89 of these and is immaterial for period prediction. A separate known-distance check retains 358. The 156 rows with the archived `approx_full_period_signal` field set to true are an exploratory check with only eight hosts at or above one solar mass. This label is used as supplied. It is separate from the earlier paper’s strong-signal cut. The small reversal in this subset is uncertain. We assign no missing distances.

## Why the physical inference remains open

[OpenOrbit](https://arxiv.org/pdf/2612.30798) reports solutions over the Gaia DR4 observing window and warns about weakly constrained partial orbits. The zero-warning cut changes how much of the outer region survives. There are no outer-band hosts at or above one solar mass in the primary extract. A zero does not establish a physical deficit.

The [GJCC 0.6 simulation](https://github.com/phillippro/Gaia-DR4/tree/ff090391eabf1ef3dbb642987c9c87f07258c407/gjcc-multipeak/v06) supplies 11,974 injected dark companions on 735 stars. The empirical-noise branch recovers a period to within 5% for 24/355, 13/633 and 1/722 outer injections across the three stellar groups. A successful trial requires detection. Using equal weights per star after averaging within each of the three bands for matched hosts gives outer rates of 6.20%, 0.87% and 0.06%. The within-star and per-draw rates have different denominators. Restricting the highest-mass outer sample to systems whose full outer band fits below the 4,000-day pilot ceiling leaves one recovery among 354 trials.

We also weight the same pilot to a Gaussian input peak of width 0.075 dex in the chosen radial coordinate. The base weights use the [original log-cell areas and star allocations](../recovery/README.md). Cases are a peak alone or one added to a log-flat background with equal peak height. The linear peak alone has median true periods of 1,179, 1,438 and 1,824 days at input. Among detections with accurately recovered periods, the corresponding medians are 1,128, 1,280 and 1,424 days. For the fixed-period peak alone the final medians are 1,427, 1,374 and 1,410 days. These simulations illustrate selection. They use no occurrence fit. Empirical and synthetic noise reuse orbits and must stay separate.

The pilot lacks fitted orbital parameters and native warning masks for each draw. It also has a different stellar distribution. Estimating a physical occurrence peak needs the stellar denominator, including non-detections, and forward modelling of the same orbit fitting and warning cuts on the actual survey stars.

## Offline replay

Run in `gold/snowline/host_mass`, keeping the original `../Snowline_OpenOrbit_repro.zip` and sibling `../eccentricity` and `../recovery` directories. No network access is required. The verified candidate extract, 11,974-geometry pilot and host screening code are in the package. The 5.21 GB full OpenOrbit FITS release is not required. See [the earlier input and release checks](../eccentricity/README.md) for provenance.

```bash
python -B -m unittest -v test_mass
python -B analyze_mass.py
python -B analyze_mass.py --out /tmp/snow-host-new
python -B report.py
```

The second command checks the 14 reference tables. The third writes a fresh directory. The last rebuilds the note from checked tables and text for this snapshot. Use the [analysis versions](../eccentricity/requirements.txt) or [report version](../eccentricity/requirements-report.txt). The analysis was tested in Python 3.9.7 and the report in Python 3.9.0. Treat the Gaia source ID column as signed 64-bit integers or strings.

| Tables in [results](results/) | Use |
|---|---|
| `host_bins.tsv`, `fine_bins.tsv`, `high_low.tsv` | Counts and medians by stellar mass, narrow-bin checks and ratios of medians. |
| `modes.tsv`, `mode_ratios.tsv`, `mode_curves.tsv` | Smoothed peaks, high-to-low ratios and the two curves per host group for the first figure. Empty intervals are uncomputed. |
| `period_shuffle.tsv` | Exact expectations, central intervals and descriptive upper tails. Half-widths are in dex of radius. |
| `forecast.tsv`, `forecast_bootstrap.tsv`, `density.tsv` | Errors for four models, intervals for the linear minus fixed-period error and mean test log densities. Lower error or higher density score is better. |
| `stellar_mass_swap.tsv` | Source-level sensitivity to replacing the host mass. |
| `pilot_rates.tsv`, `outer_coverage.tsv`, `pilot_models.tsv` | Paired host rates, per-draw outer counts and true-period selection tests. Omission ranges exclude one region at a time. |

Credit [ESA/Gaia/DPAC](https://www.cosmos.esa.int/web/gaia-users/credits), [El-Badry et al.](https://arxiv.org/abs/2612.30798), [Gilbert et al.](https://arxiv.org/abs/2612.37650) and the [Gaia-DR4 project](https://github.com/phillippro/Gaia-DR4).

# Which wide companions belong in the comparison?

The [main snow-line study](../selection/README.md) counts stars before checking for an orbit. This companion study asks a different question. Among previously identified systems, how much do earlier astrometry, new velocities and an unknown orbital inclination change an individual orbit?

**HD 68988 c is a useful target for a longer velocity baseline.** Its updated mass of about 15 Jupiter masses and semimajor axis of 12 au put it in the wide comparison. The companion of HD 26161 is very likely too massive. The 5.77-year orbit of HD 33636 b provides a check on the inclination measurement. We also [re-examined all five wide entries](inventory/README.md) in the 10 to below 20 Jupiter-mass subset of [Cui et al.](https://arxiv.org/pdf/2603.01808) and two companions that [Handley et al.](https://arxiv.org/pdf/2612.06266) put above the same mass threshold.

[Illustrated report](output/pdf/Outer_orbits_EN.pdf) · [Data and reproducibility](REPRODUCE.md) · [Results](results/) · [Seven additional fits](inventory/README.md) · [Selection and non-detections](../selection/legacy.md)

## Three California systems

The [California Legacy Survey](https://arxiv.org/abs/2105.11583) measures the projected mass from radial velocities (RVs). For the 546 eligible stars in the [independent survey audit](../selection/legacy.md), only HD 68988 c has both a catalogue minimum mass in [10, 20) Jupiter masses and a radius in [5, 20) au. HD 26161 has a catalogue minimum mass of 13.52 and an orbit at 20.45 au, with large errors crossing both boundaries. HD 33636 b has good phase coverage and a disputed earlier inclination. We chose these three systems after checking the catalogues. They do not form a statistical sample.

We fitted the stellar reflex motion in the [public velocities](inputs/rv.tsv), [Gaia DR4 transit positions](inputs/gaia.tsv) and an [earlier two-coordinate position](inputs/stars.tsv) derived from the calibrated Hipparcos–Gaia comparison. We projected the orbits over the [Hipparcos scan histories](inputs/hip.tsv). We replaced the HIRES velocities with a [public series](inputs/hires.tsv) including later observations. The three cases have 156, 92 and 71 velocities in that update. All intervals below are 16th to 84th percentiles under the specified orbital and noise model.

| System | Period in years | Eccentricity | Companion mass in Jupiter masses | Semimajor axis in au |
|---|---:|---:|---:|---:|
| HD 26161 | 51.0 (42.9–66.3) | 0.796 (0.758–0.838) | 40.3 (35.4–45.9) | 14.5 (12.9–17.3) |
| HD 33636 b | 5.774 (5.770–5.777) | 0.492 (0.488–0.496) | 9.22 (8.92–9.52) | 3.25 (3.19–3.30) |
| HD 68988 c | 38.6 (35.6–43.1) | 0.405 (0.375–0.442) | 15.1 (14.3–16.1) | 12.1 (11.4–13.0) |

Use [independent.tsv](results/independent.tsv), mode `updated`, for the underlying quantiles. [sensitivity.tsv](results/sensitivity.tsv) includes the probability of meeting the two cuts simultaneously. Quantiles of different parameters usually describe different draws. Use the [draws](../REPLAY.md#full-selection-and-orbit-calculations) (`inputs/draws/`) for forward prediction.

### Dependence on the observations

| Input to the joint orbit | HD 26161 | HD 33636 b | HD 68988 c |
|---|---:|---:|---:|
| CLS velocities as published | 32.2 | 9.20 | 14.5 |
| Updated HIRES through the last CLS date | 31.8 | 9.22 | 14.6 |
| All updated velocities | 40.3 | 9.22 | 15.1 |
| All updated velocities with the earlier position omitted | 45.5 | 9.22 | 16.0 |

Values are median companion masses in Jupiter units. These four fits use overlapping data. Their differences are diagnostic. Swapping HIRES reductions and extending the baseline are separate changes.

* **HD 26161.** The [published CLS solution](../selection/inputs/legacy/signals.tsv) had a highly uncertain period. [Feng et al.](https://doi.org/10.3847/1538-4365/ac7e57) and [An et al., section 3.4.5](https://arxiv.org/pdf/2508.08374) also infer masses above the cut, with very different orbit sizes. Our median period is 90.5 years with Gaia and velocities, 51.0 years when we add the earlier position. Accounting for a possible single noisy visit gives 48.7 years and 39.2 Jupiter masses. The absolute period and the long tail depend on the astrometric reference frame. The mass classification survives these tests.
* **HD 33636.** The measured orbital inclination is close to 78 degrees. This agrees with [Gaia Collaboration, Sozzetti et al., section 5.2(e)](https://arxiv.org/pdf/2612.15775), who revised the interpretation of the older [HST and velocity result](https://arxiv.org/abs/0705.1861). We did not fit HST measurements. The period is primarily fixed by the velocities. This check shares Gaia data with the published orbit.
* **HD 68988.** The observed RV baseline covers a little over half of the median outer period. The result is close to the 15.03 Jupiter masses at 12.1 au in [An et al., section 3.3.3](https://arxiv.org/pdf/2508.08374), who also used CLS velocities. The 6.28-day inner orbit is fitted simultaneously. Removing a nuisance term for stellar activity moves the outer eccentricity from 0.405 to 0.434. The updated two-epoch fit assigns nearly all draws to the joint mass and radius box. Omitting Hipparcos reduces the fraction to 87%.

### Independent times and the astrometric baseline

We kept every velocity after each star's last CLS visit apart for a [time test](results/time_test.tsv). The fit used the earlier segment of the replacement HIRES series. There are [27 later velocities](results/later_velocities.tsv). For HD 26161 the average of the last five rose by 138.9 m/s relative to the first five. The median forecast was +267.0 m/s. The measured change lies near the 16th percentile. Three of its 22 visits fell outside pointwise 95% prediction intervals. The most conspicuous residual in the updated fit is at BJD 2459043.13362. We keep this visit in the reference analysis and also fit a noise model that allows a single unusually noisy observation at an unknown location.

For HD 68988 the last of four velocities fell 180.4 m/s below the first, close to the median forecast of 180.3 m/s. One of the four visits lay outside its pointwise interval. The single later velocity of HD 33636 supplies no independent change. Prediction errors can be correlated across visits. These checks are too small for a test of nominal coverage.

We [added the historical position to independent Gaia and RV draws](results/history.tsv). With the adopted extra frame scatter of 0.05 mas per year, these integrations reproduce the period, eccentricity and mass medians of the joint solutions. Increasing the scatter to 0.10 and 0.20 mas per year moves HD 26161 to 62 and 84 years and HD 68988 c to 39 and 40 years. Use those integrations for the broader frames. The [reverse change](results/sensitivity_repeat.tsv) from a concentrated joint orbit to a broader frame has unstable tails for HD 26161. None of these checks calibrates the actual frame error.

## Which velocities would help?

For the three California systems, **prioritize HD 68988 c for eccentricity**. At a per-visit effective uncertainty of 6 m/s, including unmodelled noise, two visits separated by five years reduce its expected root-mean-square eccentricity uncertainty by 43%. The corresponding estimates for HD 26161 and HD 33636 are below 1%. A large future velocity change can still carry little information about the eccentricity when it mainly measures another orbital parameter.

| Second visit after 15 January 2027 | 3 m/s per visit | 6 m/s per visit | 12 m/s per visit |
|---|---:|---:|---:|
| January 2028 | 0.0325 | 0.0339 | 0.0345 |
| January 2030 | 0.0201 | 0.0270 | 0.0320 |
| January 2032 | 0.0135 | 0.0197 | 0.0267 |

These entries are the square root of the expected future variance of the eccentricity of HD 68988 c. The starting uncertainty is 0.0348. Each entry uses only two new velocities on a common instrument and allows an arbitrary constant offset. [All date pairs](results/forecast.tsv) use the same model. The times are illustrative epochs in an observing season, with no telescope, weather, time-allocation or visibility assumptions.

With both dates moved by up to 35 days, the [range across 32 trials](results/seasons.tsv) is 39–44% for the five-year reduction at 6 m/s. Propagating the fitted activity sinusoid coherently gives a similar result. Omitting this term in the orbit fit gives 26–35%. We also [predicted eccentricity in one run using the other runs](results/visits_validation.tsv). The estimated five-year reduction was 43–44% for the reference model. Real activity evolution and instrument changes could reduce the gain.

The [wide-system inventory](inventory/README.md) compares the other targets. The [combined ranking](inventory/results/priorities.tsv) includes each of the ten systems once per design. For the five-year pair at 6 m/s, HD 68988 c has the largest fractional improvement and HD 72659 c has the largest absolute decrease in the reference calculation. The absolute difference disappears when we pool the [additional simulations for HD 72659](inventory/results/deeper_forecast.tsv). Both would improve by about 0.015 in eccentricity under that calculation. The [checks across priors and held-out integrations](inventory/results/forecast_check.tsv) explain why we prefer HD 68988 c for a predictable fractional gain. The [additional calculations](inventory/results/prediction_loss.tsv) also ask which observations would help classify the seven additional systems by mass and radius. Further RVs cannot reconstruct the unobserved target lists or follow-up choices in the original surveys. We keep these case studies separate from the [measured Gaia mass trend](../selection/README.md) and the [published comparison of eccentricities](../selection/cui.md).

Credit [ESA/Gaia/DPAC](https://www.cosmos.esa.int/web/gaia-users/credits), [AIP](https://gaia.aip.de/), [OpenOrbit](https://arxiv.org/pdf/2612.30798), [Brandt](https://arxiv.org/abs/2105.11662), [Rosenthal et al.](https://arxiv.org/abs/2105.11583), [Teklu et al.](https://arxiv.org/abs/2509.06072) and the [Gaia-DR4 project](https://github.com/phillippro/Gaia-DR4).

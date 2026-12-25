# Is there a second peak that follows stellar mass?

**Adding a snow-line component to a common 1,400-day peak gives almost the same predictions.** The change in held-out log score is −0.56 with synthetic noise and −0.03 with resampled residuals. Even when the strength of each peak varies freely across stellar mass, we find no consistent gain from a second concentration. This comparison has little leverage on weak components.

[Main study](../README.md) · [Illustrated report, pp. 23–26](../output/pdf/Snowline_selection_EN.pdf) · [Analysis plan](PLAN.md) · [Tables](results/) · [Input requirements](../../REPLAY.md#full-selection-and-orbit-calculations)

## Predictions on another region of sky

We chose this follow-up after examining the [single-peak comparisons](../README.md#fitting-the-counts-and-orbits-together). A fixed-period peak and a moving one could be present together. The earlier grid allowed one peak at a time. Here both components can be present at independent strengths in all three groups, and any of those strengths can be zero. The models share stellar data, so the original and nearby samples cannot provide two independent tests.

We fit one sky half, predict the other and then reverse the halves. Larger scores mean better predictions. The unit is a natural logarithm summed over all stars. The comparison in the table subtracts the score of a smooth population plus a peak at 1,400 days. Positive changes favour the model in that row.

| Model | Synthetic noise | Visit residuals |
|---|---:|---:|
| Smooth alone | −2.13 | +0.13 |
| Smooth and a fixed radius of 2.7 au | +5.11 | −3.21 |
| Smooth and the nominal snow line | −1.57 | −0.13 |
| Reference plus a peak fixed at 2.7 au | +6.47 | −2.97 |
| **Reference plus the nominal snow line** | **−0.56** | **−0.03** |

The promising result for fixed radius under synthetic noise reverses sign under resampled residuals. We also varied peak widths, companion masses, eccentricities and twin rates, and checked the two independent integrations of each measured orbit. Across all 22 [settings](results/predictions.tsv), the extra nominal component changes the score by −0.685 to +0.291. Using eccentricity mixtures matched to [Gilbert et al.](https://arxiv.org/pdf/2612.37650) by mass gives +0.21 and −0.45. Matching by mass ratio gives +0.29 and −0.52. These are sensitivity tests based on their [published means](../gilbert.md).

## Looking at each mass group

| Host mass in solar units | Synthetic noise | Visit residuals |
|---|---:|---:|
| 0.6 to below 0.8 | −0.659 | −0.010 |
| 0.8 to below 1.0 | +0.102 | −0.025 |
| 1.0 to 1.4 | +0.001 | +0.002 |
| **Total** | **−0.556** | **−0.033** |

Each value is the contribution to the change in log score on adding the nominal component. The background, mass and eccentricity law and twin rate are fitted across the groups. A small positive contribution from a group can occur even if the nominal amplitude in that group is zero. Other parameters can change at the same time.

Under synthetic noise the [full-sample fitted shares](results/fractions.tsv) of dark companions assigned to the nominal component are 2.1%, 5.8% and 0% across the three stellar groups. Under resampled residuals they are 0%, 2.6% and 0%. These are fitted allocations under a specific mixture. A zero optimum is a boundary value. The highest mass group has particularly poor [period recovery](../results/volume_efficiency_bootstrap.tsv) beyond the line. Interpreting these values as occurrence rates or as upper limits would require a better calibrated model of the measurements, contaminating binaries and survey selection.

## Stability

[Removing each detection in turn](results/influence.tsv) gives a change between −0.87 and −0.22 under synthetic noise and between −0.14 and +0.22 with visit residuals. In the second case 65 of 448 omissions move the score above zero. The star is removed from both the training set for the opposite sky and the test set for its own sky. Its contribution includes both effects. The other 447 detections and all non-detections stay in place.

We also [resampled entire observing schedules and observed stars](results/stability.tsv) within the twelve mass, distance and sky cells 1,024 times. The two models see identical resamples. For a new library we choose 128 schedules with replacement in each cell and keep all injections on the same schedule together. For a new census each detection counts as a separate category of probability 1/N within its cell. All missing stars together have probability (N − K)/N. We sample N stars independently in each cell and refit in both sky directions. The count of detections K can fluctuate.

| Resampled population | Synthetic noise | Visit residuals |
|---|---:|---:|
| Schedules | −2.74 to +0.78 (25.8%) | −0.79 to +0.53 (40.9%) |
| Observed stars | −9.13 to +2.74 (31.3%) | −10.12 to +2.18 (29.5%) |
| Both | −9.40 to +3.36 (33.3%) | −10.20 to +2.67 (27.4%) |

The entries give the 2.5th and 97.5th percentiles of the change in score, followed by the fraction above zero. These are sensitivity ranges for the measured survey and response. The resampling does not model correlated sky errors or uncertainties shared across stars. It leaves the assumption of at most one simulated companion per star intact. The resamples address different questions from the [fixed-margin simulations](../peak_stress.md).

## Spatial validation

We chose this check after the tests above. One assignment of sky regions could hide a concentration in a few areas. We used every way of separating the 12 base HEALPix regions into two groups of six, counting reversed pairs once. Each of the 462 partitions makes predictions in both directions. The partition number is a bit mask. Bit j identifies region j in the first half. The original split is regions 0, 1, 3, 5, 6 and 10. The second exercise holds each region out in turn and trains on the other 11.

For every partition, [sky.py](sky.py) reconstructs the number of eligible stars and detections in each mass and distance group directly from source identifiers. Each of the [72 fine cells](results/sky_cells.tsv) contains 11 to 31 randomly selected schedules. A source, all its injections and its observed outcome stay on the same side of the split.

* **Design weights** retain the survey size represented by each schedule at selection. Estimate each response by a weighted mean over the schedules on that side in the same mass and distance group. With the original boundaries this recovers the original score.
* **Regional weights** give a schedule the number of stars in its own base region, stellar group and distance interval divided by the number of schedules there. This reproduces the census in every fine cell. Both sets of weights use the exact observed number of non-detections when evaluating the likelihood.

The main comparison fixes the common period at 1,400 days. For the original split and the single-region holdouts we also allow the period to move among the eight centres already in [the project grid](../model.py), about 846, 1,072, 1,233, 1,400, 1,620, 1,946, 2,341 and 2,813 days. We compute the normalized population density and response at each period. The model with the additional nominal component and the reference model each choose a common period on the training set. They can choose different periods. The fitting code restores the same physical reference measure for every orbit before comparing the scores. A centre chosen for a component with vanishing amplitude has no physical interpretation.

The [scores by partition](results/sky_splits.tsv) combine the two prediction directions. The [individual predictions](results/sky_folds.tsv) separate counts, orbit properties, stellar groups and sky areas. [Training scores](results/sky_centres.tsv) record the grid search, and [the summaries](results/sky_summary.tsv) include the total for the 12 leave-one-region-out predictions. The survey, likelihood and chosen model families are shared across partitions. Their empirical spread describes the effect of redrawing boundaries. It is not a confidence interval. These tests cannot remove systematic errors common to the sky or the influence of the original study on the choice of models.

| Withheld predictions for the added peak | Synthetic noise | Visit residuals |
|---|---:|---:|
| Median change in log score across partitions | −0.459 | −0.339 |
| Middle 95% of changes | −8.55 to +4.09 | −3.40 to +0.35 |
| Share above zero, design weights | 27.9% | 27.5% |
| Share above zero, regional weights | 23.6% | 23.2% |
| Hold out one region at a time, fixed period, design weights | −1.88 | +0.16 |
| Hold out one region at a time, fitted period, design weights | −5.28 | −2.72 |
| Hold out one region at a time, fitted period, regional weights | +0.53 | −4.14 |

The first two rows use design weights. We count only gains above 10⁻⁸ log units to avoid treating rounding errors as gains. The design-weighted counts are 129 and 127 of 462. Counting all strictly positive floating-point values would give 129 for both. One partition can favour the moving component even when most give no improvement. Re-estimating the common centre on the original training halves changes the totals from −0.56 and −0.03 to −8.08 and −1.08. Changing the regions or the calibration can change the sign. We find no consistent predictive gain from the added component.

## Calculation

For a star in group g, the fractions are dark smooth, dark peaks, near twin and no signal. We use no planet-count correction for higher multiplicity. A fraction of zero is allowed for every component. The fractions must sum to one and cannot be negative. The two main fits share a single, freely estimated near-twin fraction across groups. Other checks allow zero twins or three separate fractions.

We use the [same orbit draws](../../REPLAY.md#full-selection-and-orbit-calculations) (`../inputs/physical/`) and [same survey](../volume_protocol.md) as the nearby analysis. For each dark component integrate over 100–8,000 days, 2–50 Jupiter masses and 0 ≤ e < 0.9. Apply the fitted mass limits from 5 to below 20 Jupiter masses in the selection step. The components are normalized in log period, log mass and eccentricity at each individual stellar mass. Gaussian peaks have widths of 0.075 dex in log radius, equivalent to 0.1125 dex in log period. For the radius laws the transformation to period includes companion mass. The fixed-period law is centred directly at 1,400 days. Peak fractions refer to the integrated number of companions. Heights in the earlier [grid](../peak_stress.md) refer to a local density ratio.

For each survey cell c and component j, estimate selection probability S(c,j) by integrating actual recovered signals. Include near twins and controls with no injected signal. For a detection i, let L(i,j) denote the astrometric likelihood integrated over the component, divided by the same reference integral for every component. With fractions f(g,j), the log score is

```text
sum over detections i of log[sum_j f(g_i,j) L(i,j)]
+ sum over cells c of (N_c − K_c) log[1 − sum_j f(g_c,j) S(c,j)].
```

The observed epoch likelihood already uses the measurements that triggered detection. Multiplying the first term by selection probability a second time would bias the fit. To separate count and orbit information we add K_c log[sum_j f(g_c,j) S(c,j)] to the second term and subtract the same number from the first.

At fixed shape the objective is a sum of logarithms of affine probabilities and is concave. [The solver](concave.py) optimizes continuously over fractions. The tangent plane at a feasible answer gives an upper bound on any possible improvement. Its maximum occurs either at the all-twin point or by choosing the best component separately for each group, allowing the no-signal case. For independent twin fractions the second calculation includes twins. Require an upper gap of 0.00002 log units. The [optional C optimizer](active.c) applies a Newton step on the active coordinates for the repeated fits. Python checks feasibility and the bound independently, with a SciPy fallback.

For every fit, select the smooth trend and nuisance shape using the training region alone. Use the four [smooth laws](../model.py) and compare the log-flat mass and uniform eccentricity assumption with the joint mass and eccentricity law. The latter is a sensitivity prescription derived in part from detected systems. For [Gilbert et al.](https://arxiv.org/pdf/2612.37650) use log-flat mass with the two eccentricity mixtures separately. These inputs have already informed model design and can share objects with the test regions. The sky tests address regional transfer under a specified model family.

## Rechecking the single-peak simulations

We separately checked the 840 rows of [validation counts](../results/peak_stress_checks.tsv). For each row, count how often the validation loss reaches or exceeds the measured loss. Report (count + 1)/2,049 and an exact one-sided binomial upper endpoint at tail probability 0.05/840. The union bound covers simulation noise across the grid even where rows share random numbers. This treats each row’s response, observed score and sampling model as fixed. It gives no protection against incorrectly modelled selection.

| Fivefold peak on the nominal line in the nearby survey | Largest exceedance count among 56 laws | Corrected tail | Simultaneous upper endpoint |
|---|---:|---:|---:|
| 0.045 dex | 3 / 2,048 | 0.20% | 0.81% |
| 0.075 dex | 35 / 2,048 | 1.76% | 3.09% |
| 0.120 dex | 195 / 2,048 | 9.57% | 12.24% |

For the twofold models with the same widths, the largest corrected tails are 47%, 67% and 95%. These results support the narrow, strong peak being difficult to reconcile with these data. There is no model-independent exclusion at any height. The original cutoff itself can reject up to 15% of validation samples at a nominal 5%. The extra calculation separates finite simulation error from that calibration problem.

## Reproduction and tables

From this folder, in the same [Python environment](../REPRODUCE.md), run either check.

```bash
python -B reproduce_mix.py --quick
python -B reproduce_mix.py --out /tmp/gaia-mixture-recheck
```

The quick run verifies input and result hashes, regenerates the orbit components and schedule weights, and exercises the tests. The second command also regenerates and compares the full tables under a new directory. Omit `--out` for temporary storage. Use `--scipy` for repeated fits without the fast optimizer. The C code is optional. All numerical inputs come from the parent study. No download is needed.

* [Component calculations](components.py) check old finite-height likelihoods by reconstructing them from separately normalized smooth and peak terms. Independent sums for all selected and missed stars check the selection response. [Tests](test_mixture.py) also check known synthetic fractions, boundary solutions, data isolation, derivatives, score agreement and calibration limits.
* [Optima](results/optima.tsv) lists each attempted shape and the numerical gap. Its training scores omit a constant per star. [Fractions](results/fractions.tsv) lists the chosen components. A fold of −1 uses all stars, 0 or 1 names the withheld sky half. [Cells](results/cells.tsv) gives absolute scores relative to the orbit reference density. [Predictions](results/predictions.tsv) subtracts the period model from each log score. Counts labelled `expected` remain absolute.
* [Influence](results/influence.tsv) contains one row per omitted source and noise prescription. [Resamples](results/resamples.tsv) gives all paired trials. Draw zero uses the actual data. `fit0` and `fit1` name the training half for the fitted linear component. Fractions are per eligible star. [Stability](results/stability.tsv) summarizes the resamples.
* [Validation rows](results/tail_bounds.tsv) and [maxima](results/envelopes.tsv) check single-component heights using [tails.py](tails.py). They use the measured and simulated scores from the parent study. They are independent of the optimization in this folder but use the same observations.

Credit the [Gaia-DR4 project](https://github.com/phillippro/Gaia-DR4), [ESA/Gaia/DPAC](https://www.cosmos.esa.int/web/gaia-users/credits), [AIP](https://gaia.aip.de/), [OpenOrbit](https://arxiv.org/pdf/2612.30798) and [Gilbert et al.](https://arxiv.org/pdf/2612.37650).

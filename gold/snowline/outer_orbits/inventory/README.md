# Are the five wide companions still in the sample?

**Two of the five published outer orbits meet both cuts in more than 98% of the fitted draws.** HD 72659 c remains ambiguous. The other two move below the lower mass threshold in the models adopted here. Two additional objects from the same parent table can move into the comparison. The resulting difference in mean eccentricity is sensitive to the stellar masses and to individual stars.

[Ten-system report](../output/pdf/Outer_orbits_EN.pdf) · [Data and methods](inventory_methods.md) · [Reproduction](../REPRODUCE.md) · [Results](results/) · [Survey audit](../../selection/cui.md)

## Original five and two possible additions

We started with all five objects in [Cui et al.](https://arxiv.org/pdf/2603.01808) with masses from 10 to below 20 Jupiter masses and semimajor axes from 5 to below 20 au. We then matched the periods of [five common objects](results/handley_matches.tsv) with [Handley et al.](https://arxiv.org/pdf/2612.06266). Two other companions moved up across the lower mass cut. We refitted all seven systems using radial velocities, Gaia DR4 transit astrometry and an earlier Hipparcos position. The same measurements can contribute to more than one study.

| Host | Published mass | Fitted mass | Years | Axis in au | Eccentricity | Chance of passing |
|---|---:|---:|---:|---:|---:|---:|
| HD 142 | 11.08 | 7.89 | 19.05 | 7.62 | 0.219 | 0.5% |
| HD 62364 | 17.90 | 17.16 | 14.16 | 6.17 | 0.611 | >99.9% |
| HD 72659 | 12.82 | 18.01 | 87.41 | 20.14 | 0.106 | 41.1% |
| HD 156279 | 10.09 | 10.86 | 13.01 | 5.48 | 0.253 | 98.2% |
| HD 204313 | 15.23 | 2.77 | 35.44 | 10.88 | 0.195 | <0.1% |
| HD 169830 | 7.11 | 13.00 | 5.01 | 3.29 | 0.242 | >99.9% inner |
| HD 183263 | 9.31 | 10.62 | 14.11 | 6.17 | 0.020 | 90.3% |

Masses are in Jupiter units. The fitted columns are marginal medians. Passing requires the mass and semimajor axis cuts on the same draw. HD 169830 c is an addition to the inner group at 2 to below 5 au. The last column uses the companion cuts only. See [independent.tsv](results/independent.tsv) for intervals and [sensitivity.tsv](results/sensitivity.tsv) for the reference and alternative priors. Use the `gaps` fit for HD 72659 and `joint` for the others. [Assignment probabilities](results/assigned.tsv) use a separate resampling and fresh stellar mass draws, giving small numerical differences. For very small fractions the precise number of tail draws is unreliable.

### What drives the changes?

* **HD 142.** The resolved stellar secondary contributes a measurable acceleration. [Gaia astrometry of B](results/secondary_acceleration.tsv) gives 0.081 ± 0.014 milliarcseconds per year squared toward A and −0.007 ± 0.018 across that direction. Omitting this star gives a 28.19-year planetary orbit with a mass of 11.02 Jupiter masses and about 81% probability of passing. Accounting for the stellar orbit reduces that probability to 0.5%. Decreasing the relative radial speed of the pair by 0.8 km/s gives about 2%. Additional weighting by the secondary’s own astrometry leaves the reference result almost unchanged. The numerical values depend on the assumed instantaneous relative velocity, the stellar masses and the prior on separation.
* **HD 62364 and HD 156279.** The eccentricities are quite different even though their periods are similar. For HD 62364 we use the approximately 14-year companion, conditional on a single long orbit. For HD 156279 the recovered value of 10.86 Jupiter masses is close to the 10.75 ± 0.40 estimate in [Handley et al.](https://arxiv.org/pdf/2612.06266). The [host-mass check](results/host_scale.tsv) below shows why a systematic shift in stellar mass could affect the second case.
* **HD 72659.** We tested the 91 [HARPS-N velocities](inputs/harps_n.tsv) separately before using them in the reported fit. [The forecast](results/gaps_prediction.tsv) from the earlier instruments predicts the mean change from the first to last group of 22 visits well. The [fit including HARPS-N](results/sensitivity.tsv) still has a central 68% period range of 58–129 years. The [50.83-year solution](https://arxiv.org/pdf/2603.01808) and the [97.1-year solution](https://arxiv.org/pdf/2507.19063) lose only 0.44 and 1.50 in log likelihood when their masses and periods are fixed. The remaining elements are fitted again. Lowering the prior upper limit from 329 to 120 years increases the chance of meeting the two cuts from 41% to 52%. Tilting the prior toward longer periods by a factor proportional to the square root of period reduces it to about 35%.
* **HD 204313.** Fixing the period at 20.06 years [costs 0.96 in log likelihood](results/profiles.tsv), while also requiring 15.23 Jupiter masses costs 16.41. [Varying the host mass](results/stellar_profile.tsv) with a Gaussian penalty reduces the second value to 14.17. These are local profile comparisons within the specified model. The adopted outer signal is poorly constrained. We make no discovery claim.
* **HD 169830 and HD 183263.** The adopted masses for the hosts are 1.407 ± 0.043 and 1.171 ± 0.046 solar masses. The first is close to the upper stellar cut. The second system has a companion very close to the 10 Jupiter-mass cut. We kept all distinct velocities, including the largest residual. We tested one unusually noisy measurement at an unknown time and [averaged repeated visits on each local night](results/assigned_nightly.tsv) in a separate check.

### HD 183263 c and individual velocities

For HD 183263 c the [first attempt to reweight the orbit samples](results/visit_check.tsv) concentrates too much weight on too few points. For example, allowing one measurement an extra 75 m/s of noise leaves an effective size of 170 out of 16,384 with individual visits. The apparent 94.7% membership under that approximation is unreliable.

The [direct integrations](results/visit_refit.tsv) allow an extra 15 or 75 m/s at an unknown observation. In four calculations using every visit, the effective sample sizes exceed 37,000 out of 131,072. They give 91.4–91.6% membership at the reference stellar mass and 44.2–44.8% when we lower the host mean by 10%. The fitted mass medians are 10.65–10.66 Jupiter masses. These direct results replace the unstable reweighting for the noise check. The table at the top of this page keeps the original model with instrument-specific scatter.

Using the 295 instrument-night averages in place of 350 individual velocities gives 89.8–90.1% at the reference mass and 40.9–41.3% after the 10% reduction. All eight calculations identify the same [HIRES visit](inputs/entry_velocities.tsv) at JD 2453546.954722 as most likely to need the extra scatter. Its probability is 97.6–99.1% under this particular one-visit model. This does not diagnose an instrumental fault. The observation stays in the data.

### Numerical stability of HD 72659

The [direct importance integrals](results/importance.tsv) with HARPS-N had 524,288 proposals per run. One sampled orbit carried 16.7% of the weight in the second run. The resulting estimate of membership changed from about 40% to 33%. We archived that calculation, retained the original priors and generated four [annealed integrations](results/bridge.tsv) per instrument set. With HARPS-N the four estimates range from 39.5% to 42.4%. Their median periods range from 85 to 89 years. The adopted samples pool the four endpoints equally. The spread across runs is a numerical check. It does not span the uncertainty in the period or velocity model.

## What if the stellar mass changes?

The [analytic test](results/host_scale.tsv) holds the fitted reflex orbit fixed and changes the stellar mass distribution used in the conversion. For each orbit draw we solve for the **host masses at which the companion crosses each cut**, then integrate the adopted Gaussian between those values. This includes the dependence of the total semimajor axis on the same stellar mass. The columns shift the means while retaining their absolute uncertainties. These changes are illustrative. A shift of 10% can exceed a star’s reported error by several standard deviations.

| Chance of passing the companion cuts | Stellar mass −10% | Reference | Stellar mass +10% |
|---|---:|---:|---:|
| HD 156279 c | 61.9% | 98.2% | >99.9% |
| HD 169830 c, inner | >99.9% | >99.9% | >99.9% |
| HD 183263 c | 41.7% | 90.2% | 99.7% |

The probability for HD 169830 c drops to 43.9% when we also require the host to be in 0.6–1.4 solar masses. For HD 183263 c the published radius, period and companion mass medians imply a host near 1.05 solar masses. Its companion has about 42% probability of passing if we substitute that scale. Rounded marginal medians need not describe one orbit. We use this construction only as a sensitivity check.

## How much does the eccentricity contrast move?

Take the inner mean eccentricity minus the outer mean. In the [published data](../../selection/results/cui_orbits.tsv) the original means are 0.506 and 0.290, giving 0.216. Keep the eight published inner companions fixed and [redraw the seven fitted orbits](results/migration.tsv) with their stellar masses. The expected group sizes can be fractional. The ranges are the central 95% over 131,072 assignments.

| Treatment of the two additions | Inner count | Outer count | Mean difference | Central 95% |
|---|---:|---:|---:|---:|
| Neither added | 8.00 | 2.40 | 0.109 | 0.062–0.214 |
| Both allowed | 9.00 | 3.30 | 0.184 | 0.044–0.252 |
| Require the central stellar mass to pass | 8.00 | 3.30 | 0.213 | 0.074–0.282 |
| Require each stellar mass draw to pass | 8.44 | 3.30 | 0.200 | 0.050–0.278 |

The stellar cuts here apply to the two possible additions. Applying them to all seven refitted hosts gives 0.200 as well. In the last row, removing HD 183263 lowers the difference to 0.096 and removing HD 62364 raises it to 0.345. [Summing the assignment probabilities](results/host_contrast.tsv) with the stellar means of all seven systems shifted down or up by 10% gives 0.104 or 0.222, respectively. This calculation leaves the eight inner reference systems unchanged.

The intervals describe a conditional comparison among these systems. The analysis omits uncertainties in the other eight orbits, untested changes in membership elsewhere in the survey, and the missing record of selection and follow-up. A positive contrast in these draws cannot establish a population trend. See the [full survey audit](../../selection/cui.md) and the [stellar-mass analysis of the Gaia peak](../../selection/README.md).

## Observing priorities

The [combined ranking](results/priorities.tsv) compares all ten systems for 15 pairs of time separation and noise level. For two measurements on the same instrument on 15 January 2027 and 2032 with 6 m/s of independent noise each, the two leading targets are as follows.

| Companion | Present uncertainty in eccentricity | Expected with two visits | Absolute decrease | Fractional decrease |
|---|---:|---:|---:|---:|
| HD 72659 c | 0.1103 | 0.0925 | 0.0178 | 16.2% |
| HD 68988 c | 0.0348 | 0.0197 | 0.0151 | 43.4% |

**Choose [HD 68988 c](../README.md) for a more reliable fractional gain.** Changing the eccentricity and period priors gives absolute decreases of 0.0150–0.0152 in the reference activity model. [Testing on a separate integration](results/forecast_check.tsv) gives 0.0149–0.0154. Across 32 timing shifts of up to 35 days per visit the expected fractional gains are 39–44%. Activity, stellar variability and instrument changes remain practical uncertainties.

**HD 72659 c can lead in absolute improvement.** Testing on one run after training on the other three gives decreases of 0.009–0.028. A prior favouring lower eccentricity gives 0.0125. A density proportional to twice the eccentricity gives 0.0346. Rejecting radial overlap with the inner planet gives 0.0137. This last check is a geometric screen and leaves dynamical stability open. Omitting HARPS-N gives 0.0119. Thus the lead of about 0.003 in the reference calculation is sensitive to the sampling and model choices.

**Increasing the number of simulated orbits reverses the absolute ranking.** The [larger integrations](results/deeper_bridge.tsv) use the same data and model, with twice as many particles per run and more update steps. Their [forecast](results/deeper_forecast.tsv) for HD 72659 c gives a reduction of 0.0137 (13.1%). Pooling all 98,304 particles in proportion to the size of each run gives 0.01505, effectively tied with 0.01509 for HD 68988 c. Only 2.1% of the larger sample has eccentricity above 0.4, compared with 2.9% of the original set. The wide-group probabilities are much more stable, 40.4% and 41.1% when we integrate over the stellar uncertainty. These numbers describe numerical sensitivity under the same orbit assumptions.

The [separate risk calculation](results/prediction_loss.tsv) uses expected squared error for log period, log companion mass and membership in the wide group. For HD 72659 c the same two visits reduce those losses by 26.6%, 20.3% and 7.8%, respectively. These changes use squared error. The eccentricity comparison above takes the square root after averaging the future variance.

The [methods](inventory_methods.md) give all sources, retained observations, priors and numerical limitations. Credit the velocity teams, [ESA/Gaia/DPAC](https://www.cosmos.esa.int/web/gaia-users/credits), [AIP](https://gaia.aip.de/), [Brandt](https://arxiv.org/abs/2105.11662), [OpenOrbit](https://arxiv.org/pdf/2612.30798), [Cui et al.](https://arxiv.org/pdf/2603.01808) and [Handley et al.](https://arxiv.org/pdf/2612.06266).

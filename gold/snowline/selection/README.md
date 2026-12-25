# Does the Gaia DR4 concentration follow the snow line?

**The detected period peak stays near 1,400 days across 0.6–1.4 solar masses. Its location moves much less than the nominal snow line.** The selected catalogues alone cannot say where planets preferentially formed. Gaia’s ability to measure an orbit changes across exactly this range of periods.

In a parent list of 339,385 nearby stars, the observed count near the line is 204. Reassigning measured periods among similar detections predicts 207. With the full population in the fit, we find no reliable evidence that the peak follows stellar mass linearly. Selection and limited sensitivity leave a weaker component unresolved.

[Read the illustrated report](output/pdf/Snowline_selection_EN.pdf) · [Reproduce the calculations](REPRODUCE.md) · [Open the result tables](results/) · [See the original study](https://github.com/phillippro/Gaia-DR4/tree/90359cd1e0169e15730e90cedb4ce2149b37d736/gold/snowline)

## How the peak changes

The reference model sets the orbital radius in au to 2.7 times the host mass in solar units. Kepler’s law then gives a period approximately proportional to stellar mass. At a fixed period the corresponding orbital radius instead grows approximately as the cube root of stellar mass. We estimate the mode after smoothing log period with a Gaussian of width 0.1125 dex, corresponding to 0.075 dex in radius. All three rows require fitted companion masses from 5 to below 20 Jupiter masses under a dark-companion assumption.

| Selection | Hosts | 0.6 to <0.8 | 0.8 to <1.0 | 1.0 to 1.4 | High / low, 95% host interval |
|---|---:|---:|---:|---:|---:|
| [Original screened OpenOrbit](../host_mass/README.md) | 461 | 1,377 d | 1,406 d | 1,413 d | 1.026 (0.946–1.102) |
| [Nearby OpenOrbit](results/volume_scaling.tsv) | 448 | 1,396 d | 1,426 d | 1,348 d | 0.966 (0.876–1.063) |
| [Nearby Gaia NSS](results/volume_nss_scaling.tsv) | 837 | 1,468 d | 1,561 d | 1,522 d | 1.037 (0.973–1.102) |

The original and nearby OpenOrbit samples would have ratios of **1.581 and 1.622** if every orbit lay on the reference line before selection. Fitting the detected peak as a power of stellar mass with a free intercept gives exponents [0.355 (0.247–0.454)](results/apparent_scaling.tsv) and [0.275 (0.162–0.403)](results/volume_scaling.tsv), respectively. A fixed period corresponds to about 1/3, the reference line to 1. The intervals describe host resampling. They omit uncertainty in the selection model.

The 108 nearest OpenOrbit detections, out to 100 pc, give 1.19 (0.74–1.79). The 169 nearby detections restricted to [10–20 Jupiter masses](results/heavy_observed.tsv) give 1.26 (0.73–2.18). Both smaller samples permit the nominal shift. The 371 heavier Gaia NSS detections give 0.98 (0.89–1.13) against a nominal ratio of 1.64. Of these, 150 are also in the heavier nearby OpenOrbit list. The catalogues use many of the same Gaia scans.

Among the 448 nearby stars, [204 lie within ±0.075 dex of the nominal line](results/volume_census.tsv). [Permuting periods](results/local_shuffle.tsv) within distance and companion-mass groups gives an expectation of 206.8. The observed low-, middle- and high-mass counts are 78, 86 and 40. None shows a clear excess over its corresponding shuffled expectation of 82.63, 81.95 and 42.25.

## What was searched

* **Original list.** We retained the project’s screening, zero OpenOrbit warnings, working-list mass convention and 500 pc limit. The exact population exposed to those external screens is unknown. Tests on these 461 observing schedules condition on the detections.
* **Nearby census.** We selected stars across all 12 base sky cells before looking up their OpenOrbit outcomes. We used measured parallax ≥5 mas at signal-to-noise ≥10, 6 ≤ G < 15, 0.3 ≤ BP−RP < 2.1 and a colour tolerance of 0.15 mag about the dwarf sequence. We estimated stellar mass photometrically and used the bias-corrected OpenOrbit mass functions. These cuts define a reproducible population with a nominal 200 pc boundary. Missing astrometry, unresolved companions, extinction and measurement errors can affect membership.
* **Full release.** We checked all 4,141,690 source IDs in the [OpenOrbit v2.4 release](https://caltech.app.box.com/s/m90be6hpsjypknrwswkfvw2npiqfotc3) described by [El-Badry et al.](https://arxiv.org/pdf/2612.30798). Among 339,385 eligible Gaia sources, 310,657 have no catalogue entry, 28,728 have one and 26,404 have one with zero warning bits. A total of 448 pass both the warning and companion-mass cuts. This is a catalogue yield of 13.2 per 10,000 stars.
* **Shared data.** There are 300 stars in both OpenOrbit lists. For the same nearby parent list we applied the companion limits and a significance threshold of five to Gaia astrometry-only orbital solutions. The two pipelines share Gaia data. We compare their results without multiplying their likelihoods or counting duplicate hosts twice.

| Nearby outcome | Stars | Per 10,000 eligible stars |
|---|---:|---:|
| Both | 412 | 12.14 |
| OpenOrbit only | 36 | 1.06 |
| Gaia NSS only | 425 | 12.52 |
| Neither passes these cuts | 338,512 | 9,974.28 |

[Measured joint frequencies](results/volume_nss_probabilities.tsv) include mass and distance strata and sensitivity to leaving out each sky region. Among 412 shared hosts, [338 periods agree within 5% and 411 within 20%](results/volume_nss_agreement.tsv). The measured overlap does not give completeness at a specified true orbit. Only the OpenOrbit injection response is calibrated here. [Sahlmann et al., §6.1](https://arxiv.org/pdf/2612.02820) describe limitations in reproducing the complete Gaia exoplanet selection.

## Checks on the orbits

We independently refitted 1,168 distinct Gaia time series around the two mass boundaries. All retained-transit counts matched. A single fit changed catalogue admission, for a source below the primary lower mass limit. We kept the published selections and checked the sensitivity to [amplitude errors](results/precision_summary.tsv), [alternative stellar masses](results/volume_stellar_scaling.tsv), [the Gaia HR-diagram test](results/volume_screen_scaling.tsv) and [entries and exits under orbital uncertainty](results/volume_orbit_scaling.tsv). For each selected host we retained 4,096 orbit draws across two independently seeded integrations of 2,048 draws each. The [physical integration](volume_protocol.md#details-of-the-epoch-integration) averages over orbit parameters under explicit dark and luminous models.

The [Hipparcos comparison](baseline.md) uses the calibrated [Hipparcos–Gaia position difference](https://arxiv.org/abs/2105.11662) and 6,839 earlier scans for 57 of 609 unique hosts. After updating matched hosts the ratios from physical orbit draws change by [less than 0.01](results/baseline_scaling.tsv) in both samples. The only original point estimate beyond 5 au, HIP 109601, has an unstable formal significance. Its single-dark-companion probability of lying in both 5–20 au and 5–20 Jupiter masses changes from 57% to 30% with the reference historical update and ranges from 7% to 46% for other frame errors. This candidate cannot establish an outer population. The [Cui et al. study](https://arxiv.org/abs/2603.01808) extends to 20 au. Even the longest injection here reaches less than 9 au.


We checked 24,149 [Gaia radial velocities](velocity.md) for 607 hosts. The [review list](results/velocity_review.tsv) has two sources with split spectral lines and nine distinct systems with discrepant velocities, one shared between the samples. Removing the flagged systems gives [1.026 (0.946–1.104) for 457 original and 0.976 (0.891–1.075) for 440 nearby stars](results/velocity_omissions.tsv). We also reweighted the fixed-membership orbits by the velocity likelihood. The [median period ratios](results/velocity_trend.tsv) shift by about 0.001. The typical orbital signal of 0.15 km/s is much smaller than a typical single-visit error. These checks cannot certify a planetary nature.

## Gilbert et al. and the planet classes

We retrieved the three numerical tables in the [arXiv v1 source](https://arxiv.org/src/2612.37650v1) for [Gilbert et al.](https://arxiv.org/pdf/2612.37650). This extends the [earlier study](../eccentricity/README.md), which had ten printed examples. All 252 classified systems match both the GOLD working list and the Gaia planet candidate table. Of these, [169 have OpenOrbit solutions and 157 have no warnings](results/gilbert_matches.tsv). The published types use a joint posterior region in mass and eccentricity. We retained those labels throughout.

We used the paper’s median companion masses with the GOLD periods and working-list stellar masses. Among 162 in the primary mass range, [80 lie in the central band, compared with 79.3 expected](results/gilbert_periods.tsv) after shuffling periods within class and distance group. The class counts are 27 of 53 giant candidates (29.7 expected) and 53 of 109 super-giants (49.6 expected). There are only one and four respectively in the highest stellar bin. That leaves too few for a separate high-to-low ratio by class. Replacing the GOLD periods with OpenOrbit periods on the same 102 unflagged matches gives 57 central systems in both calculations.

The [model sensitivity analysis](gilbert.md) imposes the published conditional **means** from Tables 3 and 4 on two alternative eccentricity distributions over the injected range. This differs from the paper’s full hierarchical analysis. Individual posterior samples are unavailable in the source files. We also test a host-dependent decline in companion mass motivated by [Chachan, Blunt & Fortney](https://arxiv.org/abs/2612.33023).


## What selection does to a moving peak

For the original list we ran [177,024 blind fits](results/trial_counts.tsv), including paired empty controls. The [injections](protocol.md) cover periods of 100–8,000 days and dark-companion masses of 2–50 Jupiter masses. We report success rates below for true 5–20 Jupiter-mass companions. Success requires a catalogue fit, zero warnings, a fitted mass in our interval and a period within 5% of the injected value. The central band spans ±0.075 dex about 2.7 times the host mass in au. The outer band runs from +0.075 to +0.225 dex. We weight each trial by its area in log period and log companion mass.

| [Share of accurate recoveries](results/loss_steps.tsv) | 0.6 to <0.8 | 0.8 to <1.0 | 1.0 to 1.4 |
|---|---:|---:|---:|
| Centre, synthetic noise | 58.5% | 44.0% | 17.0% |
| Outer, synthetic noise | 21.0% | 5.6% | 0.61% |
| Centre, resampled residuals | 61.7% | 50.5% | 21.5% |
| Outer, resampled residuals | 25.3% | 7.0% | 0.64% |

In the highest stellar group, 49 of 728 outer signals with synthetic noise survived the fitted cuts. Of these, 33 landed **inside** the central band and only six recovered the period to within 5%. The raw counts here precede the area weighting. The strong asymmetry means a deficit beyond the line is difficult to interpret.

With the same cut on **fitted** mass, a population drawn entirely from a Gaussian peak at the nominal line (width 0.075 dex in radius) has an [expected detected ratio](results/peak_recovery.tsv) of 1.321. A fivefold peak on a log-flat background gives 1.262, a twofold peak gives 1.164 and a log-flat population gives 0.986. The [apparent exponents](results/simulated_drift.tsv) are 0.753, 0.686, 0.566 and 0.323 respectively. These are forward predictions conditional on the original schedules and detection counts. The selected stars themselves are unusually favourable for finding orbits.

### Does the search recover an injected slope?

We [searched 4,036 shapes](protocol.md#population-comparison-in-detail) and applied the complete search to each of 4,096 simulated catalogues per setting. The best model on the original data has a radius proportional to stellar mass to the 2/3 power. Its advantage in twice the log likelihood over a fixed period is [2.19, below the simulated threshold of 4.60](results/adequacy.tsv). The best linear law trails the fixed period. Changing the distribution of true companion masses can [change which exponent wins](results/model_fit.tsv).

In two [sky tests](results/power.tsv), the search both detected movement and identified the exact input exponent for 81–84% of fivefold linear peaks but only 13–22% of twofold peaks. Separate orbit draws on the same stars gave unstable thresholds. The [worst false-alarm rate](results/fold_rotation.tsv) for the linear test varied from 0.5% to 26% across six assignments of training, calibration and validation blocks. Even [more conservative calibration](results/guard_summary.tsv) left a 12.4% maximum in the original split. We therefore report simulation checks alongside every comparison and assign no discovery significance.

We also [fixed the measured period histogram](results/conditional_adequacy.tsv) within each half of the sensitivity distribution, along with the stellar group sizes. This removes any multiplicative bias in a period bin shared across all three masses. It discards information about a common concentration. For the original schedules, **a twofold peak at the nominal line passes all five [pointwise checks](results/compatibility.tsv), a fivefold peak fails all five, and a threefold peak is sensitive to the assumptions**. The measured loss in twice the log likelihood at fivefold is 23.27 against a threshold of 10.81 for synthetic noise. Across designs the worst false rejection rates under that hypothesis range from 2.6% to 6.8%. These checks apply to a 0.075 dex Gaussian with four alternative smooth backgrounds. They do not provide a general limit on peak amplitude.


## Recovery on a counted population

We drew 128 stars at random in each of twelve cells formed by stellar mass, measured distance and sky half. We used 108,000 Gaia transits and kept 65 of 1,536 stars with short or missing series as zero recoveries. The [sampling design](volume_protocol.md) gives each star its share of all eligible sources in its cell. The simulations have 294,912 dark-companion evaluations and 221,184 near-twin evaluations including controls and the insufficient-series outcomes. Each noise comparison uses the same true orbits.

| Solar masses | Median observing span | Full revolution in outer band | Accurate outer recovery, 95% range | Accurate at fixed 1,814–3,045 days |
|---|---:|---:|---:|---:|
| 0.6 to <0.8 | 1,852 d | 44.1% | 20.98% (19.09–22.93%) | 6.04% |
| 0.8 to <1.0 | 1,854 d | 4.1% | 3.97% (3.17–4.81%) | 4.08% |
| 1.0 to 1.4 | 1,856 d | 0.0% | 0.18% (0.08–0.31%) | 1.63% |

The [time spans](results/schedule_duration.tsv) use stars with at least thirteen visits. The other columns use every trial in its true-mass and period range. [Accuracy intervals](results/volume_efficiency_bootstrap.tsv) resample stars within the twelve cells. The log width of the [fixed-period window](results/time_window.tsv) equals that of the moving outer band. Changing only the window increases the high-mass recovery by [1.45 percentage points (1.07–1.88)](results/time_window_difference.tsv). At 1,200–1,400 days recovery is 55%, 47% and 35%. The moving window carries high-mass hosts to periods beyond a full measured revolution. Differences at fixed period still reflect signal amplitude, brightness, distance and measurement quality.

Of the 2,153 outer injections on higher-mass stars, [159 survive the cuts, 111 land inside the nominal central band and only 16 recover an accurate period](results/volume_transfer.tsv) with synthetic noise. With residual resampling the weighted recovery is 0.26%. In a separate check we added the same signals to the [unaltered measurements](results/intact_efficiency.tsv) of 1,323 sufficiently observed stars without a catalogue orbit. The outer accuracies are 20.35%, 4.87% and 0.49%. That last test conditions on non-detection. [Restoring measured proper motions](results/motion_recovery.tsv) in 23,184 otherwise identical fits changed eight admissions and no periods by over 5% among selected pairs.

### An excess compared with which population?

Compare each mass group to a [simulated population](results/local_prediction.tsv) with the observed number of detections. These predictions use synthetic noise and a distribution uniform in log companion mass. The ranges are the central 95% of 8,192 simulated surveys that also reweight entire schedules.

| Predicted detections near the nominal line | Low | Middle | High |
|---|---:|---:|---:|
| **Observed** | **78** | **86** | **40** |
| Uniform in log period | 57 (44–69) | 54 (42–66) | 32 (23–42) |
| Fivefold peak fixed at 1,400 days | 85 (71–98) | 87 (75–99) | 40 (30–51) |
| Twofold peak on the linear line | 76 (63–90) | 70 (58–83) | 43 (33–54) |
| Fivefold peak on the linear line | 100 (87–114) | 90 (78–102) | 58 (47–69) |

The lower two mass groups show a concentration relative to a log-flat period law. The highest group falls within the simulated range for that law. All three groups agree with the central counts from a common period peak. The injected 1,400-day model is an illustrative alternative. Fitting the **entire** period distribution still matters.

On the nearby stars the [linear gain](results/volume_adequacy.tsv) is 0.11 versus a threshold of 3.30 with synthetic noise. With visit residuals it is zero versus 5.26. The [two sky tests](results/volume_power.tsv) identify the correct slope and detect movement for 23–32% of twofold inputs and 86–91% of fivefold inputs. The worst linear false-alarm rates under the ten null cases are 3.4% and 4.8% in the two sky tests. On a single split of trials from the same stars they reach 9.7% with synthetic noise. In the [unaltered-data experiment](results/intact_adequacy.tsv) even the test of any peak against the four smooth alternatives falls below its threshold.

A specific twofold enhancement on a **log-flat** background predicts a [ratio of 1.159](results/volume_ratios.tsv). Only 8 of 4,096 simulated surveys have a ratio as low as the observed 0.966. A more flexible check [holds period totals fixed within each distance range](results/volume_compatibility.tsv) and profiles over four smooth backgrounds. It allows either a smooth law or a twofold enhancement at the nominal line. At the reference width the threefold and fivefold models exceed the simulated loss thresholds for both noise prescriptions. At fivefold, synthetic noise gives 29.48 versus 11.19 and resampled visits give 35.82 versus 11.10. The worst false rejection rates in the validation sets are 2.4% and 3.7%. These results concern a specific profile and a contamination-free simulation.

For [10–20 Jupiter masses](results/heavy_adequacy.tsv) the original candidate response favours fixed period. The nearby subset gives linear gains of 0.25 against 3.06 and 0.95 against 3.84. Across both selections, [7% to 14% of the apparent higher-mass companions](results/heavy_transfer.tsv) arise from other true masses in the log-flat simulations. In the separate radial comparison [none of 5,426 nearby injections wider than 5 au](results/wide_recovery.tsv) pass the cuts with an accurate period under either noise choice. The same true orbits enter both comparisons.


## Fitting the counts and orbits together

The [joint experiment](volume_protocol.md#checking-competing-explanations-in-the-same-likelihood) assigns every eligible star one of 29 outcomes. The first is missing the selection. The other 28 describe the measured period, fitted companion mass and eccentricity. We include near-equal stellar binaries, for which the centre of light moves much less than either star. The trial mass ratio is uniform from 0.96 to 1 and the brightness ratio is its fourth power. The unknown companion rates can differ by stellar mass. We compare three near-twin abundances among eligible stars, with 176 population shapes and the same nuisance grid in the simulations and data.

* [Original detections](results/joint_power.tsv). With 64,576 conditional templates including four possible fractions of selected twins, the linear gain is 1.08 against 5.65. The worst false alarm across the 40 calibration scenarios in validation is 11.5%. The mean held-out log score per detection for the linear law versus stationary alternatives shifts from [−0.0020 when withholding a sky half to +0.0067 when withholding one of twelve cells](results/joint_summary.tsv). This experiment fixes the number of detections.
* [Nearby parent list](results/volume_joint_adequacy.tsv). The linear gain is zero against 3.86 with synthetic noise and zero against 11.34 with resampled visits. The models favoured by the training responses predict 438 and 418 selected stars respectively on new injections, compared with 448 observed. The first favours a broad concentration with exponent 2/3 by just 0.69 in twice log likelihood above smooth. The second favours smooth. [In validation](results/volume_joint_power.tsv) the worst linear false-alarm rates are 3.8% and 0.1%. Detection rates for a twofold input with log-flat masses, uniform eccentricity and no twins are 66% and 10%. With the modified mass and eccentricity laws and 0.5% twins they drop to 19% and 0%. Limited power leaves room for a modest feature.
* [Prediction on the other sky half](results/volume_joint_holdouts.tsv). The table below sums natural log scores over both directions, subtracting the smooth score in the same held-out stars. All parameters were chosen using the training half. Positive values would favour the peak family. This is a different test from conditioning on the detected periods. The joint search restricts peak models to log-flat backgrounds, allows selection to act on the fitted mass and eccentricity, and must predict the number of detections.

| Noise | Fixed period | Fixed radius | Linear in host mass | Best moving family in training |
|---|---:|---:|---:|---:|
| Synthetic | −10.47 | −11.86 | −11.28 | −7.05 |
| Resampled visits | −10.67 | −11.45 | −9.92 | −10.29 |

These comparisons leave the normalization uncertain. With a [log-flat true population](results/volume_normalization.tsv) of 2–50 Jupiter masses, the inferred fraction of hosts in the lowest group changes from 1.11% to 0.36% under synthetic noise when the assumed twin abundance increases from zero to 0.5%. This latter scenario would already contribute 123 of the 181 selected objects. Withholding an entire mass group requires the extra assumption of a common rate for all three groups. Under that restriction a fixed radius improves on smooth, while a linear peak loses ground. The scores are diagnostic. The true abundance of planets and the fraction of impostors are not determined here.


## Using the Gaia measurements of individual stars

The [integrated likelihood](volume_protocol.md#details-of-the-epoch-integration) uses the actual astrometry of every selected star. At a proposed period, eccentricity and phase, we solve for the linear orbital and astrometric parameters, propagate their uncertainty, and account for the change of variables from the orbit on the sky to orientation and mass. This checks sensitivity to binning and orbital uncertainty. It uses the same stars as the other fits.

We ran two independent integrations per star at 8,192 proposals each, [repeating 22 of 609 stars](results/physical_refinement.tsv) at 65,536 per run after checking numerical stability. The smallest [effective number of dark-companion draws](results/physical_checks.tsv) was 328. The two fitted median periods differed by more than 5% on one original and two nearby stars. A narrow alternative period solution can still escape both integrations. The astrometry likelihood assumes the retained epochs, fixed uncertainties, a single orbit and either a dark companion or a specified luminous pair. We changed the simulated selection probabilities for the two noise tests.

The next table shows [out-of-sample log score differences](results/physical_predict.tsv), summed over two sky halves. Here the reference is the best stationary family (smooth, fixed period or fixed radius) **selected on the training half**. That choice can lose on the held-out half even to another stationary family. The preceding table always uses smooth as the reference. Here the reference can differ across folds. Scores from the two tables should be read separately.

| Observations | Noise | Smooth | Fixed period | Fixed radius | Linear | Any moving |
|---|---|---:|---:|---:|---:|---:|
| Original detections | Synthetic | −11.55 | +7.41 | −4.20 | +9.41 | +12.32 |
| Original detections | Resampled | −6.58 | +1.94 | −2.87 | +1.60 | +6.71 |
| Nearby census | Synthetic | −7.76 | −2.80 | −1.60 | −11.81 | −4.31 |
| Nearby census | Resampled | +9.79 | −2.18 | 0.00 | −10.37 | −7.74 |

The [full-data fits](results/physical_profiles.tsv) prefer a moving peak of slope 2/3 on the original sample, by 1.01 or 1.39 log units over a stationary peak. Nearby, the best family is fixed radius with synthetic noise and smooth with resampled visits. Withholding entire stellar groups under a shared companion rate gives linear differences of −36.42 and −39.57 nearby. The relative score for the original linear model with resampled visits changes sign between integration runs (+1.55 and −0.27). Both nearby linear scores remain negative in each run. These exploratory scores have no discovery calibration.

We also compared a specific enhancement on the nominal line to one at 1,400 days with the same width of 0.075 dex in radius, the same height, and a baseline uniform in log mass and log period. Under [all nine eccentricity choices](results/gilbert_models.tsv), a peak at 1,400 days predicts the two held-out sky halves better. On the nearby sample the linear deficit ranges from 1.7 to 9.8 log units at twofold strength and from 9.6 to 20.7 at fivefold strength, across both noise prescriptions. A rising smooth law beats both in 14 of the 18 comparisons with ten fixed shapes. Under all nine choices, [accurate outer recovery](results/gilbert_recovery.tsv) for nearby hosts of at least one solar mass stays below 0.30%. The reweightings use the same measurements and injections throughout.


### Separating the count and orbit scores

We repeated the [original conditional mixture fit](results/score_fits.tsv) on the **same 448 nearby detections**. The linear score relative to stationary alternatives changes to +0.21 and −11.96. Several things differ between the two selection designs, including the sample of stars, mass estimates and the selection response. The sign change between designs cannot be attributed to non-detections alone.

We also [split the full nearby prediction](results/score_cells.tsv), using exactly the same parameters for both terms. The count and orbit contributions are −2.78 and −9.03 for synthetic noise, +1.53 and −11.91 with resampled visits. We then refitted the entire nearby model after resampling the 1,536 injection stars within strata. The [linear prediction beat the stationary comparison](results/score_parts.tsv) in 19.8% of these 1,024 resamples for synthetic noise and 0.8% for resampled visits. The central ranges of the relative scores are −16.69 to +5.61 and −22.72 to −2.55. These [resamples](volume_protocol.md#separating-the-effect-of-counts-from-the-effect-of-the-orbit-measurements) quantify variation from the finite selection experiment. They keep the actual detections fixed and do not measure a probability that the physical law is true.

## How much depends on the width and the number of stellar binaries?

The [sensitivity checks](peak_stress.md) vary the width of a peak at 2.7 times the stellar mass, in au. They use both noise models, three eccentricity distributions and several fractions of near-equal stellar pairs. Each [proposed shape](results/peak_stress.tsv) can use any of four smooth backgrounds. A crossing means that the best-fitting background still loses to the full library by more than the calibrated cutoff. The test conditions on the six detected stellar counts and the period totals. The settings share data and simulations.

| Height and width in log radius | Original crossings | Nearby crossings |
|---|---:|---:|
| Smooth reference | 0/16 | 0/14 |
| Twofold, 0.045 dex | 0/16 | 1/14 |
| Twofold, 0.075 dex | 0/16 | 0/14 |
| Twofold, 0.120 dex | 0/16 | 0/14 |
| Fivefold, 0.045 dex | 16/16 | 14/14 |
| Fivefold, 0.075 dex | 12/16 | 14/14 |
| Fivefold, 0.120 dex | 0/16 | 8/14 |

A strong, narrow peak has difficulty reproducing the nearby data. At 0.120 dex, the fivefold model crosses in all six settings without stellar contamination and just one of six assuming 0.5% of eligible nearby stars are near twins. That assumption would supply [170–192 of 448 detections](results/peak_stress_shares.tsv) averaged over the injections under the two noise prescriptions. The fraction of twins required by the data is unknown.

The twofold and smooth models are much harder to distinguish here. For the single twofold crossing, using resampled residuals, uniform eccentricity and no twins nearby, the estimated worst validation rejection rate is 6.9%. Across all 210 settings it reaches [15.0% at a 5% nominal cutoff](results/peak_stress_checks.tsv). These tests cannot set a general upper limit on peak strength. They allow the smooth trend to change and fix the observed margins. The specific log-flat prediction of the mode ratio uses more of the period information and can disagree with that conditional test.

The [validation tails](mass_mix/results/envelopes.tsv) give a second check. In the nearby sample with a fivefold peak of width 0.075 dex, at most 35 of 2,048 validation surveys gave a score as poor as the actual data in any of 56 settings. Across all 840 tests, a simultaneous upper endpoint for the largest such tail is 3.1%. This accounts for finite simulation noise conditional on the response. It leaves systematics in that response unresolved.

## Can a common period peak and a snow-line peak coexist?

We allowed the two components to vary **independently in each stellar group** on top of a smooth background. We fit all 339,385 stars, including non-detections, in the same physical orbit model. The reference model already permits a peak at 1,400 days. An added peak at 2.7 times stellar mass in au changes the [held-out log score](mass_mix/results/predictions.tsv) as follows. Positive differences favour the extra component.

| Stellar mass in solar units | Synthetic noise | Resampled residuals |
|---|---:|---:|
| 0.6 to <0.8 | −0.659 | −0.010 |
| 0.8 to <1.0 | +0.102 | −0.025 |
| 1.0 to 1.4 | +0.001 | +0.002 |
| **Total** | **−0.556** | **−0.033** |

The differences stay below one log unit in magnitude under all 22 noise and model settings. [Removing each detection in turn](mass_mix/results/influence.tsv) leaves the sign negative throughout with synthetic noise. With resampled residuals, 65 of 448 removals change the sign, with a maximum gain of 0.22. The two predictions are close. There is no reliable gain from the additional peak. A [separate sensitivity analysis](mass_mix/README.md) checks the numerical solution and resamples all the observed stars and injection schedules.

We also tried [all 462 ways to split the 12 sky regions into two groups of six](mass_mix/README.md#spatial-validation). The extra peak improves predictions in 27.9% and 27.5% of the splits with synthetic noise and visit residuals. Matching the local star counts within each mass and distance group gives 23.6% and 23.2%. Letting each model choose the common period during training and withholding one region at a time also gives no consistent gain. These checks reuse stars and schedules. The percentages describe sensitivity to sky boundaries.

## Long-period controls

We keep the [Cui comparison](cui.md) separate. [Cui et al.](https://arxiv.org/pdf/2603.01808) report 55 orbits around 54 of 790 stars. Among 5–20 Jupiter-mass companions in their table, seven of the 18 periods at 2–5 au have an OpenOrbit match to within 5%. For the 18 at 5–20 au, four hosts have an OpenOrbit entry and none of those periods agrees to within 20%. Gaia astrometry alone gives seven entries and two agreements to 20%, both below significance five. Another planet in the same system can account for a period mismatch.

In the 10–20 Jupiter-mass subset the mean eccentricity at 2–5 au exceeds the outer mean by 0.216 across eight inner and five outer companions. Restricting to objects with quoted mass and radius intervals wholly inside both cuts leaves five and two. Their difference is 0.110, with a range from −0.17 to +0.39 when omitting single hosts. This is a precision-selected group. [Cui’s table](results/cui_orbits.tsv) does not supply a stellar denominator with per-target follow-up decisions.

The [California Legacy Survey](legacy.md) is an RV control with a median span of 21.5 years on 546 stars meeting our mass and gravity criteria. Its archived simulations have a 5% period match and pass the minimum-mass cut on 86.5%, 88.1% and 78.4% of trials just outside the nominal line. At 5–20 au, 6,898 of 12,852 trials pass, or 53.7%. We used the 1,000 trials per star in the [public files](https://github.com/leerosenthalj/CLSI/tree/689d49178f8cab5a0c8d5291035786423c530953). The [paper](https://arxiv.org/html/2105.11583) describes 3,000 per star.

At all radii, 0 of 142, 4 of 220 and 9 of 184 stars have candidates in the required projected mass range. Five candidates have projected mass 5–20 Jupiter masses and radius 5–20 au, with three also matching Cui periods. The small numbers and shared measurements preclude a separate measurement of all three peaks. We [fit individual orbits](../outer_orbits/README.md) for the one candidate with a projected mass of 10–20 in the wider box, one just outside it and a comparison star. The updated velocities and two astrometric epochs put HD 68988 c at about 15 Jupiter masses and the companion to HD 26161 near 40 Jupiter masses. A [separate study](../outer_orbits/output/pdf/Outer_orbits_EN.pdf) also checks the five wide orbits in the heavier Cui subset and [two possible additions](../outer_orbits/inventory/README.md) identified by matching [Handley et al.](https://arxiv.org/pdf/2612.06266). These targeted fits have no effect on any selection result.

## What the evidence supports

A peak in the observed period distribution is present in all three stellar groups. The data do not establish that an intrinsic peak scales with stellar mass like the nominal snow line. The strongest obstacles are the rapid decline in period recovery, the presence of stellar companions and the poor recovery of known weak signals. Even a model that predicted the selected stars well would need a separate connection to the disk temperature and accretion history during planet formation.

The nearby denominator, models of dark companions and luminous pairs, withheld regions and simulations address different parts of this problem. Their shared stars and epochs prevent treating their results as independent significance tests. A full prediction of Gaia NSS and OpenOrbit co-selection also requires the complete NSS search, model ranking and input flags. We measured catalogue overlap and simulated the public OpenOrbit procedure. The [reproduction guide](REPRODUCE.md) distinguishes those operations and identifies the data, code versions, numerical checks and limitations.

Credit [ESA/Gaia/DPAC](https://www.cosmos.esa.int/web/gaia-users/credits), [OpenOrbit](https://arxiv.org/pdf/2612.30798), [Gilbert et al.](https://arxiv.org/pdf/2612.37650), [Cui et al.](https://arxiv.org/pdf/2603.01808), [Rosenthal et al.](https://arxiv.org/abs/2105.11583), [Brandt](https://arxiv.org/abs/2105.11662), the [AIP archive](https://gaia.aip.de/) and the [Gaia-DR4 project](https://github.com/phillippro/Gaia-DR4).

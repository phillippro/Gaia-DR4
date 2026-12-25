# Testing the 82-day feature in 2M1510 B

[Survey](README.md) · [Methods](METHODS.md) · [Tables](TABLES.md) · [Offline explorer](results/explorer.html)

**The 82-day feature warrants follow-up. The available observations do not establish a satellite.** The period recurs under several calibrations, including a joint fit to both Gaia sources. Correlations between visits, competing frequencies and three independent velocities all weaken the interpretation as orbital motion.

The target is **2MASS J15104761−2818234**, Gaia DR4 `6212595980924278144`. [Triaud et al. (2020)](https://arxiv.org/pdf/2001.07175#page=3) call this wide tertiary B. Under the A, B, C convention it is C. The eclipsing brown dwarfs share the other Gaia ID, `6212595980928732032`, 6.765 arcseconds away. The proposed [polar circumbinary planet](https://pmc.ncbi.nlm.nih.gov/articles/PMC12002110/) concerns that inner binary.

![The 82-day feature, comparison-star corrections, time splits and radial velocity check](results/wide_component.png)

## What Gaia measures

Gaia supplies 85 selected single-peak visits, made up of 739 accepted CCD observations over 1,830 days. The visits occupy 32 groups for the seven-day resampling. Each visit measures a displacement in one scan direction.

* The unrestricted circular search favours a 1.37523-day wave with a 0.985 mas semimajor axis. This is far too large for the satellite scale at that period.
* The amplitude-limited search instead peaks on the 82.073-day grid point. Local refinement gives 82.267 days and 0.650 mas. The baseline RMS falls from 0.676 to 0.593 mas. At 27.365 mas parallax, a dark companion around a 41.79 Jupiter mass host would require about **8.93 Jupiter masses**, a mass ratio of 0.21 and a velocity semiamplitude of 3.01 km/s. Such a large ratio also raises a binary interpretation.
* In simulations conditional on the local circular signal, the central 95% range for the period under grouped resampling is 81.60–82.77 days. This narrow interval omits uncertainty over which peak, if any, is physical. See [conditional simulations](results/conditional.csv).
* The limited maxima from 9,999 trials yield single-target false-alarm probabilities of **3.81% grouped and 3.64% independent Gaussian**. For the seven benchmarks they are **3.99% and 10.76%**. Across all 93 eligible sources they are 100% and 87.70% using the common maximum or 97.47% and 96.92% using within-source ranks. These larger corrections include noisier and less certain hosts. The seven-source result by itself also falls short.

## Does calibration resolve the ambiguity?

The values below use a separate, higher precision simulation of all seven benchmarks. Each row uses a complete search over periods and targets. The adjusted columns allow a choice among four reductions by their smallest tail probability. The last column also incorporates uncertainty in visit correlations and noise scale. That column is a posterior predictive check and has a different interpretation from a false-alarm rate.

| Reduction | Grouped | Gaussian | Adjusted grouped | Adjusted Gaussian | Adjusted correlated |
|---|---:|---:|---:|---:|---:|
| Nominal | 3.696% | 10.745% | 9.685% | 16.546% | 55.23% |
| Instrument terms | 0.122% | 3.556% | 0.365% | 5.775% | 23.24% |
| Field correction | 0.775% | 0.633% | 2.210% | 1.068% | 21.03% |
| Field and instrument | 0.237% | 0.590% | 0.700% | 0.998% | 17.88% |

The combined correction gives the closest approach to the 1% criterion. The Gaussian value 0.998% is indistinguishable from 1% at the simulation precision, about 0.03 percentage points with 99,999 draws. Taking the largest raw score across reductions instead gives 1.061% and 1.124%. In 19,999 correlated draws the nominal seven-source tail is 34.32% and the combined correction gives 8.92% even before adjustment for reduction choice. See [paired model results](results/paired_models.csv), [correlated simulations](results/predictive_models.csv) and [covariance weights](results/predictive_noise.csv).

![Time dependence of fitted displacements and sensitivity to correlated errors](results/visit_correlations.png)

## Checks that favour a real feature

1. All five tested comparison ensembles, including three disjoint groups of 16, retain a peak near 82 days in both field-corrected reductions. Of 128 further overlapping random sets, 110 recover it with the field correction and 127 with the combined correction. These choices test the choice of references, using the same target observations. [Ensemble fits](results/reference_fits.csv) and [random subsets](results/reference_draws.csv) record the alternatives.
2. None of the initial 16 comparison sources gives as large a field-corrected score, including when those stars are searched across the grid. A small local control sample cannot measure a 1% tail precisely.
3. The [joint astrometric fits](results/pair_checks.csv) use 83 visits of the eclipsing source matched to B. All five combinations of shared parallax, drift, reference orbit, scan terms and same-visit correlations retain the 82.07-day grid maximum. The free local semimajor axes range from 0.646 to 0.703 mas. Even the smallest single-target grouped and Gaussian probabilities in these joint tests are 2.48% and 2.53%.
4. Gaia G and RP show no comparable periodic flux change. The grouped fixed-frequency probabilities are 81.27% and 35.29%, respectively. The lack of a photometric counterpart alone cannot resolve the orbital hypothesis.

## Checks that weaken the orbital interpretation

* **Sampling and instrument.** The improvement Δχ² at 82.27 days falls from 16.84 to 7.97 when third and fifth scan-angle harmonics are fitted. Fitting the 1.375-day term first leaves Δχ² of only 4.08. The mathematical overlap with the scan harmonics reaches a canonical correlation of 0.84. Several waves can explain much of the same data. [Projection tests](results/aliases.csv)
* **Prediction.** With each of five time intervals held out in turn, an independent period search on the remaining visits selects approximately 82 days in 2/5 nominal, 4/5 instrumental, 4/5 field and 2/5 combined fits. Every final-interval holdout selects about 160–163 days. Some forecasts are worse than the baseline, and the held-out scores vary strongly with the omitted interval. [Blind splits](results/paired_folds.csv)
* **Competing modes.** For the nominal data a circular solution at 160.90 days gains 13.72 in χ². Allowing eccentricity can strengthen either mode. The nominal 81.69 and 160.00 day eccentric optima both reach the imposed e = 0.9 boundary. The local fits do not determine a unique period or eccentricity. [Harmonics](results/harmonics.csv) and [mode comparisons](results/mode_comparison.csv)

## Independent velocity test

The [three Keck/NIRSPEC measurements](nirspec.csv) of the wide source in [Triaud et al., Supplementary Table 3](https://arxiv.org/pdf/2001.07175#page=33) span only **0.8 km/s**. The nominal Gaia orbit predicts a **4.0 km/s** span at those dates. Fitting only the zero point gives χ² = 0.56 for a constant and 9.63 or 12.63 for the two possible orbital node signs. The observations are sparse. An additional 1 km/s jitter reduces the two orbital values to 4.54 and 5.69.

Allowing uncertainty in the local circular Gaia fit, the velocity likelihood relative to a constant is 0.31 for a uniform mass prior or 0.46 for a log-uniform prior. The probabilities of obtaining velocities at least this quiet are about 7.4% and 11.2%. [Fixed-orbit predictions](results/rv_fixed.csv) and [velocity averages](results/rv_predictive.csv)

Across the **full 1–300 day range**, the joint likelihood averaged over circular orbits relative to the baseline is 0.32–0.74 with the adopted transit errors. With their overall scale free, the largest ratio is 1.93. Eccentric orbits reach 2.08. Allowing correlation among visits brings the circular ratios to **0.28–0.96** over the two tested reductions and mass and noise priors. These are weak or adverse odds for a new companion under the specified models. They are conditional on looking at this star. See [circular](results/integrated.csv), [eccentric](results/integrated_eccentric.csv) and [correlated](results/correlation.csv) calculations.

## An eccentric 82-day fit

The mass-limited [grid of 13 orbital shapes](results/eccentric_grid.csv) gives a higher peak at 82.073 days, e = 0.6 and mean anomaly 0.75 cycles at J2017.5. Its 0.777 mas orbital scale would require a dark secondary of 10.98 Jupiter masses under the adopted host mass. These grid parameters do not measure eccentricity precisely. Finer, local fits also favour much more eccentric solutions in other modes.

| Choice of trials in the short search | Grouped | Gaussian |
|---|---:|---:|
| One fixed shape and this source, searching all periods | 0.14% | 0.30% |
| All shapes and periods for this source | 0.40% | 0.85% |
| Seven benchmarks, maximum score | 0.40% | 2.11% |
| Seven benchmarks, minimum within-source rank | 2.71% | 5.83% |

These [comparisons](results/eccentric.csv) explain why the small individual probability deserves attention but cannot establish a new companion. Once we allow uncertainty in shared errors, the [posterior predictive tail area](results/eccentric_predictive.csv) is **12.69%** for 2M1510 B alone and **16.36%** across seven benchmarks. Those figures are conditional on the adopted covariance prior. They use a different calibration from the grouped and Gaussian columns above.

The eccentric grid winner predicts a velocity span of **5.81 km/s** at the three Keck epochs. Its best sign gives χ² = 18.04, the other 21.31, against 0.56 for a constant. The best sign still gives χ² = 8.56 after adding 1 km/s of jitter in quadrature. All 13 best period fits, including the circular grid solution, fit the reported velocities less well than a constant at either sign. These checks use the same measured velocities repeatedly. [Velocity predictions](results/eccentric_velocities.csv)

Integrating over the full 1–300 day orbital prior, including uncertainty in eccentricity and correlated visit errors, tests whether other orbits fit the joint data. Across the four reductions and the mass and eccentricity priors the Gaia plus Keck marginal likelihood ratio is **0.31–0.73** for a fixed transit error scale and **0.36–1.03** with that scale integrated out. The most favourable value, 1.033 ± 0.022, uses field and instrument corrections, a uniform mass prior and the low-eccentricity prior. The uncertainty is the Monte Carlo standard error. The nominal reduction alone gives ratios of 0.31–0.76. None offers persuasive support for a companion. [Full covariance and prior comparison](results/eccentric_joint.csv)

A further [joint search](results/resolved.csv) fitting the other Gaia source with its own astrometry and a shared parallax keeps the circular maximum at 82.07 days. Counting all three period windows for 91 targets gives false-alarm probabilities of 99.93% grouped and 88.69% Gaussian. At this grid period, the free score is 3.27 with B alone, 3.29 with a shared parallax, and 1.87 after differencing 83 pairs of measurements. The [expanded joint test](results/expanded_joint.csv) keeps the same 82.07-day grid period and gives 99.93% and 90.62% across 124 targets. The two stars' visit series do not constitute independent surveys.

Extending the search to all three period windows and 13 templates keeps 82.07 days as the best period. For the [seven benchmarks](results/shapes_bench.csv) the false-alarm probabilities are 0.63% grouped and 3.36% Gaussian. Across [126 targets](results/expanded_shapes.csv) they are 99.82% and 48.66%. A feature on a single target, even if reproducible within that time series, can be common in a large search.

### What the eccentric orbit predicts

We repeated the [five chronological holdouts](results/eccentric_cv.csv) with all 13 orbital shapes. Each fit uses the remaining visits to choose a new period across 1–300 days and estimate the full sky orbit and baseline. The omitted data enter only the prediction score. In the nominal reduction the sum of squared standardised errors fell from 119.15 to 94.73. The first four fits selected about 82 days. With the final measurements withheld all four reductions preferred 162.83 days.

| Nominal training fit | Held-out visits | Period in days | Improvement on withheld data | Extra χ² against constant Keck velocity |
|---|---:|---:|---:|---:|
| Omit first interval | 11 | 82.31 | +0.86 | +15.33 |
| Omit second | 11 | 82.07 | +2.90 | +28.35 |
| Omit third | 10 | 82.07 | +12.34 | +19.80 |
| Omit fourth | 29 | 82.07 | +7.90 | +30.51 |
| Omit last | 24 | 162.83 | +0.42 | +11.76 |

Searching blind across period and shape on each training set gives a 20.5% reduction in the total held-out error. The fractions of 9,999 simulated searches on this target with at least that much improvement are 2.43% under grouped resampling, 1.62% with independent Gaussian errors and 3.02% with correlated errors, using a plus-one correction. The comparison changes when we count all seven benchmarks. In the [prediction simulations](results/forecast.csv), the chance of at least one target improving by this amount was **18.93% grouped, 19.87% Gaussian and 22.89% with correlated errors**. The corresponding probabilities after ranking by each source's own error distribution were 15.83%, 10.83% and 19.52%. Only 2M1510 B improved in aggregate among the eight observed targets, including the separate check on 2M1633 B.

The more specific pattern of all five intervals improving and four training frequencies agreeing somewhere within their resolution intervals occurred on at least one benchmark in 226, 347 and 400 out of 9,999 simulated surveys under those three models. The pattern was chosen after inspecting the results. These frequencies are descriptive.

Positive values in the fourth column favour orbital motion in the omitted Gaia data. Positive values in the final column favour a constant velocity even after choosing the better of the two orbital signs. **All 20 training fits across the four reductions predict the three Keck measurements less well than a constant.** The training sets overlap. Adding up the Keck discrepancies or multiplying the odds from the five intervals would count the same velocities repeatedly.

Transferring the nominal eccentric waveform at fixed sign, amplitude and phase to the [matched astrometric differences](results/eccentric_checks.csv) still gains 14.17 in χ². Fitting a single scale factor in these differences gives 1.08 ± 0.29 times the original displacement, compared with −0.09 ± 0.13 on the eclipsing source alone. Separate CCD groups give 1.28 ± 0.37 and 0.85 ± 0.34. The formal errors condition on the selected waveform. The result argues against a simple common shift of the two sources. It cannot resolve source-specific bias or certify an orbit.

### Searching the differences from scratch

When the reference star and the 13 orbital shapes are fitted [jointly](results/joint_shapes.csv), the leading signal remains at 82.07 days, with e = 0.6, 0.782 mas and a dark-equivalent mass of 11.06 Jupiter masses. After accounting for 124 targets, the joint search gives **98.50% grouped and 47.60% Gaussian**. At the same period, eccentricity and phase, the 83 matched differences give a score of 2.36 with free amplitude. A [blind search of the differences](results/relative_shapes.csv) finds a slightly higher maximum of 2.45 at 109.59 days. Its amplitude is 0.671 mas. The grouped and Gaussian probabilities for the pair alone are 8.51% and 26.91%. All 9,999 simulated surveys under each noise law contain a peak at least this strong somewhere among the 102 pairs. If all the motion belongs to B, that orbit predicts a 3.18 km/s velocity span. The better velocity sign increases χ² by 3.31 over a constant.

The joint 82.07-day orbit still describes some motion specific to B. Its [signed response](results/pair_transfer.csv) is 0.99 ± 0.21 on B, −0.09 ± 0.13 on the eclipsing source and 1.07 ± 0.29 in the differences. A response of one means the fitted waveform appears at the predicted amplitude and sign. Splitting the detectors gives 1.20 ± 0.43 and 0.93 ± 0.45 in the differences. However, at the three Keck epochs the joint orbit predicts a 5.71 km/s span. Even with the better choice of orbital node it increases χ² by 16.87 compared with a constant velocity.

The [five short-period searches of the matched differences](results/relative_holdout.csv) choose 83.27, 85.93, 77.88, 82.07 and 162.83 days when omitting successive time intervals. None selects the 109.59-day band. Only the first selection helps on the omitted interval. The total weighted squared error rises from 169.54 to 232.93, an increase of 37.4%. The reference correction was refitted without each test interval. These tests use fewer visits and a different error model from the individual-source predictions above.

## Comparison with 2M1633−6808 B

Gaia DR4 `5809399363316630912` is a separately detected M8.5 component at 3.89 arcseconds from A. The UCDC model mass of 67.45 Jupiter masses is uncertain. A 32.005-day orbit with the measured 0.287 mas axis would imply 3.91 Jupiter masses and a 1.50 km/s velocity semiamplitude.

This feature is highly sensitive to the assumed noise. Its blind single-target limited probabilities are 14.45% grouped and 0.04% Gaussian. After subtraction of matched primary visits and fitting the primary’s 2,151.79-day orbit, the fixed-period score falls from 7.21 to 0.41. Only one of five held-out training sets recovers the 32-day peak. All five give poorer predictions than the baseline. A joint parallax with A gives an estimated 65.11 mas and keeps the 32-day maximum with quadratic drift. Four other joint fits switch the winning period to 16.58 or 21.53 days. The marginal astrometric likelihood ratios after allowing correlated visits range from 1.49 to 4.66. The data do not support a robust detection.

The eccentric-grid winner is at 31.959 days with e = 0.6 and an orbital scale of 0.279 mas, corresponding to 3.79 Jupiter masses. The single-source probabilities across the short grid are 4.27% grouped and 0.01% Gaussian. The correlated posterior predictive tail area is 7.38%. The [joint pair search](results/resolved_formal.csv) across 24 mass-limited targets in formal Gaia pairs gives 14.71% and 0.05% for the circular 31.959-day peak. At that grid period the free score falls from 7.01 to 0.34 in the 138 matched differences. This is consistent with the earlier, locally refined 32.005-day check.

For the [57 hosts in formal Gaia pairs](results/expanded_shapes_formal.csv), this 31.96-day peak is the highest-scoring eccentric trial. After accounting for all 13 shapes, periods and three windows, its common-score probabilities are 4.27% grouped and 0.01% Gaussian. Across [all 126 tested hosts](results/expanded_shapes.csv) the rates are 5.65% and 0.01%. The grouped data give substantially less support for a periodic orbit.

Allowing eccentricity in the blind predictions recovers the 32-day frequency in two of five nominal training sets. The sum of the omitted squared errors rises from 137.81 to 199.70, a 45% deterioration. Every reduction performs worse in aggregate. Transferring the 31.96-day eccentric displacement to the differences gives a response of 0.48 ± 0.26 with a loss of 0.52 in χ². The primary itself shows 0.50 ± 0.16 times this waveform. Both halves of the target's CCDs show the feature, which can happen when nearby stars share a calibration error.

In the [joint eccentric search](results/joint_shapes_formal.csv) the orbit is again at 31.96 days and e = 0.6. The angular semimajor axis is 0.280 mas. The grouped and Gaussian probabilities for the 57 formal hosts are 4.41% and 0.03%. Across 124 joint fits they are 4.41% and 0.04%. The grouped result for B alone also rounds to 4.41%. In the matched differences its fixed-template free score is just 0.39, compared with 8.30 for the joint fit. The [relative search](results/relative_shapes_formal.csv) instead selects a 6.159-day, e = 0.3 orbit at the allowed amplitude. The grouped and Gaussian probabilities for that relative peak are 7.10% and 0.15% across 39 formal pairs, or 7.86% and 0.43% across all 102 pairs. Only one of five training sets recovers that frequency. The weighted error on omitted intervals rises by 57.6% in aggregate. Neither period gives a reliable ephemeris.

The [signed response to the joint 31.96-day orbit](results/pair_transfer.csv) is 0.99 ± 0.16 on B and 0.50 ± 0.16 on A. Applying the whole predicted displacement to the differences increases χ² by 0.71. The two detector subsets give responses of 0.01 ± 0.32 and 0.78 ± 0.31 in the differences. At the 6.159-day peak, the separate stars respond with nearly equal amplitudes of opposite sign, +0.44 ± 0.13 on B and −0.45 ± 0.13 on A. Selecting the largest signal in B minus A favours this pattern even under noise. These conditional uncertainties cannot establish which star is moving.

**Most useful follow-up.** Obtain spatially resolved velocities of the wide component of 2M1510 on multiple nights spanning at least two 160-day cycles. A precision well below 1 km/s would test the nominal 3 km/s prediction and distinguish the approximately 82- and 160-day alternatives. Include repeated nights to measure variability. Resolve the eclipsing source from the tertiary, and do not extrapolate a single phase from the 2014–2020 Gaia data. For 2M1633 B test the 16.6-, 21.5- and 32-day alternatives with sub-km/s monitoring.

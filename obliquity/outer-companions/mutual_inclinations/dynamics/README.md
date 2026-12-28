# Could a surviving companion produce the observed obliquity and escape Gaia?

**Exploratory study · Gaia DR4 · 28 December 2026**

The most useful extension of the [angle correlation](../README.md) is to predict which perturbers Gaia should have seen. A light companion can significantly tilt a low-mass inner orbit while leaving little detectable astrometric motion. A distant planet might have acted before the inner planet migrated. Present-day obliquity alone cannot distinguish those histories.

[Individual sensitivities](matched_hosts.csv) · [Exclusion tests](matched_checks.csv) · [All 262 hosts](host_limits.csv) · [Methods and reproduction](METHODS.md) · [Validation](verification.log)

## One observed flag in 13 selected systems

I used the [Gaia visit times, scan angles and residuals](../../epoch_study/METHODS.md) to simulate companions and repeat the motion search. An illustrative history starts the stellar spin parallel to the inner orbit. The inner orbit precesses around a dominant outer angular momentum axis while the stellar spin stays fixed. I weighted the trial geometries by agreement with the observed projected angle |λ| and required sufficiently strong external forcing. The experiment uses no outer-planet RV measurements. Published stellar and inner-planet properties can rely on spectroscopy.

Of 74 hosts with |λ| > 30°, 67 have a direct inner mass estimate and a projected rotation speed. **Thirteen** have enough simulated geometries for both the heavier and lighter scenarios. All 13 inner planets are below 0.22 Jupiter masses. The sample is particularly sensitive to perturbations and should not be generalized to hot Jupiters.

| Assumption for one surviving companion at every host | Expected Gaia flags for 1–10 Mⱼ | Expected flags for 0.1–0.55 Mⱼ | Observed flags |
| --- | ---: | ---: | ---: |
| Four and three equally weighted trial masses | 9.73 | 1.05 | 1 / 13 |
| Fresh continuous draws, log-uniform mass | 9.31 | 0.51 | 1 / 13 |
| Add compatible catalogued rotation periods where available | 9.29 | 0.51 | 1 / 13 |
| Omit GJ 436 and GJ 3090 | 7.31 | 0.03 | 1 / 11 |
| Omit known multiple stars, possible co-moving neighbors and close bright sources | 5.99 | 0.50 | 1 / 8 |
| Require the angle to exceed 30° by two quoted errors | 6.52 | 0.51 | 1 / 9 |
| Require faster relativistic apsidal precession and stronger inclination-dependent forcing | 7.87 | 0.38 | 1 / 12 |

Except for the first row, each row uses continuous mass draws. Changes are made separately from the second row. Trial periods span 1.41–5.66 years and eccentricities span 0–0.7. The single flag is **HAT-P-11**. The [published joint orbit for HAT-P-11 c](https://arxiv.org/html/2612.06423v1#A2.T2) has a period of 3,414 days, or 9.35 years, beyond the test window. A flag can also reflect a more distant companion, stellar multiplicity or instrumental structure. These are predictions of flag counts, without requiring period recovery or assigning any flag to a planet.

![Simulated flag probabilities at each host and count distributions under the two continuous mass priors](sensitivity.png)

**Interpretation.** A surviving massive companion in this particular period and dynamical regime at every selected host is difficult to reconcile with the data. Crediting even the HAT-P-11 flag to the trial population, a one-sided conditional 95% upper endpoint on a *common host fraction* is 44% for the continuous giant model. It is 100% for the lighter model, so this test leaves its incidence unconstrained. Both values assume independent hosts and fixed simulated sensitivities. Selection effects, uncertain physical histories and underestimated noise could shift them substantially. They do not measure the fraction of stellar obliquities produced by planets. In particular, weak sensitivity supplies no evidence that light perturbers exist.

On the original giant grid alone, 24 high-angle systems have enough simulated cases, with four observed flags versus 14.35 expected. The corresponding endpoint is 55%, ranging from 44% to 80% in two different mass subranges with different eligible hosts. The [continuous simulations](continuous_tests.csv), [grid variants](cone_summary.csv), [paired grid results](cone_matched.csv) and [individual draws summarized by host](continuous_hosts.csv) give the assumptions and sample changes. Zeros in sensitivity tables mean no recovery at the available resolution.

## Where the missing perturbers could be

**Wide orbits.** I fitted acceleration perpendicular to each star’s proper motion so the leading perspective term can be absorbed without a radial velocity. For GJ 436 the 1% test gives p = 0.057. For GJ 3090 it gives p = 0.024. Neither passes. An illustrative 0.55 Mⱼ planet at 6.8 au is motivated by [migration models for GJ 436](https://arxiv.org/pdf/2604.09834#page=13). This combines a representative mass and an inner separation scale. It is not a unique predicted orbit.

| Assumed separation | 6.8 au | 10 au | 15 au |
| --- | ---: | ---: | ---: |
| GJ 436, probability of crossing the acceleration threshold | 26.2% | 10.0% | 3.4% |
| GJ 3090, same experiment | 20.0% | 6.6% | 2.3% |

These are probabilities for one component of acceleration with isotropic poles, a uniform mean anomaly and e uniform from 0 to 0.7. At 6.8 au the GJ 436 period would be about 26 years. A longer astrometric baseline would help. For [GJ 3090](https://arxiv.org/abs/2609.24870) include the known short-period neighbor in any dynamical analysis. [Observed acceleration tests](wide_test.csv) · [Injected orbits](wide_grid.csv)

**Stellar companions.** I queried Gaia around all 262 hosts. Possible co-moving neighbors appear at 12/74 high-angle and 22/188 lower-angle hosts (Fisher p = 0.32). Among 25 pairs passing motion and quality cuts, the angle between the projected separation and relative proper motion has a modest positive rank association with |λ| (ρ = +0.34, p = 0.098). The median folded motion angles are 59° and 34°. The direction is interesting given the [stellar-companion alignment study by Behmard et al.](https://arxiv.org/abs/2202.01798). Both eccentricity and phase affect this angle. It is a statistical proxy for orientation, and the stellar pairs must be kept separate from the planet sample. The nominal p-value reaches 0.045 for one of five exploratory subsets. None survives a five-test Bonferroni adjustment. [Pairs](binary_angles.csv) · [Subsets](binary_tests.csv) · [Neighbor screen](neighbors.csv)

A broad scan for weak acceleration initially flagged 18/74 versus 17/188 using resampled residuals (p = 0.002). Requiring consistency under three error models gives 9/74 versus 10/188 (p = 0.066). At a 5% false discovery threshold across hosts, the counts are 3/74 and 6/188. All nine already passed the earlier motion screen. After excluding known multiple stars and potential nearby contaminants, the three-model counts are 3/46 versus 8/134 (p = 1.00). No new planet candidate is claimed. [Comparisons](environment.csv) · [Per-host environment](host_environment.csv) · [Accelerations](curvature.csv)

## Which measurements would change the conclusion?

1. **Compare evolutionary histories for HAT-P-11, WASP-8 and a low-angle control such as K2-232.** Integrate spin, both orbital poles and eccentricities with stellar spin-down, tidal evolution, general relativity and the stellar quadrupole. Compare initial spin alignment with an initially tilted disk and pre-migration excitation. Condition on transit geometry and unknown nodes. Require the same trajectory to reproduce eccentricity, spin, projected angle and Gaia measurements. See the [orbit and coupling table](joint.csv).
2. **Confirm the rotation of WASP-8 A.** In a simple stellar model the forcing and coupling rates are comparable at rotation periods of 18–20 days for two stellar parameter sets. A [tentative 7.8-day TESS modulation](https://iopscience.iop.org/article/10.3847/1538-3881/acda26) would indicate stronger present spin–orbit coupling if confirmed at the adopted stellar quadrupole. Changing the stellar structure coefficient moves the threshold to about 6–40 days. Separate the primary from the nearby star, check harmonics and obtain a stellar structure estimate. HAT-P-11 is a useful comparison with a nominal transition near 9 days and catalogued spin near 30 days. [WASP-8 variants](wasp8.csv)
3. **Measure additional projected angles with a defined control sample.** WASP-34 b and WASP-67 b have [published minimum tilts near 31° and 28°](https://arxiv.org/html/2612.06423v1#A2.T2). Include WASP-132 b and HATS-59 b as lower-minimum comparisons and publish attempted targets and nondetections. These four lack λ in the [frozen match](../results/missing_angles.csv). WASP-67 b is grazing. A low minimum permits high true tilt. Add stellar inclinations or direct node constraints wherever possible.
4. **Use time evolution as an independent observable.** For [KELT-9 and WASP-33](https://arxiv.org/pdf/2203.02546#page=9) and [TOI-1518](https://arxiv.org/pdf/2611.27589#page=5), measured changes of transit impact parameter are about 89, 55 and 30 times the maximum nodal drift from a single planet within the assumed box. Stellar oblateness can dominate the current precession. A planet could still have acted earlier at larger inner semimajor axis. [Drift calculations](transit_drift.csv)

## A transit-duration test of the missing orbital node

The rate at which a companion moves the inner orbital pole scales with g |sin I cos I|. It vanishes at exact coplanarity and exact perpendicularity in the circular quadrupole model. A larger tilt alone need not mean faster current precession. Drawing uniform relative nodes, the rank association of that speed with |λ| has median **0.00** across the nine published planet pairs, with the central 95% of the draws spanning −0.45 to +0.43. For the 16 Gaia-only signals it is −0.31 [−0.63, +0.08]. The ranges describe these particular hosts under assumed nodes and orbital errors. [Node alternatives](pole_ranks.csv)

Repeated photometry can constrain the direction of motion through changes in the transit chord. The [forecasts](forecast.csv) give the absolute nodal contribution in ten years, using the instantaneous linear slope, a circular inner orbit, and uniform relative nodes in the rows below. The duration estimates use the central chord geometry and are omitted above inner eccentricity 0.1. Each value is a model median. None is a measured trend or a claim of detectability.

| Target and outer fit | Change in impact parameter | Change in first-to-fourth contact duration | Use |
| --- | ---: | ---: | --- |
| π Men c, published joint | 0.00181 | 18 s | Bright benchmark for a long photometric baseline |
| K2-232 b, published joint | 0.00315 | — | Check eccentricity, apsidal motion and nearly central transit |
| WASP-8 b, published joint | 0.00054 | — | Prioritize spin and structure constraints |
| HAT-P-11 b, published joint | 0.00012 | — | Prioritize the known eccentric orbit and rotation |
| TOI-1130 c, Gaia-only | 0.00611 | 84 s | Include the other transiting planet and verify the outer orbit |
| HAT-P-13 b, published joint | 0.01097 | 114 s | Separate comparison with a companion above 13 Mⱼ |

For π Men c the median duration change drops to about 11 s if the two lines of nodes preferentially line up on the sky. A real test should fit a common transit shape across observing seasons, include instrumental offsets and activity, and use a multi-planet secular model. See [Xuan & Wyatt on precession](https://arxiv.org/abs/2007.01871) and [recent TESS work on π Men](https://iopscience.iop.org/article/10.3847/1538-3881/ae8cfb). In K2-232 the Gaia-only median change in impact parameter is 0.00073, illustrating how orbit uncertainty changes priorities.

## Why mass alone is a poor discriminator

For the nine [published planet pairs](../results/joint_pairs.csv), projected obliquity has almost no rank correlation with the outer nodal forcing coefficient (ρ = +0.033, p = 0.948). Its rank correlation with outer mass is −0.60 (p = 0.097). Including the three heavier objects, all with |λ| ≤ 1.9°, strengthens the inverse ordering to −0.77 (p = 0.005). The result depends on how inner tidal forcing is handled. Splitting at its median gives a within-group rank correlation of −0.47 (p = 0.145). Across the 16 Gaia-only one-orbit fits, outer mass gives −0.17 (p = 0.54). Nine other hosts with RV minimum masses give −0.18 (p = 0.64). These samples measure different quantities and some share stars. A causal mass trend is unsupported.

[Measured ranks and uncertainty draws](ranks.csv) · [Tidal group tests](within_strata.csv) · [Separate RV check](extra_rv.csv) · [Gaia-only results](gaia.csv) · [Snapshot sources](sources.json)

<!-- page | Research brief -->
# Do giant companions pile up at the water snow line?

**A joint search with radial velocities, Hipparcos and Gaia DR4**  
Postdoctoral research plan for the first 12 weeks. Draft for discussion, 24 December 2026.

Please test whether giant companions occur more frequently near a predicted water snow line than we would expect from a broad rise and fall in occurrence, the observing schedules and a peak at a common orbital period. First establish whether the data can distinguish those explanations.

The strongest observational clue is a concentration near 1,400 days across stellar masses. A fixed period alone moves the corresponding orbital radius outward as stellar mass increases. We do not yet know whether a second concentration follows the snow line.

## Why combine the measurements?

![Stars whose observations span at least one trial orbit](figures/windows.png)

*Figure 1. The same 490 stars enter both series. For each star we used its catalogue mass, a 10 Jupiter-mass trial companion and the measured time spans. The outer point is 0.15 dex beyond the nominal line. These are baseline counts. Precision, cadence and orbital phase also determine recovery.*

At the outer point, radial velocities (RVs) span a full orbit for 488 stars and Gaia for 20. At 10 au only 12 RV series do so. Long RV baselines can resolve which orbit produced a short astrometric arc. Astrometry can constrain inclination and reveal stellar companions masquerading as planets.

> **First deliverable.** In week one, return the verified target list, an observation audit and the measured time windows. At the first scientific review, show five joint fits and the failure cases in a 27-star trial. Decide whether the next investment should be more stars, more velocities or better calibration.

Read pages 2 to 4 for the evidence, 5 to 9 for the search, 10 to 13 for population tests and follow-up, and 14 to 15 for the work plan and paper.

<!-- page | Scientific question -->
# Which peak would move?

Use M for stellar mass in solar units and m for true companion mass in Jupiter units. Let a be the relative semimajor axis in au. The reference radius is aₛ = 2.7 M au. This is a reproducible hypothesis about a present-day orbital distribution. Disk temperatures and the water condensation radius evolve.

## Make predictions in period as well as radius

For a family with peak radius a₀ M^α, the two-body relation gives P in years. For small companion masses the slope of log P against log M approaches (3α − 1)/2.

**P = √[a³ / (M + m/1047.35)] years**

| Host mass (solar) | Nominal aₛ (au) | Period at aₛ (d) | Radius at 1,400 d (au) |
|---:|---:|---:|---:|
| 0.70 | 1.89 | 1,127 | 2.18 |
| 1.00 | 2.70 | 1,613 | 2.46 |
| 1.20 | 3.24 | 1,937 | 2.61 |

*Table 1. Illustrative periods and radii for m = 10. The nominal and fixed-period predictions cross within the sample. Stars far from the crossing carry much of the information about the slope.*

A common period implies α near 1/3. A fixed radius implies α = 0. The nominal relation gives α = 1. Fit a free intercept when estimating α. A slope close to one with the wrong normalization still misses this nominal line. No cross-sectional comparison measures the migration of an individual orbit.

## Define the comparison before expanding the sample

**Primary test.** Use 5 ≤ m < 20 and 0.6 ≤ M ≤ 1.4. Estimate the extra occurrence and width of a localized feature over the best smooth or common-period explanation. Estimate its mass dependence only if the feature is identifiable.

**Secondary tests.** Analyse 0.3 ≤ m < 5 separately. Resolve the full distribution in continuous mass, then report 0.3 to 3, 3 to 10, 10 to 20 and 20 to 80 Jupiter masses as disjoint diagnostic bins. Lower bounds are inclusive. Include stellar companions as possible contaminants.

**Diagnostic counts.** Define x = log₁₀(a/aₛ). Use adjacent bands [−0.225, −0.075), [−0.075, 0.075) and [0.075, 0.225) dex. At one solar mass the middle band runs from 2.27 to 3.21 au. Fit the full distribution from 0.1 to 20 au, with wider support for scattered or uncertain orbits.

[Disk evolution in Kennedy & Kenyon](https://arxiv.org/abs/0710.1065) motivates a separate prediction based on formation epoch, accretion and stellar luminosity. Specify that prediction independently of the measured peak.

<!-- page | Evidence from Gaia -->
# A common period fits the detected peak

The nearby sample contains 339,385 stars. We used measured parallax ≥ 5 mas with signal-to-noise ≥ 10, 6 ≤ G < 15, 0.3 ≤ BP−RP < 2.1 and a 0.15 magnitude tolerance around the dwarf sequence. We found 448 [OpenOrbit](https://arxiv.org/abs/2612.30798) entries with no warnings and a fitted dark-companion mass of 5 to below 20 Jupiter masses. The three stellar mass groups contain 181, 150 and 117 detections.

![Detected period modes compared with the nominal reference](figures/periods.png)

*Figure 2. Points and 95% host bootstrap intervals show the modes of smoothed log periods. Diamonds show nominal modes for the same hosts before modelling recovery. The smoothing width is 0.1125 dex in period. The grey dashed line marks 1,400 days.*

The measured modes are 1,396, 1,426 and 1,348 days. The high-to-low ratio is **0.966 (0.876 to 1.063)**. The raw nominal prediction is 1.622. A free radius fit gives α = 0.275 (0.162 to 0.403). These intervals quantify host resampling. Comparing them directly to an unselected model would overstate what the survey can exclude.

## Three checks on the interpretation

**Condition on the detected periods.** We count 204 central objects. Permuting periods within distance and companion-mass groups predicts 206.83, with 190 to 223 in the middle 95% of permutations. The experiment tests alignment with host mass conditional on detection.

**Change the catalogue.** The [Gaia non-single-star pipeline](https://arxiv.org/abs/2612.02820) gives a ratio of 1.037 (0.973 to 1.102) for 837 candidates. It shares 412 hosts and Gaia scans with OpenOrbit. The 169 OpenOrbit companions with fitted masses from 10 to below 20 Jupiter masses give 1.26 (0.73 to 2.18), leaving both scales possible.

**Change the observing conditions.** For synthetic companions just outside the line, OpenOrbit meets the warning, mass and 5% period-accuracy cuts in 20.98%, 3.97% and 0.18% of weighted trials, from low to high stellar mass. These tests use 1,536 sampled Gaia schedules. Adding a nominal component to a common peak improves predictions in only 129 of 462 sky splits with synthetic noise and 127 with residual noise. Splits reuse hosts. These fractions describe stability.

<!-- page | Evidence from radial velocities -->
# What the RV catalogue adds

The [California Legacy Survey, CLS](https://arxiv.org/abs/2105.11583) observed 719 stars. Our working cut retains 546 with 0.6 ≤ M ≤ 1.4 and log g > 3.9. The median RV span is 21.5 years. We count 84 published companions labelled K or C (known or candidate) on 61 stars at 0.1 to 20 au and 0.3 ≤ m sin i < 20. These are catalogue minimum masses.

## Count orbits and hosts separately

| Radius (au) | RV orbits | Linked orbits | Similar period | RV 0.3 to 5 | RV 5 to 20 |
|:---|---:|---:|---:|---:|---:|
| 0.1 to 1 | 20 | 18 | 0 | 85% | 93% |
| 1 to 5 | 49 | 49 | 6 | 66% | 88% |
| 5 to 10 | 10 | 10 | 0 | 30% | 68% |
| 10 to 20 | 5 | 5 | 0 | 11% | 39% |

*Table 2. Linked orbits have an astrometric match. A similar OpenOrbit period lies within 20% of the published RV period for the same star. The last two columns give RV recovery percentages in two minimum-mass intervals in Jupiter masses. They require a period within 5% and a fitted minimum mass in the same interval. We used 1,000 archived trials per star across all intervals. These separate diagnostics cannot give the gain from a joint search.*

There are 82 linked orbits on 59 hosts. Only seven hosts have any OpenOrbit entry. All 15 outer RV orbits have 47 to 150 retained Gaia visits. The median Gaia span covers 25% of a published outer period. Seven RV series span at least a full period. Carry partial arcs into the population model.

## Does the RV count favour a narrow peak?

| RV minimum mass (Jupiter) | Inside | At the line | Outside | Hosts |
|:---|---:|---:|---:|---:|
| 0.3 to below 5 | 13 | 5 | 12 | 27 |
| 5 to below 20 | 1 | 2 | 1 | 4 |
| Combined | 14 | 7 | 13 | 31 |

*Table 3. The nominal bands contain 34 companions. The pooled archived RV recovery rates are 77.7%, 73.6% and 66.6% from inside to outside. These trials condition on eventual observing schedules.*

Changing the half-width to 0.10 dex gives 12, 14 and 13. Centring at 1,400 days with the original width gives 9, 11 and 10. Membership changes as well as the counts. There is too little evidence to claim either an excess or a gap.

The two data sets are most complementary just outside the line. For the heavier minimum-mass interval the archived RV recovery fractions are 86.5%, 88.1% and 78.4% across the three host groups. The Gaia trials on page 3 use a different sample and a different mass definition.

A broad enhancement over 1 to 10 au, as reported in [CLS II](https://arxiv.org/abs/2105.11584), could coexist with these counts. [Fernandes et al.](https://arxiv.org/abs/1812.05569) motivate a smooth turnover as a serious competing model.

<!-- page | Week one -->
# Establish who was observed

Start with every RV target in the adopted range. Never require a known planet, an acceleration or a Gaia orbit. Retain the original 719-star list to test sensitivity to uncertainties at the mass and gravity cuts. Keep the 546 selected entries until the identity audit resolves any duplicate systems.

## Reproduce the input counts

Run these commands from the extracted folder with Python 3.9 or newer. The checks work offline. The underlying archive queries and release details are in `rv_feasibility/METHODS.md`.

```sh
python3 -B tools/prepare.py
python3 -B tools/check_gaia.py
(cd rv_feasibility && python3 -B audit.py)
(cd rv_feasibility && python3 -B -m unittest -v test_audit)
```

| Stellar mass (solar) | Targets | Linked | ≥13 visits | RV rows paired | Gaia paired |
|:---|---:|---:|---:|---:|---:|
| 0.6 to below 0.8 | 142 | 124 | 122 | 19,678 | 9,231 |
| 0.8 to below 1.0 | 220 | 206 | 205 | 39,601 | 15,171 |
| 1.0 through 1.4 | 184 | 163 | 163 | 25,333 | 12,100 |
| Total | 546 | 493 | 490 | 84,612 | 36,502 |

*Table 4. The last two columns count rows for the same 490 stars. Thirteen retained transits is a coverage criterion. The full RV list has 87,771 rows. Counts precede any decision about repeated records.*

## Keep an exclusion and identity log

**Check the 56 exceptions.** In `worklists/review.tsv`, resolve 34 names, 16 parallaxes, two aliases sharing a Hipparcos ID and one missing catalogue match. Check the components of HD 219542 and HIP 114914 together. Three further stars have fewer than 13 usable visits. Preserve valid RV data, mark unavailable observations as missing and model the reason for missingness.

**Reconcile releases.** Store Gaia IDs as strings. Propagate coordinates and inspect the five changed IDs in `worklists/joint.tsv`. Of 493 linked stars, 348 also enter the earlier Gaia parent list, three the selected OpenOrbit list and five the selected Gaia list. Remove all shared systems from an external test, including components and aliases.

**Check repeated observations.** The [original CLS table](https://github.com/leerosenthalj/CLSI/blob/689d49178f8cab5a0c8d5291035786423c530953/legacy_tables/legacy_data.csv) contains 255 repeated star, instrument and time combinations on 37 selected stars. We found 251 extra identical rows after ignoring the index. Five groups contain distinct values. Inspect `worklists/same_time_rv.tsv`, recover exposure IDs where possible and retain an immutable raw version.

<!-- page | First joint fits -->
# Recover five benchmark systems

Start with the five entries in `worklists/benchmarks.tsv`. Fit each independently in RV, astrometry and both together. Compare blind period searches to fits initialized near the literature solutions. A seeded recovery tests the orbit model. A blind search also tests the discovery procedure.

| System | RV / Gaia rows | Test and expected diagnostic |
|:---|---:|:---|
| HD 168443 | 339 / 68 | Recover the 58.1 and 1,749.7 day RV signals together. Test whether the shorter orbit biases the mass or eccentricity of the longer one. |
| HD 145675 | 491 / 77 | Associate the 1,716 day OpenOrbit entry with the inner 1,766 day orbit. Retain competing periods for the outer companion and compare predictions on withheld RVs. |
| HD 13931 | 66 / 100 | Fit the 4,449 day RV signal despite the absence of an OpenOrbit row. Gaia spans 0.41 periods. Test how much the data narrow the inclination prior. |
| HD 100623 | 85 / 78 | Compare a stellar-companion model with a dark low-mass interpretation. Check the published stellar fit and whether a residual planet would survive. |
| HD 151995 | 22 / 125 | Test whether a possible co-moving neighbour can explain the measured acceleration in direction and size. A positional association alone is insufficient. |

*Table 5. These are method checks chosen with knowledge of previous results. An astrometric non-detection can be the correct outcome. Never require recovery of every benchmark in both channels.*

## Use discrepant solutions to find model errors

The outer CLS estimate for HD 145675 is 24,712 days. [Handley et al., table 4](https://arxiv.org/pdf/2612.06266#page=18) report about 14,716 days. Reconcile observation epochs, priors, zero points and available astrometry. Fit a common time span first. Overlay both predicted RV and sky tracks, then release withheld observations. Preserve multiple modes if the evidence remains weak.

## Test the method on ordinary targets

The 27 stars in `worklists/pilot27.tsv` span three mass groups and three RV count ranges within each group. Three names per cell were selected deterministically without planet labels, excluding the five benchmarks. Their survey has already been examined. Use the trial to estimate computing time, failures and false positives in simulations.

> **Bring to the review.** One page per benchmark with data, residuals and posterior predictions. Supply the same diagnostic columns for all 27 trial stars, including failures. Record every model change and repeat the synthetic controls after each change.

<!-- page | Orbit model -->
# Fit one physical orbit to both data sets

Use a single stellar mass and parallax for each system. For each companion sample log period, log true mass, eccentricity, inclination, node, argument of periastron and mean longitude at a shared epoch. Sample √e cos ω and √e sin ω on the unit disk. State any additional eccentricity prior. Begin with uniform cos i and uniform orbital angles, then test correlated inclinations for multiple systems.

## Relate the two observables

Use the relative orbit from primary to companion. Let B = m / (1047.35 M + m) be the companion mass fraction and β the fraction of total light in the Gaia band contributed by the companion. For a binary, the primary's barycentric semimajor axis is a B. The photocentre is displaced by (β − B) times the relative separation vector.

**K = (2π a / P) B sin i / √(1 − e²)**

**Photocentre scale in mas = parallax in mas × a in au × |B − β|**

For K in m/s convert a to metres and P to seconds. Use the signed coefficient in the sky projection. If ω describes the relative orbit, rotate it by π for the primary RV. Specify the positive velocity direction, the convention for the ascending node and the order of the sky axes. Test face-on, edge-on, circular and equal-light limits against an independent calculation.

## Generate the actual measurements

**Radial velocities.** Predict each velocity at its barycentric epoch, including an offset and excess scatter for each instrument and observing era. Add the activity and noise terms on page 8. Use the sum of reflex velocities for weakly interacting systems. Compare with a dynamical fit where interactions change the predictions at the data precision.

**Gaia along scan.** At each retained epoch form the east and north displacements E and N from position, proper motion and the signed photocentre orbit. The supplied scan convention gives E sin ψ + N cos ψ, where east includes the cos δ factor. Add the supplied parallax factor times parallax once. Include perspective acceleration consistently. Verify the projection with synthetic pure east and north displacements.

**Historical astrometry.** Prefer Hipparcos intermediate astrometric data with frame calibration and their own observation windows. If unavailable, fit RV plus Gaia first. Use [HGCA EDR3](https://arxiv.org/abs/2105.11662) as a separate comparison unless the covariance with DR4 has been modelled and validated. Adding the complete HGCA, Gaia catalogue solutions and DR4 visits as independent constraints would reuse measurements.

*The archive includes HGCA summaries and retained Gaia transits. It does not include Hipparcos intermediate data or a validated joint calibration. Those are explicit work items.*

<!-- page | Quality control -->
# Separate planets from other signals

A long RV trend, a short astrometric arc and an unresolved binary can all fit part of the same data. Compare competing explanations at the level of the measurements. Allow a planet and a stellar companion to coexist.

## Before fitting a new orbit

**Time and units.** Check each instrument's JD convention and barycentric correction against the source. Record transformations to one timescale. Gaia `t_ast_yr` is relative to J2017.5, `psi` is in radians, and `ast_obs` and `ast_err` are in mas. Keep absolute systemic velocity for perspective acceleration separate from relative RV zero points.

**RV noise.** Preserve the four instrument codes and hardware changes. Fit jitter and available activity indicators, compare correlated noise with a simpler model, and inspect the spectral window. Estimate the impact of retaining identical records once, modelling shared errors and averaging by instrument-night. Resolve the five distinct-value groups individually. Freeze the adopted treatment before recovery experiments.

**Gaia noise.** Use control stars matched in magnitude, colour and sky position. Verify field-dependent offsets, residual correlations, brightness transitions, along-scan uncertainties and high-leverage visits. Retrieve any missing calibration metadata from the source archive. Check that the same correction is never applied twice. Test annual aliases and parallax degeneracy.

## Challenge every candidate

Run a no-companion model, a trend or curvature model, one and multiple Keplerians, and luminous binary alternatives. For high flux ratios simulate both the photocentre and spectral blending. Inspect imaging, colour-magnitude offsets, duplicated sources and line diagnostics. Save the change in fit and the identity of each signal when withholding an instrument or the final contiguous observing seasons.

Of 69 published RV trends, 50 have secure astrometric identifications and 42 pass the exploratory motion screen. [An et al.](https://arxiv.org/abs/2508.08374) report stellar fits on 27 and substellar fits on five other hosts. Eight more have candidate neighbours and two have imaging reports. Use `rv_feasibility/results/review.tsv` to investigate all 42. This selected list cannot serve as a survey denominator.

**Convergence.** Test independent starts at each plausible period. Report effective sample size for mass, period and band probability. For Markov chains inspect rank-normalized diagnostics within modes. Compare mode weights across independent evidence runs. Refit or retain an unresolved status if the alternatives change with initialization.

> **Release rule.** Keep separate labels for a characterized orbit, a period alias, an acceleration with incomplete coverage, an unresolved contaminant and a failed fit. Require calibrated significance, activity and companion checks, stable predictions and a literature cross-check before describing a candidate as new.

<!-- page | Injection and recovery -->
# Measure what the joint search can find

Inject the same physical system into both time series. Preserve each target's dates, scan directions, uncertainties, activity indicators, instrument gaps and missing channels. Fit every simulated data set with the same blind search used on the observations. Archive simulated truth separately from the search inputs.

## A first experiment the team can run

For each of 27 trial stars draw 64 signal configurations and 16 null controls. Run the same 2,160 cases through RV alone, astrometry alone and their combination. Start with a fast search. Measure cost and compare a stratified subset with full posterior fits before scaling up. The supplied trial generator specifies the dark-companion and empty cases. Add realistic backgrounds separately. Use these counts for timing and code tests.

| Experiment | What to vary or preserve |
|:---|:---|
| Single companion | Stratify in log mass and log radius. Cover 0.1 to 30 au and 0.3 to 80 Jupiter masses. Add draws beyond analysis boundaries to measure scatter across the cuts. Oversample the three local bands and the annual aliases. |
| Orientation and shape | Draw isotropic orientations, uniform mean anomaly and a range of eccentricities. Test distributions that vary with mass and mass ratio. Record the proposal density for each draw. |
| Realistic backgrounds | Pair simulated noise with block-resampled residuals. Refit known signals when injecting another planet. Include no-planet systems, activity cycles, luminous binaries, triples and inner planets plus outer trends. |
| Adaptive observing | Separate routine observations from triggered visits. Compare the full schedule, a pre-trigger subset and a simulation of the follow-up policy. Where the history is unknown, report sensitivity conditional on the schedule. |

## Measure three different outcomes

First record whether each single channel detects the injected companion, giving neither, RV only, astrometry only or both. Record the combined search decision separately, even if neither channel crosses its threshold. Second, require a correct assignment and a period within 5% for the period-recovery diagnostic. Third, measure true-to-fitted transfer across mass and radius boundaries, including aliases, unresolved accelerations and wrong companions.

Report false alarms per searched star and the gain in joint recovery relative to the union of the separate searches on paired trials at matched false-alarm rates. Preserve losses as well as gains. Estimate covariance by resampling hosts. Multiplying marginal recovery fractions would assume independence.

*Increase simulations until uncertainty in the response is small compared with the population error. Check predictions on unseen hosts and fresh noise draws. Merge poorly supported cells or publish limits.*

<!-- page | Population inference -->
# Infer occurrence from the target list

The population quantity is the expected number of companions per selected star per dex in true mass and semimajor axis. It may exceed the fraction of stars with companions. Integrate over eccentricity, inclination, uncertain stellar properties and the full set of companions around each host. Keep the unit of resampling and prediction at the system level.

## Primary likelihood using all measurements

For star i with k companions, let Dᵢ denote its available measurements, Hᵢ its target selection and observation history, S its latent system including the star and companion orbits, and Λ the population parameters. A schematic contribution for an ignorable observing process is

**Lᵢ(Λ) = ∑ₖ ∫ p(Dᵢ | S, k, Hᵢ) p(S, k | Λ, Hᵢ) dS.**

Include k = 0. Use a coherent multiplicity model and ordered periods or account for label permutations. Fit the contribution of each host once. If target inclusion or continued monitoring depends on unrecorded signals, model that selection, including the inclusion probability in the normalization, or narrow the estimand to the documented subset.

For samples drawn under an interim prior, reweight each joint orbit draw by the population density divided by that prior. Include the per-model evidence when mixing k values. Monitor effective sample sizes, check repeated runs and refit systems that carry unstable weights. Do not turn one set of posterior medians into exact data.

## If only search outputs are available

Build a normalized response p(y | S, Hᵢ) from injections, including an empty search result, detections with measurement errors, false positives and trends. Integrate this response over the system distribution instead of the raw-data term above. A blank result contributes its probability. A missing channel contributes no measurement. Keep a failed optimization distinct from both.

Use simulated recovery to validate a complete time-series analysis. Applying inverse detection weights again to that analysis would double count observation selection. Document the choice of likelihood for each programme. See [Mandel, Farr & Gair](https://arxiv.org/abs/1809.02063) for selection with uncertain observations.

## Account for differences between stars

Let occurrence normalization, broad turnover and the mass distribution vary with stellar mass and metallicity. Propagate a common stellar-mass draw through a, m and the predicted line. Include survey effects and measure where host properties overlap. Obtain homogeneous metallicities and errors before this fit. Compare results at fixed mass ratio q = m / (1047.35 M) as well as fixed mass. [Van Zandt & Bowler](https://arxiv.org/abs/2611.03613) and [Chachan, Blunt & Fortney](https://arxiv.org/abs/2612.33023) motivate this control.

<!-- page | Model comparison -->
# Test the snow line against alternatives

Start with a smooth intensity b in log radius, mass and eccentricity. Use a smoothly broken power law with a free turnover and a second fit with a regularized spline. Allow the turnover to depend on host mass. Fix the broad model's flexibility by predicting simulations before opening the external sample.

## Compare models over the same domain

A practical family multiplies b by **1 + Aₚ G(uₚ) + Aₛ G(x)**, where G(z) = exp[−z²/(2w²)], uₚ = (2/3) log₁₀(P/1,400 d), and x is defined on page 2. The amplitudes are fractional excesses above b. A = 1 doubles the background at that centre when the other amplitude is zero. Use nonnegative amplitudes for an excess test and allow a signed contrast in a separate diagnostic.

| Comparison | What it can establish |
|:---|:---|
| Smooth, fixed period, fixed radius | Fit zero amplitudes, a common 1,400 day feature and a 2.7 au feature in turn. Allow a free common centre as a control for the use of previously seen data. |
| Primary added component | Allow the common period feature in both models. Test the added nominal component at w = 0.075 dex against the strongest competing explanation. |
| Free location and disk models | Replace the nominal radius by a₀ M^α, then by predictions from independent disk histories. Integrate over intrinsic scatter. Test widths of 0.05 and 0.10 dex separately. |

If α approaches 1/3 the two centres can coincide. Report the combined feature and covariance in that case. If the localized component vanishes, its slope is undefined. Do not quote a prior-driven slope. Check how much of any shift comes from a changing mixture of companion masses.

## Proposed decision rule

Freeze the target list, priors, models and score before testing a new programme. Compare summed predictive log density on held-out systems against the strongest null. Calibrate the entire procedure, including any scans, under smooth, fixed-period, fixed-radius and contaminated simulations. Use a worst-case false-positive target of 5% across the planned primary comparisons.

Require positive external prediction gain beyond that calibrated threshold for a claimed peak. Claim motion with mass only if recovery experiments distinguish the competing slopes and the external data support that distinction. For a physical interpretation, require an independently predicted location and scatter. A detected peak alone cannot establish where planets formed.

<!-- page | Survey design -->
# How much more data would help?

An optimistic calculation asks how often a single, preselected test would detect a twofold peak. Assume independent companions, a flat background per log radius and a Gaussian excess of width 0.075 dex at the nominal line. Multiply the band integrals by the three pooled RV recovery fractions and condition on membership in the three bands.

![Illustrative probability of detecting a doubled peak with a fixed centre](figures/power.png)

*Figure 3. Exact one-sided binomial tests at 5% for the pooled RV minimum-mass range. The critical count changes discretely with sample size. The curve is a planning exercise for a single known feature.*

The central probability is 0.338 under the smooth model and 0.442 with the peak. At 34 companions the rejection threshold is 17 central objects and power is 30%. With roughly 150 independent local companions power approaches 80%. The four orbits in the original heavier interval give only 3.7% power using that interval's response. **These are companion counts.** The number of required stars and the ability to recover a slope are still open questions.

## Design the next survey with complete systems

**Find the missing leverage.** The lowest stellar mass group has only one published companion meeting the broad cut on page 4 among 142 stars. The other groups have 31 companions on 220 targets and 52 on 184. Prioritize well-monitored K dwarfs while retaining a high-mass comparison with RV coverage beyond the nominal line.

**Construct an external test.** Audit [HARPS and CORALIE](https://arxiv.org/abs/1109.2497) and the [Anglo-Australian Planet Search](https://arxiv.org/abs/1601.05465) for target rosters, non-detections, rejections and follow-up histories. Check overlapping HIRES, AAPS and PFS observations by exposure and system. A new instrument on a known host improves its orbit. Reserve genuinely disjoint targets for replication.

**Simulate the choice.** Compare adding 100, 300 or 1,000 stars per mass group with extra visits to existing stars. Generate complete surveys under α = 0, 1/3 and 1, plus broad turnovers and no feature. Estimate the probability of recovering the peak and the slope separately. Target at least 80% power for the agreed effect before interpreting a null result as exclusion.

<!-- page | Warm and cold companions -->
# Search both sides of the line

Use “warm” for 0.1 to 1 au and “cold” for 5 to 20 au as shorthand for orbital distance. The 1 to 5 au interval links these searches. Quote the physical distance and the snow-line coordinate for every orbit. Report results beyond 20 au only where injections demonstrate useful support.

| Radius (au) | Period (years) | RV amplitude (m/s) | Astrometric scale (mas) |
|---:|---:|---:|---:|
| 0.3 | 0.164 | 51.9 | 0.014 |
| 2.7 | 4.43 | 17.3 | 0.129 |
| 10 | 31.6 | 9.0 | 0.477 |
| 20 | 89.4 | 6.4 | 0.954 |

*Table 6. Ideal circular, edge-on orbit of one dark Jupiter mass around one solar mass at 20 pc. The final column is the full photocentre semimajor axis. The observed curvature over five years may be much smaller.*

**Warm companions.** Use dense RV sequences, inspect rotation and sampling aliases and fit inner and outer planets together. Compare short-period amplitudes across observing seasons. Where inclination is unconstrained, carry its uncertainty into the true-mass distribution.

**Cold companions.** Fit accelerations, curvature and resolved imaging where available. Report probabilities of membership in each mass and radius range. Vary the period ceiling, eccentricity prior and historical frame errors. Check whether a distant star explains the acceleration. [Lagrange et al.](https://arxiv.org/abs/2305.00047) discuss the difficulty of counting long-period companions from partial coverage.

## Test whether the populations differ

[Gilbert et al.](https://arxiv.org/abs/2612.37650) motivate a joint model for eccentricity and mass. The project's cross-match of 252 published classifications leaves 162 in the main mass interval, with 80 central versus 79.3 expected after shuffling. Only five enter the highest stellar group. Compare continuous distributions of e at fixed m, q and M. Use the published labels for checks. Do not treat them as certain classes or independent Gaia observations.

Test the outer population suggested by [Cui et al.](https://arxiv.org/abs/2603.01808) by forward-predicting its mass, separation and eccentricity pattern through each survey. Estimate the probability of warm and cold companions in the same systems, retaining correlations and selection. Match hosts in mass and metallicity before comparing their architectures.

**Follow-up.** Rank proposed visits by expected reduction in uncertainty about band membership or model choice. The earlier ten-system forecast favours HD 68988 c for fractional eccentricity precision at 6 m/s over five years. Recompute that ranking for the population question.

<!-- page | Work plan -->
# The first twelve weeks

The first phase should establish feasibility and delimit a publishable question. Use the timing and error rates from the trial to revise the schedule before committing to a full search. The milestones below are proposed review points.

| Weeks | Work to deliver | Decision at review |
|:---|:---|:---|
| 1 | Rebuild counts. Audit the 56 exceptions and repeated observations. Prepare a table of unique stars, instrument histories, missing measurements and external overlaps. | Can every target and exclusion be traced? Freeze the versioned input list. |
| 2 to 3 | Unit-test the orbit conventions. Fit the five benchmarks. Compare RV, Gaia, historical and combined solutions. Predict withheld RVs. | Resolve unexplained discrepancies. Approve the astrometry model or continue without the historical term. |
| 4 | Run the 27-star trial. Return residuals, aliases, failure reasons, timing, memory and the number of correlated measurements. | Choose the search strategy. Specify how ambiguous and failed fits will enter the analysis. |
| 5 to 6 | Run paired injections and nulls. Compare noise models, luminous companions and alternative follow-up schedules. Measure completeness and misclassification. | Identify mass and radius cells with defensible sensitivity. Cost the full experiment and revise it if needed. |
| 7 to 8 | Analyse simulated surveys. Fit the smooth, stationary and moving models. Audit an external programme without inspecting its outcome distribution. | Freeze the protocol, score, priors, comparison set and external membership. Decide whether the slope is identifiable. |
| 9 to 10 | If validation passes, extend fits to every eligible target. Report the full status table. Propagate orbit and selection uncertainty to occurrence. | Choose between a localization study, an upper-limit paper and a targeted orbit study. |
| 11 to 12 | Run external prediction if a disjoint programme qualifies. Prepare figures, sensitivity tables, follow-up priorities and a reproducible draft. | Decide which claims the evidence supports and which need a larger survey. |

## Minimum record for each result

Save input hashes, software versions, priors, random seeds and the exact command. For each system retain likelihoods, model weights, joint samples, fit diagnostics and a reason for any failure. For each injection store the truth, proposal density, schedule, search settings, recovered object and all channel decisions.

> **At each meeting** show one result that could change the scientific conclusion, one failure with a proposed check, and the decision needed for the next stage. If no external sample qualifies, label the analysis exploratory and publish a testable prediction.

<!-- page | Writing the paper -->
# Build the paper around what survives

**Working title.** Testing a stellar-mass-dependent concentration of giant companions with radial velocities and Gaia epoch astrometry

## Draft opening for the introduction

Giant planets are more common at separations of several astronomical units than at small separations. A broad maximum in occurrence and a narrow concentration near the water snow line imply different constraints on planet formation. Distinguishing these possibilities requires a prediction for how the feature changes across host stars and a measurement of how each survey would recover that change.

The period distribution offers a direct test. At fixed orbital period, Kepler's law predicts an apparent radial shift even when orbital periods are independent of stellar mass. In a nearby sample selected with Gaia DR4 astrometry, a concentration near 1,400 days persists across stellar mass groups. Sensitivity to longer orbits falls rapidly in the very systems where a moving snow line predicts the largest shift. Long-baseline radial velocities offer a way to test this ambiguity.

We propose to analyse the observed targets of long-running velocity surveys, including those without published companions. We will compare predictions for the RVs and epoch astrometry under smooth, fixed-period and moving-radius distributions. The central question is whether a localized component improves predictions for systems outside the sample used to develop the model.

## Figures that would support a paper

1. **Target selection.** Show all targets, missing channels, overlap, stellar masses, metallicities, baselines and visit counts. Separate discovery surveys from follow-up.
2. **Orbit validation.** Show blind and seeded benchmark fits, an acceleration with several possible periods and a luminous companion. Include held-out measurements.
3. **Survey response.** Compare completeness, false alarms and mass transfer across the three searches. Plot both correct recovery and migration between fitted bins.
4. **Physical test.** Show occurrence against period, au and predicted snow-line radius for the same systems. Overlay forward predictions and the externally scored contrasts.
5. **Warm and cold populations.** Show mass and eccentricity jointly, including limits, selection uncertainty and the effect of unresolved stellar companions.

## Choose the conclusion after validation

If a broad turnover suffices, report upper bounds on the height of an additional peak by width and mass range. If a common period wins, report its location and the allowed extra component. If a moving feature survives, quote its amplitude, width, normalization, slope and covariance. If all models predict poorly, report where they fail and defer the physical interpretation.

*The accompanying LaTeX paper separates the pilot findings from the proposed joint survey. The package also includes reduced data, a protocol and two background reports.*


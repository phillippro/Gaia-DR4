# Luhman 16 AB · Planet mass limits after refitting each injection

**Gaia DR4 and HST F814W · 23 December 2026**

> **2 January 2027 update.** Use the [two-filter survey](../two_filter/periods/README.md) for the 10–400 day limits and [matched comparison](../two_filter/periods/results/comparison_f814w.tsv) at these 16 periods. The [dedicated 214.48-day study](../two_filter/README.md) excludes the 0.179275 Jupiter-mass benchmark on either host under the tested models. This page retains the original F814W experiment.

[Mass curves](results/limits.tsv) · [Recovery counts](results/recovery.tsv) · [Methods](METHODS.md) · [Reproduction](REPRODUCE.md) · [Earlier fit](../RESULTS.md)

At **214.48 days**, the conditional 95% upper limits for a single circular companion are **0.149–0.173 Jupiter masses around A** and **0.131–0.152 around B**. These ranges span two noise models. The masses required to **recover the correct host and period in 95% of blind searches** are higher, at **0.238–0.296 for A** and **0.218–0.257 for B**.

The joint fit shows no compelling planet signal. These limits average over orbital phase and inclination. They depend on the HST reference frame, noise model and assumed orbit shape. In particular, allowing the HST frame to drift raises the grouped-residual upper limit around A to **0.183**. Substituting HST F606W measurements also raises the limits on both hosts above **0.1793**. The primary fit disfavors that benchmark under both noise laws, but the conclusion is sensitive to the HST sample.

![Two-host mass thresholds versus period and recovery probabilities at 214.48 days](results/mass_limits.png)

## How to read the two thresholds

**Conditional upper limit.** A planet at this mass produces a stronger search peak than observed in 95% of simulated data sets. The comparison uses the largest peak anywhere in the two-host search. We apply a minimum-power safeguard for unusually quiet data. It leaves the primary estimates unchanged for both hosts and both noise laws.

**Blind recovery.** A trial succeeds only if the strongest peak clears the global 1% false-alarm threshold, selects the injected component and falls within half an independent frequency spacing of the injection. A detectable signal can still be assigned to the wrong host or an alias.

### Results at 214.48 days

All masses are in Jupiter masses. Brackets give 95% Monte Carlo intervals for the crossings. The last two columns refer to the **0.179275** Jupiter-mass benchmark, with 2,500 trials per cell. The two noise models use the same circular-orbit draws. The [underlying counts](results/recovery.tsv) also separate wrong hosts and aliases.

| Host | Noise drawn from | Conditional 95% upper limit | 95% blind recovery | Benchmark recovered | Benchmark peak above observed |
|---|---|---:|---:|---:|---:|
| A | Grouped residuals | 0.173 [0.170, 0.176] | 0.238 [0.233, 0.244] | 73.0% | 96.4% |
| A | Fitted mixture | 0.149 [0.145, 0.154] | 0.296 [0.288, 0.302] | 37.8% | 98.7% |
| B | Grouped residuals | 0.152 [0.149, 0.155] | 0.218 [0.213, 0.223] | 83.4% | 99.2% |
| B | Fitted mixture | 0.131 [0.125, 0.136] | 0.257 [0.253, 0.263] | 58.2% | 99.5% |

For example, 2,410 of 2,500 grouped-residual trials on A at the benchmark mass produced a peak above the measured maximum. Of these, 2,220 cleared the detection cutoff. The search chose B in 222 of those trials and an alias on A in 172, leaving 1,826 correct recoveries. This is why the data can disfavor an assumed mass while the search still misses many planets of that mass.

A pre-specified period poses an easier question. At exactly 214.48 days, 95% of injections clear the **targeted** 1% cutoff at 0.161–0.201 Jupiter masses on A and 0.142–0.177 on B. This test compares the specified host's score to a threshold calibrated over both components at that period. It does not require the blind search to identify the host.

## What the observations constrain

We follow the HST B minus A orientation. **A is Gaia DR4 `5353626573566855040` and B is `5353626573563200384`**. These working labels are reversed relative to the Gaia nearby-star figure. [The earlier astrometric check](../RESULTS.md#which-source-is-a) explains the assignment.

The fit uses 1,360 accepted Gaia CCD measurements in 155 component visits and 24 HST F814W exposures in 12 relative visits. Each simulation adds the signal before combining measurements. The search then refits the orbit, sky motion, parallax, frame offsets, excess variances, paired Gaia covariance and outlier probabilities. The separate test at the exact injected frequency runs only after the blind winner is selected.

| Fitted quantity | Joint solution |
|---|---:|
| Binary period | 26.365 yr |
| Eccentricity | 0.3411 |
| Mass ratio B/A | 0.82875 |
| Parallax | 501.373 mas |
| Dynamical masses A, B | 34.92, 28.94 Jupiter masses |
| Independent extra scatter A, B, HST | 0.478, 0.212, 0.000 mas |
| Shared Gaia scatter | 0.804 mas |
| Benchmark reflex semimajor axes A, B | 0.581, 0.658 mas |

The HST extra scatter reaches its zero boundary while the quoted measurement errors remain in the likelihood. Among 64 paired visits with both inlier probabilities at least 0.5, the residual correlation is 0.58. Removing Gaia visits flagged for multiple peaks leaves 106 component visits and reduces the shared term to 0.253 mas. See [fitted parameters and sampling ranges](results/summary.json) and [per-injection changes in the nuisance parameters](results/nuisance.tsv).

The refit changes the inference. At 0.179275 Jupiter masses and 214.48 days, the fitted binary period and at least one fitted noise term changed between the null and the winning alternative in **all 10,000 primary trials**. With grouped residuals and a planet on A, the median extra scatter on A fell from 0.562 to 0.429 mas. For injections on B, the median extra scatter on B fell from 0.491 to 0.220 mas. A binary-only fit can absorb part of the injected motion into its noise terms.

The strongest joint peak is on A at **28.31 days**, with $2\Delta\ln L=16.52$. At 214.48 days the improvements are **3.03 on A** and **2.06 on B**. The 28.31-day peak leads only three of seven fits omitting one observing year at a time. Across those omissions the 214.48-day statistic ranges from 1.74 to 4.59 on A and 0.99 to 2.96 on B. The [full period profiles](results/observed_scan.tsv) and [sample comparisons](results/crosscheck.tsv) give the individual results.

| Noise model | Global 1% cutoff | Null maxima at or above 16.52 | Held-out false alarms | Two-host tail at 214.48 d |
|---|---:|---:|---:|---:|
| Grouped residuals | 19.81 | 8.35% | 44/5,000 (0.88%) | 51.86% |
| Fitted mixture | 28.77 | 61.47% | 42/5,000 (0.84%) | 71.37% |

Each calibration uses 20,000 no-planet simulations and 5,000 fresh validation draws. The fitted mixture produces large noise peaks more often. That raises its blind detection cutoff while making it easier to exceed the relatively small **observed** maximum. The two effects move the reported mass thresholds in opposite directions. [Calibration and shortlist diagnostics](results/calibration.tsv)

## Dependence on orbital period

All masses are in Jupiter masses. Each entry takes the larger mass across the two primary noise laws for that host, period and criterion. This is a conservative comparison of these two specific assumptions. The table has no simultaneous 95% coverage guarantee across periods or models. [All crossings and uncertainties](results/limits.tsv) · [Offline curve viewer](REPRODUCE.md#check-the-published-results)

| Period (days) | Upper limit A | Upper limit B | Blind recovery A | Blind recovery B |
|---:|---:|---:|---:|---:|
| 10 | 1.365 | 1.238 | 2.492 | 2.196 |
| 20 | 0.840 | 0.758 | 1.591 | 1.336 |
| 28.31 | 0.679 | 0.647 | 1.236 | 1.068 |
| 40 | 0.511 | 0.440 | 0.935 | 0.796 |
| 62.29 | 0.403 | 0.350 | 0.684 | 0.585 |
| 80 | 0.319 | 0.296 | 0.584 | 0.527 |
| 100 | 0.282 | 0.246 | 0.521 | 0.472 |
| 125 | 0.235 | 0.207 | 0.419 | 0.384 |
| 150 | 0.215 | 0.189 | 0.374 | 0.329 |
| 182.625 | 0.205 | 0.174 | 0.357 | 0.307 |
| 214.48 | 0.173 | 0.152 | 0.296 | 0.257 |
| 250 | 0.149 | 0.134 | 0.262 | 0.232 |
| 300 | 0.127 | 0.117 | 0.218 | 0.204 |
| 335 | 0.119 | 0.109 | 0.215 | 0.196 |
| 365.25 | 0.112 | 0.107 | 0.252 | 0.219 |
| 400 | 0.111 | 0.097 | 0.199 | 0.180 |

The blind recovery threshold rises near one year. Host confusion contributes to this feature. In the fitted-mixture trials for a benchmark planet around A, the blind search selected B above threshold in 36 of 800 trials at 335 days, 69 at 365.25 days and 24 at 400 days. The corresponding counts for a planet around B were 27, 54 and 21. Every fit includes annual parallax.

## How much the sample and orbit matter

![Changes in the mass thresholds for the two components with the HST filter, frame drift, Gaia selection and orbit shape](results/sensitivity.png)

These are **214.48-day** results in Jupiter masses. Ranges span the two noise laws. Each row changes the indicated assumption in the primary analysis. The visit-sign test uses a single resampling law.

| Selection or assumption | Upper limit A | Upper limit B | Blind recovery A | Blind recovery B |
|---|---:|---:|---:|---:|
| Gaia + HST F814W | 0.149–0.173 | 0.131–0.152 | 0.238–0.296 | 0.218–0.257 |
| Free HST frame drift | 0.163–0.183 | 0.144–0.156 | 0.244–0.294 | 0.214–0.259 |
| HST F606W in place of F814W | 0.262–0.275 | 0.242–0.243 | 0.318–0.340 | 0.288–0.303 |
| Remove Gaia multipeak visits | 0.098–0.159 | 0.080–0.136 | 0.220–0.334 | 0.175–0.252 |
| Omit shared Gaia variance in fit | 0.148–0.192 | 0.131–0.165 | 0.246–0.309 | 0.217–0.277 |
| One sign per Gaia visit | 0.166 | 0.150 | 0.257 | 0.253 |
| Eccentric injections, $e=0.5$ | 0.169–0.191 | 0.146–0.176 | 0.296–0.356 | 0.268–0.307 |
| Gaia alone | 0.417–0.437 | 0.356–0.358 | 0.504–0.508 | 0.438–0.482 |

**Instrument dependence.** Gaia alone recovers just 1.7–2.8% of benchmark planets around A and 2.6–3.9% around B. Its strongest peak is at 11.09 days on B, with a global tail fraction of 5.99–8.41%. The score at that period falls from 25.52 to 5.70 when the F814W data are included. The F606W fit instead favours 10.80 days on B. Its score falls from 27.91 to 2.36 on switching to F814W. The F606W data have one exposure per visit and a fitted HST extra scatter of 0.264 mas. The F814W data have two exposures per visit. Neither secondary peak is significant at the 1% global cutoff of its own search.

**Noise and sample dependence.** After the Gaia quality cut, the observed peak falls below the minimum-power reference for the fitted mixture. The safeguard raises that model's inferred upper limits. The difference between the two noise laws remains especially large for this reduced sample. As a separate check, adding the benchmark orbit directly to the measured data gives blind recovery of 43.6–70.2% on A and 61.2–87.0% on B. Those ranges come from applying two thresholds to the same noise realisation. They describe sensitivity to the orbital angles.

**Inclination.** Under grouped residuals the benchmark recovery on A rises from 52.9% for near-edge-on orbits ($|\cos i|<0.25$) to 93.8% for more face-on orbits ($|\cos i|\ge 0.75$). For B it rises from 68.0% to 96.0%. In the fitted mixture the same percentages are 19.6% to 62.7% for A and 39.6% to 82.1% for B. For near-edge-on orbits, the grouped-residual upper limits are 0.188 and 0.167 respectively. The eccentricity check retains a circular search and therefore measures one specific mismatch between signal and search.

[Control limits](results/control_limits.tsv) · [Control trials](results/control_recovery.tsv) · [Calibrations](results/control_calibration.tsv) · [Inclination bins](results/inclination.tsv) · [Gaia-only limits](results/gaia/limits.tsv) · [Gaia-only calibration](results/gaia/calibration.tsv)

## How often the upper limit covers the true mass

We reconstructed a new upper limit for each of **80,000 fresh injections** at 214.48 days using the original mass curves. For a true mass of 0.179275 Jupiter masses, the upper limit included the injected mass in **94.40–95.45%** of trials across the four cases. In a second check we treated each of 5,000 held-out no-planet simulations per noise law as a new observation. This shows how much the inferred limit can vary if the errors change.

| Host | Noise model | True benchmark covered | Upper limit without a planet, median [16th, 84th percentiles] | Limit below benchmark without a planet |
|---|---|---:|---:|---:|
| A | Grouped residuals | 3,818/4,000 | 0.133 [0.082, 0.164] | 94.56% |
| A | Fitted mixture | 3,776/4,000 | 0.163 [0.106, 0.210] | 62.20% |
| B | Grouped residuals | 3,801/4,000 | 0.114 [0.076, 0.143] | 99.56% |
| B | Fitted mixture | 3,814/4,000 | 0.144 [0.091, 0.185] | 80.30% |

The observed maximum is comparatively high under grouped residuals and lower than the median under the fitted mixture. This explains why the measured upper limit can be tighter for the model with poorer average sensitivity. The repeated-observation ranges above are much wider than the uncertainty from a finite simulation count in the first table.

At the four measured upper limits, 94.93–95.33% of independent injections exceeded the measured peak. At the four blind thresholds, 94.93–95.85% recovered the correct component and period. The same random draws are matched across masses, hosts and periods, so these percentages should be interpreted cell by cell. The coverage check uses the same fitted population and noise assumptions. It cannot establish coverage for unmodelled systematics or an individual orientation.

[Independent checks](results/confirmation.tsv) · [Coverage](results/coverage.tsv) · [Expected limits at all sampled periods](results/expected_limits.tsv)

## Computation and verification

The published study uses **2,529,000 simulated data sets**, comprising 2,364,000 planet injections and 165,000 no-planet simulations. The main survey uses 2,500 draws per mass at 214.48 days and 800 per mass at the other 15 periods. The counts include the controls, Gaia-only comparison and independent trials. The observed-residual ensemble is counted once. We used two initial conditions per fit, for a total of 96,654,000 optimiser starts across these simulations.

- The second start improved the primary binary-only statistic by more than 0.01 in 9,430 cases. No unconverged fits were accepted. In [2,100 additional comparisons](results/restart_check.tsv), a third start improved twice the log likelihood by more than 0.01 once, with a maximum improvement of 0.133.
- In [20 independent SciPy fits](results/reference.tsv), the largest absolute discrepancy in twice the log likelihood was below $3.3\times10^{-7}$.
- The [exhaustive checks](results/search_check.tsv) recovered the same winning host and frequency neighbourhood as the eight shortlisted peaks per host on all 15 tested data sets. Doubling the shortlist left all 40,000 primary calibration classifications unchanged at the adopted 1% thresholds. These tests do not guarantee that every continuous likelihood maximum was found.

The [reproduction instructions](REPRODUCE.md) include an offline table check and an interactive viewer for exploring both components, the two noise assumptions and the Gaia-only comparison. The [method description](METHODS.md) gives the noise model, injection convention, search and scope of the limits.

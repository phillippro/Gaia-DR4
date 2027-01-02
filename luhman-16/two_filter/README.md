# Luhman 16 AB · Testing a 214.48-day planet with both HST filters

**Gaia DR4 + HST F814W + F606W · 1 January 2027**

> **Full period range.** See the [two-filter limits from 10 to 400 days](periods/README.md) for both components at 1,008 periods, with independent injections between neighboring frequencies. This page retains the higher-count 214.48-day experiment, the direct fixed-mass test and the visit-by-visit checks.

[Mass limits](results/limits.tsv) · [Benchmark trials](results/benchmark.tsv) · [Robustness checks](results/robustness.tsv) · [Methods](METHODS.md) · [Reproduction](REPRODUCE.md)

**The two-filter analysis excludes the project's 0.179275 Jupiter-mass benchmark at 214.48 days around either A or B at the 95% level under the tested assumptions.** It finds no significant planet signal. The primary limits average over random phase and isotropic orientation for a single dark companion on a circular orbit. Lower masses at the same period remain possible.

| Host | 95% upper limit at 214.48 days | 95% upper limit using the 10–400 day search | Mass for 95% correct blind recovery |
|---|---:|---:|---:|
| A | 0.076–0.078 | 0.108–0.123 | 0.225–0.262 |
| B | 0.068–0.070 | 0.094–0.111 | 0.204–0.233 |

All masses are in Jupiter masses. The ranges span grouped residuals and a fitted noise mixture. Both upper limits use planets injected at **214.48 days**. The specified-period test compares the stronger of the two host scores at that period. The wider search compares the highest peak anywhere on either host. The last column also requires a significant detection and the correct host and period.

![Upper limits in each model compared with the benchmark mass, separately for A and B](results/mass_limits.png)

## What changed with the second filter?

The [previous F814W study](../refit/README.md) gave upper limits of 0.149–0.173 for A and 0.131–0.152 for B using the wider search. F606W alone and the earlier frame-drift test raised concerns about the benchmark. The new analysis uses both filters at **the same 12 HST visits**. It estimates a separate east and north origin for each filter, separate extra scatter and contamination probabilities, and a possible displacement shared by both filters at each visit.

| HST filter | Exposures | East offset (mas) | North offset (mas) | Extra scatter (mas) |
|---|---:|---:|---:|---:|
| F814W | 24 | −0.509 | +0.001 | 0.000 |
| F606W | 12 | −0.488 | −0.450 | 0.282 |

The **F606W minus F814W north offset is −0.451 mas**. Enforcing a common origin costs 8.79 in twice the log likelihood. In 5,000 simulations per noise law under a common origin, the tail fractions were 2.94% and 1.74%. The evidence for unequal extra scatter is less consistent, with tails of 34.25% and 1.36%. We allow separate jitter in all main fits. Both the F814W and common HST jitters reach the zero boundary. Quoted measurement errors remain in the covariance. [Filter comparisons](results/filter_tests.tsv) · [Sampling distributions](results/sampling.tsv) · [Correlation profile](results/correlation.tsv)

Gaia contributes 1,360 CCD measurements in 155 component visits, including 70 simultaneous pairs. Its A, B and common extra scatter estimates are 0.451, 0.301 and 0.813 mas. The fitted outer orbit has a 26.060-year period, eccentricity 0.3357, mass ratio 0.8288 and parallax 501.356 mas. The host-side masses are 35.10 and 29.09 Jupiter masses. The proposed planet would cause a reflex semimajor axis of **0.579 mas on A** or **0.656 mas on B**. [Measured solutions and input hashes](results/summary.json)

We use the HST B minus A convention. A is Gaia source `5353626573566855040` and B is `5353626573563200384`. These labels are reversed relative to the Gaia nearby-star figure. [Source identification](../RESULTS.md#which-source-is-a) · [Bedin et al. (2017), Table 7](https://academic.oup.com/mnras/article/470/1/1140/3896221)

## Detection and exclusion answer different questions

The fitted improvement at 214.48 days is $2\Delta\ln L=3.43$ on A and $2.87$ on B. With no planet present, **45.3–65.4%** of simulated two-host tests reach the larger measured value. The strongest wider-search peak, at **45.91 days on B**, has score 16.34 and no-planet tails of 41.5–73.8%. The global 1% cutoffs are 23.40 and 30.64. [Calibration and held-out false alarms](results/calibration.tsv) · [Period scan](results/scan.tsv)

For exclusion we ask how often a planet at the proposed mass would leave a signal **as weak as the data**. In fresh circular injections the specified-period test had **zero such cases out of 20,000 for each host and noise law**. The corresponding one-sided 95% Monte Carlo upper bound is 0.015% per cell. A zero count still allows a nonzero tail probability.

| Host | Noise generation | 95% specified-period limit [Monte Carlo interval] | 95% wider-search limit [Monte Carlo interval] | Wider-search peaks as weak as observed | Correct blind recovery |
|---|---|---:|---:|---:|---:|
| A | Grouped residuals | 0.078 [0.076, 0.080] | 0.123 [0.120, 0.126] | 15 / 20,000 | 82.44% |
| A | Fitted mixture | 0.076 [0.074, 0.079] | 0.108 [0.103, 0.113] | 20 / 20,000 | 59.73% |
| B | Grouped residuals | 0.070 [0.068, 0.072] | 0.111 [0.109, 0.113] | 2 / 20,000 | 89.52% |
| B | Fitted mixture | 0.068 [0.065, 0.070] | 0.094 [0.090, 0.097] | 8 / 20,000 | 75.90% |

The 95% limits come from independent training curves. Each trial injects the orbit before the CCD median or HST mean. The search refits the binary, sky motion, parallax, offsets, active noise terms and outlier weights for each hypothesis. At the benchmark, the fitted binary period and at least one variance changed in all 80,000 primary circular validation trials. Inverting the curves on these trials covered the true mass in **94.73–95.43%** of cases across the two main tests. [Coverage](results/coverage.tsv) · [Refitted noise](results/nuisance.tsv) · [Audit](results/audit.tsv)

![Fractions of simulated planets with a stronger measured signal and with the correct blind recovery](results/recovery.png)

The data can disfavor this mass even when the automated search would miss the correct planet. For example, in the mixture trials on A, 19,980 of 20,000 planets produced a stronger peak than measured. Only 11,946 cleared the detection cutoff at the correct host and frequency. [Recovery curves](results/recovery.tsv) · [Inclination, phase and node](results/orientation.tsv)

## How far does the exclusion hold?

- **Frame and noise choices.** All six variants pass the [planned criterion](PLAN.md) with both noise laws. They cover a common HST jitter fitted or fixed to zero, separately drifting frames, 50% correlation of the quoted filter errors, drift plus correlation, and a stricter Gaia selection. Across these fits the largest specified-period limits are **0.088 for A and 0.077 for B**. The largest limits based on the wider search are **0.137 and 0.121**, both with correlated HST errors and grouped residuals. The largest upper endpoint of any of these Monte Carlo intervals is 0.140 Jupiter masses.
- **HST visit dependence.** Dropping each visit in turn keeps both tests below the 5% criterion. Omitting the last visit weakens the wider-search result most. One-sided 95% bounds on the weak-signal fraction then reach 1.58% on A and 0.52% on B.
- **Eccentricity.** With $e=0.5$ injections in the primary and combined drift/correlation models, the largest specified-period bound is 0.12% and the largest wider-search bound is 1.00%. The search still uses circular templates.
- **Unfavorable geometries.** We also test fixed near-edge-on orientations selected for low projected response and the best physical orbit compatible with the proposed mass. We refit the noise under that planet hypothesis and draw new data from it. The largest specified-period upper bound is 0.21%. [Orientation and noise checks](results/stress.tsv)
- **Direct comparison at the proposed mass.** After optimizing the viewing angles and nuisance parameters, forcing 0.179275 Jupiter masses lowers the primary twice-log-likelihood by 13.94 on A and 19.77 on B relative to a free circular amplitude. Across the 72 direct tests, the largest 95% upper bound on the chance of a discrepancy at least as large as observed in that model is 1.62%. [Physical fits](results/physical.tsv) · [Mass profiles](results/profile.tsv) · [Likelihood-ratio calibration](results/direct.tsv)

![The blind period search and the cost of forcing circular companions of different masses](results/evidence.png)

The [simultaneous check](results/robustness.tsv) accounts for Monte Carlo error across all 304 benchmark comparisons. Its largest upper bounds are **2.13% on A** and **1.24% on B**. These bound the simulated tail probabilities under the selected models. They do not measure the probability that a planet exists.

The smaller control grids show more sampling variation. Across the six fits, independent benchmark coverage ranges from 94.16% to 96.27% for the specified-period curves and 93.87% to 95.83% for the wider search. Treat the nominal 95% limits as estimates. The benchmark decisions use fresh counts at the exact proposed mass, independently of the interpolated curves.

The conclusion is conditional on the astrometric selection, quoted errors, tested frame and covariance models, dark-companion assumption and orbit populations. It does not exclude all possible orbital geometries, unknown long-term instrumental systematics or lower-mass planets at 214.48 days. The [methods](METHODS.md) give the statistical definitions and limitations.

## Reproducibility

The main campaign includes 2,184,000 injected data sets and 246,000 no-planet simulations. The supplementary checks add 576,000 planet trials and 30,000 filter comparisons. An independent dense-matrix and SciPy calculation agreed with 60 fits to within $5.4\times10^{-6}$ in twice the log likelihood. The eight-peak shortlist per host and the full set of screened local maxima gave the same winner in all 42 audit examples. [Independent fits](results/reference.tsv) · [Search checks](results/search.tsv) · [Full reproduction steps](REPRODUCE.md)

From this directory, `python3 verify.py --checksums` checks the public tables and file digests without downloading observations or running simulations.

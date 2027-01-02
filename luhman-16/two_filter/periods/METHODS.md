# From individual measurements to a mass limit

[Results](README.md) · [Analysis choices](PLAN.md) · [Reproduce or verify](REPRODUCE.md) · [Parent measurement model](../METHODS.md)

## Scope and data

We test one dark companion on one component at a time. We use HST's B minus A convention, with Gaia sources `5353626573566855040` for A and `5353626573563200384` for B. The [original identification](../../RESULTS.md#which-source-is-a) explains the label choice. The input selection and the model are those of the [two-filter 214.48-day study](../README.md).

The primary sample has 1,360 accepted Gaia CCD measurements in 155 component transits, including 70 contemporaneous A/B pairs. The two HST filters contribute 24 F814W and 12 F606W exposures in the **same 12 visits**. The visits are four-dimensional, with two sky coordinates in each band. Each filter retains its own epoch, uncertainties, two-coordinate reference-frame offset, extra variance and outlier label. A possible common shift links the filters in each visit. Gaia also has a common term per pair and component-specific jitters. The normalized likelihood integrates over all contamination flags. Its assigned prior outlier probabilities and broad-component scales stay fixed.

The mean contains one shared eccentric visual binary, barycentric position, proper motion, parallax and the HST offsets. We optimize the 17 mean parameters and six nonnegative variances in the primary null fit. Planet fits add four coefficients for a sine and cosine in each sky coordinate. The [two-filter solver](../joint.hpp) refits the active mean, variance and outlier weights under each null and alternative. Each hypothesis has two starts. In particular a simulated planet may alter the fitted parallax, outer orbit or noise even under the binary-only hypothesis.

## Spacing and injection

The 1,965.54-day time span $T$ gives a blind frequency step of about $1/(5T)$. There are 960 frequencies equally spaced between $1/400$ and $1/10$ cycles per day, inclusive. Invert and round to nine decimal places in days for the injection grid. Take the union with the 16 historical periods, 15, 30, 45.90605839 and 60 days, all multiples of ten days, and 214 days. This gives **1,008** distinct injection periods, with extra sampling at the short-period end because the blind search is uniform in frequency. The 16 historical periods and four added reference periods form the 20 landmarks. The testing code checks the endpoints, membership and trial counts. A fraction of grid points is not a fraction of the length of a period interval.

For host-side dynamical mass $M_h$ in Jupiter masses, the axis in AU and the reflex semimajor axis in mas are

$$
a_h(P)=\left[\left(\frac{P}{365.25}\right)^2\frac{M_h}{1047.35}\right]^{1/3},\qquad
\alpha_h=\varpi\,a_h(P)\frac{m}{M_h}.
$$

The outer orbit measures the total mass on that side, including the planet. We use each generating model's host mass and parallax. The scale is fixed for converting injected masses, while parallax and the binary orbit remain free in every recovery fit. This is conditional on the generating fit. There is no independent prior on the stellar masses.

For each host and period we convert the following angular grid, in mas, into planet masses.

~~~text
0.090  0.145  0.185  0.215  0.245  0.275  0.305  0.335
0.370  0.410  0.450  0.500  0.560  0.620  0.680  0.740
0.800  0.860  0.920  1.000  1.100  1.250  1.500  1.900
~~~

We include 0.179275 Jupiter masses exactly and drop any angular trial within 0.006 mas of its amplitude. Thus each curve has 24 or 25 mass points. The benchmark at other periods tests sensitivity to the same mass. The project's proposed orbit is specifically at 214.48 days.

Circular trials have uniform phase, uniform node and uniform $\cos i$ on $[-1,1]$. Geometry and error draws are matched across mass, period and host within a training experiment. Two noise laws share angles. Grouped HC2 sign resampling preserves each of the 46 Gaia sequences and each four-coordinate HST visit as a unit. The fitted mixture instead generates component errors, spurious measurements and common shifts from the fitted normalized likelihood. See the [simulation details](../METHODS.md#simulation-and-calibration). We add the planet to the host's original CCD measurements and to both HST bands with sign $-1$ on A and $+1$ on B. We repeat the original Gaia median and HST mean **after** injection.

## Three questions

For host $h$ at period $P$, let $S_h(P)=2[\ell_h(P)-\ell_0]$ be the refitted improvement of the circular model relative to the binary. The period limits concern the true injection host, even though the search tests both hosts.

1. **If the period is specified**, compare $S_t(P)=\max[S_A(P),S_B(P)]$ with the observed two-host score at exactly $P$. These estimates apply pointwise. Choosing an interesting period after examining the observations calls for the full-search calibration for detection.
2. **If the period is unknown**, compare the largest blind score $S_b$ anywhere on either host with the corresponding measured maximum. At every trial, screen 960 frequencies per host against the realization's refitted null Jacobian with full cross-filter precision. Interpolate each interior local maximum quadratically and profile the top eight per host using the full mixture likelihood. The choice of winner is locked before fitting the specified period. This finite search, including its shortlist, is calibrated as executed.
3. **How massive must a companion be for reliable identification?** Require $S_b$ above its global 99th percentile under the null, the correct host and $|1/P_{\rm found}-1/P|<1/(2T)$. We separate significant wrong-host results from aliases at the right host. A detection need not yield a correct recovery. Exclusion need not yield either.

## Calibration and inversion

We reuse the 150,000 no-planet realizations from the six parent models, including held-out trials. We check the input and code hashes and regenerate each observation vector from the original seed. For every exact-period comparison we verify the stored optimized null likelihood and refit both alternatives using both starts. We reproduce the earlier target scores at 214.48 days and use the earlier top-eight-per-host blind statistics. The primary blind null sample has 20,000 calibration draws and 5,000 independent holdouts per law. The same sizes apply to specified-period tests at the primary landmarks. At other periods we use 6,000 plus 2,000 per law for the specified-period test. Alternative models use 8,000 plus 2,000 per law. See [calibration](results/calibration.tsv) and [fit counts](results/null_fits.tsv).

The no-planet tail at the measured score is $(1+N_{\ge})/(1+N)$. Detection uses strict exceedance of the matching 99th percentile, with the higher order statistic. For **exclusion**, we compare each simulated statistic with

$$
r=\max\{S_{\rm obs},\widehat Q_{\rm null}[\Phi(-1)]\}.
$$

The 15.87th-percentile floor prevents an unusually quiet data set from producing arbitrarily tight exclusions. This is the same minimum-power convention as [the earlier analysis](../../refit/METHODS.md). A trial is weak if $S\le r$. For each mass estimate the fraction with $S>r$. The nominal upper limit linearly interpolates the last upward crossing of 95%. All higher tested masses must also pass. The recovery calculation instead interpolates the fractions correctly identified. A missing bracket is reported separately. We never extrapolate.

All 95% Monte Carlo intervals on interpolated limits resample entire trial indices across the mass curve and vary the null floor or detection cutoff. At each calibration quantile with order rank $k$ in a sample of size $n$, draw $u\sim{\rm Beta}(k,n+1-k)$, then use the original sorted value at zero-based index $\lfloor nu\rfloor$. We retain censored resamples when computing the nearest 2.5 and 97.5 percentiles. There are 2,000 bootstrap replicates at each landmark and 1,000 elsewhere. Across-law ranges show sensitivity to the error generator. They have a different interpretation from Monte Carlo error bars.

## A conservative check on the finite grid

The interpolated crossings and their bootstrap intervals are pointwise estimates. We also publish a stricter upper grid mass for use when Monte Carlo uncertainty across many comparisons matters. We split a familywise simulation error budget of 0.05 equally between floor calibration and weak-signal counting.

- There are 2,228 distinct calibration floors, including both noise laws, all tested periods of each model and its blind search. For sample size $n$ use the smallest one-based rank $j$ with $\Pr[{\rm Bin}(n,\Phi(-1))\ge j]\le0.025/2228$. Replace the floor by this upper order statistic, then take the maximum with the observed score.
- There are at most $25\times2\times2\times2\times(1008+5\times20+2\times20)=229600$ mass comparisons, including both statistics, hosts, laws, alternative models and eccentric controls. Require the one-sided Clopper–Pearson upper bound on the weak-signal fraction at error probability $0.025/229600$ to be **below 5%**. This permits at most 11 weak trials out of 800, or 53 out of 2,000. Both stages use union bounds that allow dependence across cells.
- Take the first tested mass above every failing grid mass. The minimum grid mass is used if all pass. Leave the result empty if the maximum fails. Within a model the laws use identical mass nodes, so the maximum across both laws and both statistics is itself tested for all four comparisons. The column `guard_mj` reports this value for the primary model.

This gives simultaneous protection against simulation sampling error **at the tested points**, conditional on the fitted noise and orbit models. It does not turn the observed experiment into a uniform 95% confidence band over continuous period, eccentricity or geometry. In particular it does not test masses above the largest simulated mass. The higher-count landmarks can clear the same statistical requirement at smaller amplitudes than neighboring periods. Fine structure in this stepped comparison may come from the test grid itself.

## Independent checks

We draw fresh simulations at each interpolated specified-period, blind and 95% recovery mass, at the common conservative mass and at 0.179275 Jupiter masses. The primary challenge has 800 trials per mass, host and law, rising to 2,000 at the landmarks. Alternative and eccentric checks use 400. Trial indices remain paired within one period. Challenge streams are independent across periods and disjoint from fitting the curves.

- **Achieved power** uses the original observed statistic or detection threshold and counts successful trials at the corresponding inferred mass. Its Wilson intervals describe finite validation samples. The [validation table](results/validation.tsv) also reports weak signals at the conservative grid mass with the elevated floor. The true power at an interpolated mass can differ from 95%.
- **Coverage** fixes the benchmark mass. For each new simulated data set, temporarily use its score as the observation, apply the same floor, invert the whole original training curve and ask whether the estimated upper limit lies below the known injected mass. The [benchmark table](results/benchmark.tsv) includes the resulting coverage and the direct probability of weak signals at that mass. For a weak count $k$ in $n$ draws we give $(k+1)/(n+1)$ and the pointwise one-sided 95% Clopper–Pearson upper endpoint. Coverage can approach one at short periods where the benchmark falls below the experiment's sensitivity. The [expected limits](results/expected.tsv) use the separate no-planet holdouts in place of benchmark data.
- **Between grid points**, take the midpoint in frequency of every pair of consecutive periods. Test the arithmetic average of the neighboring blind mass limits and of their recovery masses. Also test the larger of the neighbors' conservative masses. Each test uses 400 new draws per host and law. These [1,007 midpoint checks](results/midpoints.tsv) address the blind statistic and recovery only. They do not calibrate a targeted test at the midpoint.
- **Geometry** is a population assumption. The [inclination bins](results/orientation.tsv) divide validation draws by $|\cos i|$, with the first quartile closest to edge-on. The [search-depth comparison](results/depth.tsv) fits every local maximum for a separate set of injected examples. A [second optimizer](results/matrix.tsv) uses a dense likelihood, complex-step binary derivatives and SciPy to check the production kernel at multiple periods.

## Model dependence

At all 20 landmarks we repeat the full calibration and injection procedure with the fitted common HST variance fixed to zero (`independent`), separate time slopes per band (`drift`), 0.5 correlation between the two quoted HST errors on each axis (`rho50`), drift plus that correlation (`combined`), and stricter Gaia selection (`clean`). The shared shift, when enabled, is separate from the quoted-error correlation. For the primary and combined models we also inject eccentricity 0.5 with uniform mean anomaly and argument of periastron. We retain a circular search in those experiments. The original study's leave-one-visit-out tests and direct fixed-mass comparisons were specific to 214.48 days.

The [model ranges](results/sensitivity.tsv) summarize these choices at the landmarks only. Different models have slightly different dynamical masses and hence slightly different trial mass grids. We compare the largest guarded value among them, and evaluate the benchmark directly on every grid. The [comparison with F814W](results/comparison_f814w.tsv) uses its `pc95` column for exclusion and `blind95` for correct recovery. Ratios smaller than one mean a lower mass with both filters.

All results assume the original sample, astrometric projection, measured errors, selected noise laws, fixed generating orbit for simulations and a dark companion. They do not average over unmodeled systematics or estimate a probability that a planet exists. Counts sharing angles, data, or simulation draws must not be multiplied as independent evidence.

## Optimizer and candidate-list checks

The blind statistic deliberately uses the same finite algorithm in calibration, measured data and simulated signals. We test that choice in three ways.

1. At the 960 original frequencies the current two-host scores reproduce the [earlier full profile scan](../results/scan.tsv). An independent dense-matrix calculation with complex-step derivatives and a second optimizer checks 312 model fits on observed and simulated examples. Of these, 164 use the primary model. The greatest primary difference in twice the log likelihood is $5.4\times10^{-6}$.
2. In 17 alternative-model fits the initial optimizations differ by more than 0.001, with a maximum difference of 3.57. Three cases have both filter drift and correlated errors, and 14 use the stricter Gaia selection. All 17 have at least one posterior inlier probability that changes by more than 0.1. Evaluating both implementations at identical parameter values agrees within $4.1\times 10^{-11}$ in twice the log likelihood. Allowing each method to start at the other's solution reduces the largest best-fit discrepancy to $3.9\times10^{-7}$. These checks identify competing local maxima. They cannot establish a unique global optimum.
3. In 1,008 injected examples the best peak from **every** screened local maximum differs from the shortlist in 10 cases. At the original cutoffs one classification as weak or strong changes, and no detection or correct-recovery decisions change. This is a paired numerical check with reused geometries. It does not estimate a population-level probability of missing a planet.

For an additional paired audit we repeat the standard search with two more starting conditions. One starts at the fitted binary with all additional variances zero. The other uses the fitted binary and variances $(0.2,0.1,0.7,0,0.07,0)$ in square mas. This second search has its own refitted null and its own eight candidates per host. We take the maximum log likelihood over both runs for each hypothesis, including the null, before computing the new likelihood gains. We recalibrate both procedures on 2,000 matched no-planet realizations per model and law, then compare decisions in 200 matched draws at each of 0.245, 0.41 and 0.80 mas per host, law and landmark. Models are the primary fit, combined drift and correlation, and the stricter Gaia sample. These diagnostics are separate from the mass curves.

The additional starts change 7 specified-period and 15 blind weak-signal decisions among 48,000 primary injections. They change 6 and 13 in the combined model, and 13 and 39 in the stricter Gaia sample. In any one set of 200 matched injections, the net shift in either exceedance rate is at most one percentage point. Correct-recovery decisions change in 5, 28 and 38 cases respectively. The [paired counts](results/restart.tsv) count flips in both directions. They check sensitivity at three amplitudes and cannot rule out every local maximum on the full grid.

## Large-sample follow-up

After seeing variation among initial validation rates, we select the highest miss rate separately for each host and noise model in the primary study. We use seven criteria on the grid and three between grid points. Grid criteria comprise failure to exceed the observed reference at each nominal upper limit, failure to recover at the 95% recovery mass, a weak result in either test at the conservative mass, and undercoverage of the benchmark for each test. Midpoint criteria are the blind upper-limit, recovery and conservative-mass checks. Ties go to the shortest period.

We repeat each of the 40 selected cases using 10,000 independent draws, without changing the measured references, mass curves, fitted limits or calibration thresholds. The [repeat table](results/spotcheck.tsv) gives the original and fresh miss fractions, two-sided Wilson intervals, one-sided exact upper bounds and one-sided bounds with a 0.05/40 error allocation across the repeats. These are diagnostics at selected points. They do not bound the worst possible performance throughout the continuous period interval.

## Blind limits across all eight model choices

Variation among the landmarks motivated an [additional ordered test](PLAN.md#additional-all-period-model-check) using **fresh full-search injections at every one of the 1,008 periods**. It tests the six circular scenarios and two $e=0.5$ scenarios above, each with grouped and mixture errors. A passing mass requires all 16 comparisons. Each scenario uses its own fitted scale, noise, reference and binary solution. This test uses the same mass in Jupiter masses in every scenario. The blind reference depends on the model and noise law and is common to all injected periods for that pair.

For each period and host, set $b$ to the higher primary blind 95% estimate as tabulated to ten significant digits. Sort $2.10b, 1.65b, 1.45b, 1.30b, 1.15b, b$ and 0.179275 in descending order, removing any duplicates. These choices depend only on the earlier study. We fix the list before drawing new data. At each mass we test the weak-signal probability

$$
p = \Pr\left[S_b \leq \max\left(S_{b,\mathrm{obs}}, Q_{\rm upper}\right)\right],
$$

where $Q_{\rm upper}$ is the upper calibration floor for that scenario. The table below gives the cumulative number of trials and the largest weak count permitting exclusion. A cell passes on its first successful check. Stop early for failure if the count already exceeds 39. Otherwise continue up to 1,500. New blocks use disjoint streams. The same draws are paired across mass and model where possible.

| Cumulative trials | Maximum weak count | Binomial lower tail at $p=0.05$, rounded upward |
|---:|---:|---:|
| 300 | 1 | 0.0000034844 |
| 700 | 11 | 0.0000014152 |
| 1,500 | 39 | 0.0000022480 |

We descend only after all 16 checks pass. The first failure ends that host's sequence at that period. The [reported conservative mass](results/envelope.tsv) is the lowest passing node. A directly tested benchmark can pass or be inconclusive. An unreached benchmark means a higher mass failed first. The procedure can be conservative even when a lower mass is truly excludable. A skipped test provides no evidence that a companion is present. Use the [cumulative counts](results/envelope_counts.tsv.gz) to reproduce decisions. The raw proportions from optional stopping are unsuitable as unbiased estimates of power.

**Simulation error for the combined release.** Condition on the measured sample, primary simulations, calibration and fixed ladder. At a given period and host, if any listed mass has a true weak probability of at least 5% in any scenario, consider the *first* such mass in descending order. Falsely passing it or any subsequent mass requires passing that mass in at least one particular failing scenario. Take the first such scenario in the fixed order. By a union bound over the three checks its chance of passing is at most the sum of the three binomial tails above. This reasoning needs neither independence across models nor monotonicity in mass. It does require the fixed order, fresh repetitions and stopping at the first failure. Summed across the 2,016 host-period sequences, the bound is 0.014410.

The primary grid's discrete count cutoffs leave additional room in the original error allowance. At most 225,600 comparisons have 800 draws and 4,000 have 2,000 draws. Using $F(k;n,p)=\Pr[\mathrm{Bin}(n,p)\le k]$, their error is bounded by $225600F(11;800,.05)+4000F(53;2000,.05)<0.008300$. The floor error allowance is 0.025. Thus the total probability of any spurious exclusion due to Monte Carlo sampling in the two conservative procedures is bounded by **0.04771**, using unrounded tails. The [numerical accounting](results/envelope.json) and verifier recompute this bound.

This protection concerns the finite exclusion tests under the chosen generators. The estimates can move with choice of mass spacing, assumed geometry, host mass, nuisance parameters or error model. The all-model blind mass and the primary conservative mass use different conditions and grids. One requires the blind statistic in eight scenarios. The other requires both the blind and specified-period statistics in the primary scenario. Neither implies an exclusion for every mass or period between the tested points.

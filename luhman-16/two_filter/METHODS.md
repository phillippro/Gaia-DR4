# Fitting the two HST filters and testing a fixed companion mass

[Results](README.md) · [Analysis plan](PLAN.md) · [Reproduction](REPRODUCE.md) · [Single-filter model](../refit/METHODS.md)

## Data and labels

The test concerns **one** dark companion with period 214.48 days, placed on A or on B in separate runs. The benchmark mass, 0.179275 Jupiter masses, comes from the [earlier project](../RESULTS.md). A uses Gaia source `5353626573566855040` and B uses `5353626573563200384`. We follow HST's B minus A orientation. The [original assignment check](../RESULTS.md#which-source-is-a) explains why these labels differ from those in the Gaia nearby-star figure.

We use the two Gaia DR4 CCD samples and [Bedin et al. (2017), Tables 1 and 7](https://academic.oup.com/mnras/article/470/1/1140/3896221). The [input record](../results/summary.json) and [preparation](../refit/prepare.py) are unchanged. We check identity of the Gaia rows, values, pairings and CCD records in the two prepared samples before retaining Gaia once. The stricter Gaia selection uses the previously prepared cleaned rows. We keep the original astrometric projection, parallax factors, fixed perspective correction, CCD eligibility and visit summaries.

- Gaia contributes 1,360 accepted CCD measurements in 155 component visits, comprising 70 A/B pairs and 15 singletons. The stricter selection retains 106 component visits.
- HST contributes 24 F814W exposures and 12 F606W exposures in **12 visits**. Each visit has four fitted coordinates ordered F814W east, F814W north, F606W east and F606W north. The two filter mean times differ by at most 0.0201 day. Each filter retains its own time and the RMS of its quoted errors. There is no additional square-root-of-two gain for F814W.
- A simulated companion displaces only its host in Gaia. It enters **both** HST filters with a negative sign for A and a positive sign for B. The HST measurements by themselves cannot identify the host.
- A visit omission removes all three HST exposures together. Visits 1 through 12 follow Table 7 order. The reduction records the actual number of exposures, component visits, pairs and independent sign groups for each fit.

## Shared orbit and separate reference frames

The model uses one eccentric visual Kepler orbit. Its first 13 parameters are the period, eccentricity, periastron epoch, B/A mass ratio, two barycentric position coordinates, two proper motions, parallax and four Thiele–Innes coefficients. The [original solver](../refit/core.hpp) supplies the projection, derivatives, Gaia likelihood and bounded linear solve. The period is bounded to 12–60 years, eccentricity to 0.001–0.85, periastron to J2015.5–2020.5 and mass ratio to 0.3–3.

For filter $f$ the mean HST vector is

$$
\mu_f(t)=r_B(t)-r_A(t)+o_f+d_f(t-2015.5)+s_h w_h(t).
$$

Each $o_f$ is a separate two-coordinate offset in mas. The two optional drift vectors $d_f$ have units mas/yr. The host sign $s_h$ is $-1$ on A or $+1$ on B. The planet-free model sets the wave $w_h$ to zero. The primary binary fit has 17 mean parameters and six variance parameters. Allowing drift adds four mean parameters.

### Within-visit covariance

Let $I$ denote F814W and $V$ denote F606W. For an HST visit with quoted errors $s_f$, filter jitters $j_f$, common jitter $c$, contamination flags $b_f$ and assumed correlation $\rho$ of the quoted errors, the covariance in square mas is

$$
C_{\rm HST} =
\begin{pmatrix}
s_I^2+j_I^2+c^2+9b_I & c^2+\rho s_I s_V \\
c^2+\rho s_I s_V & s_V^2+j_V^2+c^2+9b_V
\end{pmatrix}\otimes I_2.
$$

Here $I_2$ is the two-coordinate identity. The common term integrates out a random east and north displacement shared by the filters at each visit. Its variance is fitted across visits. We marginalize over the four possible pairs of filter flags. Each filter has its own label for the two axes and a fixed prior contamination probability of 0.05. The broad component adds 3 mas in quadrature to that filter. The primary model fits $j_I,j_V,c$ at $\rho=0$. A zero jitter leaves the reported errors in the covariance.

Gaia has separate A and B jitters, a common variance per simultaneous pair, and independent contamination flags with the same prior probability and 30 mas broad scale. Singletons retain the marginal variance. We keep the large Gaia B excursion in the data. All component densities include their normalizations and log determinants. The posterior probability of each contamination state changes whenever the residuals or covariance change. The prior fractions and broad scales remain fixed.

| Model | Change from the primary model |
|---|---|
| `joint` | Both filters, distinct offsets and jitters, fitted shared jitter |
| `independent` | Fix common HST jitter to zero, retain the paired Gaia term |
| `drift` | Add an independent east and north slope per filter |
| `rho50` | Correlate the two filters' quoted errors by 0.5 on each axis |
| `combined` | Fit both slopes per filter and use $\rho=0.5$ |
| `clean` | Exclude multiple-peak and blended Gaia measurements |
| `omit01` … `omit12` | Leave out one entire HST visit from the primary model |

The [correlation profile](results/correlation.tsv) varies nonnegative $\rho$ from 0 through 0.95 with and without slopes. Only the preselected correlations 0 and 0.5 have calibrated injection tests. The raw correlation of fitted residuals is descriptive. It is affected by the estimated orbit, plate origins and slopes.

### Numerical fits

We maximize the full mixture likelihood by bounded Gauss–Newton and Fisher scoring steps with a likelihood line search. Conditional linear projection handles large changes along the outer-orbit degeneracy. We use variance coordinates with explicit zero boundaries. The stopping tolerance on the predicted gain is $2\times10^{-7}$, tightened for the initial fit. Each null fit starts at the measured solution and at an alternative solution with inflated noise. A wave fit starts at the realization's refitted null and at the inflated-noise start. The larger likelihood wins. [The joint kernel](joint.hpp) eliminates the four signal columns by a Schur complement while keeping all cross-filter weights.

Each trial refits the binary, parallax, proper motion, all active frame and noise parameters and the posterior mixture weights in every hypothesis. The [audit](results/audit.tsv) counts optimized hypotheses before multiplying by two starts. For injected data, `period_changed` and `noise_changed` compare the null against the injected host at the exact period. For no-planet samples those columns compare the null against the expanded winner. A change requires more than $10^{-7}$ yr or $10^{-8}$ square mas. Diagnostic iteration and second-start counts include all proposals. An invalid batch halts the run.

## Simulation and calibration

The [signal generator](../refit/simulate.py) uses the largest singular value $a$ of the relative orbit's coefficient matrix, parallax $\varpi$, and binary period $P_{AB}$ in years. The total dynamical mass is $1047.35(a/\varpi)^3/P_{AB}^2$ Jupiter masses. We split it with the fitted mass ratio. For host-side mass $M$ including the companion, period $P$ in days, and dark companion mass $m$, the angular reflex semimajor axis is

$$
\alpha=\varpi\left[\left(\frac{P}{365.25}\right)^2\frac{M}{1047.35}\right]^{1/3}\frac{m}{M}.
$$

Each simulation uses the generating binary's scale. We inject at every original CCD and exposure time and direction. We restore the within-visit measurement deviations before the Gaia median or HST mean. Their signs follow the visit. The geometry is uniform in phase and node with uniform $\cos i$ on $[-1,1]$. The primary orbit is circular. The $e=0.5$ check draws uniform argument of periastron and mean anomaly and uses the same circular search. It tests the loss of power from that mismatch.

**Grouped residuals.** We whiten each observation block with the full posterior mean precision. For the corresponding whitened hat-matrix block $H$, we apply $(I-H)^{-1/2}$ to the whitened residual and transform back. Each HST block has four coordinates. One random sign preserves their joint residual pattern. Gaia uses one sign per continuous observing sequence with gaps no longer than a day, giving 46 signs in the main sample. These draws condition on the observed contamination amplitudes and signs within each block.

**Fitted mixture.** We draw independent contamination states, noise and common displacements from the fitted normalized mixture. Each HST visit has two common displacement coordinates and two separate filter flags. The prescribed $\rho$ term uses an additional shared standardized deviate per axis. The positions of outliers can change.

The binary and noise fit uses the same model in both resampling laws. The two laws share angle draws. The same error realization and angles are reused across hosts and masses within a given experiment. Calibration, held-out nulls, the mass grid, independent circular injections, eccentric injections and the supplementary checks use separate random streams. Corresponding variant results are correlated. Counts are per configuration and cannot be pooled as independent evidence.

## Statistics and limits

For component $h$ and period $P$, the signal has four free sky-plane sine and cosine coefficients. The statistic is $S_h(P)=2[\ell_h(P)-\ell_0]$, with both log likelihoods optimized. All upper limits here concern an injection at **214.48 days**.

| Column | Statistic |
|---|---|
| `target` | Larger of the A and B scores at the specified period |
| `blind` | Largest refitted peak in the two-host 10–400 day search |
| `A` or `B` | Score of the specified host alone at 214.48 days |
| `target_detect` | Mass needed for 95% of targeted two-host scores to cross their 1% false-alarm cutoff |
| `recovered` | Mass needed for 95% correct blind recovery |

The blind search projects the four signal columns against the current null Jacobian on an equally spaced frequency grid, including cross-filter precision in both the projection and signal Gram matrix. Spacing is at most $1/(5T)$ for time span $T$. The primary grid has 960 frequencies. We interpolate each interior local maximum with a parabola, then refit the eight highest proposals **per host** using the full likelihood. This calibrated search is finite. We select the blind winner before the specified-period tests. The calibration and held-out nulls of all six full-data models also refit 16 per host for comparison. The reported statistic always uses eight. The [full grid](results/scan.tsv) and [all local maxima checks](results/search.tsv) are additional diagnostics.

For detection we use the empirical 99th percentile of the matching no-planet statistic, taking the higher order statistic. We count a detection only if the statistic exceeds it. The reported null tail is $(1+N_{\geq})/(1+N)$. We verify the thresholds on fresh nulls. Correct blind recovery requires the right host and $|1/P_{\rm found}-1/P|<1/(2T)$. A significant peak with a different host is counted first as a wrong host. An alias has the right host and wrong frequency.

For exclusion we set $r=\max(S_{\rm obs},q_0)$, where $q_0$ is the matching no-planet 15.8655th percentile. This lower bound protects against unusually quiet observations. The minimum-power convention follows the [previous analysis](../refit/METHODS.md). We count $k$ out of $n$ trials with $S\leq r$. The estimated tail uses $(k+1)/(n+1)$. The reported 95% Monte Carlo upper bound is the one-sided Clopper–Pearson endpoint $\mathrm{Beta}^{-1}(0.95;k+1,n-k)$, or one if all trials are weak. A zero count therefore has a finite upper bound. This interval characterizes simulation error conditional on the fitted model and reference. The `upper95_high_floor` column repeats it with the upper 97.5th percentile of the resampled floor.

The [plan](PLAN.md) requires the upper bound to lie below 5% on both statistics, both noise laws and the model checks before describing the circular, orientation-averaged result as robust. We test hosts separately. The probabilities refer to simulated data under an assumed planet. A posterior probability of planet occurrence would require a different analysis with explicit priors.

For a mass curve we linearly interpolate the last upward crossing of 95% strict exceedance. Every larger mass on the grid must also pass. We use no extrapolation. The 95% Monte Carlo intervals use 2,000 paired bootstrap resamples, keeping each draw index aligned across masses. Threshold or floor uncertainty is included through bootstrap order statistics of the calibration sample. The independent coverage test applies these same curves to fresh benchmark trials and counts the limits below the known true mass. Expected limits use held-out no-planet data. These are conditional, pointwise limits. There is no simultaneous confidence interval over all noise models or orbits.


## Supplementary checks

These tests complement the planned peak-height comparisons. Their results are reported separately. They do not change the decision thresholds or the simulated mass grid.

### Can a favorable orientation fit at the proposed mass?

For a circular planet the four free wave coefficients form a $2\times 2$ matrix. The constrained fit uses

$$
A=\alpha(p,m)R(\Omega)\operatorname{diag}(1,\cos i)R(\phi)
$$

with the ordinary plane rotation $R$. The phase $\phi$ refers to J2017.5 and the node angle $\Omega$ is measured from the east axis towards north for this matrix convention. The apparent reflex semimajor axis is the largest singular value. It varies as the fitted binary parameters $p$ change, even with $m$ fixed. We include its derivatives with respect to period, mass ratio, parallax and the visual-orbit coefficients.

[The physical-mass fit](physical_check.py) uses constrained optimization with a QR change of coordinates. We minimize the projected signal strength in the linearized, precision-weighted orbit fit to identify a weak geometry. We also find a starting geometry using the actual residuals. For the nonlinear likelihood these two proposals and a grid of 144 additional geometries each get two noise starts. A further 60 starts perturb the current best angles and initialize the nuisance terms by independently fitting the wave-subtracted data. The best likelihood must be replicated to $10^{-5}$ in log likelihood. The [table](results/physical.tsv) gives the replication counts. A narrow optimum in the stricter Gaia selection for B was found by only one broad start. The additional starts reproduce it. This search does not prove a continuous global optimum.

We repeat the specified-period test in three deliberately different situations, with **5,000** trials per model, host, law and case.

1. `weak_axis` fixes the geometry of lowest linearized response and uses the binary-only noise fit.
2. `profile_axis` fixes the most favorable nonlinear geometry in the actual data and uses the binary and noise fitted **with** the proposed planet.
3. `profile_random` uses that same companion-compatible noise and binary fit with new isotropic circular orbits.

In the latter two cases the grouped residuals are computed after subtracting the physical planet. Their leverage uses the derivative of the mass-dependent wave at fixed angles. We remove the generating wave from the simulated mean before injecting the requested geometry at the individual timestamps. There is no double injection. The [stress tests](results/stress.tsv) compare the larger of the two host scores with the original targeted reference.

The [physical mass profiles](results/profile.tsv) repeat the constrained fit from 0.01 to 0.22 Jupiter masses plus the benchmark. Each fit uses the same starts plus the unconstrained wave's orientation. We also check that the singular-value decomposition reproduces the free likelihood at its implied mass. If the best solution has been reached only once, further starts perturb the full set of parameters in scaled coordinates. The curves give a likelihood diagnostic. We obtain confidence limits from the simulations.

### Independent fixed-mass likelihood ratio

At the specified period and host we also compare a free circular signal with the fixed-mass orbit,

$$
D=2\{\ell_{\rm free}-\ell_{m=0.179275}\}.
$$

Both fits re-estimate the binary, noise, offsets and permitted drift. This two-sided discrepancy can be large if the data prefer either smaller or larger motion. In the observed data the unconstrained amplitudes are smaller. The [direct calibration](direct_test.py) uses **3,000 fresh simulations** per case defined above, independently of the peak-height checks. It counts $D_{\rm sim}\ge D_{\rm obs}$. The null of this comparison **contains the proposed planet**. Each scenario gives a conditional calibration at selected nuisance parameters.

In each simulation the physical optimization starts at the generating geometry and parameters. A feasible generating state is retained as a fallback. Keeping a suboptimal forced fit can only increase its simulated discrepancy for a given free likelihood. The unconstrained fit takes the better of its two usual starts and a restart at the forced solution. We record fit flags, free-fit improvements and the empirical 95th and 99th percentiles. No asymptotic chi-square calibration is assumed. [Direct results](results/direct.tsv)

### Do the filters need separate parameters?

The [filter checks](filter_check.py) constrain the primary binary-only fit to a common offset, common excess variance, or both. Each restricted fit retains the quoted filter errors and shared visit term. We generate 5,000 trials under each restriction and noise law, recomputing the restricted leverage and residuals. The comparison uses twice the log-likelihood gain of the separate model over the corresponding restricted fit. This accounts for the jitter variances reaching zero. These checks describe the requested model. We retain separate filter parameters throughout. [Filter results](results/filter_tests.tsv)

### Numerical verification

An [independent implementation](dense_check.py) solves Kepler's equation in NumPy, differentiates the nonlinear elements by complex steps, constructs dense covariance matrices for every contamination pattern, and optimizes with SciPy L-BFGS-B. It checks the binary, both 214.48-day alternatives and the winning period on measured and simulated data for three model configurations. [Reference fits](results/reference.tsv)

The tests in [test_joint_filters.py](test_joint_filters.py) check the signs, raw visit counts, zero-mass injection, paired residual draws, leverage, covariances, log densities, variance scores, physical scale derivatives, target fitting and full-matrix least-squares screening. The [offline verifier](verify.py) independently recounts trials, checks the binomial equation for each upper bound, reconstructs the mass crossings and validates the reported diagnostic tables.

### Simultaneous Monte Carlo check

The [robustness table](results/robustness.tsv) adds a conservative accounting for the number of simulation comparisons. There are 48 primary and alternative circular comparisons, 96 visit omissions, 16 eccentric checks, 72 additional orientation checks and 72 direct likelihood-ratio checks. The first three counts include the specified-period and blind statistics for each host and noise law. The count omits single-host diagnostics, detection cutoffs and filter-equality tests.

For each of these 304 benchmark comparisons we invert the binomial lower tail with error probability $0.05/304$. We report the largest resulting upper endpoint per group, test and component. The Bonferroni bound requires no independence across comparisons. It applies to **Monte Carlo uncertainty in the conditional tail probabilities** for the listed configurations, given each calibration and fitted nuisance model. It does not assign a probability to planet existence, account for all possible systematic errors, or turn the pointwise mass curves into simultaneous confidence bands.

### Scope

The simulations condition on the observation times, quoted errors, selection and within-visit measurement shapes. The primary model assumes independent HST visits after the frame terms. Seasonal instrumental effects outside these models, large unmodelled distortions, more eccentric or luminous companions, and multiple-planet solutions can change the inference. No all-orientations theorem follows from the random-orbit limits or the additional stress tests.

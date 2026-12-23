# Estimating planet mass limits for Luhman 16 AB

[Results](README.md) · [Original astrometry and source identification](../RESULTS.md) · [Reproduction](REPRODUCE.md)

## What the limits describe

We test one dark, dynamically light companion at a time. Each host has its own absolute Gaia orbit. HST measures the **relative** position B minus A. Consequently a displacement of A enters HST with a minus sign and a displacement of B with a plus sign. Our labels follow the HST position angle. They are reversed relative to [Gaia Collaboration, Fig. 7](https://arxiv.org/pdf/2612.03619#page=12).

| Working host | Gaia DR4 source ID | Accepted CCDs | Component visits |
|---|---|---:|---:|
| A | `5353626573566855040` | 701 | 80 |
| B | `5353626573563200384` | 659 | 75 |

We use the same public inputs as the [earlier analysis](../results/summary.json). The primary sample has 70 paired Gaia visits, 15 singletons and 12 HST visits with east and north coordinates. The HST measurements come from [Bedin et al. (2017), Table 7](https://academic.oup.com/mnras/article/470/1/1140/3896221). The primary fit uses both F814W exposures per visit. The F606W check substitutes one exposure per visit. The joint time span is 1,965.52 days. Gaia alone spans 1,885.85 days. The original archive selection, tangent plane, parallax factors, barycentric time correction and AGIS eligibility are held fixed throughout.

## Outer orbit and measurement errors

The model follows [orbit.py](../orbit.py). It fits the period, eccentricity, periastron epoch, mass ratio, four Thiele–Innes coefficients, sky position, proper motion, parallax and two HST frame offsets. The Gaia-only fit omits the offsets. The drift test adds two HST slopes. The perspective correction uses the same fixed radial velocity of 22.2 km/s as the earlier fit. The bounds are 12–60 years in period, 0.001–0.85 in eccentricity, J2015.5–2020.5 in periastron and 0.3–3 in mass ratio. The visual orbit is evaluated through Kepler's equation at each iteration.

Let $s_i$ be the median formal error of the accepted Gaia CCDs or the root mean square of the HST errors. We do not divide by the square root of the exposure count. Let $j_A$, $j_B$ and $j_H$ be nonnegative excess standard deviations and let $c$ be the standard deviation of a shared Gaia displacement. For a pair with latent contamination flags $b_A,b_B$ the covariance in square mas is

$$
C = \operatorname{diag}(s_i^2+j_i^2+30^2 b_i) + c^2\mathbf{1}\mathbf{1}^{\mathsf T}.
$$

Each singleton retains its marginal variance including $c^2$. For an HST visit the covariance is $(s_H^2+j_H^2+3^2 b_H)I_2$. The two HST axes share one flag. Gaia flags are independent a priori. We sum the normalised Gaussian densities over every flag configuration with prior probability 0.05 for a broad component. The broad widths and the contamination prior match the pilot and stay fixed. The likelihood includes the log determinant. The large Gaia B excursion remains in the data.

For every simulated or observed data set, the binary-only and binary-plus-signal fits separately optimise **all applicable orbital, sky, frame and noise parameters**. Each likelihood evaluation updates the posterior outlier probabilities. Jitter variances can reach zero. We use Gauss–Newton updates for the sky model, constrained Fisher scoring for the variances and step halving against the marginal log likelihood. A conditional linear solve handles large changes along the period–eccentricity degeneracy. The stopping tolerance on the directional score is $2\times 10^{-7}$.

Every model gets two starts. For the null we start at the observed correlated fit and at the independent fit with enlarged noise variances. For an alternative we start from that data set's null with zero signal and from the same enlarged-noise start. The better likelihood wins. In early single-start checks an injected signal could push all HST visits into the broad component. [The regression test](test_refit.py) exercises that case. The published simulations use the corrected two-start procedure throughout.

## Noise realisations and injection

- **Grouped residuals** use the full fitted residual vector with a leverage adjustment. For each original visit, let $R^T R$ equal the posterior mean precision, $J$ be the binary Jacobian and $H$ be that visit's diagonal block of the whitened hat matrix. The corrected residual is $R^{-1}(I-H)^{-1/2}Rr$. We apply one random sign per continuous Gaia sequence with gaps no longer than a day, preserving A/B pairing and short-lag patterns. This gives 46 Gaia sequences and 12 HST signs. HST signs are common to both coordinates. The visit-sign check instead uses 85 separate Gaia signs. This resampling conditions on the observed outlier sizes.
- **Fitted mixture** draws fresh independent errors, a common Gaussian deviate per Gaia block and new outlier flags from the fitted generative model. It allows rare events at different dates. The fitted HST extra variance can be zero even with nonzero quoted HST errors. Both noise laws use the same likelihood and search unless a control explicitly changes it.
- **Observed residuals** add a signal to the actual measurements with no new visit noise. The two classifications apply the respective primary thresholds to those same draws. This check measures phase and orientation sensitivity for one realised error pattern.

The random geometry is uniform in phase and node, with $\cos i$ uniform on $[-1,1]$. The primary reflex orbit is circular. The eccentricity check uses $e=0.5$ with random argument of periastron and uniform mean anomaly, retaining the circular search. Geometry and random noise are matched across masses, periods and hosts within each experiment. Calibration, validation, injection and confirmation draws have separate random streams.

Each simulated visit centre is the fitted binary prediction plus the simulated visit error. We restore the measured deviations of individual CCDs or exposures about their centre, optionally reversing their sign, and add the projected planet displacement at each individual timestamp and direction. Only then do we take the Gaia median or HST mean. With zero injection this exactly restores the intended visit centres to rounding precision. The within-visit shape is conditional on the observed sample. We do not simulate image formation, reprocess AGIS or use the scatter of individual CCDs as independent visit information.

Let $a$ be the largest singular value of the relative orbit's coefficient matrix, $\varpi$ the fitted parallax and $P_{AB}$ the binary period in years. With the pilot's mass conversion, $M_{AB}=1047.35(a/\varpi)^3/P_{AB}^2$ in Jupiter masses. We split this total using $q=M_B/M_A$. For injected period $P$ in days, mass $m$ and host-side dynamical mass $M$, the reflex semimajor axis in mas is

$$
\alpha=\varpi\left[\left(\frac{P}{365.25}\right)^2\frac{M}{1047.35}\right]^{1/3}\frac{m}{M}.
$$

The resolved outer orbit constrains the total subsystem mass. A dark planet shares that total with its host. The pilot added the planet mass to the fitted host mass. This small convention change is explicit here. The injection uses fixed physical scales from the measured fit for that sample. The orbit and parallax are re-estimated in the recovery. The null-refit quantiles in [summary.json](results/summary.json) describe the sampling scatter of the conversion.

## Search and decision rules

For each data set the binary-only solution supplies its own Jacobian and full block weights. We project four sky-plane circular basis columns against that Jacobian on evenly spaced frequencies from 1/400 to 1/10 per day. There are 960 grid points in the joint fit and 921 with Gaia alone. The spacing is at most $1/(5T)$. We refine each interior local maximum by a parabola through the three adjacent screen scores. This is a frequency proposal. The final score uses the independently optimised normalised likelihood,

$$
S(h,P) = 2[\log L(\mathrm{binary}+\mathrm{wave}_{h,P})-\log L(\mathrm{binary})].
$$

The blind statistic $S_{\max}$ is the maximum refitted score among the top eight proposals **per host**. This is a calibrated search with a finite candidate list. It does not claim a global continuous optimum. The two models are nested at zero signal. The injected period is scored separately after selecting the blind winner. It cannot enter the blind list through the fixed-period test.

The calibration uses the upper empirical 99th percentile of the null maxima with the higher order statistic. A new signal must strictly exceed that threshold. False-alarm fractions at the observed statistic use $(1+N_{\ge})/(1+N)$. We check the cut on a disjoint hold-out sample. A separate targeted threshold uses the maximum over the two known-period host tests at 214.48 days. It accounts for those two tests only.

| Column in [limits.tsv](results/limits.tsv) | Criterion in the injected sample |
|---|---|
| `blind50`, `blind90`, `blind95` | At least 50%, 90% or 95% clear the blind cut, select the injected host and satisfy $\lvert f_{\rm best}-f_{\rm inj}\rvert<1/(2T)$. |
| `any95` | 95% clear the blind cut anywhere, including aliases and incorrect host assignments. |
| `data95` | 95% produce a blind maximum above the measured maximum. |
| `pc95` | The conditional upper limit, with a minimum-power safeguard as described below. |
| `fixed95` | At the specified host and 214.48 days, 95% exceed that host's observed fixed-period score. |
| `known95` | At the specified host and 214.48 days, 95% exceed the two-host targeted threshold. No host ranking is required. |

The inversion of simulated power follows the principle used by [Cumming et al. (2008), §2.5](https://arxiv.org/pdf/0803.3357#page=7) and related [PHASES astrometry searches](https://arxiv.org/abs/1010.4044). We use the largest refitted two-host statistic for the main inversion. Under a given mass and period, an unusually small observed maximum disfavors that mass. This test does not require the simulated winner to be at the injected period. A weak observed peak by chance can lead to a spuriously stringent upper limit. Following the minimum-power convention of [Cowan et al. (2011)](https://arxiv.org/abs/1105.3166), the reference for `pc95` is the larger of the measured maximum and the 15.87th percentile of zero-signal maxima. This enforces minimum rejection power under the no-planet model. We publish the raw crossing too. These are conditional, orientation-averaged, pointwise simulations. They provide neither posterior probabilities nor simultaneous confidence across all periods and possible orbits.

We interpolate linearly in mass at the **last** upward crossing. Every larger sampled mass must pass. Unbracketed crossings are marked above or below the sampled range. Each cell has a Wilson interval. We use 2,000 paired bootstrap replicates for the threshold intervals, resampling complete trial indices across masses and varying the null cut through the bootstrap distribution of its order statistic. For rank $k$ in $n$ samples, we draw a Beta$(k,n+1-k)$ quantile and evaluate it on the empirical distribution. We retain unbracketed resamples when computing the interval endpoints. A blank endpoint means the grid did not bracket that percentile. The intervals quantify Monte Carlo precision conditional on the setup. They do not cover astrophysical, calibration, model or interpolation uncertainties.

## Expected limits and independent coverage

For a new search maximum $s$, we replace the observed maximum with $s$ while keeping the calibrated minimum-power reference and training injections fixed. At each grid mass the estimated probability is the fraction of the simulated maxima strictly above this reference. We invert the full curve again, with the same last-crossing rule.

The [expected limits](results/expected_limits.tsv) use each of the 5,000 held-out null maxima per noise law. We report the median and the 2.5th, 16th, 84th and 97.5th percentiles. The lower percentiles can coincide when the minimum-power bound binds. The fraction of limits below 0.179275 Jupiter masses estimates how often a no-planet observation under the model could exclude that benchmark.

For the [coverage test](results/coverage.tsv) we instead use the 4,000 fresh simulations for each of five masses, two components and two noise laws at 214.48 days. These draws are independent of the training grid and matched by index across masses. A limit covers the true injected mass if it is at least as large. The test applies the same global-maximum upper-limit procedure to every mass, including those chosen using fixed-period or blind-recovery criteria. The columns named for those criteria identify the **injected masses**. Coverage can reach 100% for masses below the power floor's implied mass. The estimated coverage is conditional on the primary calibration, observing times and injection population. We also [check each original criterion directly](results/confirmation.tsv).

## Limits of the experiment

The fitted outer arc covers only about one fifth of the binary period. Relative HST measurements alone cannot identify the host. Sparse sampling, the Earth-year parallax term, colour and frame systematics, the fixed contamination prior and long-timescale correlations can affect sensitivity. The test holds the visit selection fixed and omits later HST epochs, absolute frame recalibration, full space motion, differential light time and three-body dynamics. No limit here applies to arbitrary phase, eccentricity, multiple planets, luminous companions or unsampled periods. The alternative noise laws and data selections reuse measurements and cannot provide independent confirmation.

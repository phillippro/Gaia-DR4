# Comparing eccentricity and mutual inclination

[Overview](README.md) · [Files and provenance](DATA.md) · [Orbit summaries](tables/orbit_posteriors.csv)

## What is being estimated?

Let $x=\max(e_1,e_2)$ and let $\psi$ be the directed mutual inclination of one designated pair per host, ordered by orbital period. We estimate $F_t(x)=\Pr(\psi\le t\mid x)$ for the selected pairs. Distinct empirical questions include whether $F_{15^\circ}$ varies with $x$, how large $F_{\psi_\odot}(x_\odot)$ is, and where the total angular momentum deficit falls in a distribution of new pairs. The subscript $\odot$ refers to Jupiter and Saturn at J2000.

The fits are exploratory. Several checks followed inspection of eccentricities, model sensitivity and influential stars. The 82 hosts have different histories of discovery, follow-up, RV availability and target selection. None of the likelihoods here includes a survey-wide historical inclusion probability. A cut on listed mass or a synthetic recovery test cannot supply that probability.

## From two orbits to one host likelihood

The underlying Keplerian fits used radial velocities (RV), Gaia DR4 epoch astrometry and, when available, an early two-coordinate position. Additional modeled companions, offsets, jitter and astrometric parameters enter the orbit fit as nuisance parameters. The primary sample contributes 3,960,000 retained continuous configurations. Individual orbit draws carry correlated eccentricities, sky orientations and other fitted parameters.

With both poles in the same frame,

$$
\cos\psi=\cos i_1\cos i_2+\sin i_1\sin i_2\cos(\Omega_1-\Omega_2).
$$

[The reference calculation](code/compare.py) uses the cross product and dot product together in `atan2` for stability. Shifting one ascending node by 180° flips the sign of the second term alone. For example, 22° and 35° inclinations with equal nodes give 13°, and opposite nodes give 57°. Reversing one entire pole yields the supplementary angle. Folding all inclinations to acute values would erase that distinction.

For each continuous configuration, the analysis evaluates four combinations of node shifts, four combinations of periastron shifts at fixed mean anomaly, and four choices of signs of the two cosines of inclination. Joint likelihood weights across these 64 possibilities combine into at most four distinct directed tilts. The RV signal can distinguish among these possibilities. Their relative probabilities depend on the data and prior.

Write $q$ for the interim density of tilt, $c=0.94$ for the upper limit of both uniform interim eccentricity priors, and $\mathcal L_{sa}$ for the likelihood of orientation $a$ on draw $s$. For a population density $g_\theta$ of the two eccentricities and conditional tilt density $f_\theta$, the host contribution is proportional to

$$
\pi_{sa}\propto\mathcal L_{sa}\frac{q(\psi_{sa})}{\sin\psi_{sa}},
\qquad \sum_a\pi_{sa}=1,
$$

$$
L_j(\theta)\propto
\frac{1}{N_j}\sum_s c^2 g_\theta(e_{1s},e_{2s})
\sum_a\pi_{sa}\frac{f_\theta(\psi_{sa}\mid x_s)}{q(\psi_{sa})}.
$$

This removes the interim priors while keeping the eccentricities and all angle probabilities on the same draw. The constant factors cancel in model comparisons on identical hosts and orbit solutions. The [grids](inputs/grids/) compress this calculation before the product over stars. Alternative solutions for a given host appear in separate samples.

## Population models and prediction

Each pair draws one component label shared by its two eccentricities. Conditional on that label, both are independent draws from the same density. Two components are half-normal with widths 0.08 and 0.25 truncated at $c$. The third is uniform up to $c$. Mixture weights have a Dirichlet(1,1,1) prior. This exchangeable form allows correlated eccentricities but imposes no stability boundary. See [inner and outer orbit checks](tables/order_results.csv) for a separate analysis.

For the standard fits let

$$
u(x)=\operatorname{logit}^{-1}\left(a+\beta\frac{x-0.25}{0.20}\right).
$$

The prior on $u(0.25)$ is uniform and $\beta$ is standard normal. We also fit the point hypothesis $\beta=0$. The two angular families are as follows.

- **Two Fisher components.** Order two independent log-uniform scales between 0.2° and 60°. With $t$ and $s$ in radians, each component has CDF $[1-\exp(-(1-\cos t)/s^2)]/[1-\exp(-2/s^2)]$. The broader component receives weight $u(x)$.
- **Half-normal.** Truncate at 180° and vary the scale as $0.2^\circ \times 300^{u(x)}$.

A positive $\beta$ broadens the angular distribution. The column `p_increase` gives the probability of that sign. The change `delta15` is $F_{15^\circ}(0.40)-F_{15^\circ}(0.10)$ and is positive for **more** alignment at higher eccentricity. The column `p_rare` measures the posterior probability that $F_{\psi_\odot}(x_\odot)<0.05$. It differs from the fraction `Fjs_solar` itself.

Additional runs halve or double the slope prior width. The `matched` runs anchor the intercept at $x_\odot$ and place the same log-uniform prior on the Solar-angle fraction over the two families' overlapping support. See [case definitions](tables/cases.csv).

The [integrator](code/quadrature.py) adapts its proposal in two pilot stages. The primary calculation uses eight independently scrambled Sobol integrations with 32,768 points each per family and slope choice. The [integration diagnostics](tables/integration.csv) include effective sample sizes, maximum weights, numerical errors and invalid interpolation mass. Diagnostics cannot rule out missed modes in the original orbit fits.

For star $j$ the held-out log score is $\log Z-\log Z_{-j}$ up to a constant shared by the trend and constant models. Sum paired score differences and multiply their sample standard deviation by $\sqrt{N}$ for the paired standard error. This measures between-star variation. The [deletions](tables/deletions.csv) and the [transfer between 15 and 67 hosts](tables/transfer.csv) address different predictions. No overlapping samples are multiplied together.

## Two ways to measure orbital excitation

We use [JPL mean elements](https://ssd.jpl.nasa.gov/planets/approx_pos.html) and [mass parameters](https://ssd.jpl.nasa.gov/astro_par.html) at J2000. The eccentricities are 0.04838624 and 0.05386179, and $\psi_\odot=1.251865292^\circ$. In the small-companion approximation, define $w$ as the inner planet's fraction of circular angular momentum, proportional to $m\sqrt a$. Write $h_1=w\sqrt{1-e_1^2}$ and $h_2=(1-w)\sqrt{1-e_2^2}$. Then

$$
D=1-\sqrt{h_1^2+h_2^2+2h_1h_2\cos\psi},\quad
D_e=1-h_1-h_2,\quad D_i=D-D_e .
$$

**Total excitation.** The comparison fixes $w$ to Jupiter's share for every pair and uses $D_\odot=0.00130107$. This standardizes the mass and semimajor-axis weights. [The numerical integral](code/deficit.py) changes variables to $u_j=\sqrt{1-\sqrt{1-e_j^2}}$. The condition $D_e\le D_\odot$ becomes a quarter ellipse. At each eccentricity pair inside it, integrate the tilt CDF to the largest allowed angle. The code splits the quadrature at $e_1=e_2$. The hypothetical coplanar comparison sets both the reference and comparison tilts to zero.

![Comparison at the Solar angular momentum weights](assets/fig_excitation.png)

The inferred percentile depends on the shape of the distribution. A [flexible mixture](tables/profile_summary.csv) permits roughly 0.15% to 6.19% for the same total-deficit comparison within one natural log-likelihood unit of its optimum. The range describes likelihood sensitivity without calibrated coverage. It is distinct from the Bayesian intervals in the overview.

**Tilt relative to eccentricity.** For any positive angular momenta, if $D_e>0$, put $d_j=1/\sqrt{1-e_j^2}-1$. Maximizing over their relative weights gives

$$
\frac{D_i}{D_e}\le B=\frac{2\sin^2(\psi/2)}{d_1+d_2+2\sqrt{d_1d_2}\cos(\psi/2)}.
$$

The actual Solar ratio is 0.03907. Its geometric bound is 0.04557. Thus $B\le0.03907$ is a sufficient condition for a pair's actual ratio to be at most the Solar ratio. In the [smooth profile](tables/ratio_summary.csv) the fraction meeting this sufficient condition reaches down to about 21.0% within one log unit. Permitting a discontinuity at the threshold [lowers it to about 11.1%](tables/split_summary.csv). This tests a ratio, so neither number estimates the prevalence of angles below 1.25°.

## Hipparcos and 14 Her

The provisional [HipTyc-DR4 v0.4 calibration](https://github.com/sefffal/HipTyc/releases/tag/v0.4) supplies Recipe B positions, covariance, frame and perspective corrections and excess Gaia position variance. The initial projection used 6,093 positive-error local records. The matched check uses the [ESA Java-tool export](https://www.cosmos.esa.int/web/hipparcos/hipparcos-2) with 6,072 accepted records and 21 rejections across 59 stars. The two inputs describe the same observations.

[The scan audit](code/hipparcos.py) fits the five weighted position, parallax and motion columns by QR decomposition, reproduces each reference epoch and checks the residual projection. Each calibrated position enters once. A separate curvature test uses only residual components orthogonal to the five columns. The screened variant drops residuals for HD 142 and HD 34445. [Scan diagnostics](tables/hip_java_audit.csv) and [population changes](tables/hip_java_summary.csv) are available separately.

In [all 1,711 omissions of two early positions](tables/hip_java_pairs.csv), the RVs and Gaia transits remain in the fit. Only removing HD 111232 and HD 145675 (14 Her) together lets the split model reach a 5% fraction under the sufficient ratio condition within one log unit. This measures leverage. It does not establish bad astrometry for either star.

[The JWST position of 14 Her c](inputs/jwst.json) provides an independent observing technique. The [308-night comparison](tables/relative14_orbits.csv) changes the isotropic median tilt from 11.01° to 5.46° when that position is included. In the [508-night experiment](tables/wide14_summary.csv), the upper period limit is extended from 66,852.5 to 267,410 days. With isotropic poles, 415 of 49,152 chain samples exceed the original limit for velocities alone. Including the activity model reduces that count to 9. The latter tail is weakly sampled. The [independent integration](tables/wide14_comparison.csv) is a check on this single-star calculation.

## What the selection experiments can show

The archived [recovery study](tables/pair_recovery.csv) injects synthetic signals on real observing schedules. The [power calculation](code/power.py) asks another question. Give each of 697 observing schedules an eligible pair with the masses and semimajor axes of Jupiter and Saturn and $x\le x_\odot$. One candidate has $0<\psi\le\psi_\odot$. Rotate the outer orbit outward by another $\psi_\odot$ for the other candidate. The closer candidate occurs with probability 5% under the null and 2.5% under the alternative. Each host has two specified predictions.

The default assumes independent Gaussian noise with floors of 3 m/s for RV and 0.10 mas for Gaia. It removes two position and two proper-motion components, with known offsets and parallax. For signal-distance upper bounds $D_j$ in noise units and fractions $r_0,r_1$, define

$$
T=\sum_j\log\left[1+(r_1-r_0)^2\min\left(\exp(D_j^2)-1,\frac{1}{r_0(1-r_0)}\right)\right].
$$

The two terms cap the likelihood-ratio second moment using Gaussian signal separation and perfect knowledge of the hidden labels. For test size $\alpha=0.05$, Cauchy–Schwarz gives a power ceiling of $\min(1,\alpha+\sqrt{\alpha(1-\alpha)(\exp T-1)})$. The [bounds](tables/angle_power_bounds.csv) are about 7.95% for the present design and 10.36% with both extensions. Other tilt distributions can be easier to distinguish. These specific ceilings cannot be used as detection efficiencies or survey weights.

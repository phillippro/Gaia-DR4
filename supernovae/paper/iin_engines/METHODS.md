# Model assumptions and numerical checks

[Results](README.md) · [Reproduction guide](REPRODUCE.md) · [Parameter tables](output/parameters.csv)

The question is whether a small family of heating histories can account for the measured fluxes of SN 2015da. The models share a diffusion calculation, an empirical spectrum and a dust response. The data constrain the combination. Neither the progenitor nor the number of episodes of mass loss follows uniquely from a preferred fit.

## Measurements

The analysis uses Gaia source `1496996424227576192`. Time in rest-frame days is $(\mathrm{MJD}-57030.445)/(1+0.0067)$. The first bin is at day 27.4 and the last infrared visit at day 3412.4. All fits fix this clock. The [Letter archive](../iin_review_v2/) contains the calibration files, measurements and reduction scripts. [Input hashes](provenance.csv) identify the particular files read or used upstream. [prepare.py](prepare.py) reconstructs the input arrays without modifying the frozen files.

| Channel | Rows | Unit | Selection |
| --- | ---: | --- | --- |
| Gaia G | 46 | electrons per second | Transit photometry |
| g, r, i | 38, 38, 31 | mJy | AB detections with positive reported errors from [Tartaglia et al.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/635/A39) |
| Gaia RP Hα blend | 39 | $10^{-14}$ erg s⁻¹ cm⁻² | Reference template from the [paired visit fits](../iin_review_v2/results/paired_rp_visits.csv), divided by the empirical G response |
| NEOWISE W1, W2 | 19 each | mJy | Forced visits including their shared scan and template noise, with a median calibration factor from six published pairs per band |

Within each optical channel we average times and fluxes in 15-day bins anchored at zero. The bin error is the larger of the propagated standard error and the standard error estimated from scatter. The line measurements summarize RP spectra. We do not fit the full XP pixel arrays, individual line profiles or upper limits. The G counts include line photons, so G and the RP estimate are physically linked in the prediction. The likelihood ignores any remaining measurement covariance between optical channels.

The infrared visits stay unbinned. Published measurements set the flux scale and do not enter as additional independent points. The covariance starts with the matrix of scan noise vectors times its transpose. We raise the diagonal to the control-position variance where needed and add a 0.05 mag visit floor in quadrature. Each band gets a 0.05 mag common calibration term and an independent 18% model error. The two bands are treated as independent. See [delays.py](../iin_review_v2/delays.py). The `error` column in [measurements.csv](measurements.csv) includes the visit floor and excludes the added common and model terms.

## Heat and diffusion

The calculation is in cgs units with time converted to seconds when evaluating powers. It uses the same one-zone linear diffusion operator for each input $Q$. With $L(0)=0$,

$$
\frac{dL}{dt}=\frac{2t}{t_d^2}(Q-L),\qquad
t_d^2=\frac{2\kappa M}{13.8cv_0},\qquad E_0=\tfrac12 Mv_0^2 .
$$

The solver interpolates $Q$ linearly in $t^2$ within each step and integrates the exponential kernel analytically. Steps split at zone boundaries. The grid includes the observation times, a logarithmic mesh with spacing 0.045 in natural log time, and day 3600. We use a trapezoidal integral of $L$ for the delayed response. A finer mesh with spacing 0.008 provides a likelihood check for 128 final particles and the best sampled point in every run.

The prescription is motivated by [Chatzopoulos, Wheeler & Vinkó (2012)](https://doi.org/10.1088/0004-637X/746/2/121) and [Moriya (2014)](https://arxiv.org/abs/1402.2519). The specific implementation and priors here are simplified. The flow conserves radial momentum from the start of interaction and neglects ongoing momentum injection, multidimensional transfer and evolving diffusion opacity.

### The five baseline families

- **M1, radioactive decay.** For $t$ in days, the source in $10^{43}$ erg s⁻¹ is $(M_{\rm Ni}/M_\odot)[6.4078\exp(-t/8.8)+1.3522\exp(-t/111.3)]$ times the deposition fraction below.
- **M2, magnetar.** The input is $E_{\rm rot}/[t_p(1+t/t_p)^2]$ times the same deposition fraction. We use $E_{\rm rot}=I\Omega^2/2$, $\Omega=2\pi/P_0$, $t_p=3Ic^3/(B^2R^6\Omega^2)$, $I=1.5\times10^{45}$ g cm² and $R=12$ km. Spin-down energy goes into the heating term. There is no extra dynamical acceleration.
- **M3, steady wind.** A shell of entering mass $M_s$ and kinetic energy $E_s$ sweeps through gas at constant mass per unit radius, with negligible initial wind speed. In each zone let $\mu=M_{\rm zone}/M_s$, $D$ be its crossing time, and $w=D/(\mu+\mu^2/2)$. At elapsed time $0\leq u<D$, the heating rate is

$$
Q(u)=\frac{\eta E_s}{w}\left(1+\frac{2u}{w}\right)^{-3/2}.
$$

The integrated heat is $\eta E_s\mu/(1+\mu)$. The exiting speed and residual kinetic energy each equal their entering values divided by $1+\mu$. The input ends at the outer boundary.

- **M4, two interaction zones.** Apply the same solution twice with one efficiency. Carry the swept mass, momentum and residual energy into the second zone. A freely sampled coasting interval has zero shock heating. Diffusion and echoes continue during this interval.
- **M5, hybrid.** Add M1 and M3 before applying diffusion.

For central power the default deposition fraction is $1-\exp[-(t_\gamma/t)^2]$ with $t_\gamma^2=3\kappa_\gamma M/(4\pi v_0^2)$ and $\kappa_\gamma=0.03$ cm² g⁻¹. This is an effective leakage law. M1t, M2t and M5t instead deposit all of the central power. They test one extreme of thermalization. Their tabulated `Tgamma` is a diagnostic computed from the ejecta and does not enter those fits.

### Does the gas need a gap?

**M4c** fixes the M4 gap to zero. Mass per unit radius can jump at the boundary. **M3e** leaves the M3 mass per radius fixed and uses

$$
\eta(t)=\eta_{\infty}+
 \frac{\eta_0-\eta_{\infty}}{1+(t/t_b)^s}.
$$

Both increasing and decreasing efficiency are allowed. The initial and final efficiencies have the same prior. The transition time $t_b$ is the midpoint of this function. It is distinct from a break time in a measured passband or a pseudo-bolometric light curve. In particular, [Tartaglia et al. (2020)](https://www.aanda.org/articles/aa/pdf/2020/03/aa36553-19.pdf#page=10) discuss a break around day 290 using a different observable. [Smith et al. (2024)](https://doi.org/10.1093/mnras/stae726) provide long-baseline photometry and spectroscopy of the interacting event. We make no priority claim for circumstellar interaction.

### An explicit alternative density profile

Choose a constant $\eta_*=\max(\eta_0,\eta_\infty)$ and conserve the initial shell momentum $P=Mv_0$. Define the remaining kinetic energy, speed and radial mass loading as

$$
E(t)=E_0-\eta_*^{-1}\int_0^t Q(u)\,du,\qquad
v(t)=2E(t)/P,\qquad
\lambda[r(t)]=\frac{dM_s}{dr}=\frac{2Q(t)}{\eta_*v(t)^3}.
$$

The energy stays positive because the original finite wind dissipates less than $E_0$ and its efficiency never exceeds $\eta_*$. Thus $r(t)=\int_0^t v(u)du$ increases. Differentiating $M_s=P/v$ gives the stated mass per radius. This profile has positive mass loading throughout the interaction, with $\rho=\lambda/(4\pi r^2)$ in spherical symmetry. It gives the same input $Q$ as the original evolving-efficiency wind. With the same diffusion scale, colors and dust response it also gives the same fluxes.

[equivalent_wind.py](equivalent_wind.py) constructs this alternative for the highest sampled likelihood in each M3e fit. It integrates the heat in time, constructs the radial profile, then independently integrates swept mass in radius and recovers the speed from momentum. The [checks](output/equivalence_check.csv) cover the entire wind duration at 0.1-day steps. The [plotted example](output/equivalent_wind.csv) uses `run_6_3_0`. This is an equality of the forward predictions under the stated assumptions. A distribution on physical density laws would be needed to assign it a separate model evidence.


## Spectral and dust response

The fraction `absorbed` goes into a delayed component. The remaining luminosity splits between a hot blackbody and an effective Hα blend. We interpolate the natural logarithms of the temperature and the line fraction linearly in rest days, holding the end values outside their knots. The line fraction is relative to the unabsorbed direct component before foreground reddening. The blend contributes to G and the ground bands through their respective responses. Only G has an additive host term. Late blue light can include emission lines, so the hot temperatures are effective color parameters.

We integrate redshifted spectra through the response curves in the Letter archive, with an AB reference for g, r, i and CALSPEC Vega for G, W1 and W2. The line-to-G conversion is the empirical 15.1481 electrons s⁻¹ per line-flux unit. We use a CCM extinction curve with $R_V=3.1$ for direct optical light. Log flux in each optical band is linearized about $E(B-V)=0.98$. At the endpoints the largest absolute log-flux discrepancy on the response grid is 0.0245 in G. The W bands include the hot continuum and the dust emission, with foreground infrared extinction neglected.

For the echo, the absorbed light is convolved with two normalized rectangular delays. The intervals start at zero and at `farDelay`. The near fraction sets their relative weight. The dust has a single effective temperature $T_{518}(t/518)^{-q}$ clipped to 80–1800 K. The model conserves the assigned bolometric fraction over the full response. It does not impose radiative equilibrium, a dust destruction front, grain physics, a compact emission area or line contamination such as CO in W2. Quantitative dust constraints require the separate [Letter calculations](../iin_review_v2/).

## Priors

`U` denotes uniform and `L` log-uniform on the indicated interval. Parameters are independent except for the velocity cap and explicit derived quantities. The limits define this comparison and should be varied before physical interpretation.

| Variable | Baseline prior | Unit or meaning |
| --- | --- | --- |
| `Mej` | L(3, 40) | Ejecta mass in solar masses |
| `v0` | L(1800, 10000), upper limit reduced to enforce $E_0\leq5\times10^{52}$ erg | km s⁻¹ |
| `opacity` | L(0.06, 0.34) | cm² g⁻¹ |
| `EBV`, `D` | U(0.68, 1.28), U(40, 66.4) | mag, Mpc |
| `hostG` | U(0, 130) | electrons s⁻¹ |
| `T35,T120,T430,T1200` | Each L(3800, 24000) | K at the indicated days |
| `Ha60,Ha450,Ha1350` | Each L(0.0005, 0.25) | Line fractions |
| `absorbed` | L(0.005, 0.75) | Intercepted fraction, also in optical-only fits |
| `nearFraction`, `nearWidth` | U(0.01, 0.99), L(10, 500) | Fraction, days |
| `farDelay`, `farWidth` | U(120, 760), L(150, 3800) | Days |
| `Td518`, `q` | L(600, 1800), U(0, 0.95) | K, cooling exponent |
| `fNi` | L(0.001, 0.60) | Nickel fraction of ejecta mass for M1 and M5 |
| `Pms`, `B14` | L(0.9, 20), L(0.1, 30) | ms, $10^{14}$ G for M2 |
| `Mcsm`, `eff` | L(0.3, 100), U(0.05, 1) | Total circumstellar mass in solar masses, conversion efficiency |
| `duration1` | L(300, 5000) for one zone, L(70, 1300) for two | Days |
| `massFrac1`, `gap`, `duration2` | U(0.05, 0.95), U(0, 400), L(200, 5000) | Inner mass fraction, days, days |
| `transitionDay`, `lateEff`, `steepness` | L(100, 1200), U(0.05, 1), L(1, 30) | M3e transition day, late efficiency, exponent |

The zero-gap and fixed-distance probes retain one inactive unit-uniform coordinate with integral one. The optical-only fits drop six dust-response parameters. The cooler late-time test puts an upper bound of 12,000 K on the last two hot-component knots.

## Likelihood and sampling

For observed flux $y$ with measurement error $e$, optical residuals use a normalized Student distribution with four degrees of freedom and scale $\sqrt{e^2+(ay)^2}$ with $a=0.14$ for the four photometric bands and $a=0.25$ for the RP line. The infrared calculation uses a normalized multivariate Gaussian per band, including the log determinant. The wide-error case multiplies the model terms 0.14, 0.25 and 0.18 by 1.7. The measurement and calibration errors stay fixed. Since these scales depend on the data, the evidence is a conditional comparison of working likelihoods. Compare models only within a single case.

[smc.cpp](smc.cpp) uses adaptive sequential Monte Carlo. It starts from the normalized prior, raises the likelihood to powers from zero to one, and chooses each power to retain about 77% of the particle count in importance-weight effective sample size. The last step can retain more. After systematic resampling, two halves alternate Metropolis updates using the opposite frozen half. Proposals mix single-coordinate, subset and full-vector differences in logit coordinates. The Jacobian of the transformed prior enters the acceptance ratio. The sum of log mean incremental weights estimates log evidence.

The standard budget is 4096 particles and 24 sweeps per temperature. The larger budget is 8192 particles and 48 sweeps. Each comparison cell has three independent seeds. Tables give the median of three log-evidence estimates and the min–max range. These summaries describe numerical stability. They are neither a pooled estimate of model probability nor a credible interval. Distinct modes occur, especially in the free-gap and magnetar fits. Avoid combining marginal medians into a single physical solution.

## Prediction test

Before each block fit, [holdout.cpp](holdout.cpp) removes all 52 G, g, r, i and RP rows from rest days 300–650 inclusive. The other 140 optical rows and all 38 infrared rows stay in the likelihood. The test interval was chosen after inspecting the light curve. It diagnoses sensitivity to a scientifically important interval. It is a retrospective interpolation test.

After fitting, model fluxes are evaluated at the omitted epochs. The scalar error is the median over the 52 rows of $2.5|\log_{10}(\tilde F_i/F_i)|$, where $\tilde F_i$ is the within-run median model flux. The signed version is positive for overprediction. Each row has equal weight, so channels with more visits contribute more. For every particle we also interpolate G and Hα linearly at 351 and 518 days, then form the ratio. These binned values differ slightly from the paired unbinned endpoints in the Letter. The bands in the prediction figure show model uncertainty without an extra realization of the observation noise.

Separately, [infrared_rise.csv](output/infrared_rise.csv) compares the W1 and W2 fluxes at the actual days 351.21 and 517.60. It gives a ratio of two pointwise medians from each fit. It is an in-sample diagnostic. All block fits retain the infrared measurements.

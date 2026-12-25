# HD 4113 orbital dynamics and astrometric checks

This workflow tests two questions. Can the brown dwarf C produce large eccentricity excursions of planet b? Which observations determine the direction of the apparent motion of C, and how much can orbital interactions change the Hipparcos prediction?

[Original analysis](../../README.md) · [Joint orbit and calibration](../posterior/GRAVITY.md) · [Secular model](secular.cpp) · [Fourth order](fourth.hpp) · [Direct integrations](validate_direct.py) · [Omission fits](holdout.py)

## Student Letter

For the current Letter use [the student dynamics workflow](../../student/DYNAMICS.md). It takes 19,200 states per fit from the four 459-RV runs H, L, W and S. The earlier experiments described below used 16,800 draws per fit and different data selections. Keep their results separate. The dense output now records an accepted final state directly to avoid a missing last sample due to floating-point rounding. Rebuild the libraries before rerunning.

## Reproduce the calculations

Use Python 3.9 or a compatible environment, a C compiler, a C++17 compiler and the dependencies in [requirements.txt](requirements.txt). The direct integration callback uses the C header shipped with REBOUND 4.6.0. Build and run the synthetic tests in this directory.

```sh
python3 -m pip install -r requirements.txt
./build.sh
python3 -m unittest -v test_dynamics
```

These tests are self-contained. The scientific runs also require the cached [GRAVITY-inclusive workflow](../posterior/GRAVITY.md) and team inputs. Preserve the original production chains, compact draws, all-sky tie and RV files. Run the original verification before using the archives. Set these variables for the team files. The last two also accept files named `hip1.csv` and `HGCA_vEDR3.csv` under ignored `../work/catalogues/`.

| Variable | Expected file |
|---|---|
| HD4113_DATA | Directory of RV and Hipparcos inputs. Include the local HD4113_hipgaia.hg123 catalogue history |
| HD4113_HIP1 | Pipe-separated [ESA 1997 I/239 hip_main](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I%2F239%2Fhip_main) export with the original VizieR headers |
| HD4113_HGCA | [Brandt 2021 EDR3 HGCA](https://arxiv.org/abs/2105.11662) in CSV with the published field names |

Use a fresh `../work/dynamics/` directory for a full rerun. The scripts refuse to replace existing samples. The [run script](run.sh) executes the following stages in order. It does not download data, install dependencies, delete old runs or use a cluster. Run `./run.sh` after preparing the files. Computation time depends on the processor. The large integrations use at most four worker threads per invocation with BLAS parallelism disabled.

1. Rebuild the likelihood and the dynamics libraries and test them. Replay posterior scores and verify the reference archive.
2. Refit the same joint likelihood without SPHERE. Repeat without Hipparcos and with one of the two SPHERE dates at a time. Each run trains an independent-Metropolis proposal on four differential-evolution pilots. For each single omission test the 24 production chains retain 14,000 steps apiece. Diagnostics use every retained state. The smaller raw exports keep every tenth state. The coordinates used by the dynamics keep every twentieth state per chain with one conditional linear realization each. Recheck the input matrices, stored posterior probabilities, orbital projections and convergence.
3. Withhold both SPHERE and Hipparcos. The broad transverse velocity distribution in this case introduces strong curvature. Use the first run (`anchor/`) only to train the [new proposal](curved.py). A polynomial function of the radial and tangential sky velocities is subtracted from the other physical coordinates before fitting the mixture. The two velocities are unchanged, so the transformation has unit determinant. Retain 28,000 states in each of 24 fresh production chains (`anchor2/`) after discarding 2,000 per chain. Use every fortieth state for the compact export. Only the second run contributes to the [joint prediction](joint_prediction.py).
4. Run the orbital histories, controlled forward experiments and sensitivity cases. Direct integrations validate both the long-period approximation and perturbations over the actual observing baseline.
5. Generate the catalogue, scan, image and injection diagnostics, CSV tables, charts and standalone offline viewer. Node.js is optional for the viewer test. A new scientific interpretation requires examining the diagnostics. The dated narrative accompanies the team run separately.

Outputs belong under ignored `../work/dynamics/`. Keep the entire output tree, including figures and the standalone viewer, private. The source and synthetic tests are independent of the research data.

## Interpretation of the orbital experiments

[Cheetham et al. 2018, Section 4](https://arxiv.org/pdf/1712.05217#page=9) explored a grid of orbit directions. Here the inputs are correlated samples from each orbit fit. `global` includes all observations. `nohip` withholds the Hipparcos scans. `nosp` withholds both SPHERE nights. All three use the same radial velocities, Gaia transits and both GRAVITY dates from [Roberts et al. 2026, Table 4](https://arxiv.org/html/2612.00740v1). These are overlapping sensitivity cases. No probabilities are assigned to the fits.

The initial epoch is JD 2460627.661. Dynamical coordinates use astronomical units, Julian years and solar masses. The sky basis is north, east, away. The inner Jacobi vector points from A to b. The fitted argument of periastron for b refers to A, so add π when constructing the relative eccentricity vector. C is relative to the A+b barycentre. The stellar reflex of b must be removed from C’s relative position when predicting images. Check the resulting barycentric positions, velocities, outer state, centre of mass and mutual angle against the archived sky and RV convention.

Each main calculation uses all 16,800 compact draws from one fit. The experiment starting from today's fitted state goes backward for 10 Myr. Record the minimum eccentricity, time of first descent below each threshold, peaks and time spent at high eccentricity. A low eccentricity at an earlier time establishes dynamical accessibility in that model. It does not measure the probability of a primordial orbit. A separate forward experiment resets the inner eccentricity to 0.01 at the fitted masses, axes and orientations. It tests excitation at fixed geometry and changes the initial angular momentum. The forward event is reaching eccentricity at least 0.90. One sensitivity test randomizes the starting inner periapse direction.

Both experiments stop when the planet’s pericentre reaches 0.03 au. This is a numerical boundary for omitting tidal dissipation, tidal precession, rotational flattening, collisions and stellar evolution. No destruction is inferred. The analysis repeats the backward experiment with 0.02 and 0.05 au boundaries and on a longer horizon. All starting draws are in each denominator. Integrations stopped before crossing the eccentricity threshold have unknown earlier histories. A more restrictive statistic counts only crossings in trajectories that also completed the full window. A separate test with B has an additional hierarchy boundary.

### Secular equations and checks

The double-averaged Jacobi Hamiltonian follows [Liu, Muñoz & Lai 2015, equations 7–10 and 32](https://arxiv.org/pdf/1409.6717#page=3) through octupole order with first post-Newtonian periapse precession. Both orbits react. Normalize energy by the inner reduced mass times G m_C a_b² / a_C³. Normalize time by the inner circular angular momentum divided by this energy. The dimensionless angular momentum and eccentricity vectors obey j·e = 0 and j² + e² = 1. For each pair the rate of j is the sum of the cross products of each Hamiltonian gradient with the corresponding vector. The rate of e exchanges those vectors. Scale both outer rates by the ratio of circular angular momenta.

The primary results add the fourth Legendre term of the Newtonian interaction. With r and R in units of their respective semimajor axes, the order ℓ term is the mean of −r^ℓ Pℓ(r̂·R̂) / R^(ℓ+1) times its mass and scale coefficient. At order four this coefficient is (a_b / a_C)² times [1 − 3 m_A m_b / (m_A + m_b)²]. [fourth.hpp](fourth.hpp) contracts fourth moments of the inner ellipse, then integrates the dependence on outer true anomaly with the cubic weight (1 + e_C cos f_C)³. The remaining outer angular-momentum factor is |j_C|⁻⁷. The derivatives include the orientation and magnitude of the outer angular momentum. Independent product quadrature in the two eccentric anomalies evaluates the second, third and fourth terms directly. Independent finite differences test the analytic gradients.

A Dormand–Prince 5(4) solver integrates vectors with an absolute local error threshold of 2 × 10⁻¹¹ in the fourth-order runs. It uses cubic interpolation at extrema, a bracketed last step for the inner cutoff and no periodic renormalization of the orbital vectors. Conservation diagnostics measure absolute changes in the normalized Hamiltonian and total angular momentum and errors in the orbital identities. [test_dynamics.py](test_dynamics.py) also checks the analytic test-particle quadrupole limit, time reversal and a DOP853 solution. The reported Monte Carlo error for a fraction is the standard error of its 24 per-chain means. This excludes model uncertainty.

Use [REBOUND](https://rebound.hanno-rein.de/) IAS15 for six selected systems over 200,000 years or until a sampled close passage. Add the isolated A–b 1PN acceleration from [equation 8](https://arxiv.org/pdf/2004.09390#page=3) and test its precession against the analytic value. The direct calculations retain the true mass of b, gravitational forces from all three bodies and the orbital phases. They omit post-Newtonian terms involving C. A separate 48-system Newtonian WHFast run samples one draw per chain in the all-data and no-Hipparcos fits, with time steps of 0.008 and 0.004 years. Compare like-for-like Newtonian secular calculations. The shorter checks do not validate the phase of any individual orbit millions of years away.

### Periapse motion and short-range forces

[apsides.py](apsides.py) measures the inner relative argument of periapse from the ascending node on the outer orbital plane. With unit inner pole h and outer pole H, the node direction is proportional to H × h. The angle is measured toward h × (H × h). This is the orbit-relative argument, distinct from the fitted stellar argument in the sky plane. See [Naoz 2016, Section 2](https://arxiv.org/pdf/1601.07175#page=9) for the physical distinction between libration and circulation.

Use the first million years backward with output every 200 years. Classify stops separately. Flag a trajectory as unresolved if e falls to 0.003 or below, the sine of the mutual inclination falls to 0.01 or below, or adjacent angles differ by at least 30° on the wrapped circle. For libration require the argument to stay entirely in the positive or negative half-plane and cross +90° or −90° at least six times. Circulation requires the unwrapped span to reach 360°. Keep an unclassified group for other cases and repeat at 400-year output spacing as a resolution check. This operational definition concerns a finite window. It cannot decide whether a system will stay in resonance over its lifetime.

[precession.py](precession.py) compares the fourth-order model with and without inner relativistic precession. Two other trials add a static tidal bulge and aligned rotational quadrupole on b using [Liu, Muñoz & Lai, equations 34–44](https://arxiv.org/pdf/1409.6717#page=6) and keep the relativistic term. The trial values are a radius of 71,492 km, coefficients k₂ = 0.25 and k_q = 0.125 in that convention, and constant spin periods of 240 or 10 hours. These are hypothetical sensitivities. The spin is assumed aligned throughout. There is no dissipation, spin evolution, stellar quadrupole or tidal migration. Compare the same 3,360 draws within each direction and retain the 0.03 au stopping rule.

### Wide star B

[wide.py](wide.py) uses the [SIMBAD position and proper motion](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=HD+4113B) for Gaia DR3 5000774909728716544 and the 0.55 solar mass estimate in [Cheetham et al., Section 2](https://arxiv.org/pdf/1712.05217#page=2). The instantaneous projected position and velocity are relative to the fitted A+b+C barycentre. Use a common distance for the small-angle sky conversion. A relative radial velocity of −0.6 km/s and three line-of-sight depths are trial values. A zero depth, zero relative radial velocity case tests a stronger interaction. No prior over bound outer orbits is inferred from the catalogue parallaxes or spectroscopic velocities.

[wide.cpp](wide.cpp) adds the C–B quadrupole torque and the reaction of B’s pole, retaining the fourth-order b–C interaction. B’s eccentricity is constant in this approximation. The external quadrupole term can alter both C’s eccentricity and pole. Direct b–B tides, cross terms and higher external multipoles are omitted. The comparisons use identical draws, including a zero-torque control integrated by the same Cash–Karp method. Stop at the first accepted step with q_b ≤ 0.03 au or q_C ≤ 8 a_b. The latter is an approximation boundary. It does not classify the system as unstable.

### Astrometric methods

[astrometry.py](astrometry.py) fits five catalogue differences to the withheld Hipparcos projection at a fixed extra scan noise of 1.2 mas. It varies satellite-orbit correlations and checks early and late subsets. A geocentric parallax-factor calculation checks signs and axes. The independent Hipparcos-1 reduction shares the satellite observations. Estimate each reduction’s median frame correction from the same local single-star sample. Hipparcos-1 uses the Hipparcos-2 window as a proxy for small differences between instantaneous and catalogue coordinates. The available original catalogue file has incomplete sky coverage. A centred 8° subset and a colour-magnitude subset test sensitivity to the available footprint. The HGCA check uses the unique Hipparcos identifier, validates position and parallax and ignores the unreliable Gaia ID in this local CSV. The [EDR3 time window](https://arxiv.org/abs/2012.03380) is approximated using DR4 transit geometry. No catalogue proper motions for the target are counted as new independent likelihood terms.

[influence.py](influence.py) reweights the fit without Hipparcos after dropping Gaia groups or changing SPHERE reductions. The posterior for all linear coefficients is integrated in the likelihood. The Hipparcos predictions use their conditional means. Low effective weight counts require fresh fits. [holdout.py](holdout.py) performs these from the full likelihood. The image predictions in [imaging.py](imaging.py) retain covariance between the two SPHERE epochs from the same orbit. A common angle discrepancy is descriptive and cannot identify a calibration error.

[joint_prediction.py](joint_prediction.py) makes both predictions from the same radial velocity, Gaia and GRAVITY draw. A positive transverse residual points toward increasing position angle. To summarize the joint test, let H be the Hipparcos transverse residual and S the SPHERE angle residual in degrees, both observed minus predicted. Subtract β S from H, where β = Cov(H, S) / Var(S) across the predictive draws. Add the variance of the model combination to the Hipparcos scan and frame variance and β² times the published angle variance. This descriptive calculation preserves the model covariance. It assumes independent Hipparcos and SPHERE measurement errors and does not compare model evidence.

[baseline.py](baseline.py) uses the measured epochs to estimate the difference between direct and Keplerian predictions at two osculation dates. [response.py](response.py) solves a first-order least-squares problem for changes in 15 physical coordinates, six astrometric terms and seven velocity offsets. It reevaluates the shifted state by direct integration. This is a sensitivity test with a fixed noise model, not a new dynamical posterior. [physical_checks.py](physical_checks.py) projects trial photocentre shifts, a proper-motion bias or a circular face-on perturbation through the same linearized model. The estimated residual signal norms quantify remaining observable changes. They are neither detection significances nor companion exclusions.

### How to read the imaging forecasts

The continuous position intervals contain orbital uncertainty only. The viewer adds the selected independent, isotropic Gaussian measurement error to the covariance ellipses. In the CSV the columns beginning with `p_larger_PA` refer to a future measured angle larger than the **first measured** GRAVITY angle, given each fit. Project the future position on the unit tangent perpendicular to the first measured separation vector and average the Gaussian probability over all draws. The November 2024 measured direction is a fixed reference because the fit already includes its uncertainty. The separate `cross_since_2024_mas` columns subtract each orbit’s **modeled** first position to describe its displacement. No extra cross-instrument offset is assumed.

### Data products

| Product beneath the ignored output directory | Contents |
|---|---|
| `summary.json`, `experiments.csv` | Fractions, errors, quantiles, matched-index tests and conservation checks |
| `*_fourth.npz`, `*_cold4.npz` | Per-trajectory diagnostics for the primary backward and forward integrations |
| `apsides.json`, `*_angles.npz` | Periapse classifications and sampling-resolution checks |
| `precession.json`, `bulge_*.npz` | Conservative force comparisons with paired indices |
| `nosp/`, `sp15/`, `sp16/`, `anchor2/` | Input hashes, posterior diagnostics and thinned draws for the new fits |
| `direct_check.json`, `wide.json` | Direct integration validation and outer-star tests |
| `holdouts.json`, `astrometry.json`, `influence.json` | Scan, catalogue and imaging checks |
| `joint_prediction.json`, `prediction_residuals.npz` | Correlated predictions for both omitted measurements |
| `baseline.json`, `response.json`, `physical_checks.json` | Baseline perturbations and missing-signal calculations |
| `ephemeris.csv`, `imaging.json` | Future east/north, separation and angle forecasts with covariances |
| `HD4113.html`, `HD4113_figures.pdf` | Interactive offline viewer and four diagnostic figures |
| `verified.json` | Input, code and product digests, versions, replay counts and environment |

Each dynamics archive carries `idx`, the exact zero-based indices of the compact posterior, and an input hash. The ordering is randomized within each chain. Match indices before comparing different experiments. Times are positive elapsed years along the selected integration direction. An event time of −1 denotes no recorded crossing. Events in initially low-eccentricity runs must be read from the maximum eccentricity or upward crossing time. Summary quantiles ordinarily follow 2.5%, 16%, 50%, 84% and 97.5%. Check the explicit quantile fields in individual diagnostics.

# What the Gaia scans tell us about HD 4113 b

[Project](../README.md) · [Observed profiles](results/profiles.tsv) · [Simulation results](results/summary.json) · [Recovery table](results/recovery.tsv) · [Reproduction](#reproduction) · [GRAVITY and independent Hipparcos calibration](posterior/GRAVITY.md)

For the later two-companion analysis, see the [joint posterior and archive workflow](inference/README.md). That workflow keeps individual CCD observations, estimates both independent and transit noise, and compares alternate astrometric and RV calibrations. The figures and numerical profiles on this page belong to the earlier fixed-template experiment.

**23 December 2026.** The earlier 6.5° solution predicts much more motion than the Gaia data allow under every tested noise model. The position of the minimum near 34° is stable. The upper end of the allowed range is sensitive to the covariance. In particular, the data do **not** robustly exclude an edge-on orbit.

![Observed profiles, simulated power and node-dependent edge-on calibration](results/calibration.png)

## Observed Gaia data

[ESA Gaia DR4 epoch astrometry](https://gea.esac.esa.int/data-server/data?ID=5000774703569900800&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA) for HD 4113 A, source `5000774703569900800`, solution `2888461026632663040`, retrieved 2026-12-23 UTC. Of 105 unique transit records, 77 have at least one along-scan CCD used by AGIS. Those 77 contain 679 selected CCDs. The [CSV product](https://gea.esac.esa.int/data-server/data?ID=5000774703569900800&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA) independently returned the same transit IDs, selection flags and selected CCD values at the VOTable field precision. The pilot selection differs from the NSS catalogue's 552 good AL observations. We do not add catalogue acceleration or jerk as independent observations.

Each row below uses the same epochs. The gain is χ² without b minus the minimum χ² with b. A penalty is the increase from that minimum after fixing inclination and refitting everything else. The last column comes from simulations.

| Extra error | Best i / Ω | Gain | Penalty at 6.5° | Penalty at 90° | Null trials ≥ observed |
|---|---:|---:|---:|---:|---:|
| Independent 30 μas | 33.5° / 354° | 14.79 | 225.59 | 5.47 | 115 / 100,000 |
| Shared 30 μas | 34.5° / 354° | 11.67 | 194.49 | 4.16 | 542 / 100,000 |
| Independent 60 μas | 33.5° / 356° | 8.21 | 124.99 | 3.17 | 3,286 / 100,000 |
| Independent 100 μas | 33.5° / 358° | 4.00 | 60.86 | 1.57 | 24,460 / 100,000 |

The independent 30 μas solution has χ² = 60.38 before adding b and 45.59 afterward. Adding b changes the estimated east and north accelerations from (0.0435, 0.0411) to (0.0441, 0.0306) mas yr⁻². Inferences about C from the local acceleration therefore depend on the treatment of b.

### Model and time convention

- Add the barycentric correction to the Gaia observation time in nanoseconds from JD 2455197.5 TCB. Compute every design row at its own CCD time. Average the observations and rows by inverse formal variance within a transit. East and north project as sin θ and cos θ.
- Fit two positions, two proper motions, parallax, a colour term, two accelerations and two jerks about J2017.5. Acceleration and jerk use t²/2 and t³/6. The reference motion subtracted in the pilot is in the fitted column space. All 77 averages pass the pilot's 1 mas cut. Simulations retain that fixed selection.
- Reproduce [the pilot](../HD4113_DR4/fit.py) with P = 526.5239 d, periastron JD 2451145.390, e = 0.8999, stellar ω = −48.45°, K = 89.16 m/s and α sin i = 44.88 μas. This hybrid uses the numerical TCB JD directly. Repeating the fit with TDB orbital times and the scale calculated from 23.8484 mas changes the gain by less than 0.0001. The linear Gaia time coordinate remains in TCB.
- [Feng et al. (2022)](https://doi.org/10.3847/1538-4365/ac7e57) as tabulated in the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/HD%204113) gives 37° / 346° using the full RV template. [Cheetham et al. (2018), Appendix B and Table B.1](https://arxiv.org/pdf/1712.05217#page=16) gives 33.5° / 354° using the modal mean anomaly. At JD 2455500, M₀ = 97.575° implies the **preceding** periastron at JD 2455357.273. The listed JD 2455642.738 is on the other side of the reference date. The optional velocity check compares both interpretations. These are sensitivity checks at 30 μas with independent errors.
- Each fit searches 356 inclinations from 2° to 179.5° in 0.5° steps and 180 nodes from 0° to 358° in 2° steps. Whitening and QR projection remove the ten linear parameters. The four remaining orbital basis coordinates preserve all differences in χ². Exact nearest-neighbour queries over 64,080 grid points give the same answer as exhaustive search. The null model has no inner reflex motion and is outside this grid.

### Scan and year dependence

![Transit residuals against time, scan angle, gate and colour](results/residuals.png)

The [77 residuals](results/residuals.tsv) have RMS 42.9 μas. The 21 from 2018 have RMS 53.3 μas, compared with 38.3 μas for the other years. Dropping 2018 lowers the gain to 7.62 and moves the node to 22°. Two influential pairs in 2018 have scan angles near 135° and 130°. Dropping either pair alone leaves a gain above 11. The 72 transits with gate 4 throughout give 30.5° / 8° and gain 16.40. The five mixed-gate transits are too few to estimate separate gate offsets reliably.

[Deleting each year](results/holdouts.tsv) gives inclinations from 27° to 38°. Deleting each observing group gives 30.5° to 37.5°. The 6.5° penalty stays above 132 in every deletion. These are refits of the retained scans.

## Simulation calibration

**Does adding the RV template help?** The Gaussian null includes the stellar reflex from a fixed orbit of C, using the rounded maximum-likelihood elements from Cheetham et al. Table B.1. The stellar node places C northeast of A with a positive stellar RV slope. We evaluate the Keplerian at the observed CCD times and fit the same free acceleration and jerk as in the data. The remaining whitened norm of C alone is 0.0016 at 30 μas. No inner orbit is present in the null.

Each transit retains its formal variance. Independent trials add a separate random error per transit. Shared trials add one 30 μas Gaussian offset per group of consecutive scans with gaps ≤1 day, giving 40 groups. Both 30 μas models have identical marginal variances. This grouping is a stress test. The data have not established that covariance.

- At the rounded pilot threshold of 14.8 there were 114 independent exceedances and 537 when the same independent analysis ignored shared errors. The table above uses unrounded observed gains for each fitted covariance.
- A separate block wild bootstrap flips the signs of the restricted, leverage-adjusted residuals by group. The full physical search exceeded the observed independent gain 237 times in 100,000 trials. This differs from the pilot's unconstrained four-coefficient statistic.
- These rates condition on the specified RV template and fixed target. They exclude any search over periods, phase, noise models or other stars. The exact binomial intervals in [summary.json](results/summary.json) describe Monte Carlo error alone.

**Can the inclination be recovered?** We injected 5,000 orbits per inclination and noise case with continuous uniform nodes, 225,000 injections in total. At 33.5°, power at the simulated 1% false-alarm threshold falls from 76.9% to 67.2% when the 30 μas error is shared. For the shared model the fraction recovered within 10° of 33.5° is 78.4%. [The table](results/recovery.tsv) gives the fitted median, directional pole recovery within 15°, coverage and false rejection at Δχ² = 3.84, and the empirical 95th percentile. Coverage measures whether the true inclination belongs to the full profile set.

**Is 90° excluded?** The conventional 3.84 cutoff covers only 90.4% of edge-on injections with shared errors. A separate [240,000-trial check](results/edgeon.tsv) uses 10,000 random nodes per 30° bin in each of two models. With independent errors, 3.76% of edge-on orbits have a penalty at least as large as observed. With shared errors the rate is 8.20%, ranging from 7.46% to 9.16% by node bin. The empirical 95th percentiles are 4.95 and 5.08, respectively. No single 95% interval is warranted by the pilot reference line.

**Could the near-face-on cases evade the grid?** For either 6.5° or 173.5°, the fit at the true inclination can always use the nearest grid node. After projection the Gaussian noise has four independent unit components. If the penalty is D, the noise norm must be at least √D minus the maximum node discretization error and the projected outer signal norm. The discretization bound is twice the largest singular value of the two projected node axes times sin(0.5°). [Conservative χ²₄ tail bounds](results/bounds.tsv) are below 10⁻⁸ even at 100 μas. This analytic check is conditional on the fixed orbit, matched Gaussian covariance and chosen C trajectory. It cannot bound unknown systematics.

## Reproduction

Run [run.sh](run.sh) from the [project directory](../README.md). The reference environment was Python 3.9.0, NumPy 1.24.4, SciPy 1.8.0, Astropy 6.0.1 and Matplotlib 3.5.1. The script requires curl for an uncached request. It checks the SHA-256 in [summary.json](results/summary.json) and runs [unit tests](test_calibration.py). A changed archive response needs inspection before using the reference regression tests.

From this directory, rebuild figures with `python3 plot.py results`. For a short check use `python3 calibrate.py --null 1000 --inject 100 --out work/smoke`. The full runs use seeds 4113 for the null and recovery calculations and 411390 for the separate edge-on tests. Raw archive responses remain under ignored `work/`. Acknowledge [ESA, Gaia and DPAC](https://www.cosmos.esa.int/web/gaia-users/credits) when using the data.

## Optional two-companion fit

Run `python3 joint.py --rv-dir /path/to/team/HD4113` from this directory after retrieving the Gaia file. The local directory must contain `HD4113_CORALIE98.dat`, `HD4113_CORALIE07.dat`, `HD4113_KECK.vels`, `HD4113_MIKE.vels` and `HD4113_PFS.vels`. Each has one header row followed by BJD, RV and RV error in m/s. Only the first three columns are read. Keep the inputs and `work/joint.json` within the team.

The model fits two Keplerians to Gaia, RVs and the 2015 YH and 2016 H2 measurements from [SPHERE Table 3](https://arxiv.org/pdf/1712.05217#page=5). It uses one reduction per date, with independent radial and tangential errors. The inner reflex is removed when predicting the position of C relative to A. The parallax scale is solved jointly with the astrometric terms. Neither free acceleration and jerk nor Gaia catalogue constraints are added. The host mass is fixed to 1.05 solar masses. Each RV era gets a separate offset and fitted jitter including its variance normalization. The [HIRES detector change](https://www.ucolick.org/~vogt/hires_2004ccd.html) and the pilot's J2018.0 PFS split define separate eras.

The output includes a phase check after separate quadratic detrending of each RV era, four optimization starts, conditional inclination comparisons, a period profile for C and a prediction with the 2016 image withheld. The optimizer varies u = (105 yr / P)^(2/3) and v = −ln(e)/u for C to handle the long-period, high-eccentricity degeneracy. The allowed period is 40–6,000 yr. The profile holds ten periods from 70 to 5,000 yr fixed in turn while refitting the other parameters. Objective differences apply within each covariance and data selection. The fits assume the supplied BJDs are compatible with TDB. The velocity time standards still need independent confirmation. These local optimizations do not establish mode weights, mass uncertainties or mutual inclination.

## Hipparcos and full orbital posterior

The [posterior analysis](posterior/README.md) uses the fit above for initialization. It incorporates the Hipparcos-2 intermediate observations, estimates a local frame correction and fits the host mass, both orbital poles and the noise scales. The pipeline exports all retained joint draws and runs a matched comparison without Hipparcos. It includes convergence diagnostics, an independent numerical orbit check and tests of the frame, covariance and orbital priors. Additional imaging remains useful for testing the long-period solution.

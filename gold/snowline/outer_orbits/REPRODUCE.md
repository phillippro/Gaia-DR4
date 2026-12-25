# Data and numerical methods for the wide-orbit analysis

**Using the Git checkout?** [Restore the frozen inputs](../REPLAY.md#full-selection-and-orbit-calculations) before running the science replay below, including its quick mode. The [summary checks](../REPLAY.md#checks-available-in-git) work without those files.

[Three California systems](README.md) · [Five Cui entries and two possible additions](inventory/README.md) · [Survey selection](../selection/REPRODUCE.md)

## Offline use

Keep `outer_orbits` beside `selection`. Use a fresh Python environment with [the offline packages](../selection/requirements.txt), a C99 compiler and the system math library. The reference calculations used Python 3.9.7 with NumPy 1.26.4, SciPy 1.13.1, pandas 1.3.4 and PyArrow 21.0.0. The reports use ReportLab 5.0.1. Keep source and transit IDs as integers or strings. Start in `gold/snowline/outer_orbits`.

```bash
python -B replicate.py --quick
python -B replicate.py
python -B report_orbits.py --out /tmp/Outer_orbits_EN.pdf
```

The quick check verifies hashes and runs the tests. The default recomputes the summaries and predictions, including the sensitivity to the stellar mass, from the archived numerical draws. Use `--integrate` to rebuild the importance integrals and the four annealed runs per data set for HD 72659 from the pilot ensembles. That option also repeats the four larger integrations for HD 72659 and the direct noisy-visit refits of HD 183263. The default checks the stored results of the latter by digest and tests and regenerates the additional HD 72659 forecasts from the larger draws. Use `--sample` to refit starting at the stored search solutions. `--out DIR` keeps the checks in a new directory. The progressively more expensive runs use the same settings and random seeds. Optimization and posterior sampling can differ between processors, compilers and numerical libraries. Compare the independent-run spread before interpreting a change in a fitted parameter. The scripts never upload the results.

## Public observations

The reduced inputs are included. No connections, private velocities or telescope access are needed to reproduce the fits. [refresh.py](refresh.py) is optional. It rebuilds the archive reductions, using [the same native fitter and Hipparcos epoch files as the selection study](../selection/REPRODUCE.md). For a network refresh, install the [native dependencies](../selection/requirements-native.txt), set `HIP2` to the 2007 Hipparcos intermediate-data directory, and choose an empty work area. Without `--download` the command uses previously downloaded files in the cache.

```bash
WORK=$(mktemp -d)
python -B refresh.py --cache "$WORK/raw" --out "$WORK/reduced" --hip "$HIP2" --download
```

* **Source matching.** Use the HIP and DR4 source identifiers in [prepare_orbits.py](prepare_orbits.py) and the [Cui matches](../selection/results/cui_orbits.tsv). Check the HIP number against the [EDR3 Hipparcos–Gaia catalogue](https://github.com/t-brandt/orvara/blob/764dae85c90c030431ebf5c722ce32e3729b28ba/HGCA_vEDR3.fits), its file hash and the separation from the propagated position. We recorded the angular differences, original and retained transit counts, HIP scan counts and HIP file hashes. The two coordinates of HD 142 B have [a separate check](inventory/secondary.py).
* **Gaia.** Query the [ESA archive](https://gea.esac.esa.int/archive/) for the selection study's `META` fields. Ask [AIP](https://gaia.aip.de/) for epoch astrometry on the identical source list. Use the [OpenOrbit v1.1.0 code](https://github.com/kareemelbadry/gaiamock/tree/f1408a65d13e35694644ebaf0933a15570ba815d) to reduce accepted CCDs to individual transits, compute the field template and the radial-motion correction. This step does not use the catalogue orbital elements. Subtract the perspective term and the tentative parallax bias times the parallax factor. Convert epoch times from TCB to approximate TDB and use the native RV time standards to the accuracy reported. The reference epoch is J2017.5.
* **Velocities in the three systems.** Take every listed observation from the [CLS numerical release](https://github.com/leerosenthalj/CLSI/tree/689d49178f8cab5a0c8d5291035786423c530953), verified by [Git blob identifiers](../selection/inputs/legacy/sources.tsv). The three systems contribute 298 RVs, 231 Gaia transits and 276 HIP scan directions. The CLS solution file provides starting values only. The stellar mass priors are Gaussian using `mass_c` and `mass_err_c` in [stars.tsv](inputs/stars.tsv).
* **Later visits.** [hires.py](hires.py) reads 212 observations from [Teklu et al., Table A.1](https://arxiv.org/pdf/2509.06072) through [VizieR](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/702/A68). Use `RVcor` and `e_RVcor`. The numerical values are in m/s, despite the km/s label in the returned metadata. We checked the article, nightly correction identity, uncertainty propagation and [119 mutual nearest-time matches](inputs/hires_checks.tsv) within 0.002 day. The updated velocity series have the same scale as CLS. Replace both Keck subsets to avoid duplicating spectra. Split the two detector configurations at JD 2453230 in a gap. Leave APF and Lick unchanged. The three last-CLS dates leave 22, 1 and 4 later velocities, respectively. Those visits are excluded from the `early` fits.
* **Activity.** The [CLS signal table](../selection/inputs/legacy/signals.tsv) marks a third periodicity on HD 68988 as stellar activity. We represent it by sine and cosine terms at the posterior median of 1922.270799 days, each with a zero-mean Gaussian coefficient of width 8 m/s. The starting-element file has a different summary of this activity period. We fit the 6.28-day planet in the velocities. Its expected edge-on astrometric displacement is only about 0.002 mas. We neglect the inner astrometric signal, which may be larger if that orbit is nearly face-on.
* **Independent checks.** [test_orbits.py](test_orbits.py) compares the 64 accepted Gaia transits of HD 33636 with a separately prepared selection-study file. The primary likelihood is checked against QR factorizations and the scan and velocity conventions against physical derivatives. [test_delivery.py](test_delivery.py) checks disjoint dates, posterior stability, numerical expectations and predictions on independent samples.

## Shared likelihood

For each dark companion, use the primary's argument of periastron, a node measured from north toward east, and radial velocity positive away from the observer. The same phase, eccentricity, amplitude and orientation apply at all epochs. Use the exact two-body mass function. With period P, velocity semiamplitude K and inclination i, the stellar reflex radius is

```text
a1 = P K sqrt(1 - e²) / (2 pi sin i)
m2³ / (m1 + m2)² = 4 pi² a1³ / (G P²)
```

[posterior.py](posterior.py) solves the second equation by Newton iteration for each stellar mass draw. It checks the recovered mass function and total semimajor axis. We use 1,047.35 Jupiter masses per solar mass, 365.25 days per year and 149,597,870,700 metres per au. Stellar masses affect these derived quantities but do not inform the free astrometric amplitude. Luminous companions require a separate photocentre model.

The Gaia terms are position and proper motion in two directions and a parallax column that includes the projected orbital displacement in au. This treats parallax and the angular scale jointly. The last column has the known field template with a standard normal amplitude. We subtract a constant reference proper motion before solving and apply the same change of coordinates to the earlier position.

Use the [selection study’s historical-position construction](../selection/baseline.md). At the component-specific epochs, subtract the calibrated position-difference motion times the baseline from the EDR3 endpoint. This reconstructs an approximate earlier position, with cancellation of the later endpoint to first order. Project the orbit on all the historical scan directions and apply the five-parameter Hipparcos position response. The scans define the response of two coordinates. They are not additional independent Hipparcos positions. The two-coordinate covariance preserves the reported correlation and adds a 0.05 mas/yr floor per axis to allow for uncertain calibration. We never multiply the result by a separate EDR3 acceleration likelihood.

Use independent velocity offsets and extra scatter for each instrument configuration, plus extra Gaia noise per transit. [likelihood.c](likelihood.c) and [inventory/systems.c](inventory/systems.c) integrate out the offset, harmonic and astrometric coefficients by completing the square, including the log determinant. The Gaussian standard deviations include the extra noise in quadrature. The linear flat priors imply arbitrary constants. Compare orbit scores only on the same data and with compatible linear parameters. In the broad-noise sensitivity test, a prior probability of one half allows one velocity with added 75 m/s standard deviation. Its position is uniform over all visits. We integrate that assignment analytically, retaining the other half of the prior for no such visit.

## Parameter ranges and numerical integration

For the three California examples the period prior is uniform in log from 10 to 500 years, except for the 4–8 year control. Use log-uniform K from 10 to 3000 m/s, uniform e from 0 to 0.99, isotropic inclination, uniform angular elements and uniform orbital phase. The transformation to time of periastron includes 1/P. The internal coordinates also include log(1−e) with its Jacobian. Gaia extra scatter is log uniform from 0.001 to 2 mas and each velocity scatter from 0.25 to 100 m/s. For the short inner RV signal use 6.25–6.30 days, 100–300 m/s and e below 0.8. The [seven additional fits](inventory/README.md) use separate conditional windows and include both astrometric orbits where applicable. No relative model odds are inferred from integrals with different prior domains.

[explore.py](explore.py) searches four populations per target. The seeds for the three data configurations are [joint](inputs/jointcheck.json), [early](inputs/earlycheck.json) and [updated](inputs/updatedcheck.json). In [sample.py](sample.py), half the walkers propose differences from the complementary group. Each pilot has 48 walkers, 1,200 discarded steps and 3,600 production steps thinned by six. There are three independent runs per original or updated orbit and two per time test and sensitivity. The pilots have visible correlations, particularly for HD 26161. The [pilot diagnostics](results/parameters.tsv) include split, rank-based and folded statistics on coupled walkers. We use them to construct proposals.

[importance.py](importance.py) fits a 12-component proposal separately to each pilot and uses multivariate Student distributions with 12 degrees of freedom. It evaluates 65,536 new points per integral with the original likelihood and priors, using the raw importance weights. The [36 runs](results/importance.tsv) record the effective sample sizes, largest weights, a fitted generalized Pareto tail shape, mass classifications, numerical integrals and weighted quantiles. These checks measure reproducibility within explored families. A disconnected solution can still escape detection. For predictions, systematically resample 8,192 points from each integral and combine the repetitions in equal proportions. Only the independently evaluated points contribute.

The resampled files store physical parameters in the order `period, e, omega, tp, K, cosi, node, j_gaia, j0, j1, j2, pi_days, ei, wi, tpi, Ki`. Period is in days, time of periastron in Julian dates, angles in radians and the two extra-noise terms in mas or m/s as appropriate. The final five columns are zero except for HD 68988. The three velocity scatter columns follow sorted instrument names. Use [kepler_fit.py](kepler_fit.py) to transform the pilot coordinates.

## Result guide

| Tables | Interpretation |
|---|---|
| [independent](results/independent.tsv), [sensitivity](results/sensitivity.tsv) | Reference predictions and prior or data changes. Use `in_both` for the probability that mass and radius pass together. `in_broad` uses the lower mass bound of 5 Jupiter masses. |
| [history](results/history.tsv), [sensitivity repeats](results/sensitivity_repeat.tsv) | Reweight from Gaia and RV by adding the earlier position, or from the reference fit to a different frame variance or field treatment. The broader Gaia-based calculation is preferred for the large frame floors. |
| [fit](results/fit.tsv) | Integrated scores, nuisance estimates and residuals at a high-likelihood draw. The sky residuals are in mas, velocities in m/s. Historical residuals are whitened. |
| [parameters](results/parameters.tsv), [ensembles](results/ensembles.tsv), [membership](results/membership.tsv) | Pilot summaries to diagnose training. The independent integrations above supply the quoted results. |
| [time test](results/time_test.tsv), [later velocities](results/later_velocities.tsv) | Frozen-at-cutoff prediction with the updated reduction. It checks a previously identified orbit using the historical timestamps. |
| [forecast](results/forecast.tsv), [repeats](results/forecast_repeat.tsv) | All pairs of January visits from 2027 through 2032 and separate repeats. |
| [visit designs](results/visits.tsv), [validation](results/visits_validation.tsv), [seasons](results/seasons.tsv) | Dependence on timing, noise, activity and the independently evaluated proposal. |

## Forecast calculation

Let D be a future velocity difference. A constant offset cancels. Conditional on each orbit the difference is normal around its predicted value, with standard deviation equal to the per-visit noise times the square root of two. We integrate over D and evaluate `sqrt(E[Var(e | D)])`. The reported gain is one minus that quantity divided by the current standard deviation of e. The assumed effective measurement errors of 3, 6 or 12 m/s already include random stellar and instrument noise. No telescope performance is assumed beyond these scenarios. For the three California cases the dates use 15 January at 12:00 in the Julian-date convention. The [ten-target table](inventory/results/priorities.tsv) uses the 15th of a month chosen by right ascension for each additional object. See [epoch](visit_design.py). The season tests use 32 Sobol pairs around the two dates with independent offsets up to 35 days. In a separate check, the fitted activity coefficients are sampled from their conditional normals and propagated coherently. The [validation code](visit_design.py) trains the conditional mean of eccentricity on one set of integrations and evaluates its expected squared error on a held-out integration. Tiny negative gains in this check can arise from finite posterior samples.


The velocity grid uses 24 steps per standard deviation of the difference. Each draw contributes to adjacent grid points by linear interpolation. For prediction across runs a very unlikely orbit can fall beyond the velocities sampled by the other runs. In these tails the [validation calculation](visit_design.py) evaluates the conditional mean from the original velocities using Gaussian weights scaled by their maximum. [Tests](inventory/test_forecasts.py) include this extrapolation case, a pair with no information and a case with two fully separated signals. They also check the two leading five-year predictions using a four-times finer grid and [separate Gaussian quadrature](inventory/forecast_check.py) without velocity binning.

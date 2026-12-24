# τ Ceti · Does a common long-period orbit fit both data sets?

23 December 2026 · Joint search · [Astrometric analysis](../../README.md) · [Joint statistics](joint.tsv) · [RV variants](summary.tsv)

24 December 2026 · [Conditional direct-imaging forecast](../imaging/README.md) · [Direct imaging calculator](https://phillippro.github.io/Gaia-DR4/tau-ceti/)

**A broad feature near 16 years is worth recording, but the data do not establish an orbit.** A circular fit sharing orbital phase, amplitude and orientation between the sky motion and radial velocities improves χ² by 8.96. In the field-calibrated noise experiment, 2,871 of 10,000 no-companion draws gave at least that improvement in the search. The conditional search-wide p is 0.287. A smaller p results from using the formal Hipparcos-2 uncertainties, which underestimate the scatter observed in comparable stars.

![Trial periods and gains with alternate velocity trends and the shared orbit](joint.png)

## What was compared

The baseline combines four signed proper-motion departures from the Hipparcos-2 and Gaia DR4 positions with the September 2026 velocity series. The angular calculation keeps the covariance caused by the common position difference. It uses a large-scale field correction from 788 other stars and the empirical scatter described in the [astrometry report](../../README.md#why-the-choice-of-calibration-matters). Neither the Gaia DR2 and DR3 solutions nor the original Hipparcos catalog enter this baseline.

The local RV archive contributes 2,642 observing nights counted separately by instrument, covering BJD 2447046.93–2461012.65 (about 38.2 years). The 24 instrument and configuration offsets prevent jumps between series from being interpreted as orbital motion. We used the September 2026 assembly and secular-acceleration conventions and its OU plus activity model. No new raw reductions were performed. Varying the treatment of secular acceleration in the flagged MIKE and EXPRES series keeps the broad maximum near 16.2 years.

We reconstructed the covariance of each series with its saved jitter and exponential kernel, then removed the offset and the same available activity covariates by generalized least squares. Before adding any long-period terms the reconstructed log likelihoods matched all 11 stored baselines to within 0.00001. The default includes the two quadratures at the previously chosen 20.05255-day signal as nuisance parameters. The long-period test has a common linear velocity trend in both hypotheses. Its fitted value without a long orbit is +0.037 ± 0.025 m/s/yr, conditional on the noise model. [File hashes and numerical checks](inputs.tsv)

## Dependence on the velocity model

| RV treatment | Maximum (yr) | K at peak (m/s) | Improvement in χ² |
|---|---:|---:|---:|
| Default with common trend | 16.17 | 0.380 | 8.17 |
| Omit 20-day term | 16.82 | 0.334 | 6.51 |
| OU without activity | 14.83 | 0.226 | 4.10 |
| White noise | 8.27 | 0.240 | 20.62 |
| Alternative DRS reduction | 12.22 | 0.294 | 4.61 |
| Omit HARPS | 7.76 | 0.279 | 3.65 |
| Omit ESPRESSO | 16.82 | 0.400 | 8.52 |
| Omit HIRES | 16.60 | 0.429 | 6.73 |
| Modern observations only | 17.29 | 0.472 | 11.73 |

The RV-only null probabilities are 0.136 with the common trend and 0.162 with no trend. Allowing every instrument its own slope moves the maximum to the 120-year grid boundary (p = 0.201). At such long periods the fitted sinusoid and the removed trends become nearly degenerate. Omitting just the HARPSpre group reduces the gain at 16.17 years from 8.17 to 3.09. These changes argue against identifying 16 years as a measured period. [Full scan](spectrum.tsv) · [Single-series omissions](omissions.tsv)

## Common circular orbit

We sampled 251 periods spanning 5–120 years. At each period we projected a circular primary orbit onto Hipparcos and Gaia scans, refit their astrometric parameters and recomputed the long-baseline motion. The same displacement predicts the RV through the time derivative of the line-of-sight coordinate, assuming a dark companion and the DR4 distance. Inclination and sky node were gridded at 5° spacing, retaining 2,522 distinct angle pairs per period. Two fitted coefficients are the angular radius times the cosine and sine of phase at J2017.5. This makes both the transverse displacement and line-of-sight velocity physically consistent. No mass or inclination posterior was estimated.

| Astrometry treatment | Peak (yr) | Improvement in χ² | Search-wide p |
|---|---:|---:|---:|
| Bright-star field correction and scatter | 15.96 | 8.96 | 0.287 |
| Uncalibrated Hipparcos-2 with formal errors | 15.01 | 15.51 | 0.034 |
| Original Hipparcos with formal errors | 16.17 | 9.28 | 0.243 |
| Earlier local frame correction and error floors | 16.17 | 14.15 | 0.037 |
| Field correction with formal errors | 14.83 | 11.55 | 0.147 |

The latter four comparisons are sensitivities on overlapping data. Their p-values do not include the choice among these assumptions. The older calibration also increases the median DR4 departure among the 80 held-out stars from 0.082 to 0.172 mas/yr. The small p-values are a reason to check frame calibration before discussing an orbit.

**Simulation check.** For the default model the four astrometric residuals contain 1.61 units of χ². Even fitting those four numbers exactly and taking the optimal independent RV sinusoid gives a maximum improvement of 9.79. In 1,569 of 10,000 null draws a physically shared fit at just the best RV period already exceeded this upper bound. This conservative check is insensitive to refining the orientation grid at the same periods. Using all 72 Hipparcos scan times, reweighting Gaia CCDs or adjusting the Gaia finite-window perspective bias left the corresponding fractions at 0.157–0.171. [Joint spectra](joint_spectra.tsv) · [Simulation checks](joint_null.tsv)

The reported full-grid p-values count simulated searches that reach the observed improvement. A trial is skipped only when even its unrestricted six-component fit falls below the threshold, or when that simulation already exceeds the threshold. The grid uses the actual RV sampling and covariance between periods. The 10,000 draws assume Gaussian residuals, fixed noise parameters, and independent RV and astrometric errors. The field dispersion includes genuine binaries and may overestimate the noise for a single star. The null model does not cover every instrumental drift or activity process. Eccentric and multiple orbits have not been excluded. Periods exceeding the RV span have poor phase coverage.

## Rerun

The [aggregate fit coefficients](spectrum.tsv) allow the [imaging analysis](../imaging/README.md#reproducibility-and-checks) to run independently of the raw radial velocities. Each row gives a trial period, improvement in χ², two fitted stellar velocity coefficients (m/s), amplitude and their covariance ((m/s)²) after nuisance projection at J2017.5. The four combinations cover the default model, no common trend, no activity term and the alternative reduction.

The full search and null experiment require separate night-binned velocities and noise fits. The public tables cannot reconstruct those observations or simulate their time sampling. To rerun the original search with those files, run the following from `tau-ceti/long_baseline`. The folder supplied in `RVROOT` must contain `data/<variant>/nightly_activity.tsv` and `results/<variant>/<model>/fits.json` as read by [local_rv.py](../../local_rv.py). Results go to `work/rv_long/`.

~~~bash
RVROOT=/path/to/prepared-velocity-analysis
python3 local_rv.py "$RVROOT"
python3 shared.py "$RVROOT"
python3 plot.py --rv work/rv_long
python3 -m unittest -v test_long.py
~~~

The archived summaries report fitted model parameters and simulation statistics. Individual velocity measurements are excluded.

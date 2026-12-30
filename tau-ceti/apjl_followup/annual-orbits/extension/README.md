# Annual geometry and injection tests

Run these commands from the release root after the uniform sample measurements. Every script works offline. Use [Protocol.md](Protocol.md) for the original design and [Width_check.md](Width_check.md) for the subsequent sensitivity check. The protocol describes a retrospective study. The width check followed the primary results. The public protocol omits editorial details. The hashes in this folder refer to the published files. The earlier analysis plan hashes are preserved in [the replay record](../checks/offline_replay.json).

```bash
python3 -B extension/geometry.py
python3 -B extension/tau_budget.py
python3 -B extension/paired.py --jobs 2
python3 -B extension/summarize_search.py
python3 -B extension/targets.py
python3 -B extension/validate.py
python3 -B extension/check_width.py --jobs 2
python3 -B extension/sign_selection.py
python3 -B uniform/figures.py
```

The first allocation of a process pool can take time on macOS. The paired search accepts `--step raw` for the initial calibration and observed maxima, followed by `--step inject` for recovery counts using the same frozen rows. Keep the two stages together if any calibration code, visit or selection changes. With `--jobs 1` the primary search runs without a process pool. Use the tested Python package versions in `checks/verification.json` for numerical replication.

## Annual motion

The signed offset convention is fixed. If the unit line of sight is n, the spin axis z and the Sun direction s, then l = z × n at field center. Projection of q = n × s onto l is −z · s. The exact identity concerns a unit direction toward the Sun and the local scan orientation. In the plot we also rotate the actual pair of tabulated parallax factors. They encode the barycentric observer position and need only be close to the ideal direction.

The sign of the orbital inclination is computed before taking any absolute values. Using east and north as the rows, the orbit matrix has rows (B, G) and (A, F). The normalized determinant is −cos i. An independent computation uses the difference over the sum of hypot(A + G, B − F) and hypot(A − G, B + F). The prediction cos i = −sin β follows for the ideal mixture of the two annual ellipses. The orbit’s direction at one date reverses under a half turn, preserving that determinant. A direction-of-circulation match need not identify a constant along-scan error.

- `results/geometry_stars.tsv` lists all 3,123 orbit cadences. The columns `f365` and `f385` give the fraction of the remaining offset power fitted by four circular coefficients at 365.25 and 385.2 days. Columns beginning with `weak` give norms, before squaring. After whitening and fitting position and proper motion, orthonormalize the circular columns and separately the remaining parallax and constant. Project the latter two vectors out of the former basis and take singular values. The largest two are unity within numerical precision. The small two give the weakest directions without selecting an orbital coordinate system.
- `results/geometry.json` includes a 6,000-draw vector identity check, 10th, 50th and 90th percentiles, and five τ Ceti reductions. Only the primary reduction uses the Letter’s weighting and corrected epoch convention. The other four use AF4 or individual CCDs, unit weights and uncorrected observation times.
- `results/inclinations.tsv` uses signed and axial Spearman correlations. A signed match requires the product of measured and predicted cosines to be positive. The 345–385 day window is nested inside 310–410. The rows at G ≥ 6 are distinct by processing run.
- `results/tau_budget.json` uses PyERFA [epv00](https://github.com/liberfa/erfa/blob/master/src/epv00.c) and the DR4 [epoch astrometry columns](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html). AF4 TCB is converted to TDB. The linear light-time reconstruction uses the catalog reference direction, both parallax factors and the barycentric timing correction. The Sun at perihelion in the J2000 mean ecliptic fixes the Kepler reference longitude. We allocate each signed contribution using its residual dotted with the total residual after the combined sky and annual fit. Divide by residual offset power after sky terms alone, and multiply by a million. Standalone squared powers do not add in the presence of cross terms. This diagnostic is specific to 365.25 days.

## Predictions and thresholds

A source’s sky region is the upper HEALPix base index encoded in its integer identifier. The primary draw has 1,592 distinct field sources. The observation series always includes any existing companions, correlated errors and offsets. The seven models in the protocol are applied to each series. Each model uses the same nuisance parameters for the null and orbital fits.

| Method in data | Assumption |
|---|---|
| sky | Five sky terms with zero offset |
| free | Fit a common offset without a prior |
| fixed | Subtract the held-out bin median as if exact |
| calibrated | Gaussian prediction centered on the bin median, width 1.4826 times the median absolute deviation |
| zero | Same width centered on zero |
| wide | Twice the original width centered on the bin median |
| trend | Median pairwise slope with median residual intercept and a width from residuals |

The internal name `calibrated` identifies an estimated predictor. It does not certify the prediction intervals. Widths represent total spread of fitted offsets, which includes measurement error, genuine motion and instrument-dependent scatter. Independent noise and a common latent difference are working assumptions. A single Gaussian will miss some stars in the tails.

For each test region, every training prediction omits both that test region and its own region. The model’s target threshold comes from the unmodified training peaks in the same magnitude bin. Sort these n values and use the ceiling of (1 − p)(n + 1), with the maximum score if the rank exceeds n. Count strict exceedances. This produces an empirical ranking. Companions can raise thresholds and lower recovery, and a pre-existing peak can count if it lies near an injected period. None of these trigger rates measures the fraction of instrumental artifacts.

For an independent Gaussian offset of mean m and width w, subtract m and add w² to every covariance element. After whitening by the original noise and removing sky terms, the inverse metric changes by a rank-one term. The fractional weight remaining along the residualized constant is k = 1 / (1 + w²D), with D the squared norm of that constant. The free fit is k = 0. Information on a fixed orbital coefficient falls by (1 − k) times the squared signed cosine. The same rank-one update to the four-column orbital normal matrix allows fast searches on all injected series. Thresholds use N times the natural logarithm of the ratio of the matched weighted residual sums. The tests use this score to rank periods and sources, with no analytic trial factor.

## Reading the search tables

- `observed.tsv` and `recovered.tsv` have one row per source and method, joined by the string source ID and method. `D` has inverse square μas units. The scale is the weighted rms of the pre-injection residuals after fitting the five sky terms and an intercept, multiplied by the square root of N / (N − 6). The injection semimajor axis is an angular amplitude before projection. The relative scales are common to all models for a given star.
- For each source the seed is the pair 20261230 and its integer source identifier. Three sets of 512 Keplerians give 2,445,312 distinct injections, paired across the seven fits. The best circular peak may be eccentricity-mismatched. An orbit is recovered only above the cutoff and within 5% of the input period. Counts `a0` through `a3` are out of 128 each in the central window. The short, year and long counts are out of 512 each. Only the `inner` subset has varying denominators. The same draws are reused in the width check.
- `search.tsv` contains equal-star percentage rates and trigger counts. `year_quiet` restricts to sources without a trigger in any of the seven original models. `year_new` counts only recovery on a previously untriggered source for that model and retains all sources in the denominator. `contrasts.tsv` gives paired percentage-point differences and discordant counts. The regional deletion and resampling ranges hold the fitted thresholds and predictors fixed. They describe sensitivity to the test sample. `regions.tsv` keeps each test region separate.
- `target_scales.tsv` is a secondary check on the 31 bright central orbits, HD 33564 and the separate τ Ceti example. Each uses the appropriate out-of-region field estimate. The formal standard error assumes fixed shape and the supplied covariance. The full-bin subtraction in Section 4 and the region-specific predictions in Section 5 intentionally use different training subsets.
- `validation.json` records independent checks of the orbit solver, holdouts, direct least squares after Cholesky whitening, and the fixed-shape information formula. Two visit counts per bin, nine periods, seven models and eight series give 9,072 direct comparisons. The large numerical sample does not substitute for physical validation.
- `tail_stars.tsv` and `tail_summary.tsv` record the follow-up in [Width_check.md](Width_check.md). The two additional fits repeat the central draws and all cutoff calculations. Coverage here tests the distribution of measured offsets on held-out stars. It is separate from a detection probability or calibration of the true latent instrumental error.

## Directional selection test

The 31 bright central orbits supply the scan times for a separate retrospective test with a [recorded design](Selection_plan.md). [Selection.md](Selection.md) records the observed counts, the conditional selection procedure and the denominators. Each of three backgrounds is reused under three offset assumptions. Read [sign_trials.tsv](results/sign_trials.tsv) for the counts per star and [sign_selection.json](results/sign_selection.json) for the pooled and equally weighted fractions. These simulations use different stars and answer a different question from the 1,592-star recovery experiment.

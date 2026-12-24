# GRAVITY astrometry and an independent Hipparcos frame calibration

[Posterior methods](README.md) · [All-sky fit](global_frame.py) · [Measurement model](gravity.py) · [Checks](gravity_checks.py)

The follow-up adds both November 2024 relative positions in [Roberts et al. 2026, Table 4](https://arxiv.org/html/2612.00740v1). It fits the observed east and north coordinates of HD 4113 C relative to the luminous primary. Neither the orbital elements reported by the authors nor a catalogue proper-motion anomaly for the target enters the likelihood.

For each epoch we use the published standard deviations and RA–Dec correlation to construct a 2 × 2 covariance matrix. Its inverse Cholesky factor multiplies both the observed vector and the sky projection. The inner reflex must be subtracted from C’s separation from the inner barycentre. The dates use the tabulated MJD plus 2,400,000.5 days, with no additional sub-day time-scale adjustment. We treat the nights as independent. A common calibration error would require a cross-epoch covariance. The two epochs are only 4.865 days apart and provide nearly the same orbital phase.

See also the [dynamical histories and imaging omission tests](../dynamics/README.md). These follow up the tension between the early astrometry and imaging.

## Data and execution

Use the [Python requirements](requirements.txt), the stellar RV files and the Hipparcos-2 IAD described in the [posterior guide](README.md). Prepare `../work/epoch.xml` as in the [Gaia workflow](../README.md). Use a fresh working copy to repeat the analysis. From `hd4113/calibration/posterior` run

```sh
export HD4113_DATA=/absolute/path/to/team/HD4113
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python3 prepare.py
python3 global_frame.py
./build.sh
python3 -m unittest -v test_posterior test_gravity
./gravity.sh nohip
./gravity.sh local
./gravity.sh global
for fit in nohip local global
do
    python3 gravity_report.py "$fit"
    python3 gravity_checks.py "$fit"
done
python3 gravity_report.py nohip --sensitivity
python3 gravity_report.py global --sensitivity
python3 gravity_stress.py
python3 verify_gravity.py
```

If the original `shared` chains are available, the last command also reweights the earlier fit to the new frame. `python3 gravity_plot.py` compares the original `shared/posterior.json` with the updated fits. Outputs stay in the ignored directory `../work/posterior/gravity/`. They depend on the team's velocities and should stay private. The verification script checks exact 64-bit source identifiers, the input hashes, a subset of posterior scores, every exported quantity and the stored percentile summaries. The original workflow and its files are separate. Rebuild the compiled evaluator after updating the source, including before rerunning the original workflow.

## Independent frame experiment

[global_frame.py](global_frame.py) requests Hipparcos-2 single stars with five parameters, F2 below 2, G from 6 to 9.5 and DR4 RUWE below 1.2. The query uses the Hipparcos-2 to DR3 best-neighbour match and unchanged DR4 source IDs. HIP 3391 is excluded. Further cuts reject large propagated astrometric discrepancies, positions with errors of at least 2 mas, nonfinite colour and non-unique associations. As in the previous calculation, stars lacking radial velocity use zero radial motion. The new fit propagates Cartesian directions in three dimensions to J1991.25 and projects both catalogues onto the same tangent basis.

The calibration uses **no stars in the original 22° cone**. That entire field tests predictions made from the rest of the sky. This is an independent control sample and a different model using the same parent catalogues. Residuals are Hipparcos minus propagated DR4. For both positions and proper motions we fit a three-component rotation or spin, a dipolar glide, and three-component linear dependences of rotation or spin on G and BP−RP. Parallax uses a monopole, sky dipole, magnitude and colour. The rotation convention is the rotation vector crossed with the unit stellar direction. First-order formal errors provide diagonal weights and a Student-t score with four degrees of freedom limits the influence of outliers. The method is motivated by the treatment of frame and colour terms in [Feng et al. 2024](https://arxiv.org/abs/2402.04919).

For calibration errors we divide the outer field into cells in RA and sine of declination. We hold out groups of cells in four folds, compute median residuals in cells with at least 40 stars, and take their root mean square. Each resulting width is bounded below by the original prior floor. We retain five independent Gaussian residual terms. The 22° validation field contributes neither to the fit nor to these widths. Full coefficients, cuts, validation statistics and the input hash are recorded in `frame.json`.

## Inference and validation

- `nohip` excludes the Hipparcos scans. `local` uses the original median frame. `global` uses the independently trained all-sky frame. All three include Gaia DR4 transits, seven RV groups, the 2015 and 2016 SPHERE measurements and both GRAVITY nights.
- The physical priors, two-Keplerian approximation and noise model follow the earlier analysis. The outer Jacobi state is now at JD 2460627.661 to avoid an exceptionally narrow correlation in the sky-plane fit. Positions and velocities in the raw chain and derived state fields refer to that date. The field `M_C_2016` is propagated back to JD 2457589.5. The integration determinant uses a fixed whitening transform for each chosen error model. Constants common to draws cancel in normalized weights. Do not compare log posterior values between data sets as evidence.
- The two pilot runs use four ensembles and six chunks of 1,000 steps. The global fit uses the frozen proposal trained on the local pilot only, with fresh independent random seeds. It evaluates the full new target density at each proposal. Each fit retains 24 chains and 14,000 states per chain after 2,000 discarded steps. No pilot states enter reported probabilities. `posterior.json` records the diagnostics, branch fractions and quantiles, ordered 2.5%, 16%, 50%, 84% and 97.5%.
- `global/full_posterior.npz` holds all retained draws and conditional linear realizations. `joint_draws.npz` in each case holds every twentieth draw. Linear summaries for the two comparisons use these compact draws. All orbital summaries use all retained states. The companion mass fields are in Jupiter masses, periods are in days for b and years for C, and orbital angles are in degrees. See the [field guide](README.md#sampling-and-output).
- For the held-out Hipparcos test, project 4,200 draws from the no-Hipparcos posterior through all 97 scans. Fit the remaining five catalogue differences by weighted least squares. The position discrepancy covariance adds propagated posterior scatter, the linear fit covariance and frame variance. The Mahalanobis distance in the two position components is a scale diagnostic. It is not a one-dimensional detection significance. Repeat over assumed extra scan noise and remove one satellite orbit at a time.
- `checks.json` includes observed-coordinate scatter tests, the two-date GRAVITY displacement residual and an independent numerical integration of C using full CCD epochs. `stress.json` uses draws from the no-Hipparcos fit with the unused jitter sampled from its prior. It reweights them with the Hipparcos likelihood and a common two-component Gaussian position shift of different fixed widths. These widths are exploratory. Weight ESS tests overlap, not model preference. The displacement term is a diagnostic of possible coherent error or missing motion, without specifying a physical source.
- `sensitivity.json` checks alternative priors, independent extra GRAVITY noise and, for the joint fit, alternate frame treatments. The weight calculations use a compact subset with the astrometric and RV nuisance parameters integrated analytically. Inspect the weight ESS before interpreting a reweighted interval.

The experiment does not include an additional companion, photocentre wobble, cross-night GRAVITY calibration parameters or an N-body model. Any tension between epochs is conditional on these assumptions.

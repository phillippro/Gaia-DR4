# Independent Gate 4 experiment

23 December 2026 · Rules recorded before examining the new AL residuals. The earlier τ Ceti results and the first ten stars were already known. This is a local analysis plan, without external preregistration.

## Sample and evaluation

- Freeze the [93 candidates](candidates.tsv) from the local Hipparcos–DR3 match with [select_controls.py](select_controls.py). Exclude all ten earlier stars. Require G within 0.50 mag of 3.31 and BP−RP within 0.50 of 1.045. Assign 62 training and 31 test candidates by deterministic hashing stratified in 0.1-mag G bins. The split is immutable. Do not replace rejected stars.
- Verify the same source ID against Gaia DR4 and require a position within 1 arcsec of the linearly propagated DR3 direction, with the same brightness and color cuts in DR4. Require at least 30 retained visits and 15 seven-day groups and at least 95% of accepted AF samples at Gate 4. Apply the existing five-CCD visit filter. Keep all surviving visits. Record losses. Do not cut on RUWE, offsets, residuals or fitted periods.
- Use the earlier barycentric reduction, with DR4 parallax and catalogue RV for the control perspective scale, using zero RV where missing. Report median-CCD and inverse-variance results separately. No test star, pilot star or target may contribute to the new coefficients.

## Estimators

The primary estimator for each reduction is an affine function of DR4 G and BP−RP fit to one AL offset per training star. Measure each offset by simultaneous least squares with the five astrometric columns. Use Huber regression with a 1.345 cutoff and MAD scale to prevent one large orbit dominating the training fit. Center predictors at the nominal target values above. Also test a training median, no correction and, for the median reduction, the original five-star mean (−174.9678 μas). Keep the primary estimator fixed regardless of which model scores best.

For each test star subtract the predicted constant from its transit residuals. Hold out whole time groups and refit the initial CCD and final astrometric parameters on the remaining visits. Primary endpoint is the median across test stars of the paired change in RMS in μas with the median CCD reduction. Use a percentile 95% interval from 10,000 whole-star bootstrap draws, resampling training and test sets separately and refitting the calibration. Also report the number improved, the sign test and the weighted reduction. External validation requires the upper end of the primary interval to be below zero.

## Applying the locked prediction to τ Ceti

Use the training-only estimate even after opening the test set. Compare against the uncorrected five-parameter baseline and report changes with paired group resampling and training-star uncertainty. Check fixed 385.2 and 128 days under both reductions, repeat the 100–1,000 day search with 10,000 group-sign null draws per reduction and verify CCD-level signal transfer by injection (512 per period and amplitude). Hold calibration fixed for target injections. Check both periods for annual confusion, peak recovery within 2%, and recovery of the injected coefficient difference.

For advancing to a physical joint orbit, require external improvement, target improvement with an interval below zero, and no more than 5% median attenuation of the injected coefficients. A candidate must improve group predictions after calibration, clear a 1% scan-wide threshold in both reductions at a consistent period, and be compatible with the independent RV screen. The thresholds are analysis choices. Report diagnostic results even if these conditions fail.

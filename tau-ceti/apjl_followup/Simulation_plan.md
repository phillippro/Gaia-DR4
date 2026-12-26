# Search calibration and injections

Local numerical design recorded 26 December 2026 UTC. The earlier on-sky peak counts, fixed-frequency transfers and named cases are known. This is a test of a locked calibration on additional simulations. It cannot make the original selections blind.

## Samples and models

Use the original 58 training stars only to determine thresholds and calibration parameters. Make whole-star exclusions for their detection statistics. Score the 33 adjacent-colour and 66 outer-colour stars as a fixed sample of 99, with the 25 earlier holdouts as a separate check. These stars have at least 95% Gate 4 in the calibration magnitude interval. The colour range is deliberately wider. Keep both CCD reductions and all three fixed correction choices. Fit five astrometric parameters anew in every model. Models that depend on a known planet are not used to generate the trial labels.

## Signal and detection rule

Use a frequency grid of 181 points from 0.001 to 0.01 cycles per day plus the four named periods 160, 365.25, 385.2 and 642 days. For a circular orbit, maximize the reduction in residual sum of squares over four linear coefficients at every frequency. Rank by S = −(n−9) log(1−max R²) / 2, where n counts transits. This is a monotone ranking statistic within one star. No analytical null probabilities are used. Calibration uses 256 null trials per training star. The primary threshold is the 95th percentile of these training maxima, separately by reduction and correction to compare performance at a common nominal false-alarm rate. Also score all models at the raw threshold of that reduction. Publish actual rates on the other stars. Thresholds are fixed before scoring their trials. No substitution of a test-set threshold.

Use 256 common trial orientations per star, isotropic cos i and uniform phase and node. Inject 300 and 600 µas at each of the four named periods. Record any detection above threshold and recovery with an absolute frequency error ≤ 0.5 / T, where T is the star's span. A different peak above threshold counts only toward detection. Report the near-year peak fraction separately for null trials and real backgrounds. Injections are additive at transit level, keeping the empirical scan direction and all five-parameter covariances. This tests the search and fixed correction. It does not simulate image formation or Gaia catalogue selection.

## Noise and instrumental bias

Fit a per-star constant along scan plus five astrometric terms to the uncorrected visits. For the main simulation, take the residuals with a diagonal leverage correction, multiply by one random sign per 7-day group and add back the same star's fitted constant. Signs and orientations are shared between reductions and corrections. No visit-level coefficient enters this noise generator. Intrinsic motion can inflate the estimated noise. The observed offsets, sampling, within-group structure and noise scales are retained, but the long-term phase and any coherent time-dependent bias need not survive.

Use the same noise with zero instrumental offset, with an affine bias, or with a visit-dependent bias to test sensitivity of the false alarms to misspecification. Also inject into the actual observed transits with no sign changes, where an apparent recovery may include pre-existing power. Never identify the on-sky peak fraction or the simulated false-alarm rate with the false-discovery fraction of an archive catalogue.

Use stars as the unit of uncertainty. Give rates per star, mean rates, and paired differences with 5,000 resamples of whole stars stratified by the two validation cohorts. The primary recovery comparison is 385.2 days, 600 µas, median, visit versus raw. Report the remaining cells as diagnostics. Do not retune thresholds after seeing the results.

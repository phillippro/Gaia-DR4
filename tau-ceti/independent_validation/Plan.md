# Follow-up test of spurious annual power in bright-star astrometry

24 December 2026. Local analysis plan recorded before running the new comparison on the 25 stars. The earlier calibration scores and all τ Ceti results were known. This is exploratory and has no external preregistration. Keep the joint-fit manuscript unchanged.

## Main question

If detector offsets mimic near-year photocentre motion in τ Ceti, does an offset predicted without a star's measurements suppress its 385.2-day fit more than its 160-day and 642-day fits? The comparison periods are the two off-year controls from the earlier injection study.

Use the original sample split in tau-ceti/validation. The 58 training stars determine the original Huber calibration using G and BP−RP. Use all 25 accepted test stars as assigned. Make no cuts based on RUWE, noise, multiplicity, offset, or fitted period. Treat the median of CCD residuals within a visit as primary, inverse variance as a robustness check. Use equal weights between visits. Keep τ Ceti separate from all inference about the test stars.

## Analysis

For each star, subtract its externally predicted offset from the measurements. Fit position, motion and parallax in every model. At each fixed period add four free projected circular columns. Report the RMS of the difference between the five- and nine-parameter residual vectors in μas. The reduction in this RMS after calibration is positive for suppression. Use the paired contrast of suppression at 385.2 days minus the mean of the two off-year suppressions. Take the median across stars, and report the numbers positive and a two-sided exact sign test. Obtain a percentile 95% interval by 10,000 paired resamples of training and test stars using the original Huber fit. Include the effect of using a training median offset as a comparator. An interval crossing zero does not support a distinct near-annual effect.

In secondary analyses calculate the geometric fraction of a pure along-scan bias fitted after single-star subtraction, the fractional reduction in residual sum of squares, held-out prediction errors with and without each orbit, and the highest peak over the original 842 trial periods (100–1,000 days). Count maxima within 30 days of 365.25 days and separately within 2% of a Julian year. Compare the observed shift with the altered frequency response expected from each scan pattern. These counts are descriptive. The comparison stars need not be single and their measurements can share systematics. This experiment cannot directly determine a planet false-positive rate or the origin of any particular orbit.

Reproduce the prior τ Ceti fit and each test star's original calibration prediction. Validate the design against separate direct least-squares calculations. Record raw input hashes and exclusions. Retain the underlying numerical summaries and code for independent inspection.

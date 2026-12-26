# Further checks of transfer and residual motion

Local exploratory analyses. None affects either prospective decision. The analytic choices below were recorded after inspecting the catalogue and epoch counts for the target and β Pic, before scoring the new cohort. The catalogue gives no astro_n_obs for any of the 137 spurious_signal matches. The absence of a published statistic carries no physical verdict.

## Sky, detector and covariance

For each accepted star leave out its nearest original training sources, by position and by differences in field fraction and CCD row frequencies. Repeat with one spectral side and catalogue tier at a time in evaluation, never extending training. Compare paired held-out errors and sign. This is a stress test of extrapolation. Bright core saturation and detector gate are nearly constant in this regime.

Use a separate Gaussian likelihood, with positions, proper motion and parallax removed per star. Keep the detector slopes from the original training calibration, let the effective AL zero point have a shared G and colour trend and a star-to-star dispersion. Account for a per-star visit noise scale and a shared within-time-group correlation. Profile the variance components on training stars only. Compare the full training sample, screened subset, template adjustment of known orbits and uncorrelated case. Test whether the inferred scatter and correlation improve grouped prediction and whether they affect the target. The fitted dispersion includes unmodelled astrophysics, reduction effects and calibration errors. Covariance alone cannot identify its physical origin.

## Target and positives

Apply the published third and fifth scan-angle harmonics as an exploratory alternative nuisance model for τ Ceti, with and without the 385.2 d orbit. Compare predictive errors, parallax coupling and projection of the reported orbit. Recheck any remaining interval near one year in terms of the target RV and orbital projection. For known companions among the 48 stars, show the signed change in recovery at independently specified periods. Do not select an orbit, ephemeris or exclusion by which calibration scores best. Historical spectroscopic reports and accepted discoveries differ in reliability. β Pic has its own plan in Positive_control.md.

The long-baseline catalogue residual uses a distinct population-level field correction. A correction to signed visit residuals cannot be subtracted directly from a published proper motion. Keep this interpretation separate.

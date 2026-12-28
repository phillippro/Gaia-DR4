# Guide to the results

All links below open tab-separated files in [out](out/). The files use a header row, decimal points and UTF-8 text. Read `source_id`, `transit_id`, generic `id` and bit fields as **strings**, including in spreadsheets. Ordinary floating-point conversion loses low digits. Blank means unavailable or outside the chosen reduction. A zero is a measured or computed value. Rows with different processing, model, method or noise columns can contain the same observations.

## Start with the 147 astrometric solutions

[annual_orbits.tsv](out/annual_orbits.tsv) has one row per OrbitalAlternative solution with $G<6$ and $210\le P<510$ days. Each has a different source identifier. There are 125 supplementary and 22 main solutions. The [18 detailed tracks](out/orbits.tsv) have a different purpose. In particular, the nearby-star fit to τ Ceti is not an extra member of the 147.

| Columns | Meaning |
|---|---|
| `source_id`, `HIP`, `HD` | Gaia DR4, Hipparcos and Henry Draper identifiers. Use the first for joins. |
| `run`, `flags`, `strict_sample` | Main or supplementary (`supp`) processing, native solution flags and the archive's strict sample flag. A strict flag does not establish a physical companion. |
| `G`, `color` | Mean G and BP minus RP in magnitudes. |
| `P_d`, `sigma_P_d`, `e` | Period and formal error in days, eccentricity. |
| `alpha_mas`, `sigma_alpha_mas`, `parallax_mas` | Angular semimajor axis of the photocenter, its formal error, and parallax in milliarcseconds. |
| `incl_deg`, `node_deg`, `omega_deg`, `tp_d` | Inclination, longitude of the ascending node and argument of periastron in degrees. Time of periastron is a day offset from J2017.5, as in the input elements. The sky track has a twofold node ambiguity. |
| `nominal_K_ms` | Positive radial-velocity semiamplitude in m/s predicted if the companion contributes negligible light and the elements describe the primary. Companion light can invalidate this mapping. |
| `central`, `primary` | Central means $310\le P<410$ days. Primary also requires the supplementary run and $G<3.81$. There are 28 primary entries. |
| `external` | This flag excludes this study’s 284 calibration and control stars, the eight velocity case studies and five central bright exoplanet-catalog entries. In that order the exclusions remove 10, 3 and 1 of the 28 primary cases after overlap. All 14 remaining cases use the same Gaia release and processing. |
| `eligible`, `color_inside` | Eligibility requires $2.81\le G\le3.81$, a finite color and at least 95% Gate 4 among retained CCDs. The independent color flag tests $0.545\le {\rm BP-RP}\le1.545$. Among 17 eligible primary cases, ten pass both. |
| `n_visits`, `n_groups` | Accepted transits with at least five usable AF CCDs, and contiguous time groups separated by gaps longer than seven days. |
| `gate4_fraction`, `saturation_fraction` | Fractions of accepted AF CCDs at Gate 4 and with processing flag mask 256. These are CCD fractions. Independent image clipping is recorded in [clipping.tsv](out/clipping.tsv). |
| `C` | Cosine of the orbit with a **negative** along-scan constant after applying the same five-column projection to each. Positive values indicate the sign expected for a negative offset. No observed AL residual enters this cosine. |
| `C_field1`, `C_field2` | The same statistic in one field of view at a time, with at least ten visits and a full-rank astrometric design. |
| `C_omit_min`, `C_omit_max` | Minimum and maximum after dropping one time group and repeating the projection. |
| `C_cov_usable`, `C_p05`, `C_p50`, `C_p95` | Formal covariance check and the 5th, 50th and 95th percentiles of C among physical draws. The calculation tests 8,192 correlated Gaussian draws in native parameters for each usable fit. It excludes placeholders, invalid scales and singular matrices. See [oa_covariance.tsv](out/oa_covariance.tsv) for flags and acceptance counts. The percentiles omit selection and calibration errors. |
| `orbit_as_offset_uas` | Signed coefficient, in µas, of a **positive** AL intercept that best fits the published track after nuisance projection. Its sign is opposite to C. |
| `field_median_uas` | Median signed AL intercept of separate field stars in the same magnitude bin, using CCD medians. This bin statistic is separate from the 58-star regression used for calibration. |
| `lost_to_parallax` | Fraction of orbit power remaining after position and proper motion that is removed by fitting parallax. |
| `lost_to_target_offset` | Additional fraction of the five-parameter residual orbit power removed by a fitted target intercept, exactly $C^2$. Multiply surviving fractions when combining losses. |
| `offset_fit_by_circle`, `offset_fit_at_year` | Fraction of a **synthetic constant's** five-parameter residual power fitted by four circular sky coefficients at the listed period and at 365.25 days. These have a different denominator from the two preceding losses. |
| `{median,weighted}_{raw,affine,visit}_rms_uas` | Six held-out baseline rms values in µas. The first label describes aggregation of CCDs within a transit. The second specifies no external correction, the magnitude and color regression, or that regression with visit terms. Visits have equal weight. Only eligible stars have calibrated scores. |
| `{median,weighted}_{raw,affine,visit}_gain_uas` | Six paired changes in µas, each baseline rms minus rms with the **fixed** orbit. Positive means better prediction on the omitted visits. The evaluated star is excluded from training. |
| `rvs_n`, `rvs_b_ms`, `rvs_group_error_ms` | Number of usable Gaia velocities, signed velocity-template amplitude B and its group-based error, both in m/s. Fits require at least four selected epochs spanning at least a day. The comparison permits either sign of the nominal K. See [rvs_fits.tsv](out/rvs_fits.tsv) for selection, jitter and other error estimates. |

### Reproduce the counts

Run this from the analysis directory. The output should be `28 28 14` followed by `17 17 0`. The calculations count distinct stars.

```python
import pandas as pd
s = pd.read_csv("out/annual_orbits.tsv", sep="\t",
                dtype={"source_id": str, "flags": str})
x = s[s.primary]
print(len(x), (x.C > 0).sum(), x.external.sum())
v = x[x.eligible]
print(len(v), (v.median_raw_gain_uas > 0).sum(),
      (v.median_visit_gain_uas > 0).sum())
```

## From the instrument to the predictions

* [window_census](out/window_census.tsv), [bright_nss](out/bright_nss.tsv), [candidate_window](out/candidate_window.tsv) and [contrasts](out/contrasts.tsv) distinguish period components, sources, runs, families, candidate lists and conditional contrasts. One star can have multiple periods. Do not sum overlapping rows.
* [scans](out/scans.tsv) lists 17,916 visits on 226 stars. `east north mu_e mu_n pf` are the five columns in order. `year_offset` is in Julian years from J2017.5. `fov row group` identify field of view, CCD row and within-source time group. `ccd g4 sat` are counts. `fz` is the across-scan parallax factor. `median weighted` are AL observations in µas after the initial CCD fit. `template` is the listed OA displacement before projecting out the five columns. Subtract the corresponding `*_old` or `*_visits` column for external affine or visit calibration. Missing calibration entries are intentional.
* [τ Ceti CCDs](out/tau_ccd.tsv) give 522 retained measurements. `al_mas sigma_mas` are in mas. [τ Ceti visits](out/tau_visits.tsv) give 59 visits with design, metadata and residuals in µas. [example.py](example.py) recomputes the reductions by deleting each of 30 time groups. [transfer_checks](out/transfer_checks.tsv) compares two implementations of the calibration.
* [projection_checks](out/projection_checks.tsv) and [constant_response](out/constant_response.tsv) describe projected tracks and synthetic intercepts. [annual_harmonics](out/annual_harmonics.tsv) and [plane_harmonics](out/plane_harmonics.tsv) use synthetic signals, without fitting measured eccentricities of companions.
* [field_frame](out/field_frame.tsv), [field_coverage](out/field_coverage.tsv), [field_measurements](out/field_measurements.tsv) and [field_split](out/field_split.tsv) identify selected, usable and paired field stars. `under`, `range` and `edge` correspond to $G<2.81$, $2.81\le G\le3.81$ and $3.81<G<4$. Subsequent bin names give lower edges at intervals of 0.5 mag. [field_holdout](out/field_holdout.tsv) records the external prediction check. The 58 in-range field stars are separate from the 58 training stars.
* [orientation_scores](out/orientation_scores.tsv) and [named_astrometry](out/named_astrometry.tsv) give omitted-group performance for OA and detailed cases. `old` is the affine model and `visits` the model with additional visit terms. `frozen` denotes the adopted initial reduction. `perspective` is an alternative treatment. Fixed, rescaled and freely fitted sky tracks answer different questions.

## Dates, velocities and common orbits

* [velocities](out/velocities.tsv) has one row per selected night and series, Julian date `t`, velocity `rv` and reported or adopted uncertainty `sigma` in m/s, contributing count `n` and within-night scatter `swithin`. Preserve `series` and `era`. [shared_nights](out/shared_nights.tsv) compares reductions of common observations. They are alternatives. [velocity_test](out/velocity_test.tsv) contains the signed tests at nominal elements. [digitization](out/digitization.tsv) and [figure_audit](out/figure_audit.tsv) identify approximate observations recovered from literature figures.
* [joint_fixed](out/joint_fixed.tsv) gives weighted gains at the listed ephemeris. `fixed_gain` chooses the better node at full nominal amplitude. `scaled_gain` optimizes a common scale. `common_gain` fits a common physical orientation and scale. `independent_gain` relaxes the constraints by observable. The latter is an upper bound. These are in-sample decreases in weighted squared error. They are distinct from the held-out rms gains in µas.
* [joint_points](out/joint_points.tsv) contains the plotted observations and predictions after projection off each block's nuisance terms. Select a single `label method model variant` combination. `G` and `H` give Gaia and Hipparcos AL positions in µas. `V` and `R` give ground and Gaia velocities in m/s. `t` is a Julian date and `error` a marginal weighting scale. `template` uses the original nominal node, `fixed` the better one, `scaled` the rescaled orbit, `common` a fitted physical orbit and `independent` the block's own linear solution. The fitting code handles covariance when specified. Subtracting separate five-parameter solutions discards long-baseline proper-motion information.
* [joint_rephased](out/joint_rephased.tsv), [joint_ephemeris](out/joint_ephemeris.tsv), [rv_orbits](out/rv_orbits.tsv) and [sophie_joint](out/sophie_joint.tsv) relax ephemeris or trend assumptions. [tau_profile](out/tau_profile.tsv), [tau_peaks](out/tau_peaks.tsv) and [tau_crosscheck](out/tau_crosscheck.tsv) cover the circular period scan and independent orientation solver. [Joint_null.md](Joint_null.md) describes the conditional physical-orbit simulations. [rv_season](out/rv_season.tsv) uses a different velocity-only statistic. [espresso_transfer](out/espresso_transfer.tsv) tests fixed predictions on later observations.
* [exofit_fits](out/exofit_fits.tsv), [exofit_tracks](out/exofit_tracks.tsv) and [exofit_points](out/exofit_points.tsv) retain the five nearby-star cross-checks. They use the same astrometric epochs as the main reduction.

## Injection experiments

[simulation_inputs](out/simulation_inputs.tsv) identifies training and validation cohorts. [thresholds](out/thresholds.tsv) and [simulation_rates](out/simulation_rates.tsv) use transferred thresholds. [matched_thresholds](out/matched_thresholds.tsv), [matched_stars](out/matched_stars.tsv) and [matched_intervals](out/matched_intervals.tsv) use additional per-star simulated nulls. [alignment_geometry](out/alignment_geometry.tsv), [alignment_stars](out/alignment_stars.tsv) and [alignment_summary](out/alignment_summary.tsv) examine orientation and the one-year competitor. A detection passes the stated power threshold. Recovery adds a frequency test. The stricter 385.2-day check also requires the recovered frequency to be closer to the injected frequency than to one year. These rates describe the chosen generator, cadence, orientation distribution and noise model.

[Source URLs and hashes](sources.json) · [Archive queries](queries.adql) · [Reproduction](Reproduce.md) · [Study overview](README.md)

## Additional controls on pages 38–39

In [magnitude_field](out/magnitude_field.tsv) each fitted intercept is predicted from other field stars nearest in G. In [magnitude_orbits](out/magnitude_orbits.tsv) the same field sample predicts an intercept for each orbital track. The two selections exclude each other. The `family` and `case` rows contain overlapping targets and sometimes repeat the same solution under different names. Count the 147 family and 18 case tracks separately. There are 150 distinct stars across the two sets. Each is evaluated with two CCD reductions and three choices of neighbor count `k`.

* `G_min G_max inside` describe the range spanned by the neighbors. `prediction` is the median measured intercept of those neighbors. `flat` is the median for all field stars brighter than G = 3.81, excluding the target. It is a useful reference within the bright range only.
* `measured` is the signed intercept fitted to target data, `catalog` the signed equivalent offset of the fixed orbit. `error` and `catalog_error` are prediction minus the respective value. `gain_abs` is the reduction in absolute error relative to predicting zero. `gain_vs_flat` and `catalog_gain` compare absolute errors with the flat reference.
* `raw_base` and `corrected_base` are held-out five-term rms values and `base_gain` is their difference. `raw_gain` and `corrected_gain` give the incremental improvement from adding the fixed orbit within each reduction. All amplitudes and rms values are in µas. [magnitude_summary](out/magnitude_summary.tsv) aggregates the results. For this exploratory sensitivity test we tabulate 11, 21 and 41 neighbors. The adopted 21-neighbor result is separate from the two frozen 58-star models.

[beta_her_fits](out/beta_her_fits.tsv) uses the period in days, eccentricity and Julian date of periastron from [Gray (2016)](https://doi.org/10.3847/0004-637X/832/1/68), with ±0.04-day period checks. `field` fixes a constant from the 21-neighbor predictor. `free` estimates a constant from the target. `B A G F` in µas are the four sky coefficients. `jk_*` gives conditional standard errors from omitting one of 30 groups. `K_kms` is the velocity semiamplitude in **km/s** at the OA parallax. `K_shifted_kms` uses that parallax plus the change from the corresponding raw fit. These are inferred from the sky solution. The measured velocity reference is a published number. [beta_her_points](out/beta_her_points.tsv) contains 50 visits in six reductions at 411.04 days. `al_uas orbit_uas res_uas` are the projected observation, prediction and difference. `cv0_uas cv_orbit_uas` are the two held-out residuals.


## The expanded comparison on pages 41–49

The [extension guide](magnitude_extension/README.md) gives the sample design and inventory. Read `source_id` and `transit_id` as strings in all joins.

| Question | File and interpretation |
|---|---|
| Do the two fields differ? | [Pairs](magnitude_extension/data/pairs.tsv) lists visits of each star seen through the two fields within a few hours. The contrast is field 2 minus field 1. A displacement common to both cancels by construction. |
| Can a star's early offset predict its late offset? | The split at J2017.5 uses separate CCD fits and a correction trained on other stars. See [the time test](magnitude_extension/Repeat.md). |
| Are annual solutions also peculiar at fainter magnitudes? | [Uniform sky directions](magnitude_extension/data/sky_directions.tsv) records the comparison with the rotated solar direction at 256 equal time steps. [Actual scans](magnitude_extension/data/alignments.tsv) gives the corresponding measurements from observed times and directions for a subset. Each cosine removes the corresponding five-parameter model. |
| Do fitted parallaxes differ? | In the [comparison by period and brightness](magnitude_extension/data/alignment_summary.tsv), `med_diff`, `med_proj` and `med_abs_resid` are medians of absolute values in µas. `rho_difference` compares the signed observed and projected shifts. The shared inputs preclude treating the normalized difference `D` as an independent Gaussian significance. |
| Does a field offset persist? | [Fainter field summaries](magnitude_extension/data/faint_field_summary.tsv) count negative intercepts and central peak locations separately for each CCD reduction. Membership in this sample is independent of the sign or size of a residual. |
| Can the ESPRESSO cadence miss the nominal velocity amplitude? | [Phase bounds](magnitude_extension/data/velocity_bound.tsv) gives the least rms over phase and a period interval after projecting out the specified constants. `lower` is a lower bound on the model rms and `residual_lower` is a lower bound on the rms of data minus model, both in m/s. |


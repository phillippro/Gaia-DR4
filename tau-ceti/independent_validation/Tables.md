# Reading the tables

All analysis tables are UTF-8 tab-separated files in [output](output) unless a path is shown. Import `source_id` and `transit_id` as **text**. Spreadsheet software can round large integer IDs. Gaia offsets, orbital scales and residuals use microarcseconds (µas) unless the name or description specifies other units. A visit is one transit. The two CCD reductions of a visit are correlated observations of the same event.

## A route through the results

| Question | Tables and columns |
|---|---|
| Which measurements did the mirror check cover? | [checks/mirror.json](checks/mirror.json), [mirror/archive.json](mirror/archive.json). Values are compared at the underlying type, including array elements and nulls. |
| Which candidates were rejected? | [Adjacent](output/roster.tsv), [outer](output/outer_roster.tsv), [magnitude](output/brightness_roster.tsv), [final](output/captest_roster.tsv). `status` gives the first exclusion or `included`. |
| What did the first prospective test measure? | [Primary contrast](observation/new_cohort_summary.tsv), [per star](observation/new_cohort_stars.tsv), [decision](output/decision.json), [prediction comparisons](output/transfer.tsv). |
| Did the effect replicate? | [Outer comparisons](output/outer_summary.tsv), [decision](output/outer_decision.json), [sky blocks](output/sky_summary.tsv), [subgroup differences](output/subgroup_differences.tsv), [detector tests](output/diagnostic_summary.tsv), [covariance](output/variance.tsv). |
| What was learned about training with companions? | [Paired refits](output/host_refits.tsv), [stratified summaries](output/host_strata.tsv), [target sensitivity](output/host_tau.tsv), [cross-checks](output/diagnostics.tsv). |
| What happens when the model leaves the magnitude range? | [First band](output/brightness_report.tsv), [final bands](output/captest_report.tsv), [decision](output/captest_decision.json). The associated `*_signals.tsv` files give paired period recoveries by source. |
| Does it retain real signals? | [β Pic](output/pic_test.tsv), [sensitivity](output/pic_sensitivity.tsv), [binary comparisons](output/orbit_competition.tsv), [outer controls](output/outer_companions.tsv), [RV hosts](output/rv_hosts.tsv), [injections](output/recovery.tsv). |
| What is subtracted from τ Ceti? | [Raw tool input](output/tau_input.tsv), [signed corrections](output/tau_ceti_corrections.tsv), [coefficients](output/coefficients.tsv). One row per accepted visit, ordered by time. |
| How much remains at 385.2 days? | [Fit comparisons](output/tau_checks.tsv), [projection geometry](output/tau_geometry.tsv), [simulations](output/tau_simulations.tsv), [paired draws](output/tau_draws.tsv), [ExoFit cross-check](output/exofit_summary.tsv). |
| Do the velocities permit the proposed orbit? | [Public fits](output/lick_checks.tsv), [bound](output/rv_check.json), [face-on checks](output/face_fits.tsv), [earlier fits](output/archived_rv.tsv). |
| How unusual is the long-term motion? | [Hipparcos](output/hip_check.json), [proper-motion comparisons](output/endpoint_ranks.tsv), [long trial](output/long_trial.tsv), [Hipparcos projection](output/long_hip.json), prior grid in the offline archive (`inputs/prior/joint.tsv`). |

## The common tables and viewer

[comparison_stars.tsv](output/comparison_stars.tsv) contains two rows for each of 284 unique stars, with `method` equal to `median` or `weighted`. [comparison_visits.tsv](output/comparison_visits.tsv) contains the corresponding 40,484 rows of visit responses and residuals. [correction_input.tsv](output/correction_input.tsv) has one row per visit including both reductions and the metadata for [correct.py](correct.py). The command-line tool returns the immediate corrected response. The astrometric fit must then be recomputed.

| Field | Meaning |
|---|---|
| `batch` | `train` uses whole-star omissions. `original` is the earlier 25-star test. `adjacent` and `outer` are the two colour tests. `brightness` and `captest` are the two magnitude studies. `target` and `positive` denote τ Ceti and β Pic. |
| `tier` | `orbit`, `caution`, `screened` or `screened_RV`, plus the two special objects. `evidence` lists catalogue hits. `screened_RV` is merged into `screened` in the pooled comparison. |
| `raw`, `G_only`, `old`, `visits`, `capped` | Uncorrected reduction, brightness alone, original affine brightness and colour, full visit model, and the experimental visit model with G in its linear term limited to [2.81, 3.81]. In the stars table the standalone `visits` column is a count. |
| `cv_*` and `held_*` | RMS over withheld visits and individual signed prediction errors. The training observations omitted each time group in turn. Smaller RMS is better. `gain` in the common tables equals `cv_old − cv_visits`. `gain_raw` compares with uncorrected visits. In comparison tables use the named reference minus the named model. |
| `bias`, `corrected`, `resid5` | Predicted AL bias, response after subtraction and residual after refitting five astrometric parameters. Positive bias requires a negative change to AL. |
| `annual`, `visit_contrast` | Reduction in fitted orbital RMS at 385.2 days relative to the mean reduction at 160 and 642 days. These use the brightness-only and visit models, respectively. They are not changes in physical semimajor axis. |
| `peak_*` and `power_*` | Period in days and fractional reduction in residual sum of squares at the largest circular-orbit peak. The display uses the full grid of 842 periods from 100 to 1,000 days, including extra points near one year. `near30` uses 365.25 ± 30 days. |
| `display_spectra.npz` | Per-star, per-reduction curves for raw, affine, visit and capped predictions. The binary display array stores power multiplied by 10,000 and rounded to the nearest integer. Viewer visit values are rounded to 0.001 µas. |
| `lo`, `hi` | The 2.5th and 97.5th percentiles of the stated resampling experiment, except the separately labelled profile ranges. Group-resampled prediction intervals are conditional on the set of fitted folds. They do not give planet probabilities. |

## Statistical distinctions

- `host_strata.tsv` uses a common draw of the 58 training stars, downweighting or filtering within each draw. The 99-star comparison resamples the two blue and two red bands separately. The original 25 are kept distinct. The `combined` rows are descriptive only. `host_tau.tsv` distinguishes calibration-only intervals on the fixed-geometry signed scale from the paired training-and-time-group intervals on the free-orbit prediction gain.
- In `tau_geometry.tsv` the quantity `parallax_fraction` projects the parallax vector on a four-dimensional orbit space. `shape_lost_fraction` projects one specified orbit on the single parallax column. Both remove position and proper motion first. Neither number is a probability of recovery.
- In `tau_simulations.tsv` use the rows with `model=visits` and `grid=842` for the primary corrected result. `injected` is the signed central-template radius in µas. `fixed_ge` tests four-parameter orbital power at the chosen period. `max_ge` compares maxima across the search. `alpha_le` refers to the signed scale of the fixed geometry. Draws with the same trial number are paired.
- In `endpoint_ranks.tsv` `at_least` counts stars with an equal or larger Gaia departure. In `long_trial.tsv` proper-motion components are in mas/yr, `alpha_mas` is in mas and the scan residuals and prediction gains are in µas. `archived_rv.tsv` uses m/s. The long trial is the earlier fixed circular example.


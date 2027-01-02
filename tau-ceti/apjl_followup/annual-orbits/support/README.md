# Supporting data for the Gaia annual-orbit Letter

[Full manuscript](https://github.com/phillippro/Gaia-DR4/blob/main/tau-ceti/apjl_followup/annual-orbits/output/pdf/Letter.pdf) · [Appendices A–E](https://github.com/phillippro/Gaia-DR4/blob/main/tau-ceti/apjl_followup/annual-orbits/output/pdf/Appendices.pdf) · [Download all 11 tables and checks](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Supporting_data.zip) · [Use your own observations](https://github.com/phillippro/Gaia-DR4/blob/main/tau-ceti/apjl_followup/annual-orbits/community/README.md)

These files accompany *Systematic Along-scan Offsets Can Mimic One-year Orbits in Gaia DR4 Astrometry of Bright Stars*. They connect each appendix to the sample, fits or simulations behind it. The complete manuscript includes all five appendices. The shorter PDF reproduces the same pages and references.

## Verify the main results

Unzip `Supporting_data.zip` and run the first command from the `Gaia_AL_support` directory. Python 3.9 or later suffices. The second command uses NumPy to fit the 59 τ Ceti visits, propagate the held-out calibration covariance, and calculate the minimum predicted velocity scatter over all circular phases for each star.

```bash
python3 check_data.py
python3 check_data.py --projection
```

Both commands verify the file hashes, check coverage and bin medians, count the signs, combine the selection trials, compare paired recoveries, and reconstruct the joint-fit improvements from the individual data points. No network or catalogue query is required.

| To check | Open | Result |
| --- | --- | --- |
| Which projection absorbs which signal? | `A_tau.tsv` | A free offset absorbs 57.65% of the residual power of the reported orbit. An optimized 385.2-day circular orbit fits 93.32% of the residual offset power. |
| Which stars enter the analysis? | `B_coverage.tsv` | 4,715 of 4,820 stars pass, including 1,592 comparison stars. |
| Which stars give 29 of 31? | `C_bright.tsv` | Filter `interval` to `year` and count `C > 0`. The eight other rows are adjacent-period controls. |
| What changes with an offset constraint? | `D_recovery.tsv` | At `group = <4`, the measured-median constraint recovers 22,374 of 151,040 central injections. The free fit recovers 17,490. |
| How much do the joint fits improve? | `E_fits.tsv` and `E_series.tsv` | For τ Ceti the gain in χ² falls from 20.33 to 6.55 when the Gaia constant is free in both fits. |

## Reading the tables

All tables use UTF-8, tabs and one header row. Keep `source_id`, `transit_id` and `random_index` as **text** when importing them in a spreadsheet. Missing or inapplicable fields are empty. The large geometry and coverage files use ten significant digits for real-valued fields. The full analysis retains the original precision.

- `G` is apparent Gaia magnitude. `band` uses lower-inclusive, upper-exclusive limits, with `<3` and `18+` as open-ended bins. `run` is `reference` for comparison stars, `main` or `supp` for the two Gaia orbit pipelines.
- `interval` takes `short` for 210 ≤ P < 310 days, `year` for 310 ≤ P < 410, `long` for 410 ≤ P < 510 and `field` for comparison stars. Only the first three denote published orbits. The comparison sample can include companions.
- `region` identifies one of 12 base HEALPix sky regions. The same region is withheld when predicting a comparison star’s offset. A visit combines at least five accepted astrometric CCD measurements. A gap greater than seven days starts a new time group.
- A positive weighted cosine means that the track aligns with a **negative** along-scan (AL) shift. The square of the cosine is the fraction of a fixed orbit’s residual power absorbed by fitting a free AL constant after the five sky terms. It carries no information about the sign.

## A. Geometry and weighted projections

**`A_geometry.tsv` · 3,123 orbit stars.** `P` is the published period in days. `C` is the weighted cosine in Equation 2. `Q` is the semimajor axis divided by its formal uncertainty. `ecl_lat` is ecliptic latitude β in degrees. `ci` is cos i, `predicted_ci` is −sin β, `discrepancy` is their absolute difference and `signed_match` is 1 when their signs agree.

`f365` and `f385` are fractions of residual offset power fitted by a circular orbit with four adjustable coefficients at 365.25 and 385.2 days. At each period, `weak1` and `weak2` give the two smallest surviving **rms fractions** of the circular basis after fitting parallax and an AL offset, normalized after fitting position and proper motion. The other two singular values equal one.

**`A_tau.tsv` · 59 visits of τ Ceti.** `t_day` counts days relative to J2017.5. `group` is the time group, `fov` is 1 for preceding and 2 for following, and `ccd` counts accepted CCDs. For the fit use `east north mu_e mu_n pf` as the five columns in order, with proper motion per year. `mean_uas` is the precision-weighted AL measurement after removal of a common sky solution. This subtraction leaves the residuals of a new sky fit unchanged. `sigma_uas` is the adopted visit uncertainty. `projected_uas` is the reported orbit projected onto that visit. These three quantities use microarcseconds. The illustrative factors `p_al`, `p_ac` and `q_al = −p_ac` correspond to Figure 1. Use `pf` in the design matrix because it includes the visit weighting and distance factor.

## B. Coverage and comparison offsets

**`B_coverage.tsv` · 4,820 drawn stars.** `random_index` is the archive ordering key. `status` is `ok` for retained stars and `visits` for those with fewer than 20 qualifying visits. `visits groups ccd` count coverage. `saturated` counts CCDs with at least one discarded saturated sample and `gate4` counts CCDs using Gate 4. Only retained comparison stars have `offset_uas` and `prediction_uas`, the fitted AL constant and the median from their magnitude bin outside their sky region. τ Ceti is a separate case study. HD 33564 is included among the 3,123 orbits.

**`B_offsets.tsv` · nine comparison bins.** `drawn retained missing negative` count the original draw, retained stars, excluded stars and negative offsets among those retained. `median low high` give the comparison median and its pointwise 95% bootstrap limits. `lower_possible upper_possible` bound the full draw’s median when assigning all missing values to either extreme. `median_absolute_raw median_absolute_prediction` compare absolute errors using zero and the held-out median. `contrast` is the median following-minus-preceding field difference among `contrast_n` stars. All offsets and errors are in microarcseconds. The last four columns sum the visit and CCD counts for retained comparison stars.

## C. Observed signs and simulated selection

**`C_bright.tsv` · 39 published orbits at G < 4.** `period` is in days. `q C power` give Q, the signed cosine and its square. The columns `equal_C rho50_C color_C field_contrast_C` repeat the cosine with equal visit weights, within-group correlation 0.5, a fitted AL color coefficient and a fitted field difference, respectively. `rotated_median` is the median absolute cosine over 180 rotations on the sky. `b_reference` is the full-bin comparison median in microarcseconds. `base_scale delta_s corrected_scale free_scale` give the original fitted multiplier of the published orbit, its change on subtracting that median, their sum and the fit with a free constant. `named_in_K26` marks the central examples discussed by K26. Treat subtraction here as a sensitivity test.

**`C_selection.tsv` · nine simulated scenarios.** Each combines 4,096 trials per observing schedule across the same 31 stars. `background` is `block` for randomly reversing residual groups, `gaussian` for correlated Gaussian errors, or `block_orbit` for residual groups plus Keplerian orbits. `arm` adds zero, the held-out prediction (`training`) or its negative (`reversed`). These scenarios are paired.

`trials` counts realizations. `peaks` counts best fits in the central interval, `symmetric` counts survivors of the sign-symmetric cuts, and `selected` counts those also passing the parallax and mass cuts. `positive` counts selected positive signs. `pooled` divides positive by selected. `mean_per_cadence` instead averages the fractions of the `contributing` stars with at least one selected peak.

**`C_trials.tsv` · 279 schedule–scenario pairs.** `offset_uas` is the imposed shift. `year` corresponds to `selected` above. `low` and `high` split survivors at Q = 5, with equality in the high group. `short` and `long` count selected peaks in adjacent intervals. The suffix `_positive` counts positive signs at the named stage. Conditioned simulations cannot measure catalogue contamination.

## D. Paired injection and recovery

**`D_recovery.tsv` · 12 groups × seven models.** Nine bins are disjoint. `<4`, `5+` and `all` are overlapping summaries. `n` counts stars. `injected_per_interval` is 512 times `n`. The three intervals together give 2,445,312 distinct injections for the entire sample. Each model sees the same injections.

| `method` | AL offset in both the null and orbital fit |
| --- | --- |
| `sky` | Fixed to zero |
| `free` | Fitted independently for the target |
| `fixed` | Held-out comparison median treated as exact |
| `calibrated` | Gaussian centered on the held-out median with width 1.4826 times the median absolute deviation |
| `zero` | Gaussian centered on zero with the same width |
| `wide` | Gaussian centered on the median with twice that width |
| `trend` | Within-bin linear prediction in magnitude with residual scatter |

`count_flag` counts unmodified stars above the 5% upper-tail threshold and `count_ann` counts those whose best period also lies in the central interval. These are measured backgrounds. Real companions can contribute. `count_year` counts recovered central injections. `count_year_gain_over_free` and `count_year_loss_vs_free` are the two discordant paired counts relative to the free fit.

All remaining fields are **percentages**. `short year long` use the 5% tail and require a period within 5% of the injected value. `year01 year10` use 1% and 10% tails. `a0` through `a3` split central recovery by injected semimajor axis at 0.5, 1, 1.5 and 2 times the adjusted weighted rms.

**`D_width.tsv` · 12 groups × two centers.** `tail` centers on the median and `tail_zero` on zero. `n_MAD n_tail` count measured offsets inside 1.96 times the original or wider training-derived width. `median_ratio` is the median wider-to-original width ratio. `triggers` counts flagged unmodified stars. `year year01 year10` give central recovery percentages with the wider width. `free primary` give the 5% results for the free fit and original width at the same center.

## E. Independent observations and joint fits

**`E_fits.tsv` · four fits.** `target` is `tau` for τ Ceti or `hd` for HD 33564. `model` is `baseline` for zero Gaia offset or `intercept` for a free Gaia offset. `period_day` is fixed. `alpha_mas inc_deg K_ms` are the jointly fitted semimajor axis in milliarcseconds, inclination in degrees and RV semiamplitude in m/s. `chi2_gain` is the improvement over the matched no-orbit fit. `G H V` label Gaia, Hipparcos and RV blocks. `_N` and `_gain` give the number of observations and contribution to that improvement. A block can have a negative contribution.

The RV-only quantities repeat across both models. `nominal_K_ms` is the prediction for a dark companion. `phase_K_ms phase_se_ms` are the signed fit at the published phase and its standard error. `phase_floor_ms measured_rms_ms` compare the smallest predicted circular rms over all phases with the measured rms after removing one mean. The floor holds angular size, inclination, parallax and period fixed.

**`E_series.tsv` · 1,010 model–observation pairs.** Each of the 505 observations appears once for each model. `block` uses the same G, H, V convention. `t` counts days from J2017.5 and `phase` is `(t / period_day) mod 1`. `observed nominal joint` are the data, published prediction at the preferred node and joint prediction after projecting the same nuisance terms from all three. `sigma` gives the adopted uncertainty before projection. Units are **microarcseconds** for G and H and **m/s** for V. Figure 4 uses the `intercept` rows and displays astrometry in milliarcseconds. Sum `joint × (2 × observed − joint) / sigma²` within a model and target to reconstruct the improvement in χ². The projected points are correlated and cannot be treated as independent raw measurements in a new fit.

## Provenance and reuse

The [analysis directory](https://github.com/phillippro/Gaia-DR4/tree/main/tau-ceti/apjl_followup/annual-orbits) includes the full visit data, input provenance, analysis programs and model checks. From that directory, `python3 -B support/package.py` assembles the archive from `uniform/results` and `extension/results`. Add `--check` to compare every member against the source products. The archive includes its own `SHA256SUMS` file.

Please credit the original data providers and cite the sources in the [manuscript](https://github.com/phillippro/Gaia-DR4/blob/main/tau-ceti/apjl_followup/annual-orbits/output/pdf/Letter.pdf), including Gaia DR4, Hipparcos, the DACE ESPRESSO19 series and the digitized ELODIE velocities of [Galland et al. (2005)](https://doi.org/10.1051/0004-6361:200500176). A large cosine alone cannot establish that an orbit is spurious. Use independent observations and test the calibration on held-out stars before applying it to a target.

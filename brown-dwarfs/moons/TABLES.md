# Reading and reproducing the search

[Survey report](output/pdf/gaia-companion-search.pdf) · [Host identifications](HOSTS.md) · [Results](README.md) · [Methods](METHODS.md) · [Offline explorer](results/explorer.html) · [Validation](results/validation.json)

## Quick start

Open the downloaded `results/explorer.html` in a browser. Use **Source** or **Pair difference** under a Gaia ID to open or copy a direct link. Examples include [2M1510 B alone](results/explorer.html#source-6212595980924278144), [2M1633 relative to A](results/explorer.html#pair-5809399363316630912), [SDSS J1316+5735](results/explorer.html#pair-1566378730380179712) and [J1726](results/explorer.html#pair-4111704752338441856). The charts and controls work offline with no server. The links to other local files assume the directory structure here. For the formal subset, use [gaia_pairs.csv](results/gaia_pairs.csv). It lists 45 Gaia pairs by separation. Each has at least one searched component, and 15 have two. Use [searched.csv](results/searched.csv) for the 132 targets with usable astrometry, ordered by formal Gaia pair status and name. For a single table covering all samples, read [all_sources.csv](results/all_sources.csv). It contains 136 sources in the original selection, 42 further Gaia pair candidates and ten controls, including the exclusions. Read both IDs as strings. In the explorer, expand **Measured visits and fitted motion** to inspect a target in time order, by observing date or by orbital phase. The slider selects individual visits even at nearly identical times. Where available, choose **Pair difference** to inspect the two transit IDs and residuals of each matched observation. The plotted difference uses the order printed above the chart. The `prediction_` columns give the nominal holdout statistics and the corresponding shared-error posterior predictive tails for the eight tested components. For example, the following selects searched candidates with formal resolved-pair entries.

```python
import pandas as pd
stars = pd.read_csv("results/all_sources.csv", dtype={"source_id": str, "companion_id": str})
searched = stars[(stars.state == "search") & (stars.cohort != "control")]
pairs = searched[searched.gaia_pair]
print(pairs[["name", "source_id", "companion_id", "sep_arcsec", "visits", "pair_mass_flag"]])
```

* In `gaia_pairs.csv`, suffixes `_1` and `_2` distinguish the two directions. A lone target is first. When both are searched the brighter target is first. These indices make no assumption about the binary's mass ratio. A blank second test means only the first member entered this survey. Probabilities use the 57-host correction over all three windows, where an individual mass is available. `ecc_` uses all 13 orbital templates, `joint_` uses the two-source circular fit and `joint_ecc_` repeats that fit across all 13 templates. The unsuffixed `relative_` columns describe the whole pair and use the 39-pair trial correction. A period alone does not establish a companion. In the searched list `test=open` marks the six components without an individual mass. Their `open_` columns report the 99-source short search separately.
* Use `source_id` as the key. A paired row can appear twice with the target and companion reversed. The two directions test different hosts. An absent name or flag is unknown. Keep Gaia identifiers as text to avoid spreadsheet rounding.
* In `all_sources.csv` the `cohort` column separates core, supplement and control targets. `expanded_` columns without further qualifiers give the best constrained circular result across all three windows, with the trial penalty for 126 sources. `expanded_shapes_`, `expanded_joint_` and `expanded_joint_shapes_` show the eccentric, joint circular and joint eccentric fits. A `formal_` qualifier applies the smaller 57-host trial correction. `expanded_recovery_` gives the grouped injection rate at the full circular survey threshold. The six ambiguous core sources have no assigned mass. The `shapes_` and `joint_` columns cover 93 individual hosts and 91 paired fits respectively in the core. The `short_` fields are from the original short-window radial rescaling on the 93 core sources. The `control_` fields refer only to the separate mass-ratio controls. The `recovery_` columns use grouped noise with the short or two-cycle threshold as appropriate. The two reported mass floors are lower bounds on a signal needed to reach the score in these data, in Jupiter masses.
* For relative motion, `relative_source_id` identifies the positive direction of the difference. In the source lists, each eligible member of a reciprocal pair links to **the same** pair result. Deduplicate by that ID. `relative_` covers 102 pairs with enough time-matched data, including 39 in `relative_formal_`. A `shapes_` qualifier includes eccentric templates. The period of a difference cannot be assigned to a particular member from that series alone.
* `gaia_pair` in the combined list and `formal_pair` in the core list require both catalogue identifiers in one Gaia resolved-pair entry. `clean_single` requires single-peak visits and an explicit false value for the Gaia unreliable-astrometry flag. A source can satisfy either, both or neither condition. `choice` describes the adopted visits. `state` tells whether the source entered the search.
* Periods are in days, separation in arcsec, projected distance in au, sky displacement and parallax in mas, motion in mas/yr and velocities in km/s. Masses ending in `_mj` are in Jupiter masses. The raw Gaia mass fields and columns marked `_solar` use solar masses. Quoted absolute magnitudes assume no extinction correction.
* `_day` or `grid_day` denotes the period at a selected peak. Tables can include a separate locally refined value. Four projected coefficients give the ellipse. `alpha_mas` or `axis_mas` is the inferred angular reflex semimajor axis. It equals the apparent semimajor axis for a circular orbit. The eccentric fit uses the largest singular value of the Thiele–Innes matrix, before the eccentric anomaly factors. `at_cap` means the amplitude reached the imposed bound. A value at a bound is a warning, never a measured mass at that value.
* `score` is a ranking statistic. Larger values fit better. `gain` is a decrease in χ². `wild` resamples grouped residuals. `gaussian` generates independent visit noise. Probabilities are fractions between zero and one. They include frequency trials within the indicated test unless explicitly labelled fixed-period.
* `source` and `fap` are single-target results, `bench` covers seven benchmark sources, and `all` covers the family indicated by that table. `rank_all` uses within-source ranks instead of a common score threshold. `rank_pool` in the mass table spans all five choices and 93 sources. Use the expanded tables for the widest corrections across both short and long periods. [Details](METHODS.md)
* `fraction` and `capped_fraction` count threshold crossings at the correct injected frequency for unrestricted and radial amplitude-limited searches. A blank can mean the assumed mass violates the ceiling. In the recovery-crossing tables it can mean no tested mass has sufficient recovery. Do not interpret either as zero.
* `long_day` in the component list uses the unrestricted one-cycle grid. The one-cycle and two-cycle windows overlap and each has its own simulation. The scores depend strongly on how the sky motion is fitted.

## Measured astrometry

| File | Description |
|---|---|
| [astrometry.csv](results/astrometry.csv) | 7,694 transits on all 132 searched candidates. Use the pair of identifiers `source_id` and `transit_id` as text. The table includes barycentric TCB days since J2010.0, accepted CCD count, image multiplicity, scan direction, parallax and colour terms, along-scan centroid in mas, formal and adopted errors, leverage and per-visit model residuals. `group7` counts local time blocks for inspection. The resampling uses blocks shared within systems. |
| [astrometry_fits.csv](results/astrometry_fits.csv) | One circular template per target. The four coefficients are in mas, ordered as cosine and sine in the east, then cosine and sine in the north. `expanded` rows use the mass ceiling over all three windows. `open` refers to the six unrestricted controls with no individual mass scale. [Equations and checks](METHODS.md#per-visit-data-and-fitted-residuals) |
| [relative_visits.csv](results/relative_visits.csv) | 5,638 pairs of matched transits across 102 systems. Keep both transit IDs and both source IDs as text. The measured series is `raw_difference_mas + correction_mas`. The correction accounts for a small difference in scan directions and times. `group7` is zero-based here. The last columns show the highest-scoring fit across all 13 shapes. `phase` is elapsed cycles from J2017.5 modulo one. Add the fitted phase in [relative_shapes](results/relative_shapes.csv) for the mean anomaly in cycles. |

## Survey-wide results

| Result files | Contents |
|---|---|
| [all_sources](results/all_sources.csv) | Combined 188-row index of candidates and controls. Includes IDs, positions, trial families, fitted periods, response to simulated signals and caution flags. |
| [companions](results/companions.csv) | All 136 original candidates, comparison IDs, measured separation, adopted mass basis, joint-pair flags, cuts and headline probabilities. |
| [additional_links](results/additional_links.csv) · [additional_sources](results/additional_sources.csv) | Supplement and control links before choosing the nearest consistent reference, then one row per component with visit counts, Gaia flags and any UltracoolSheet match. |
| [additional](results/additional.csv) · [additional_controls](results/additional_controls.csv) · [additional.json](results/additional.json) | Circular tests with catalogue nuisance orbits and separate trial penalties for the two extra samples. The control host masses are illustrative. |
| [expanded](results/expanded.csv) | Trial correction combining the core and additional photometric targets. Excludes the controls. |
| [expanded_formal](results/expanded_formal.csv) · [expanded_trials.json](results/expanded_trials.json) | Full circular search repeated on the 57 individual hosts in formal Gaia pairs. Thresholds for all the new target sets. |
| [additional_shape_grid](results/additional_shape_grid.csv) · [expanded_shapes](results/expanded_shapes.csv) · [expanded_shapes_formal](results/expanded_shapes_formal.csv) | New eccentric templates and the 126-target and 57-target trial corrections including the core data. |
| [expanded_joint_inputs](results/expanded_joint_inputs.csv) · [expanded_joint](results/expanded_joint.csv) · [expanded_joint_formal](results/expanded_joint_formal.csv) | Shared-parallax coverage and circular signals after accounting for the 124-target or 57-target searches. |
| [joint_shape_grid](results/joint_shape_grid.csv) · [joint_shapes](results/joint_shapes.csv) · [joint_shapes_formal](results/joint_shapes_formal.csv) · [thresholds](results/joint_shapes.json) | Joint parallax, 13 templates per window on 124 targets and a second correction over 57 formal targets. `joint_diff_score` is the unrestricted diagnostic in matched differences at the joint fit's period, phase and eccentricity. |
| [relative_inputs](results/relative_inputs.csv) · [relative](results/relative.csv) · [relative_formal](results/relative_formal.csv) | Ledger for all 108 distinct paired fits. Separate circular searches of matched differences for 102 pairs with sufficient data, including a 39-pair formal subset. |
| [relative_shape_grid](results/relative_shape_grid.csv) · [relative_shapes](results/relative_shapes.csv) · [relative_shapes_formal](results/relative_shapes_formal.csv) · [thresholds](results/relative.json) | Blind 13-template search across the same matched series. The amplitude limit uses the positive component's mass model. Both directions of a reciprocal pair contribute one test between them. |
| [pair_transfer](results/pair_transfer.csv) · [relative_holdout](results/relative_holdout.csv) | At the joint and relative peaks, signed response of each component and the differences to the fitted orbit. Two selected systems also have separate CCD checks and five held-out time intervals. Velocity predictions for 2M1510 assume motion on the wide tertiary. |
| [attribution](results/attribution.csv) · [training fits](results/attribution_fits.csv) · [per-visit predictions](results/attribution_visits.csv) | [Source identification for long peaks](RELATIVE.md). For each baseline order, `groups` withholds one observing group at a time, `intervals` omits five successive sets in turn and `all` fits and assesses the same data. Errors in the visit table are observed minus predicted positions in mas. The summary gives the weighted prediction loss and the descriptive free-amplitude score at the original relative period after removing the predicted added motion. |
| [pair_size](results/pair_size.csv) | At the 102 matched peaks, the free semimajor axis, the maximum over all host masses, Gaussian and grouped lower edges from four-coefficient regions and the range with one group removed. The A, F, B, G columns with each prefix reproduce the constrained or lower-edge fit. The mass and required parallax columns condition on the free optimum and motion entirely on the first component. A blank host maximum means even a 13 Jupiter mass dark object with an arbitrarily light host cannot reproduce that point estimate. [Definitions](METHODS.md#how-uncertain-is-the-amplitude-of-a-matched-signal) |
| [size_predictions](results/size_predictions.csv) · [size_forecast](results/size_forecast.csv) | Refit the full long-period grid for each omitted set of matched visits in three selected systems. Compare the baseline, one Jupiter mass ceiling, nominal ceiling, upper envelope for all host masses and free amplitude. Lower loss is better. A positive `free_gain` favours the unrestricted fit over the envelope. Rows labelled `all` use the same data for training and evaluation. [Prediction method](METHODS.md#can-larger-orbits-predict-omitted-differences-better) |
| [pair_bounds](results/pair_bounds.csv) · [bound_summary](results/bound_summary.csv) | Continuous bounds for joint and relative fits, then totals including the single-source calculations. `below` counts series whose entire upper bound is below the corresponding survey score. A larger bound says nothing about a detection. `range` means the longest included period in days, or the actual baseline for `span`. `q01` and `q04` are 1% and 4% mass ratios. |
| [scales](results/scales.csv) | Expected angular sizes in microarcseconds and power for an optimally oriented, previously known circular template at 1% under independent Gaussian visit errors. `scaled_` columns also multiply the errors by the fitted noise scale. |
| [combined](results/combined.csv) · [combined.json](results/combined.json) | Uniform 1–300 day search over all 99 components, including the 93 amplitude-limited tests. Survey-wide raw and rank corrections and thresholds. |
| [subsets](results/subsets.csv) · [mass_scenarios](results/mass_scenarios.csv) | Recalibrations for joint pairs and clean visits, and for five host and satellite mass choices. The latter also accounts for selecting among 465 source and scale combinations. |
| [optimal](results/optimal.csv) · [optimal_residuals](results/optimal_residuals.csv) · [optimal.json](results/optimal.json) | Full optimisation of the allowed ellipse, first on the original baseline and then with short catalogue orbits included. The last columns bound periods shorter than a day. |
| [combined_longer](results/combined_longer.csv) · [one_cycle](results/one_cycle.csv) | Overlapping longer windows with two-cycle and one-cycle baseline requirements. Rows retain annual and edge flags. |
| [combined_recovery](results/combined_recovery.csv) · [combined_sensitivity](results/combined_sensitivity.csv) | Blind injections on the 93 eligible cadences, then recovery counts by trial mass and period. The amplitude-limited test uses the original radial rescaling. |
| [windows](results/windows.csv) · [windows.json](results/windows.json) | Fully optimised circular search with known inner orbits included. `_union` counts all period windows and all 93 hosts. `_rank_union` corrects the within-source ranks, reported at each winning window. |
| [long_recovery](results/long_recovery.csv) · [long_sensitivity](results/long_sensitivity.csv) | Blind two-cycle injections from 365.25 to 800 days with each sample's original scan geometry. `correct` requires the appropriate frequency and survey threshold. |
| [expanded_recovery](results/expanded_recovery.csv) · [expanded_sensitivity](results/expanded_sensitivity.csv) | The blind circular search over all windows. Compare `scope=expanded` (126 hosts) with `formal` (57). Counts satisfy `correct = reference_hits + added - lost`. The reference is a noise-only search on the same draws. Counts with `within_ten_pct` use a 10% period tolerance. `above_half` counts eligible hosts with ≥50% recovery. |
| [evidence_bounds](results/evidence_bounds.csv) · [additional_bounds](results/additional_bounds.csv) | Necessary angular amplitude and satellite masses under continuous period bounds. Use `full_baseline` and `folded_floor_mj` for all eccentricities out to one cycle. `any_e_floor_mj` uses only the box relaxation. |
| [shape_grid](results/shape_grid.csv) · [shapes](results/shapes.csv) · [shapes.json](results/shapes.json) | Eccentric search across 93 core hosts. One maximum per shape and window, then one per window with the joint trial correction. |
| [shapes_bench](results/shapes_bench.csv) · [shapes_formal](results/shapes_formal.csv) | Restricted trial corrections using the same template bank for seven benchmarks or 24 individually modelled targets with a joint Gaia solution. |
| [resolved_inputs](results/resolved_inputs.csv) · [resolved](results/resolved.csv) · [resolved_formal](results/resolved_formal.csv) · [resolved.json](results/resolved.json) | Shared-parallax survey using the two stars' astrometric measurements. Scores on differences are evaluated at fixed periods. `independent` denotes the original single-target selection. |
| [sips](results/sips.csv) · [sips.json](results/sips.json) · [sips_recovery](results/sips_recovery.csv) | SIPS J2045 components, three mass scenarios, relative acceleration, within-system false alarms and blind injections. |

## Selection and main sample

| Result files | Contents |
|---|---|
| [crossmatch](results/crossmatch.csv) · [nss_screen](results/nss_screen.csv) · [dynamical_screen](results/dynamical_screen.csv) | Published UCDC identifications, loose Gaia joint-pair cuts and dispositions of 12 resolved orbit entries. |
| [targets](results/targets.csv) · [catalog_orbits](results/catalog_orbits.csv) · [spectra](results/spectra.csv) | All 115 main targets, orbital catalogue entries and Gaia ESP-UCD temperature cross-checks. The separate input file in the parent directory records human annotations. |
| [visits](results/visits.csv) · [summary.json](results/summary.json) | Epoch counts, selection failures, span, weights, leverage and numerical thresholds for the first sample. |
| [survey](results/survey.csv) · [peaks](results/peaks.csv) · [checks](results/checks.csv) | Main unrestricted 1–300 day maximum for each of 81 sources, five separated peaks each and sensitivity to reductions and deleted intervals. |
| [constrained](results/constrained.csv) · [constrained_all](results/constrained_all.csv) · [amplitude_screen](results/amplitude_screen.csv) | Rescaled search for seven benchmark sources and all 75 with a mass scale, plus a separate diagnostic retaining only free-amplitude solutions inside the limit. |
| [longer](results/longer.csv) · [profiles](results/profiles.csv) · [envelopes](results/envelopes.csv) | Initial extended windows, detailed scores for selected stars and binned periodograms for the main sample. |
| [recovery](results/recovery.csv) · [limits](results/limits.csv) · [population](results/population.csv) · [sensitivity](results/sensitivity.csv) | Benchmark injections, recovery crossings and coarser main-sample experiments. Each uses the family specified in the methods. |

## Additional samples

| Result files | Contents |
|---|---|
| [near_summary.json](results/near_summary.json) · [near_pairs](results/near_pairs.csv) · [near_visits](results/near_visits.csv) · [near_infrared](results/near_infrared.csv) | Nearby sky matches, visit selection and propagated 2MASS counterpart checks. |
| [near_search](results/near_search.csv) · [near_envelopes](results/near_envelopes.csv) · [near_population](results/near_population.csv) | Four additional nearby targets. Independent search, binned spectra and injections. |
| [xp_summary.json](results/xp_summary.json) · [xp_screen](results/xp_screen.csv) · [xp_pairs](results/xp_pairs.csv) · [xp_visits](results/xp_visits.csv) · [xp_infrared](results/xp_infrared.csv) | Checks on the ESP-UCD search, candidate pairs, coverage and 2MASS identifications. |
| [xp_search](results/xp_search.csv) · [xp_envelopes](results/xp_envelopes.csv) · [xp_population](results/xp_population.csv) | Five additional sources selected by Gaia RP temperature. |
| [ucs_summary.json](results/ucs_summary.json) · [ucs_screen](results/ucs_screen.csv) · [ucs_pairs](results/ucs_pairs.csv) · [ucs_visits](results/ucs_visits.csv) · [ucs_spectra](results/ucs_spectra.csv) | UltracoolSheet identification decisions, observing list, visit counts and Gaia spectral properties. |
| [ucs_search](results/ucs_search.csv) · [ucs_envelopes](results/ucs_envelopes.csv) · [ucs_population](results/ucs_population.csv) | Nine usable additional literature targets. Separate search, binned spectra and injections. |
| [ucs_models](results/ucs_models.csv) · [ucs_citations](results/ucs_citations.csv) | Matches to other published mass estimates and the original discovery and classification references. |

## Signal checks and controls

| Result files | Contents |
|---|---|
| [catalog_checks](results/catalog_checks.csv) · [eb_checks](results/eb_checks.csv) · [gj1001_checks](results/gj1001_checks.csv) | Refitted Gaia catalogue waveforms and tests of the eclipsing system and unresolved GJ 1001 BC. |
| [followup_details](results/followup_details.csv) · [followup_cv](results/followup_cv.csv) · [followup_variants](results/followup_variants.csv) | Selected peaks, predictive diagnostics and alternative reductions. |
| [aliases](results/aliases.csv) · [ccd_split](results/ccd_split.csv) · [held_out](results/held_out.csv) · [resampling](results/resampling.csv) · [instrumental](results/instrumental.csv) | Projection onto nuisance terms, disjoint detectors, independent period selection in time splits, block width and instrument terms. |
| [pair_checks](results/pair_checks.csv) | Shared-parallax and separate drift fits for the 82-, 32- and 252-day leads, including matched-visit covariance. |
| [scr_models](results/scr_models.csv) · [scr_search](results/scr_search.csv) | Joint visual binary models and searches on the faint components of SCR J1845−6357 and SCR 0838−5855. |
| [g196_band](results/g196_band.csv) · [g196_test](results/g196_test.csv) · [vb10](results/vb10.csv) | Restricted frequency tests for the published G 196−3 B and vB 10 periods. |
| [cd_check](results/cd_check.csv) · [cd_scales](results/cd_scales.csv) | Sparse CD−35 2722 B at a specified velocity template. The second table allows separate unknown noise scales for A and B. |
| [photometry](results/photometry.csv) · [conditional](results/conditional.csv) | Matched Gaia photometry and simulations conditional on selected local modes. |
| [control_stars](results/control_stars.csv) · [control_shifts](results/control_shifts.csv) · [control_tests](results/control_tests.csv) | Properties of local comparison stars, matched shifts and fixed-period fits. |
| [field_search](results/field_search.csv) · [field_splits](results/field_splits.csv) · [field_held_out](results/field_held_out.csv) | Benchmark searches after local corrections, comparison subsets and temporal checks. |
| [negative_controls](results/negative_controls.csv) · [negative_summary](results/negative_summary.csv) | Independent noise controls around five selected targets. |
| [reference_sets](results/reference_sets.csv) · [reference_fits](results/reference_fits.csv) · [reference_splits](results/reference_splits.csv) · [reference_draws](results/reference_draws.csv) | Stability under changes in the set of comparison stars. |

## Detailed checks of 2M1510 and 2M1633

| Result files | Contents |
|---|---|
| [eccentric_grid](results/eccentric_grid.csv) · [eccentric](results/eccentric.csv) | First 1–300 day eccentric experiment for the seven benchmarks and three further inspected sources. `phase` gives the mean anomaly in cycles at J2017.5 TCB. |
| [eccentric_predictive](results/eccentric_predictive.csv) · [eccentric_covariance](results/eccentric_covariance.csv) | Tail areas in 19,999 correlated simulations and posterior weights of nine error models. `_lo95` and `_hi95` are Wilson intervals for the simulation count. |
| [eccentric_velocities](results/eccentric_velocities.csv) · [eccentric_joint](results/eccentric_joint.csv) | Keck comparisons for 13 fitted templates, both node signs and four error or time choices. Marginal likelihood ratios using the physical orbit priors over 1–300 days. |
| [eccentric_cv](results/eccentric_cv.csv) · [eccentric_checks](results/eccentric_checks.csv) | Predictive tests of the selected short-period leads. Fold zero uses all visits. Folds 1–5 exclude disjoint blocks. Positive held-out gain favours the training orbit. The fixed-shape comparisons refit four coefficients or apply the identical signed sky waveform. |
| [forecast_folds](results/forecast_folds.csv) · [forecast](results/forecast.csv) | Five blind predictions for each benchmark and 2M1633 B. Fractional reduction in held-out squared error, calibration under three noise models and counts of positive predictions and overlapping frequency intervals. The `any_` counts cover seven benchmarks. |
| [paired_search](results/paired_search.csv) · [paired_models](results/paired_models.csv) · [paired_folds](results/paired_folds.csv) | Four reductions with matched draws across seven benchmarks. The minimum-rank and largest-score trials measure different selection effects. |
| [fitted_visits](results/fitted_visits.csv) · [harmonics](results/harmonics.csv) · [mode_comparison](results/mode_comparison.csv) | Projected visit models, rival periods and integration of competing local orbits. |
| [rv_fixed](results/rv_fixed.csv) · [rv_predictions](results/rv_predictions.csv) · [rv_predictive](results/rv_predictive.csv) | Keck velocities of the wide 2M1510 source. Fixed templates, predicted measurements and likelihoods averaged over orbital uncertainty. |
| [integrated](results/integrated.csv) · [integrated_eccentric](results/integrated_eccentric.csv) | Orbit versus baseline likelihood ratios including the prior period range, for circular and eccentric families. |
| [correlation](results/correlation.csv) · [predictive_noise](results/predictive_noise.csv) · [predictive_search](results/predictive_search.csv) · [predictive_models](results/predictive_models.csv) | Visit covariance grid, posterior weights and correlated simulations including reduction selection. |

## Long-period leads

| Result files | Contents |
|---|---|
| [long_checks](results/long_checks.csv) · [long_profiles](results/long_profiles.csv) · [long_variants](results/long_variants.csv) · [long_delete](results/long_delete.csv) | Refinements, alternative models and influential visits in 2M0525−7425 B and L 347−72 B. |
| [long_physics](results/long_physics.csv) | Direct physical fits to both of those sources and J1726. Six baselines, two orbit families and two constraints per source. |
| [j1726_visits](results/j1726_visits.csv) · [j1726_residual](results/j1726_residual.csv) · [j1726_profiles](results/j1726_profiles.csv) | Along-scan measurements, long fit, short residual peaks and sampled curves. |
| [j1726_checks](results/j1726_checks.csv) · [j1726_controls](results/j1726_controls.csv) · [j1726_photometry](results/j1726_photometry.csv) · [j1726_delete](results/j1726_delete.csv) | Independent reductions, comparison stars, band variability, and omitted groups and years. |
| [j1726_mass](results/j1726_mass.csv) · [j1726_eccentric](results/j1726_eccentric.csv) · [j1726_conditional](results/j1726_conditional.csv) | Host-mass dependence, eccentric alternatives and local conditional intervals. |
| [j1726_neighbours](results/j1726_neighbours.csv) · [j1726_alignment](results/j1726_alignment.csv) | Sky geometry and forced one-dimensional fits. |
| [j1726_field_visits](results/j1726_field_visits.csv) · [j1726_field_flux](results/j1726_field_flux.csv) · [j1726_field_checks](results/j1726_field_checks.csv) | Independent observations for three neighbours. The visit table records each match to J1726. |
| [j1726_imaging](results/j1726_imaging.csv) · [j1726_chromatic](results/j1726_chromatic.csv) · [j1726_vhs](results/j1726_vhs.csv) · [imaging.json](results/imaging.json) | Pan-STARRS1 positions and same-exposure comparisons, VISTA identifications and flags. |

## Figures

Each measured or simulated figure is available in two formats.

| Topic | PNG | PDF |
|---|---|---|
| Survey and sensitivity | [View](results/overview.png) | [Vector](results/overview.pdf) |
| Main sample and benchmark periods | [View](results/signals.png) | [Vector](results/signals.pdf) |
| Benchmark recovery | [View](results/sensitivity.png) | [Vector](results/sensitivity.pdf) |
| Wide 2M1510 source | [View](results/wide_component.png) | [Vector](results/wide_component.pdf) |
| Correlated visit errors | [View](results/visit_correlations.png) | [Vector](results/visit_correlations.pdf) |
| Longer periods and G 196−3 B | [View](results/long_periods.png) | [Vector](results/long_periods.pdf) |
| J1726 orbit diagnostics | [View](results/j1726.png) | [Vector](results/j1726.pdf) |
| J1726 neighbours | [View](results/j1726_field.png) | [Vector](results/j1726_field.pdf) |

## Offline checks from Git

Run these commands here after installing [the survey packages](requirements.txt). Node.js is only needed for the explorer test.

```sh
python3 verify.py
python3 -m unittest test_moons test_pair_search test_pair_size
node test_explorer.js
```

These checks reconcile the stored results and the recorded provenance. To recheck original archive bytes, supply the cache described below.

## Portable copy with the original archive responses

The separate full ZIP contains the code, report, source lists, results and original public archive responses with provenance. Extract it and work inside `gaia-bd-moons/`. The files can be inspected offline. Links to related projects outside this folder assume the full Gaia-DR4 repository. The ZIP omits computed simulation caches, which can be regenerated from these inputs. To validate the included results after installing the dependencies, run the following commands in that directory.

```sh
python3 download.py --offline
python3 verify.py --raw observed
node test_explorer.js
```

To package a validated run or to verify the checksums in an existing copy, use [bundle.py](bundle.py). Creation requires an unused output filename.

```sh
python3 bundle.py ../study.zip
python3 bundle.py --verify ../study.zip
```

## Reproduction

Run from the `brown-dwarfs/moons` directory in a dedicated Python environment. The exact Python and package versions for this run are in [validation.json](results/validation.json). [requirements.txt](requirements.txt) lists the dependencies. Node.js is only used for the optional standalone browser-script checks.

```sh
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 download.py
python3 download.py --offline
python3 run.py --offline --out replay
python3 -m unittest -v
python3 verify.py --out replay --raw observed
node test_explorer.js replay/explorer.html
python3 make_report.py --results replay --out replay/gaia-companion-search.pdf
```

The raw responses, download records and derived numerical caches are in the local `observed/` directory, excluded from Git. If using the original cache, skip the online command and check the tables against the saved reference run.

```sh
python3 verify.py --raw observed --compare replay
```

* A fresh run makes public archive requests, then performs a large simulation. The full 13-shape calibrations can take many hours. Allow multiple days for a first single-CPU reconstruction. For the `joint-shapes` and `relative` stages use `--workers 3` to run three independent processes if resources permit. The numerical cache accelerates repeats. Interrupted downloads can be resumed with the same command. Use a new `--cache` directory for a different set of queries and pass it to both download and run commands. Exact replay requires identical inputs, numerical libraries and settings. A fresh download can have different timestamps, ordering or catalogue content. The comparison is intentionally strict.
* `python3 run.py --help` lists individual stages. Some read tables from earlier stages. Run the full sequence first. The default output directory is `results/`. Use `--out` for a separate copy. To redraw after analysis use `python3 run.py --offline --stage plot --out replay`. Reduced trial counts are for development only. The validator checks the full-size experiment.
* [verify.py](verify.py) checks identification, data selection, signal and control calculations, numerical identities, null trial probabilities, recovery counts, figures, the explorer payload and archive hashes. `--compare` checks every CSV cell and JSON object except the validation report itself. When given `--raw`, [verify_pairs.py](verify_pairs.py) also reconstructs the measurements and checks the 8,814 joint and relative fits at their tabulated maxima. [verify_attribution.py](verify_attribution.py) refits the individual-source predictions from the underlying visits. [verify_size.py](verify_size.py) checks the conditional sizes, coefficients and errors on omitted groups. The tests do not establish astrophysical reality or completeness.
* [inputs.csv](inputs.csv) specifies the main Gaia epoch requests, [pair_inputs.csv](pair_inputs.csv) the comparison star batches and [additional_ids.csv](additional_ids.csv) the supplementary sources. The `shapes` stage requires `windows` and `members`. The `additional` stage reuses the circular calibration. The `transits` stage follows `additional` and `combined`. The `unified` stage follows `shapes`, `additional` and `resolved`. The `joint-shapes`, `relative` and `expanded-recovery` stages follow `unified`. Run `pair-followup` after `joint-shapes` and `relative` to produce the transfer, short-period prediction and long-period attribution tables. Run `pair-size` after `pair-followup` for the conditional size fits and predictions. The `pair-bounds` stage requires `bounds`, `additional-bounds`, `unified`, `joint-shapes` and `relative`. The `additional-bounds` stage requires the `optimal` and `additional` stages. Running `python3 unified.py` in advance only prepares cached null series for the additional pairs. Run `scales` with the same inputs to calculate hypothetical angular amplitudes and known-orbit sensitivity. The `eccentric-predictive`, `eccentric-checks` and `forecast` stages require the `eccentric` run. `source-list` and `plot` consolidate the results. After those stages, rerun the report command to refresh the PDF.
* [targets.csv](targets.csv) and [sheet_hosts.csv](sheet_hosts.csv) document labels, conditional mass choices and literature. [nirspec.csv](nirspec.csv) contains three published measurements. [nss.adql](nss.adql) and [nearby.adql](nearby.adql) are catalogue queries. Other queries are generated in the linked Python modules.

### Public data manifests

The following manifests record the request URL, file name, retrieval timestamp, row count, SHA-256 digest and any missing epoch IDs. The UltracoolSheet inputs also record published checksums. The manifests preserve the particular query and response used in the analysis. The row total includes catalogue records, repeat requests and control stars.

[additional](results/additional_provenance.json) · [resolved](results/resolved_provenance.json) · [extra](results/extra_provenance.json) · [field](results/field_provenance.json) · [hosts](results/hosts_provenance.json) · [imaging](results/imaging_provenance.json) · [j1726](results/j1726_provenance.json) · [members](results/members_provenance.json) · [near](results/near_provenance.json) · [neighbours](results/neighbours_provenance.json) · [pair](results/pair_provenance.json) · [photometry](results/photometry_provenance.json) · [provenance](results/provenance.json) · [ucs](results/ucs_provenance.json) · [xp](results/xp_provenance.json)

# Reproduce the Gaia DR4 selection experiment

**Using the Git checkout?** [Restore the frozen inputs](../REPLAY.md#full-selection-and-orbit-calculations) before running the science replay below, including its quick mode. The [summary checks](../REPLAY.md#checks-available-in-git) work without those files.

Use the complete archive with the original Snowline ZIP and the sibling `recovery`, `eccentricity` and `host_mass` directories. Start from `gold/snowline/selection`. Treat every Gaia source ID and donor ID as an exact signed 64-bit integer or a string. The field-region labels are strings and may start with zero.

## Offline analysis

The package contains the native OpenOrbit solutions and controls. Install the dependencies in [requirements.txt](requirements.txt) before working offline. The numerical analysis was tested with Python 3.9.7. The report used Python 3.9.0 and ReportLab 5.0.1. The report is included in the archive.

```bash
python -B -m unittest -v test_selection test_physical test_results test_survey
python -B reproduce.py --quick
python -B reproduce.py --out /tmp/gaia-snowline-recalc
python -B mass_mix/reproduce_mix.py --out /tmp/gaia-snowline-mixture
python -B report.py --out /tmp/gaia-snowline-note.pdf
```

The two `reproduce.py` commands are alternatives. Both verify the frozen input and reference manifests, run tests and compare regenerated tables. The full version includes the Monte Carlo searches in the main results directory. The separate [mixture calculation](mass_mix/README.md) uses the same physical orbit draws and archived survey cases to reproduce 14 tables in mass_mix/results, including the [spatial checks](mass_mix/README.md#spatial-validation) across all balanced sky partitions. It also has a quick mode. Use a new output path. Omit `--out` to use a temporary directory. The last command renders the checked reference tables and the interpretation for this specific snapshot. To render the note after changing the science inputs, review its text and numerical checks as well as the tables.

The full calculation uses [margin.c](margin.c) for the fixed-margin probabilities when a C compiler is available. Both implementations are checked against explicit enumeration. The wrapper compiles the C code in a temporary directory on macOS and Linux. Use `--numpy` for the slower implementation or `--lib PATH` for a library already compiled from this source. The calculation requires no licensed statistical packages, no GPU and no cluster. The native waveform unit test is skipped when gaiamock is not installed. No upstream file retrieval is needed for the table comparisons.

## Data sources and versions

| Data | Version and provenance |
|---|---|
| Candidate data | Six files in the [Gaia-DR4 repository snapshot](https://github.com/phillippro/Gaia-DR4/tree/90359cd1e0169e15730e90cedb4ce2149b37d736/gold/snowline). The sibling `Snowline_OpenOrbit_repro.zip` has SHA-256 `85d65ab1a0b03ac172e4ad7b71ecd73360b2fb0f3f7a2cc7a4ca80432cc9c5e3`. It contains a column subset of the OpenOrbit v2.4 and Gaia DR4 NSS candidate union plus the 1,800-row GOLD working list. |
| GJCC 0.6 | The [pilot reconstruction](../recovery/README.md) checks two million regional records and recovers 11,974 distinct 5–20 Jupiter-mass geometries. The [host design](https://github.com/phillippro/Gaia-DR4/tree/90359cd1e0169e15730e90cedb4ce2149b37d736/gjcc-multipeak/v06) supplies actual measured outcomes for the stellar census. |
| GJCC 0.5 | The five [evaluation regions](https://github.com/phillippro/Gaia-DR4/tree/90359cd1e0169e15730e90cedb4ce2149b37d736/gjcc-multipeak/evaluation) provide 200,000 raw signal and control records. [external.py](external.py) checks their geometry indices, simulated periods, masses, eccentricities and paired ordering. [Seven original blob identifiers](inputs/validation_blobs.tsv) pin these and two host files. |
| Real transit series | [HipDR4](https://github.com/phillippro/Gaia-DR4/tree/90359cd1e0169e15730e90cedb4ce2149b37d736/rv-accelerations/HipDR4) supplies measured transits, photometry and reference decisions. The [45-source manifest](inputs/source_blobs.tsv) lists these files, the GJCC host tables and the 38 real examples. Each source was checked against its Git blob identifier before use. |
| Fitter | [gaiamock v1.1.0](https://github.com/kareemelbadry/gaiamock/tree/f1408a65d13e35694644ebaf0933a15570ba815d) at commit `f1408a65d13e35694644ebaf0933a15570ba815d`. The [29-file manifest](inputs/gaiamock_blobs.tsv) lists the checked Python and C sources, calibration tables, metadata and upstream tests. |
| OpenOrbit v2.4 | [El-Badry et al.](https://arxiv.org/pdf/2612.30798) and the [public release](https://caltech.app.box.com/s/m90be6hpsjypknrwswkfvw2npiqfotc3). The full 5,214,430,080-byte FITS file has SHA-256 `c57891ee4b803721f54d1a0fa8320c663c01aaa30d0c72f3e0c9ec40a1b8ade8`. [release.py](release.py) streams the file, keeps all 4,141,690 IDs and retains only needed columns and rows. |
| Gaia DR4 | [ESA archive](https://gea.esac.esa.int/archive/) for the source frame, astrometric inputs, Gaia non-single star (NSS) solutions and mass estimates, and [AIP](https://gaia.aip.de/cms/services/query-interface/) for epoch astrometry and catalogue comparisons. The [single](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html) and [double](https://gaia.aip.de/metadata/gaiadr4/rvs_epoch_parameters_double/) spectral time series are included in compressed form under `inputs/velocity`. The scripts retain the raw query-file hashes, compact source tables and arrays of reduced transits. |
| Eccentricity summaries and classifications | [Gilbert et al. (2026)](https://arxiv.org/pdf/2612.37650), Tables 3, 4 and 8, [arXiv v1 source](https://arxiv.org/src/2612.37650v1) with SHA-256 `86fc6001cc021a3ab17fc7fd010e13d2d8f0e1893829cc6047e07bbfefba04f2`. The [member manifest](inputs/gilbert/members.tsv) records checksums for the three original tables and reduced numerical fields. |
| Wide orbits | [Cui et al., Table S1](https://arxiv.org/pdf/2603.01808) from the [source archive](https://arxiv.org/src/2603.01808), member `BDdesert.tex` with SHA-256 `709b2332a409dce3c0e2cb36e36ea5e56ec4f4a856a8675e550976e6e352061d`. The [Gaia queries](inputs/cui/adql.tsv) refer to EDR3 and DR4 identifiers checked against the HGCA. The four NSS tables include all published alternatives for this match. |
| Long-baseline RV survey | The [California Legacy Survey I release](https://github.com/leerosenthalj/CLSI/tree/689d49178f8cab5a0c8d5291035786423c530953). The [722 Git blob IDs](inputs/legacy/sources.tsv) pin the 719 completeness files, stellar table, planet list and velocities. Archive size is about 111 MB. |
| Historical positions | [Brandt (2021)](https://arxiv.org/abs/2105.11662), [EDR3 HGCA FITS](https://github.com/t-brandt/orvara/blob/764dae85c90c030431ebf5c722ce32e3729b28ba/HGCA_vEDR3.fits) and the van Leeuwen (2007) DVD intermediate data. The 57 matched sources, per-file checksums, tangent points and Hipparcos scan geometry are in `inputs/baseline`. The position response uses all DVD scans. The [DVD format does not identify rejected scans](https://orbitize.readthedocs.io/en/latest/tutorials/Hipparcos_IAD.html). |

We rechecked the [24 December repository tree](https://github.com/phillippro/Gaia-DR4/tree/276237137fd00f856f264c757869f0c2f315faac/gold/snowline). All six project files and all 52 Git object identifiers in [source_blobs.tsv](inputs/source_blobs.tsv) and [validation_blobs.tsv](inputs/validation_blobs.tsv) match the snapshot used here. Neither target of the [additional acceleration analysis](https://github.com/phillippro/Gaia-DR4/tree/934f2b766416e540b7715ae40b532286d3598f0d/gjcc-multipeak/ai4gaia/refit34/physical) is among the [609 distinct OpenOrbit hosts](results/physical_stars.tsv).

The local native build used x86-64 macOS, Apple Clang 21.0.0, optimization level 3 with native CPU tuning, and static GSL 2.8 and GSL CBLAS libraries. The compiled solver SHA-256 was `8f7d1269751fecd4668ea9264ca445d4e1f85d06943d47760679a8522a49fbb5`. A different compiler can produce a different binary. The only Python change in the temporary upstream tree guarded the optional `import healpy as hp` against a missing module. Every call here supplies its own epoch times and angles. No scanning-law file lookup is used. The original sources were verified with that import restored in memory. Both upstream DR4 test modules passed all 32 tests. The native solver source, acceptance logic and calibration grids were unchanged. The shared library is not bundled. Install the pinned [native requirements](requirements-native.txt) and the build dependencies in the upstream project to run new orbit searches.

The direct Gaia products record each target’s own transits. HipDR4 supplies a separate control for transferring observing schedules. Each `*_epochs.parquet` holds time, scan angle, parallax factor, centred along-scan coordinate, formal uncertainty, exact transit ID and source ID. The `*_source.csv.gz` files include the stellar inputs to the native fits. The three target and field `*_hosts.tsv` files reflect the actual transits. The earlier `inputs/hosts.tsv` supplies the original star index, the proxy design and the HipDR4 stars. The exact and proxy fits must stay in their respective paths. The three sets of posterior draws under `inputs/dr4` together cover the 916-star extended window. The folder `inputs/volume` contains the independently defined parent census and the 252 additional measured-orbit profiles. It also contains six estimates using the original compiled residual function at different finite-difference steps for the amplitude error diagnostic. The archives under `inputs/physical` record individual integrated log likelihoods, numerical diagnostics and physical draws from both importance runs. The conditioning, priors and proposal densities are described in [the survey protocol](volume_protocol.md#details-of-the-epoch-integration).

## Optional native reconstruction

Use a separate working copy of the full delivery. These commands replace inputs and results **in that copy**. Set `SOURCE` to a separate checkout of [Gaia-DR4 at 90359cd1](https://github.com/phillippro/Gaia-DR4/tree/90359cd1e0169e15730e90cedb4ce2149b37d736) that contains the original files in the source manifests. Keep `../recovery/pilot.csv.gz` as distributed or reconstruct it by following the earlier recovery note. The small example files are already in `inputs/checks`.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg
WORK=$(mktemp -d)
python -B frames.py --source "$SOURCE"
python -B external.py --rebuild "$SOURCE"
python -B check_fits.py
python -B overlap.py --source "$SOURCE" --refit
python -B native.py real --jobs 3 --work "$WORK"
python -B native.py replay --jobs 3 --chunk 5 --work "$WORK"
python -B native.py target --jobs 3 --blocks 6 --chunk 3 --work "$WORK"
python -B native.py hip --jobs 3 --blocks 3 --chunk 3 --work "$WORK"
python -B cadence_check.py --source "$SOURCE" --jobs 3 --work "$WORK/check"
```

For an independent download, keep the same separate working copy and the same `WORK` directory. The first group uses public AIP delivery and ESA TAP queries. The second defines the nearby population and chooses the injection stars without loading OpenOrbit. The FITS step can use either a regular file or a stream. A complete read and an exact checksum match are required. Set `FITS` to the local FITS filename, or pipe the bytes into `python -B release.py -`. The `URL` string at the top of `release.py` points to the selected public v2.4 object. The published compact tables suffice for all offline summaries. The following network steps are optional.

```bash
RAW="$WORK/archive"
python -B download_dr4.py --archive "$RAW"
python -B dr4_epochs.py all --archive "$RAW"
python -B real_dr4.py all
python -B real_dr4.py draws --work "$WORK/profile"
python -B star_checks.py --archive "$RAW"
python -B boundary.py --archive "$RAW" --refit
python -B entrants.py --archive "$RAW" --download --refit

python -B volume.py fetch --archive "$RAW"
python -B volume.py prepare --archive "$RAW"
python -B volume.py check
python -B volume.py epochs --archive "$RAW"
python -B volume_native.py fit
python -B release.py "$FITS"
python -B volume_catalogue.py
python -B volume_nss.py --archive "$RAW" --fetch
python -B volume_stellar.py --archive "$RAW" --fetch
python -B volume_hrd.py --archive "$RAW" --fetch
python -B epoch_retention.py --refit --prepare-only
python -B volume_orbits.py --archive "$RAW" --fetch --refit
python -B epoch_retention.py
python -B precision.py --native-steps --measured
python -B orbit_integrals.py --work "$WORK/integrals"
python -B refine_orbits.py
```

To reconstruct the ancillary checks, set `HGCA` to that EDR3 FITS file and `HIP2` to the directory of original DVD files in the form `H109/HIP109601.d`. The first command requires the raw Gaia deliveries to recover the actual reference points. Skip it with the supplied tables if the raw inputs are unavailable. The velocity projections require the two preceding astrometric integrations. The new spectral downloads are optional if using the supplied files.

```bash
python -B baseline_inputs.py --archive "$RAW" --hgca "$HGCA" --hip "$HIP2"
python -B baseline_native.py --work "$WORK/history"
python -B baseline_native.py --work "$WORK/history" --refine
python -B velocity_inputs.py --archive "$RAW" --fetch
python -B velocity_native.py --work "$WORK/doppler"
curl -fL https://arxiv.org/src/2612.37650v1 -o "$WORK/gilbert.tar"
python -B gilbert.py --archive "$WORK/gilbert.tar"
curl -fL https://arxiv.org/src/2603.01808 -o "$WORK/cui.tar"
python -B cui.py --archive "$WORK/cui.tar" --hgca "$HGCA" --gaia "$WORK/cui" --fetch
curl -fL https://codeload.github.com/leerosenthalj/CLSI/tar.gz/689d49178f8cab5a0c8d5291035786423c530953 -o "$WORK/cls.tar.gz"
python -B legacy_inputs.py "$WORK/cls.tar.gz"
```

The combination of a successful HTTP response and a valid header was insufficient for several sky cells. We queried separate row counts. We retried shorter lists asynchronously or in disjoint source-ID ranges and required the exact count, a unique key and the correct sky cell. Repeated downloads can serialize the same rows in a different order. For a failed UWS job, restart the affected download with the same archive folder. Check individual raw file names and counts before restarting. Use a new path for each replacement of a corrupted response. When different providers disagree, inspect the exact integer IDs and the astrometry before comparing counts.

To rerun the expensive direct searches, use the frozen reduced inputs or the validated native rebuild. Keep the execution directories separate because the field and twin labels correspond to different lists in the two experiments.

```bash
python -B direct.py target --jobs 3 --blocks 6 --chunk 3 --work "$WORK/direct"
python -B direct.py replay --jobs 3 --blocks 1 --chunk 3 --work "$WORK/direct"
python -B direct.py field --jobs 3 --blocks 3 --chunk 3 --work "$WORK/direct"
python -B direct.py twins --jobs 3 --blocks 3 --chunk 3 --work "$WORK/direct"
python -B volume_native.py planets --jobs 3 --blocks 3 --chunk 3 --work "$WORK/volume"
python -B volume_native.py twins --jobs 3 --blocks 3 --chunk 3 --work "$WORK/volume"
python -B intact_native.py --jobs 1 --blocks 3 --chunk 3 --work "$WORK/intact"
python -B motion_native.py --jobs 1 --chunk 6 --work "$WORK/motion"
```

Star and block seeds are fixed. Splitting into chunks changes scheduling only. Interrupted steps can resume with the same work directory, settings and source files. The work cache verifies hashes of the calling script and simulation inputs. Use a fresh cache after changing any native library or calibration. For a short smoke test use `native.py target --limit 3 --out "$WORK/small" --work "$WORK/demo"`. A limited run cannot replace the released profile.

The frozen manifests identify this delivery byte for byte. Do not change them to make a different native installation pass. For a full native rebuild compare the table values and decisions against the supplied references. Compression and serialization alone can change binary hashes. Run individual analysis stages with a fresh `--out` directory to avoid replacing the originals. [reproduce.py](reproduce.py) lists the stages in order.

## Index of results

Probability and rate fields use fractions unless the column names specify a scale, such as per 10,000 stars. Periods are days. Unless indicated otherwise, mass fields use solar units for the host and Jupiter units for the companion. Empty entries mark unavailable or inapplicable results. [The protocol](protocol.md) defines the selection and estimators.

| Tables in [results](results/) | What they contain |
|---|---|
| `apparent_scaling`, `sky_omissions`, `mass_recut`, `stellar_scales`, `stellar_scatter` | Continuous descriptive exponent, spatial sensitivity, mass-function-preserving stellar mass changes and resampling. |
| `pipeline_overlap`, `pipeline_changes`, `pipeline_funnel`, `pipeline_scaling`, `pipeline_peaks`, `observed_warnings` | Source-level and group-level comparison of measured OpenOrbit and NSS decisions, periods and masks. |
| `shuffle_checks`, `independence` | Two implementations of an observed host–period association diagnostic, including nuisance-stratified tests. |
| `census`, `cadences`, `validation_census`, `overlap_validation`, `overlap_details`, `orbit_stability` | Source and schedule counts, blind real-data refit agreement and five individual orbit checks. |
| `validation_periods`, `native_fields`, `paired_fields`, `pilot_regions`, `pilot_transfer` | Independent field evidence, per-draw and equal-star recovery, and the comparison against the original experiment. |
| `trial_counts`, `warning_masks`, `fit_errors`, `transfer`, `loss_steps`, `paired_rates`, `cadence_transfer` | Recovery stages, mass migration, interval coverage, full transfer including misses, paired resampling and withheld schedules. |
| `peak_predictions`, `peak_recovery`, `peak_curves`, `simulated_drift` | Fitted-period modes, high-to-low ratios, central occupancy, absent outer-band probability, predicted density curves and apparent slope after selection. |
| `host_support`, `host_coverage`, `host_weighting` | Per-star support, average ranks and the effect of matching individual targets instead of pooling them. |
| `split_sizes`, `critical_values`, `power`, `model_fit`, `adequacy`, `cell_diagnostics`, `period_diagnostics` | Full search calibration, held-out false alarms, sensitivity, best template in each family and fit diagnostics. |
| `guard_thresholds`, `guard_rates`, `guard_summary` | Sensitivity to calibration-orbit and schedule reweighting, using untouched validation blocks. |
| `fold_rotation`, `fold_rotation_detail` | Variation when exchanging the three paired-block responses among training, calibration and validation roles. |
| `conditional_critical`, `conditional_power`, `conditional_fits`, `conditional_adequacy`, `compatibility`, `compatibility_detail` | Results at fixed period and stellar margins, and the separate comparison imposing each nominal peak amplitude. |
| `joint_fit`, `joint_holdouts`, `joint_predictions`, `joint_summary`, `joint_power`, `joint_critical` | Joint predictive comparisons in period, fitted mass and eccentricity, including near-equal binary mixtures. |
| `dr4_census`, `dr4_epoch_check`, `dr4_sources`, `epoch_retention` | Numbers of actual Gaia transits before and after clipping and agreement of periods, mass functions and masks with the release. |
| `matched_replay`, `replay_differences`, `proxy_inputs`, `target_schedule_comparison` | Exact replays of archived injections and diagnostic comparisons using surrogate schedules. |
| `host_estimators`, `independent_masses`, `independent_scaling`, `nss_types`, `nss_verified`, `release_mass_guard` | Source-level stellar mass checks, paired changes, parameterization of the Gaia fits and checks at the mass cuts. |
| `orbit_profiles`, `orbit_membership`, `orbit_scaling`, `boundary_*`, `expanded_*` | Individual fitted orbits, uncertainty in sample membership, and trends after repeating both mass cuts. |
| `release_verification`, `volume_parent_sky`, `volume_strata`, `volume_trial_hosts`, `volume_coverage` | Whole-release ID checks, parent list sizes, random stellar subsample, observing schedules and coverage. |
| `volume_detections`, `volume_census`, `volume_scaling`, `volume_stratum_counts` | Counts and denominators, the 448 primary candidates, and descriptive trends under alternative nearby cuts. |
| `volume_nss_*` | The Gaia archive cross-check, measured orbit types, observed joint publication probabilities conditional on stellar mass and distance, and the peak shift on identical sources. |
| `volume_stellar_*`, `volume_flux` | Counts and coverage of FLAME estimates, stellar and companion mass reselection, and the comparison with constant incident flux. |
| `volume_hrd_check`, `volume_member*`, `volume_screen*` | Checks against Gaia candidate IDs and cuts on binary indicators or the probability that the companion is below 20 Jupiter masses. |
| `volume_orbit_*`, `precision_*` | Orbit uncertainty on the counted sample, sensitivity to estimated amplitude errors and numerical checks at the selection boundary. |
| `volume_fine`, `local_shuffle`, `local_prediction` | Finer observed mass intervals, stratified period permutations and predicted central excesses for each stellar-mass group. |
| `volume_efficiency*`, `volume_transfer`, `volume_response`, `volume_true_mass` | Weighted detection probabilities, errors and leakage from outside the selected interval, and the contribution of each true mass group. |
| `volume_normalization`, `volume_cells`, `volume_holdouts` | Binomial count model, alternative backgrounds, diagnostics on all stars and prediction on withheld cell groups. |
| `volume_peaks`, `volume_ratios`, `volume_power`, `volume_critical`, `volume_adequacy` | Fitted period peaks, simulated intervals, ability to identify an inserted peak and fit diagnostics. |
| `volume_independence`, `volume_conditional_*`, `volume_compatibility*` | Tests holding fitted period totals fixed in each distance interval and checks of specified peak strengths. |
| `volume_joint_*` | Multinomial model for non-selection and fitted period, mass and eccentricity with a near-twin component. Includes simulations of the full search in this smaller grid. |
| `physical_*` | Diagnostics for the integrations over the actual astrometry, likelihood comparisons using the two sets of trial sensitivities and scores for withheld groups. |
| `score_*` | [Checks on the same 448 systems](volume_protocol.md#separating-the-effect-of-counts-from-the-effect-of-the-orbit-measurements). The sky scores split into contributions from counts and from the orbits given selection. Draw zero uses each observing schedule once. Subsequent draws resample complete schedules within strata. |
| `intact_*` | Signal addition to unaltered measurements from stars without catalogue entries, with matched noise comparisons and simulations. |
| `heavy_*` | Checks on the fitted 10–20 Jupiter-mass interval, including leakage, fit diagnostics and the measured trend using both pipelines. |
| `cui_*` | [Separate RV and astrometry inventory](cui.md), period matches and descriptive eccentricity contrasts. The individual comparison tests period agreement without a cutoff on the inferred Gaia mass. |
| `legacy_*` | [California Legacy Survey control](legacy.md), targets with and without candidates, survey injection tests, comparison by star and period with Cui. Results use minimum mass. The separate [three-star follow-up](../outer_orbits/README.md) estimates orbital inclinations. |
| `wide_*` | Separate checks of the limited radial coverage of the region between 5 and 20 au. |
| `baseline_*` | [Historical position check](baseline.md) with Hipparcos scan geometry, astrometric predictions, numerical diagnostics and sensitivity of the peak ratio. |
| `velocity_*` | [Velocity measurements and predictions](velocity.md), flags, comparisons after omissions and period changes with updated orbit weights. |
| `gilbert_*` | [Matched planet classes, conditional eccentricity curves and selection sensitivity](gilbert.md). The measured comparison uses all electronic Table 8 entries. Model comparisons also use the numerical means in Tables 3 and 4. |
| `motion_*` | Effect of restoring measured proper motions in matched injections. |
| `schedule_duration`, `time_window`, `time_window_difference` | [Measured observing spans](volume_protocol.md#the-same-orbital-periods-at-every-stellar-mass), fraction spanning one true period, selection and accuracy at fixed or moving periods. |
| `peak_stress`, `peak_stress_checks`, `peak_stress_shares` | [Pointwise checks](peak_stress.md) on the effects of peak width, a luminous twin mixture and Gilbert’s two eccentricity trends. Includes per-stratum fractions and calibration using held-out simulations. |

Use the survey protocol for the [sampling frame](volume_protocol.md#parent-list), [count model](volume_protocol.md#counting-outcomes-as-well-as-fitting-the-detected-periods), [joint model](volume_protocol.md#checking-competing-explanations-in-the-same-likelihood) and [integration of the orbit likelihoods](volume_protocol.md#details-of-the-epoch-integration). A star can appear in multiple sensitivity tables. Do not sum over design, catalogue, noise, alternative background, or validation settings.

# Reproducing the HD 41004 working paper

Run commands inside `hd41004/paper/`. Keep the adjacent `continuation/` modules and the small historical speckle table together with this directory. The research archive preserves those paths. Everything here runs locally without a cluster.

## Check the delivered results first

Use a clean Python 3.9 environment for an exact comparison with the numerical run. The offline checks read the tables that accompany the paper.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
shasum -a 256 -c SHA256SUMS
sh run.sh verify
```

Package installation needs access to a package index or a local wheel cache. Once installed, verification makes no network requests. On Linux, `sha256sum -c SHA256SUMS` is equivalent. Verify the checksums **before** rebuilding the data or changing the manuscript. They cover the scripts, text, numerical tables, figures and required neighbouring modules. The PDF is included in the research ZIP. Its checksum is separate from the source manifest.

The tests compare analytic group deletion with direct refits, evaluate the drift-prior correction by quadrature, test projected Keplerian motion against the binary model and reconstruct reported numbers from the tables. Three checks requiring original observations skip in an extraction without the input cache. The remaining checks work from the supplied data. In particular, `test_prediction_table` reconstructs all reference predictions from the 42 transit rows with direct least squares.

## Rebuild from public observations

Use a separate copy to preserve your reference results. The next two commands obtain missing inputs, verify their structure and run the full calculation. They regenerate the derived tables, figures, article TeX and print PDF. The velocity integrations, repeated image fits and simulations are compute-intensive.

```sh
sh run.sh fetch
sh run.sh full
```

- The 55 public data products in [sources.json](sources.json) go to `work/inputs/`. The first 30 support the target and the original controls. A further 24 cover the two samples of other pairs, and one holds the Gaia spurious signal summary for the 22 systems. The records include exact ADQL and DataLink URLs. Use `curl` with HTTPS support. The two public PDFs for the marker audit go to `work/checks/`. The archive contains derived measurements and summaries only.
- [raw_sha256.tsv](data/raw_sha256.tsv) records the bytes returned on 24 December 2026. The runner rewrites this manifest with the files actually analysed. A regenerated ZIP can have different metadata. Compare member content, source identifiers, selection counts and numerical results before drawing conclusions about changed files. Review any change to the SOAR compilation or Gaia product layout before updating the checks.
- `sh run.sh full` uses the local cache only. If the paper PDFs are absent it retains the supplied figure checks. `sh run.sh audit` repeats the overlay against cached article files. The fit never reads RV values from a figure. Replacing the PDF by a new version requires checking its page and panel geometry.
- The [historical match](data/historical_match.json) is a separate record of the comparison with two earlier local files. It is the only optional local provenance step. The observation-based calculations use the public files alone. To repeat the old comparison with an existing mirror, use `python observations.py --old /path/to/HD41004`. The earlier alternate 104-row reduction has no role in the paper.
- Further reductions in the new tables were explored after the initial analysis. See [analysis_plan.txt](analysis_plan.txt) for the order of the choices. The primary work is retrospective. The [northern check](validation_plan.txt) uses a rule fixed after inspecting the first six southern pairs and before querying the northern sample. These are internal analysis records without external registration.

## Interactive Gaia plots

`sh run.sh viewer` recreates `output/HD41004_Gaia_DR4.html` from the fitted tables without the input cache. Open the file locally. The numbered transits, orbit projections, free circular-period fits and TSV export require JavaScript. This supplement has no network dependencies. If Node.js is available, `node check_viewer.js` tests 210 view and transit combinations, the catalogue period, both RV trial periods, numerical bounds and navigation. It exercises the embedded code and does not require a browser.

## Rebuild just the manuscript

[manuscript.md](manuscript.md) is the editable master used by [draft.py](draft.py). It uses page comments to group the print layout. The portable TeX source begins each section of the print layout on a fresh page and needs no journal class. In the tested build the two editions have the same 24 pages, with the transit fit on page 5 and the sky projections on page 16. Local font changes may affect pagination. Keep any direct edits to the generated `manuscript.tex` in a separate copy before running the renderer.

```sh
sh run.sh render
mkdir -p tmp/tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=tmp/tex manuscript.tex
```

This writes the print edition to `output/pdf/HD41004_paper.pdf` and a LaTeX proof to `tmp/tex/manuscript.pdf`. Use `sh run.sh tex` to regenerate only the TeX source. The portable source includes its own numbered references. [references.bib](references.bib) supplies matching records in citation order for journal conversion. The small LaTeX ZIP needs just `pdflatex` with the usual article, mathematics and graphics packages. Keep the `figures/` subdirectory in place. Replotting with `sh run.sh figures` requires the raw spectra tables and the image caches created by `full`.

## Software and scope

The reference calculation used macOS on x86-64, Python 3.9.7, NumPy 1.26.4, SciPy 1.13.1, Matplotlib 3.4.3 and PyERFA 2.0.0. The print interpreter used Python 3.9.0, ReportLab 5.0.1, Matplotlib 3.5.1, Pillow 9.2.0 and PyMuPDF 1.26.4. The TeX proof used TeX Live 2018. The runner sets the linear-algebra libraries to one thread. `PYTHON` chooses the science interpreter and `PRINT_PYTHON` chooses the renderer and PDF reader. Both default to the same `python3`. A different SciPy, random stream, font version or BLAS library can change the last digits, plot bytes or local minima. Compare numerical results at the stated precision.

## Which files support each claim?

| Test | Calculation | Inputs and principal outputs |
|---|---|---|
| Identity and sample | [observations.py](observations.py) and [selection.py](selection.py) | [Catalogue check](data/environment.json), [selection](data/target_selection.json), [unused visits](data/extrapolation_summary.tsv), [gate codes](data/gate_codes.tsv) |
| Spectra and repeated reductions | [lineage.py](lineage.py), [figure_audit.py](figure_audit.py), [replacement.py](replacement.py) | [Exposure mapping](data/row_matches.tsv), [night prediction](data/lineage.json), [preprint](data/figure_audit.json), [published](data/published_audit.json), [one velocity per spectrum](data/replacement.tsv) |
| Profiles and correction | [profiles.py](profiles.py), [reduce.py](reduce.py), [diagnostics.py](diagnostics.py), [calibration.py](calibration.py) | [Control split](data/control_counts.tsv), [reserved images](data/control_validation.tsv), [target](data/image_summary.tsv), [ratios](data/unused_ratios.tsv), [calibration variations](data/calibration.tsv) |
| Velocity inference | [doppler.py](doppler.py), [drift.py](drift.py), [spectroscopy.py](spectroscopy.py) | [Profile fits](data/rv_profiles.tsv), [integrals](data/rv_quadrature.tsv), [slope priors](data/drift_prior.tsv), [secondary slope](data/secondary_drift.json), [separate RVS check](data/rvs_checks.tsv) |
| Withheld prediction | [predict.py](predict.py), [stress.py](stress.py) | [Transit table](data/transits.tsv), [free ellipse](data/flexible_fits.tsv), [scores](data/scores.tsv), [groups](data/group_scores.tsv), [influence](data/influence.tsv), [sensitivity](data/sensitivity.tsv) |
| Signal injection | [injection.py](injection.py), [power.py](power.py), [convergence.py](convergence.py) | [Direct perturbations](data/paired_shifts.tsv), [projected amplitudes](data/transfer.tsv), [counts](data/classification.tsv), [larger template bank](data/classification_convergence.tsv) |
| Comparison stars | [comparison.py](comparison.py), [matched.py](matched.py) | [Comparison fits](data/comparison_stars.tsv), [matched subsets](data/matched_stars.tsv) |
| Common orbit | [coupled.py](coupled.py), [boundaries.py](boundaries.py) | [Updated SOAR astrometry](data/soar.tsv), [profile solutions](data/coupled.tsv), [expanded boundaries](data/boundary.tsv) |
| Gaia DR4 fits | [gaia_fit.py](gaia_fit.py), [gaia_plots.py](gaia_plots.py), [epoch_view.py](epoch_view.py) | [Positions and predictions](data/gaia_fit.tsv), [summary](data/gaia_fit_summary.json), [joint sky projections](data/gaia_joint.tsv) |
| Projected separation | [scan_bias.py](scan_bias.py) | [All bases and splits](data/scan_models.tsv), [residuals](data/scan_residuals.tsv) |
| DR4 circular frequency | [angle_test.py](angle_test.py) | [Catalogue comparison](data/scan_catalogue.tsv), [fitted AL series](data/circular_fit.tsv), [peaks](data/circular_summary.tsv), [spectra](data/circular_scans.tsv), [group deletions](data/circular_omission.tsv) |
| Simulated blends without an orbit | [blend_null.py](blend_null.py), [blend_diagnostics.py](blend_diagnostics.py), [blend_trials.py](blend_trials.py) | [Shifts](data/blend_shifts.tsv), [fixed periods](data/blend_orbits.tsv), [acceleration](data/blend_acceleration.tsv), [counts](data/blend_trials.tsv), [trial values](data/blend_distributions.tsv), [integration checks](data/blend_trials_checks.tsv) |
| Simulated blends with an orbit | [blend_signal.py](blend_signal.py), [orientation.py](orientation.py) | [Period errors](data/blend_signal.tsv), [trial values](data/blend_signal_scores.tsv), [direct checks](data/blend_signal_check.tsv), [prior sensitivity on observed data](data/orientation.tsv) |
| Separate samples of pairs | [pair_transfer.py](pair_transfer.py) | [South](data/pair_screening.tsv) and [north](data/north_pair_screening.tsv) screening. [Southern](data/pair_transfer.tsv) and [northern](data/north_pair_transfer.tsv) prediction errors. [Target with catalogue flux ratio](data/pair_target.tsv) |
| Alternative descriptions of the scan signal | [frequency_control.py](frequency_control.py) | [Six nuisance models](data/frequency_control.tsv). Each uses the same projection for the trial orbit and the measured positions. The catalogue period is a retrospective check. |
| Secondary tracks on the sky | [resolved_check.py](resolved_check.py) | [All 21 searches](data/resolved_screening.tsv), [20 SOAR measurements](data/resolved_pairs.tsv), [repeat reductions](data/resolved_transits.tsv), [comparison](data/resolved_check.tsv) |
| Peak flags | [peak_test.py](peak_test.py), [flag_controls.py](flag_controls.py) | [Visits](data/peak_flags.tsv), [per-star errors](data/peak_results.tsv), [strata](data/peak_summary.tsv), [geometric controls](data/flag_controls.tsv), [512 group refits](data/flag_omissions.tsv) |
| Future visits | [next_rv.py](next_rv.py) | [Visibility examples](data/observing_windows.tsv), [simulated outcomes](data/future_rv.tsv) |

## Interpretation notes

### How to read the Gaia supplement

[Figure 3](figures/gaia_fit.png) and the first four viewer modes use the posterior means of the two orbital models. In `gaia_fit.tsv` the released and corrected transits are medians. Their difference is generally different from the median of the individual CCD shifts. The reference columns use ten nuisance coefficients without a planetary orbit. `offset_P` is the change in the full fitted position when the orbit is included and the other coefficients are refitted. `sky_al_P` is the projected physical waveform before that refit. `q16_P` and `q84_P` bound the projected change. The `oc` columns have the observed minus calculated sign. Each `pred_P` omits the whole observing group. Its uncertainty combines measurement noise, nuisance uncertainty and orbit uncertainty.

[Figure 13](figures/gaia_joint.png) uses the two restricted minima in Table 4. Add the residual times the unit scan vector to the fitted east and north coordinates to land on the line consistent with the measurement. This construction preserves one degree of freedom. These physical fits use the common A–B orbit and differ from the independent long-term terms in the posterior averages.

The **Circular test** fits four free circular coefficients after removing five reference terms. The viewer recomputes them using two-pass reorthogonalization. The [catalogue](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_spurious_signal.html) used 56 observations and a different weighting prescription. We compare the catalogue frequency on our own 42 matched transit medians. The power statistic is the fraction of residual sum of squares absorbed by the added columns. The RMS in [Fig. 6](figures/circular.png) equals the baseline RMS times the square root of this fraction. The fitted component can be compared in mas across reductions without ignoring differences in the reference RMS.

### Which simulations answer which question?

- [No planetary displacement](data/blend_trials.tsv) uses profiles from eight reserved stars for the simulated pair, the same 42 transit times and seed 567456210 for noise. `base` has eight common terms, `harmonic3` adds the third sine and cosine, and `separation5` adds the third and fifth powers of signed projected separation. The log ratio `delta` is the value for 821 days minus that for 963 days. `prefer963_10` counts differences below minus ln 10. `prefer963_vs_both_10` additionally requires a tenfold preference over the reference with no planetary displacement. These are conditional period comparisons with no RV period odds. The aggregate includes all cases. The trial table retains the four main Gaussian cases for each basis.
- [Moving A](data/blend_signal.tsv) uses RV seed 79 for the signal and seed 31 for recovery. The orientations use 9244000 plus the injected period in days and noise uses 9244999. The same noise vectors enter both truth periods and every reduction. `ideal` uses the true projected displacement. The other three cases use finite differences of simulated CCD measurements and keep B fixed on its track. The [checks](data/blend_signal_check.tsv) compare local predictions with direct image fits out to the largest injected axis. Each half of the integration sample has 8,192 orientations plus their opposite nodes. The two equal halves are combined in linear likelihood space.
- [Perturbed observed images](data/paired_shifts.tsv) keep the actual baseline and compare changes in position. The [signal identification tests](figures/response.png) use this response with a separate noise model. Distinguish these results from the absolute bias of a synthetic pair. None of the three experiments reruns Gaia processing or source selection.
- [Southern comparison](pair_plan.txt) and [northern check](validation_plan.txt) share the original estimator, catalogue flux ratios, 16 training templates and 8 reserved templates. Both retain the fixed four-day groups and identical nuisance design. For the flag rule, the released position is used whenever `multipeak` is true. `blended` has a different meaning and is not a substitute. The flags can coexist. Per-star ratios are formed before taking medians across stars. The [post hoc checks](data/flag_controls.tsv) draw 4,096 assignments or enumerate all smaller sets. For each star the seed is 410042 plus its integer source ID. Each group-deletion sensitivity run refits all remaining predictions after the first deletion.
- `sh run.sh full` runs both samples through the same sequence. To rebuild the catalogue and peak tables after the image fits exist, use the science environment and run `python3 peak_test.py`, `python3 angle_test.py`, `python3 frequency_control.py`, `python3 flag_controls.py` and `python3 resolved_check.py` in that order. The scan comparison depends on the original catalogue query. The offline tests reconstruct the public-frequency power from the supplied tables.

### Ground-based check on external pairs

[resolved_check.py](resolved_check.py) propagates each primary to J2000. It searches the HRCam table within 5 arcsec, verifies the WDS and Hipparcos identifiers and retains the reported quadrants. Six southern systems match. Of those, S02, S05, S08 and S10 have dates on both sides of J2017.5. Average the east and north measurements at each epoch before the unweighted linear fits. Substituting only these relative tracks leaves the original celestial sampling, flags and G contrasts unchanged. The largest RMS change under the flag rule is 0.0052 mas. This check uses a different data source for the relative geometry. It cannot validate a true orbital amplitude for the primary.

### Additional conventions

**Identifiers and conventions.** Read the 19-digit Gaia source identifiers and the transit identifiers as strings. Positions in [transits.tsv](data/transits.tsv) are in mas. The columns `t`, `h`, `p` and `c` are Julian years from J2017.5, scan direction in radians, parallax factor and colour factor. `bjd_tcb` includes the barycentric correction. Positive velocities are receding and AL projects east and north onto the sine and cosine of the scan angle. The catalogue track is shared information, so cross-validation is conditional on that fixed geometry.

**Image response.** Each celestial transit supplies a median over retained CCDs. The main measurement is the released centroid plus the empirical two-source minus one-source shift. For each size, train the image template on 16 stars and reserve eight. Trials perturb A and B separately. The anchor response in an altered image is approximated with a one-star analytic fit. The direct perturbations and the larger simulations have different roles. The latter use the local response including recomputation of the transit median, separate velocity integrations for generation and recovery, and a comparison of two periods. There is no simulated onboard selection. The 74 visits with usable image geometry split into 42 accepted and 32 further visits. One additional CCD failed AGIS use within an accepted visit.

**Scores and signs.** In [scores.tsv](data/scores.tsv), select `rv=trend`, `design=standard`, `rho=0`, `days=4`, `method=empirical`. The difference between full-data log ratios and the sum of omitted-group log scores are distinct statistics. The sign of the astrometric contrast throughout the text is 821 minus 963 days. The RV table gives 963 minus 821 days. Subtract the latter when computing joint log odds for 821 days. Compare periods at fixed data, priors and nuisance model. The shared observations across training sets invalidate a product of independent fold odds. The [resampling table](data/fold_resampling.tsv) treats fitted predictions as fixed.

**Sensitivity checks.** The 16 omitted-calibrator fits each use four ratios. The full training set also supplies a separate grid of flux ratios with frequencies from 10,000 resamplings of the 21 time groups more than four days from any retained transit. These frequencies measure sensitivity to the median estimator only. Do not combine them with the omission experiment as independent evidence. In [classification.tsv](data/classification.tsv) select `recovery=pooled` and `response=proxy`, then sum `correct` over both truths separately for each noise model. The enlarged-bank run uses the same random synthetic observations.

**Relative astrometry.** The Earth-based orbital diagnostic uses the 11 measurements in the current [SOAR archive](https://www.ctio.noirlab.edu/~atokovin/speckle/) with Julian epochs. A separate track sensitivity test uses seven earlier publications in [the historical compilation](../continuation/followup/speckle_sources.tsv), including the alternative 2013 quadrant. The two lists are never stacked. The common orbit ties the accelerations but holds the pixel calibration fixed. It provides local profile minima at specified weights. Changes in bounds and initial conditions matter.

**Independent audit of the velocity plots.** The comparison uses Figure 6a of the [preprint](https://arxiv.org/pdf/2503.17090v1#page=10) and of the [published article](https://iopscience.iop.org/article/10.3847/1538-4357/adc444/pdf#page=9). Map ticks to pixel coordinates separately in each raster and project velocities from the archive without fitting the axis transformation to the data points. In the 3,022 by 2,720 raster mask the legend and residual panel. Compare the remaining red pixels with circles of radius 14, 16 and 18 pixels around the predicted marker centres. In the lower-resolution published version check the centres and the reported count independently. Overlap between plotted points and an unknown observation likelihood prevent stronger claims.

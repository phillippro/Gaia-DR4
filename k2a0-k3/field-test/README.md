# Testing the 41-day signal in StKM 1-1369

**Gaia DR4 1310908754150989824 · TIC 458517791 · 2MASS J16375183+2831560**

We estimated scan-angle corrections from nearby stars and compared predictions for five withheld intervals. In a narrow 39–44 day window, the 2+2 model reduced the astrometric RMS by 12.8% relative to the triple. The [wider period search](../survey/validation/ground/deep/REPORT.md) recovered the 41-day signal in only one of five folds. This experiment alone cannot establish a second binary.

[Results](RESULTS.md) · [中文报告](output/pdf/Gaia_K3_Field_CN.pdf) · [Analysis plan](PLAN.md) · [Observation record](field/provenance.md)

## Reproduction

For a read-only test, run `python3 verify_followup.py --replay` from `k2a0-k3/` with [the follow-up packages](../requirements-followup.txt) and a C++17 compiler. See [environment.txt](environment.txt) for the original field calculation. A new field fit takes longer than the replay.

1. In a clean working copy of `field-test/`, run `bash run.sh --check` to rebuild the integrator from [the original source](../nbody/six/tree.cpp), reduce the archive observations and rescore the saved fits. The script checks six starting states, 18 masks, the Monte Carlo maxima and the inputs to the integrations. It writes the reduced tables in place.
2. For a fresh numerical run, use a separate working copy. Move the included results directory aside there with `mv results results_frozen`. Then run `WORKERS=4 bash run.sh`. The first pass stops at 160 evaluations. The second restarts capped fits with another 160 evaluations. Use a new results directory after changing any input or model. Numerical differences near local minima and stopping tolerances are expected across builds.
3. To regenerate the Chinese PDF, install ReportLab and use `REPORT=1 bash run.sh --check` in the replay copy. The default fonts are macOS STHeiti Light and Medium. On other systems set `FONT_LIGHT` and `FONT_MEDIUM` to compatible Chinese TrueType font paths.

The [restore script](scripts/restore.py) prepares `work/six/` from the existing [model files](../nbody/six/) and extracts the six frozen tangent designs from [checkpoints.zip](checkpoints.zip). With `--check` it also restores 144 fits and 27 scan products. It refuses to replace a different local solution. The compiled library stays in `work/`.

## Observations and controls

The [field inputs](field/) contain the new archive material, ADQL query, exact source identifiers and per-batch URLs. The target was retrieved again and matched to [the earlier positions](../nbody/six/al.dat). Each retained visit averages AGIS-used CCDs using inverse formal variances. Position is in mas, scan angle in radians, and barycentrically corrected time in days relative to J2017.5. CCDs are not treated as independent visits.

In the 3° cone the broad cuts are 9.7 ≤ G ≤ 11.9, 1.26 ≤ BP−RP ≤ 2.58, 0.8 ≤ RUWE ≤ 1.2 and multi-peak fraction ≤ 1. scripts/select_field.py ranks by (separation/2°)² + (ΔG/0.45)² + (Δcolour/0.35)². The target values G = 10.782082 and BP−RP = 1.919099 come from the supplied SED. The 60 nearest in that metric have usable astrometry. Of those, 13 satisfy |ΔG| ≤ 0.5 and |Δcolour| ≤ 0.30. Low RUWE is only a proxy. Undetected companions and the quieter selection both limit transfer to the target.

Each reference star is fit with five astrometric terms and paired sin/cos functions of orders 3, 5, 4 and 6 using the same 0.07 mas added noise. For orders 4 and 6, the matched-star medians and 1.4826 times their MADs define independent Gaussian penalties (results/prior.json). The dispersion includes coefficient estimation noise. References with fewer than 40 usable visits or deficient design rank would be dropped. The whole-sample and dominant-gate variants enter the residual scan sensitivity analysis only. The dominant gate per visit is the one receiving the greatest total weight and the dominant gate per source is the modal visit setting. Nearby simultaneous comparisons require |ΔTCB| ≤ 15 min and angular difference ≤ 5°. Per-visit reference medians use residuals from five parameters and orders 3 and 5. No target measurements enter these medians.

## Nonlinear predictions

scripts/validate.py uses the supplied Newtonian integrator and reproduces the archived fixed-noise objective on unmasked data. The three-body hierarchy is (AB)–C. The 2+2 hierarchy is (AB)–(CD). The outer, AB and CD search intervals are 680–750, 23.8–24.35 and 39–44 days, respectively. The 41-day frequency in the linear residual scan is a different quantity from the initial osculating CD period in the dynamical fit.

Five consecutive equal-duration intervals hold out 21, 26, 25, 16 and 28 astrometric visits. Each fit conditions on the other AL visits, all 64 Gaia and four APOGEE velocities, the four projected APOGEE spectra, eight SED bands and two magnitude-offset penalties. Residual scales include 0.07 mas, 0.55 km/s and 0.17 km/s added in quadrature. The RV model follows A and does not model time-variable line blending. The original spectral compression and SED assumptions remain. Candidate periods and archived starts were informed by earlier full-data analysis. The comparison is retrospective and conditional on those choices, with no claim of prospective validation. The original generic starting prescription is a sensitivity check.

For each proposed orbit the AL nuisance coefficients are determined by weighted least squares on training rows plus any field penalties. The SED uses the resulting parallax. Slopes and offsets are recomputed for each fold. The nonlinear optimizer profiles the RV offsets, fits masses, photometric offsets and osculating elements, and selects the lowest training loss from four starts. Withheld values are used solely for scoring after optimization. Full-data fits have fold −1 and never enter the predictive scores. Fold numbers 0–4 refer to the five intervals. Start −1 uses Model.start(0), while starts 0–2 are the supplied chain representatives. Scans and chains share data.

Prediction gain is Σ[(y−ŷ₃)²−(y−ŷ₂₊₂)²]/σ² across the 116 held-out positions. Positive values favour 2+2. RMS is unweighted. Both metrics are point-prediction scores. No nuisance-parameter or posterior uncertainty has been propagated into σ. The training sets overlap, so the five scores cannot be treated as independent draws. Numerical sensitivity uses a halved integration step and re-profiles linear terms at fixed nonlinear parameters. The independent 1,000-year forward screens use the two steps for each full-data optimum. Diagnostics monitor energy and semimajor axes every 503 steps and at the end, along with the original integrator's stop conditions. They do not establish secular stability.

## Frequency scans and simulations

scripts/scan_check.py reuses the frozen tangents, residual vectors and per-chain jitters restored to `work/alias/s*.npz`. It reproduces the peak locations and all three candidate powers for six archived states under two choices of scan harmonics. For the calibrated test, the control median is subtracted, and the weighted covariance I + Z diag(s²) Zᵀ is whitened before projecting out the baseline. Z is the error-scaled matrix of extra harmonics and s the field dispersions in mas. The triple scan is AL-only with four sky coefficients. The 2+2 residual scan adds two independent RV coefficients. These spectra test free sinusoids.

The 2–1,500 d grid follows `../nbody/alias/cal.py` including the targeted frequencies. Each reported global rate uses (1 + number of full-band simulated maxima reaching the observed window maximum)/4,001. The half-width in frequency is 1/T and T spans the supplied observation times. Letters a, b, c and d indicate 3.8960474, 2.3414, 41.29 and 7.36712 d. Only c is the main triple question. Each simulation column is a different conditional null.

- gauss draws unit Gaussian noise in whitened coordinates.
- empirical draws Gaussian errors plus a complete vector of scan coefficients sampled from the 13 controls, retaining between-coefficient dependence.
- day draws a control vector as above and flips leverage-adjusted residuals from the freely extended local design by integer-day blocks. This removes coherent free harmonics before reinjecting an independent control vector. This differs from the old block-sign simulation.

The control and day variants are applied to the main field calibration. Results are conditional on local baselines, sample cuts and the adopted noise law. They do not account for the original system search, baseline selection or target-specific image distortions. The stored Monte Carlo maxima, observed powers and raw forecasts allow independent checks.

## File guide

- results/all_fits.csv, chosen.csv and fits/*.npz hold optimization diagnostics, fitted parameter vectors, weights through the shared noise model, and residuals. status 0 denotes an evaluation cap and a positive status a local stopping criterion. No status certifies a global optimum.
- results/scores.csv, folds.csv, predictions.csv and subsets.csv contain the predictive comparison, including individual errors in mas and group RMS in microarcseconds. The converged-only row is produced only if every held-out model has at least one uncapped fit.
- results/controls.csv, control_visits.csv.gz, shared.csv, coincidence.csv, coefficients.csv and prior_loo.csv document selection, overlaps and calibration stability. target_power.csv and control_power.csv compare fixed-period projection diagnostics. Different fitted baseline ranks make their fractional powers descriptive.
- results/scans_*.csv, scan_*.npz, dynamics.csv, replay.csv, audit.json and verified.json hold the scans, dynamical checks and audit. The compiled library and interpreter caches can be rebuilt locally.

### Paired sensitivity check

The very small day-block rates for the 41-day peak prompted a follow-up in scripts/paired.py. It keeps the same random control coefficients, sign patterns, covariance, frequency grid and observed ordering. Only the source residuals change. One version projects out the baseline and four extra scan coefficients before block flipping, while the other projects out the baseline only after subtracting the reference median. The first eight extended draws are numerically checked against the archived simulation maxima for each chain. results/paired.csv and paired_*.npz record the differences. These cases bracket different noise assumptions, with no guarantee that either generates the actual noise.

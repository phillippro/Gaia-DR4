# Gaia DR4 accelerations with RV drift

[Chinese report, pp. 5–11](../../AI4Gaia_34_Refits_CN.pdf) · [Physical fits](results/joint.csv) · [Replicates](results/seeds.csv) · [Observed epochs and residuals](results/observed.csv) · [Same-instrument RV forecasts](results/velocity_forecast.csv)

These are conditional dynamical masses from the 3D orbit, including inclination. The input is the observed transit sample from [the first-pass study](../README.md). Those screening periods used different coefficient and period priors. Neither target has a usable Hipparcos match. The original independent-acceleration alternatives remain relevant. Relative evidence among Keplerian explanations alone cannot establish a companion.

| Source and hypothesis | Outer mass, solar | Outer period, years | Interpretation |
|---|---|---|---|
| 3675257498632709248 · 12L dark | 0.43 (0.33–0.58) | 27.2 (20.7–44.9) | Preferred simple description |
| 3675257498632709248 · 12H dark | 0.56 (0.37–1.15) | 34.7 (23.8–67.1) | Short plus long orbits, broad outer tail |
| 1956818887114347904 · 17L dark | 1.06 (0.61–2.20) | 23.2 (13.5–42.0) | Gaia RV only |
| 1956818887114347904 · 17L main sequence | 0.80 (0.54–1.15) | 17.6 (11.4–26.0) | Also requires companion lighter than the primary |

Values are medians with 16th and 84th percentiles. For #12 the nominal dark L/H Bayes factor is about 3.2, with meaningful seed variability. H usually fits a small inner signal. An inner mass floor of 0.03 solar changes the inferred outer mass substantially. The [fixed NSS diagnostic](nominal/README.md) still leaves a Gaia-only RV slope near +0.75 km/s/yr. Its conditional inner mass of 38.5 Jupiter masses should not be claimed as a discovery. For #17, imposing mass ordering alone on the dark draws gives almost the same median as the luminous model. No compact object identification follows.

## Reproduction

Use Python 3.12 in this directory in a working copy. The offline fits read [transits](../epoch.json.gz), [calibration terms](../common_mode.csv), [Gaia RVS and APOGEE](../spectroscopy/rv_epochs.csv) and [RAVE](../spectroscopy/rv_rave.csv). Set GJCC_REFIT only to point at another copy of the parent refit34 directory. Read transit and source identifiers as strings or 64-bit integers.

```bash
python -m pip install -r requirements.txt
python test_model.py
python nominal/check_nss.py .. --out nominal/nss_test.csv
export JOBS=4
bash run_smc.sh
bash more.sh
bash deep.sh
bash prior17.sh
bash rho17.sh
python compare.py --deep --host
python residuals.py
bash run_nested.sh
python verify_results.py
```

The shell scripts generate 48 SMC fits in 16 groups of three independent seeds and five auxiliary nested runs. The main 24 SMC fits cover both photometric prescriptions and fully free instrument offsets. The additional 24 check Gaia RV alone, the inner mass floor, a larger particle population, the second host prior, parallax correction and within-visit correlations. Exact trajectories can differ across numerical libraries. Raw runs stay in the ignored runs directory. A full replay overwrites the archived tables. To rebuild just the PDF from the frozen summaries, use WeasyPrint 70 with Noto Sans CJK SC and Lato installed, then run `python make_report.py`. The first-round RVS plot is retained from the earlier brief. Reproduction source files and notes for the optional online cross-checks are in [hosts](hosts/README.md) and [rv_audit](rv_audit/README.md).

## Model

- Period and companion mass have log-uniform priors. L uses 6–120 yr and 0.01–5 solar masses, S uses 1,300–2,050 days and 0.005–1.1 solar. H combines them. The S interval deliberately covers the catalogue solution. No catalogue orbit, mass posterior, mean RV or parallax measurement is counted again as independent data. These conditional evidence ratios do not correct for selection of the period window or stars.
- The host has a truncated normal prior between 0.6 and 2.3 solar masses. #12 adopts 1.10 ± 0.07, expanding the [APO-K2 seismic](rv_audit/seismic.csv) uncertainty of 0.05. #17 uses 1.40 ± 0.20 following the [Gaia FLAME comparison](hosts/host_comparison.csv). Direct SMC uses these priors. Auxiliary nested samples on #12 start from 1.36 ± 0.34 and use normalized importance ratios to check the seismic and XP choices. Reweighting to a low-mass host on #17 has low overlap. Use the directlow fit instead.
- Each orbit uses e uniform on [0,0.85], uniform mean anomaly at JD 2457936.875 TCB and an isotropic orientation. A uniform radial direction plus a uniform tangent roll specifies that orientation. North and east project as cos and sin of scan angle. Positive radial velocity is receding. H sums two Jacobi Keplerians with the inner total mass in the outer orbit. It conditions the prior on the empirical [Mardling & Aarseth stability criterion](https://ui.adsabs.harvard.edu/abs/2001MNRAS.321..398M/abstract) including mutual inclination. No long-term integration is implied.
- A primary-pointing radius gives signed photocentre coefficient B − β. B is companion mass divided by total mass. β is companion G light divided by total G light. For the inner pair β is renormalized by one minus the outer light fraction. The MS model assumes each companion is lighter than the primary and uses a coarse [dwarf sequence](hosts/README.md) with approximate extrapolation outside 0.1–1.65 solar masses. The total G magnitude is fixed at the nominal extinction and distance for this sensitivity test. Check unphysical_flux in the output. The main RV tracks the primary. A second limiting case in blended_RV tracks the G-band photocentre for L. These hypotheses do not describe evolved secondaries or template-dependent line blending.
- The along-scan model subtracts perspective and the tentative parallax bias times the parallax factor. The fitted parallax multiplies the sum of parallax factor and signed orbital displacement in au. Position, proper motion, 3ψ sine and cosine, a field term and parallax are integrated with shared wide flat priors. The input uncertainty includes the original transit scale. Visits use gaps above 0.30 day and an equicorrelation of 0.25 within each group. A further scale has log-uniform prior 0.6–10. RV has a common systemic velocity, Gaussian offsets APOGEE 0 ± 0.5 and RAVE 0 ± 1 km/s relative to Gaia, independent error floors 0.30, 0.15 and 1 km/s for Gaia, APOGEE and RAVE, and a common log-uniform jitter 0.02–10 km/s integrated on a 24-point grid. [Field comparisons](rv_audit/field_offsets.csv) shift only the offset centres in the field test.
- Tempered SMC uses adaptive temperature increments, systematic resampling and alternating half-population differential proposals. Each evidence estimate includes the rejection probability, removed using two independently scrambled Sobol estimates of the admitted prior fraction. Repeats are mixed by estimated evidence. Shared likelihood constants are dropped. Subtract logZ only within a given star, input set, nuisance convention and noise model. Never compare absolute logZ across offset conventions or the first-pass pipeline.

## Reading the products

- In joint.csv start at case=direct, test=base. Suffixes 16, 50 and 84 mark percentiles. out_m is in solar masses, out_P in Julian years, out_inc in degrees, out_ar in au, out_a0 in mas, out_K in km/s. Mass and period also include 2.5% and 97.5% bounds. Inner quantities have prefix in_. The NSS window flags use approximate two-error boxes on amplitude alone or jointly on amplitude, period and eccentricity. They are descriptive overlaps. The upper mass tail depends on the finite mass prior.
- directfree gives independent flat offsets. directrvs drops ground spectra, direct30 raises the lower inner mass to 0.03 solar, directdeep uses 6,144 particles and 28 updates instead of 4,096 and 16. directlow, directzero and directrho independently refit #17 at a 0.95 ± 0.20 host prior, zero tentative parallax correction and zero visit correlation, respectively. These three tests use 3,072 particles and 14 updates.
- Other tests reweight the direct particles. overlap compares effective importance counts before and after reweighting and ignores population ancestry. Inspect largest_weight too. Avoid low-overlap results, especially the uncorrected #17 reweighting. cap60 and mass_order are posterior subsets with logZ deliberately omitted. The independent nested files end in _replicas.csv and _posterior.csv. These use the same data and do not add independent observational evidence.
- Files ending in _draws.csv.gz contain 2,048 representative draws. The three _state.csv.gz files store 1,024 unit-cube states with nuisance draws. Set model.M0[star] = model.MS[star] before calling Model.calc on the u columns in numeric order. Use model.elements and model.basis for the complete orbital orientation and reference phase. Full quantiles in joint.csv use all particles.
- observed.csv contains each transit or spectrum for each plotted model. For AL, observed means the perspective- and bias-corrected coordinate in mas. The linear nuisance terms are profiled per draw. For RV, observed is the measured value in km/s and fit50 includes offsets. Subtract offset50 to compare with model_velocity.csv. Residuals are observed minus fitted, with pointwise percentiles. The error-normalized column includes scale or jitter but does not whiten correlations. These are in-sample diagnostics. velocity_forecast.csv gives RV differences from Julian year 2027.0 on one instrument, without future measurement noise.
- Test coverage includes the Kepler equation, finite-difference line-of-sight velocity, light cancellation, stability cut, projected vs dense Gaussian RV integration, and direct quadrature of the astrometric noise scale.

Credit ESA/Gaia/DPAC, SDSS and APOGEE, RAVE, CDS/VizieR, APO-K2, the authors of the empirical dwarf sequence and the public catalogues cited in the linked audits.

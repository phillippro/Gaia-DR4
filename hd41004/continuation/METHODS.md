# HD 41004 follow-up methods

[Findings and proposed observations](FOLLOWUP.md) · [Baseline model and data](README.md) · [Runner](followup.sh)

## Observational inputs

All local tables are read-only. The [baseline loader](binary.py) checks units, ordering and duplicated exposures. The A and B systems have fixed masses of 0.70 and 0.40 solar masses and the angular scale is 25.17 mas per au. A shared bound outer orbit sets both RV accelerations. A's reflex motion affects RV and astrometry. B's short-period orbit enters the velocities only. The model omits interactions, stellar variability, the sky motion due to Bb and any covariance of velocities extracted from the same spectra. Weights of 10 and 600 m/s are working scales. A 500 m/s Gaussian constraint on the two RV offsets is a sensitivity assumption wherever specified.

### Relative positions

[Leave-one-out refits](holdouts.py) initialize from fixed seeds independent of the omitted measurement. All 149 A and 103 B velocities stay in each fold. Of the single-epoch attempts, 128/144 fixed and 77/125 free fits converged. The median absolute [withheld separation error](followup/held_out.tsv) is 2.14 mas at 963 days and 0.53 mas for free period. In eight of nine free fits the outer pericentre falls inside the inner apocentre. This makes the hierarchy questionable without a dynamical calculation. Residuals use quoted measurement errors alone. Near-minimum ranges use converged fits within four training score units. The extra fold dropping 1991 and 2014 together is a post-hoc test excluded from the totals. [Fold solutions](followup/fold_fits.tsv) and [provenance](followup/holdouts.json) are retained.

The [catalogue comparison](epoch_audit.py) changes the 1991 separation to the Hipparcos main value while retaining the local epoch and 1.8° angle uncertainty. The [reference orbit](followup/visual_reference.tsv) from [Circular 195, HDS 814](https://www.astro.gsu.edu/wds/bsl/cir195.pdf#page=1) predicts 303.17 mas at the 2014 epoch and may share data. The [sensitivity fits](followup/catalogue_fits.tsv) test the catalogue change alone, an additional scale term of 1.6 mas per arcsecond in quadrature, a minimum error of 2 mas per coordinate, the offset constraint, and omission of the 2014 and 2016 points. These alternatives leave the original compilation intact.

The [source comparison](speckle.py) matches five local positions to SOAR records and converts their Besselian dates using ERFA. The date changes are 0.39–0.82 day. Two additional measurements appear in the [2013 observations, Table 2](https://arxiv.org/pdf/1403.4970#page=17) and [2015 observations](https://arxiv.org/pdf/1603.07596). For 2013 the printed 342.7° has an unresolved quadrant. We try 162.7° for continuity. Interpolating separation alone, independent of quadrant, still gives a 10.12 mas discrepancy. The two original 963-day fits [predict](followup/extra_predictions.tsv) the additional separations to within 0.4 and 1.6 mas respectively. The full sky vectors differ by 2.1–4.1 mas.

The 2014 export has a tangential error only. The local 1.8 mas separation uncertainty is retained before applying any minimum. The [2014 instrument description](https://arxiv.org/pdf/1506.05718#page=2) and [later calibration assessment](https://arxiv.org/pdf/2605.01487#page=4) motivate varying these weights. Dividing pre-2021 SOAR separations by 1.0053 and adding 0.2° as a [scale sensitivity test](https://arxiv.org/pdf/2207.02925#page=4) leaves a 9.98 mas discrepancy. The calibration status of each compiled point needs verification.

[Eleven-epoch fits](followup/augmented_fits.tsv) use the Hipparcos alternative and ten speckle epochs with radial and tangential uncertainties of at least 2 mas. Gaussian and bivariate Student fits give fixed-period amplitudes of 71–72 m/s. The Student contribution is 6 log(1 + q/4) per speckle pair where q is the sum of the two squared standardized residuals. RV and Hipparcos residuals stay Gaussian. [Inclination profiles](inclination.py) refit nuisance parameters at fixed 963 days and both senses of motion. Fitted inclinations often reach the imposed |cos i| = 0.985 boundary. Several fits reach the line-of-sight separation limit of 120 au. The local optimizations retain failed attempts where available and make no claim to global optimality.

### Hipparcos and catalogue-motion alternatives

The [scan calculation](hip_scan.py) uses HIP 28393 abscissae, time J1991.25 + EPOCH and east/north directions CPSI/SPSI. It whitens the residuals with SRES and projects out two coordinates, parallax from PARF and two linear motions by QR. This follows the approach of [Brandt et al.](https://arxiv.org/abs/2109.06761). The five-parameter null gives χ² = 153.57 over 112 contrasts. A within-orbit correlation of 0.5 gives 237.98 and serves only as a stress test. At secondary light fraction β the motion is (β − 0.4/1.1) times the outer B−A vector plus (1 − β) times A's reflex vector. The primary-only model uses β = 0. Hipparcos ΔHp = 3.68 implies β = 0.0326 for a linear light centroid.

[Joint scan fits](hip_joint.py) remove the 1991 catalogue position. The free search covers 500–1,600 days and 5–500 m/s. [Additional trials](hip_search.py) use 22 RV starting curves over 11 target periods with both signs of depth. [Refinement](hip_refine.py) retries the lowest score, including stalled trials, and transfers several solutions across the scan assumptions. These seeds do not add another RV likelihood.

The [motion check](hgca.py) uses the [EDR3 HGCA](https://arxiv.org/abs/2105.11662) with its existing frame and perspective corrections. The local CSV stores 1661824, the low 32 bits of the Gaia identifier. Validation requires a unique HIP match, the full Gaia ID in the target file, proper motions, parallax and propagated coordinates agreeing within 0.05 mas. Adding the calibrated Gaia and long-baseline 2 × 2 covariances reproduces the published χ². Each orbital template is fit to a five-parameter design for each mission, then evaluated at the separate central epochs for right ascension and declination. Subtract the change in fitted position divided by the epoch interval from the fitted Gaia motion.

The Hipparcos-2 design approximates the geometry of the combined Hipparcos reductions. For the [34-month EDR3 window](https://gaia.aip.de/metadata/gaiadr3/), 40 equal-weight [GOST predictions](https://gaia.esac.esa.int/gost/) approximate the Gaia design. The parallax-factor sign is checked against the Earth's barycentric position. The [frozen comparisons](followup/hgca_checks.tsv) drop eight random visits in each of 256 sensitivity trials. The [joint catalogue fits](hgca_joint.py) include only the two-component motion difference alongside the RV and speckle terms. Neither Hipparcos residuals nor the 1991 catalogue position enters. The four labels give the Hipparcos and Gaia responses in that order. A denotes the primary. Blend denotes a linear centroid, with Gaia β = 0.05625/1.05625.

[Image simulations](hgca_blend.py) use the baseline analytic profiles, 18 × 12 samples, four frozen orbits, three true light ratios, two profile widths and 12 subpixel placements per case. Each one- or two-star fit is differenced against the isolated-primary fit. The bias includes the change in both the Gaia and the long-baseline terms. The [additional refits](motion_stress.py) cap eccentricity at 0.80 or 0.95 and optionally add the fixed illustrative 963-day single-source shift at B/A = 0.05625. The shift is a scenario, never a correction to the archived measurement.

The [DR3 quality check](gaia_check.py) matches five catalogue parameters and the full identifier to a separate import. It groups 832 rows in a second file by gaps over 0.01 day into 99 candidate visits and uses one median epoch per group. The mean scan angle is circular. All original 40 match uniquely within 17.12 seconds using the stored times. The files label time as TCB and TDB respectively. No precise time conversion is claimed. The RMS differences from the ten reported DR3 astrometric correlations are 0.12 and 0.24 for the 40- and 99-visit equal-weight designs. Neither file contains the accepted scan list. Both are forecasts. The measured RUWE is a fit diagnostic, without a unique physical interpretation.

## Spectroscopy and observing simulations

[Paired RV checks](pairs.py) match 103 epochs to 104 entries of an alternative reduction within 60 seconds. One entry remains unused. The centred difference has RMS 25.71 m/s and correlation 0.894 with B. Leaving out each integer-JD night, residual RMS falls from 26.09 m/s for an offset to 11.69 m/s for a linear dependence on B. Within 43 repeated nights, A's published slope is 1.18 m/s per km/s of B, with a 10,000-night-resample central 95% interval of 0.30–2.09. Shared extraction errors can also produce correlations. Extrapolating B's early fitted orbit to the later 46 A velocities worsens locally detrended RMS from 8.91 to 10.44 m/s. Keep the alternate reduction separate.

The [RV-only integration](rv_design.py) uses all 149 primary velocities, flat intercept and optionally slope, log-flat noise, log-uniform amplitude 5–500 m/s and period 500–1,600 days or fixed 963 days. Eccentricity is uniform up to 0.95, phase and stellar argument are uniform. Importance weights include the inverse square of amplitude for the sine and cosine coefficients. Two scrambled Sobol runs give [effective sample sizes](followup/rv_posterior.json) above 16,000 for free period with trend. Seed 42 gives period percentiles 16/50/84 of 775/961/1,287 days, compared with 942/973/1,010 without a trend. This is a separate planning model. It omits the astrometric likelihood.

[La Silla](https://cdn3.eso.org/sci/facilities/lasilla/site/aboutls.html) candidates use the first and fifteenth of each month with at least two hours at elevation ≥45° and solar altitude ≤−18° on a 15-minute grid. The first triplet visit precedes May 2027 and visits are at least 21 days apart. Visibility neglects weather, Moon, overheads and allocation. [Three-visit selection](followup/schedule.tsv) maximizes the chance of a three-standard-deviation departure from a straight line under 10 m/s independent Gaussian errors. The selected 2027–2029 dates give 82.5% versus 28.9% for the best 2027-only triplet. Detecting curvature is easier than identifying the period.

[The main classifier](cadence.py) assigns equal weight to periods below 925 days, 925–1,001 inclusive, above 1,001 and below 1,300, and 1,300 days or longer within the search. The central band follows the [published 963 ± 38 days](https://doi.org/10.1051/0004-6361:20040384). Project out a common offset and linear or quadratic drift. Choose the largest Gaussian mixture likelihood over the remaining coordinates. Train on one numerical integration and evaluate 2,048 noisy realizations per band on the other. The integrations share the historical data. Resampled orbital curves can repeat. [Two-class comparisons](followup/cadence.tsv) omit intermediate periods and are more optimistic. [Stress tests](followup/cadence_stress.tsv) vary the amplitude, phase and integration order. No experiment simulates a population of stars without a companion.

## Dynamical checks

The [three-body calculation](interactions.py) starts from the original three fits, four fits with Hipparcos scans and four with catalogue motion. Each set of two Keplerian orbits defines instantaneous positions and velocities at either JD 2452500 or J2017.5. The epochs are alternative conventions for initializing these elements. There is no optimization of the interacting orbits. I split the 0.70 solar masses of the A system between A and Ab so that Ab's mass fraction equals the fitted primary reflex axis divided by the relative Keplerian axis. The B system is a single 0.40 solar mass point. The short velocity signal cancels in the comparison. The model omits relativity, tides, stellar evolution and external perturbations. These are conditional tests of particular orbits.

[IAS15](https://arxiv.org/abs/1409.4779) in REBOUND integrates from each epoch separately in each direction, using AU, Julian years, solar masses and G = 4π². I used tolerances of 10⁻⁹ and 10⁻¹¹. The [historical comparison](followup/interactions.tsv) removes an offset for each velocity component and compares the relative positions of B and A directly at ten speckle epochs. The six-visit comparison removes a common offset and a linear trend. The largest absolute velocity disagreement between tolerances is below 0.000014 m/s. The [independent DOP853 check](followup/periastron_check.tsv) evaluates all three Cartesian velocities at seven proposed times for the 1,484-day case. To find nearby periastra I bracketed a zero of the inner separation dotted with the relative velocity within ten days on either side of the Keplerian prediction. I used the same calculation at two tolerances for the [unobserved passages in 2002](followup/gap_timing.tsv). The timing differences use the same numeric dates in each model. The proposed UTC visits are approximate scheduling times.

The [longer integrations](encounter_check.py) start at J2017.5. The first test runs for 5,000 years forward, stopping if a pair comes within 0.01 au or any component travels over 1,000 au from the barycentre. Both thresholds are diagnostic choices. I record orbital elements at five-year intervals and on termination. The smallest separation sampled is distinct from the pericentre calculated from the instantaneous orbital elements. The largest sampled fractional change of the A–Ab semimajor axis was 8.1% in the original free-period fit. Maximum relative energy errors were below 6.3 × 10⁻¹¹. The three original fits have initial outer periods longer than the screen. A separate check in both time directions uses a duration of three initial outer periods rounded up to five years, with a 10,000 au distance threshold and the same close-approach criterion. Interactions can change those periods.

For the [extended runs](followup/long_orbits.tsv), I calculate the final inner elements for Ab relative to A and the outer elements for B relative to the A–Ab centre of mass. In the original 1,449-day fit the initial wide pericentre is 2.23 au and the inner apocentre is 4.34 au. After 27,485 years forward, B's relative speed is 2.11 km/s at 6,595 au, above the two-body escape speed of 0.54 km/s. The backward endpoint gives 1.95 km/s at 8,145 au versus 0.49 km/s. At these distances the inner pair is effectively a point mass. The two energy checks use different systems. The complete three-body energy stays nearly constant while energy transfer changes the binding of the outer pair.

At the two 42,040-year endpoints of each 963-day integration, the outer semimajor axes range from 600.0 to 602.4 au. The wide and inner pairs have negative relative energies. The maximum relative error in total energy over all extensions from J2017.5 is below 2.7 × 10⁻¹⁰.

The [alternate start](followup/long_epoch_check.tsv) applies the Keplerian elements at JD 2452500 instead of J2017.5 in a post-hoc check of the 1,449-day solution. These are different initial conditions. Both integrations into the past end with the outer eccentricity near 0.99975. Both forward integrations stop at the 10,000 au boundary with positive relative energy for A–Ab. The stops are about 25,380 and 23,879 years after the start. The two tolerances give different final elements despite fractional errors in total energy below 10⁻¹⁰. Near an encounter or after an exchange, the original choice of coordinates can cease to describe a physical pair. The disruption flags a problem with this configuration. Its detailed outcome and timing are unresolved.

## Running and checking

From this directory, use [requirements.txt](requirements.txt). The archived environment used Python 3.9.7, NumPy 1.26.4, SciPy 1.13.1, Matplotlib 3.4.3 and pyerfa 2.0.0. The offline unit tests use saved products. Input-dependent checks skip when the corresponding mirrors are absent.

```sh
python3 -m unittest -v test_continuation test_followup
shasum -a 256 -c followup/SHA256SUMS
PYTHON=/opt/anaconda3/bin/python3 HD41004_WORKERS=2 sh followup.sh work/fresh
```

[followup.sh](followup.sh) defaults to a new output location under `work/`. Supply the output directory first, then optional stages in dependency order. For example, `sh followup.sh work/fresh figures check` uses the populated products. Use the [baseline runner](run.sh) first to rebuild `results/` in a separate path and set `HD41004_OUT` to that path. The archived baseline is also usable as supplied.

| Stage | Required inputs beyond the baseline | Main outputs |
|---|---|---|
| holdouts | Original velocity and relative tables | Held-out predictions and solutions |
| catalogue | Hipparcos I/239 mirror | Reference orbit and alternative fits |
| speckle | I/239 and five SOAR tables | Extra epochs, robust fits, inclination |
| scans | speckle, Hipparcos-2 abscissae | Frozen and refitted scan comparisons |
| pairs | Alternate reduction | Transfer and night diagnostics |
| design | Baseline velocities and fits | RV draws in the cache, schedules, confusion matrices |
| search | scans, speckle and design cache | Extra starts and cross-model refits |
| motion | search, full-width ID file, HGCA and GOST | Motion diagnostics, image simulations and fits |
| sampling | Motion stage plus the DR3 parameter file and alternate forecast | Source quality and sensitivity to visit selection |
| figures, check | Completed products | Two figures and unit tests |

Set `HD41004_DATA` to the directory containing the [baseline files](README.md), `HD41004_hip2.abs`, `HD41004_hipgaia.hg123` and `bkp/HD41004_COR98.dat`. The default is `../../../../dwarfs/data/combined/HD41004`. Relative to this folder the defaults for `HD41004_HIP`, `HD41004_HGCA` and `HD41004_IMAGING` are `../hip1/hip1.csv`, `../../HGCA_vEDR3.csv` and `../../../imaging`. Required imaging filenames are in [the source manifest](followup/speckle.json). For the additional sampling check set `HD41004_DR3` to the directory with `param_4794830231453653888.csv` and `GOST_4794830231453653888.csv`. It defaults to `../../../periodogram/data/nasa` relative to the target folder. Use `HD41004_WORK` to isolate the cache. The default is `work/followup_cache`.

[table2.py](table2.py) is an optional import check for a complete VizieR TSV with JD, RVA and RVB in days and km/s. Run `python3 table2.py /path/to/table2.tsv` after obtaining the archive. It rejects missing values, unexpected units, duplicate epochs or inconsistent A velocities. It replaces overlapping pairs in a separate run. Only synthetic parser fixtures were available to exercise this importer. No missing secondary velocities were filled.

### Optional tasks

To regenerate the dynamical tables, use Python with REBOUND 4.6.0 in addition to the usual dependencies. These runs used Python 3.9.0, NumPy 1.24 and SciPy 1.8. The first command needs the original observations. The others use only the archived fits. For a separate run, supply `--base` and `--out` pointing to populated copies of `results/` and `followup/`. Pass `--data` and `--imaging` to the first command for alternate input locations. The standard runner omits REBOUND. Its test stage checks the integration files when present.

```sh
python3 interactions.py
python3 encounter_check.py
python3 encounter_check.py --long
python3 encounter_check.py --epoch-check
```

The [Gaia target checker](gaia_windows.py) takes a directory containing `images.csv` and `astrometry.csv` from the [pilot queries](../HD41004-Gaia-DR4/HD41004_images/README.txt). Check the ESA [epoch image](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html) and [epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) layouts before adapting to a different export.

```sh
python3 gaia_windows.py /path/to/target-csvs --require-pilot
```

It validates string IDs, rejects duplicate transit keys, and selects class 0 AF windows with the pilot’s centre, scale, flux and AGIS checks. The pilot counts are 87 image rows, 86 matched transits, 371 selected windows in 42 transits and 27 groups separated by gaps over four days. The strict flag checks these counts. Without the flag, the output records differences. The two outputs in `work/windows/` give selection counts, rejections, observed scan geometry and **predicted** separations for four orbit templates. The tool does not estimate centroids. On 24 December 2026 the public DR4 files reproduced the pilot counts, including 11 detector-row-4 records with padded AF9 samples. The reader accepts a compact row or an empty final block only when both AF9 dimensions in the padded form are zero and all 216 added samples are missing. Synthetic tests also cover malformed padding, missing windows, bad IDs and failed pilot checks. The new analysis in `../paper/` fits the actual images and reports the phase and calibration sensitivity.

For a two-page printable summary, run `python3 brief.py` with Matplotlib and ReportLab (tested with ReportLab 5.0.1). The PDF is generated locally under `output/pdf/`. ReportLab is optional for the analysis.

This analysis uses ESA Gaia data processed by DPAC. The [pilot documentation](../HD41004-Gaia-DR4/README.md) includes the mission acknowledgement and data references.

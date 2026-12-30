# Data, tests and replay instructions

30 December 2026 · Gaia K2A0 follow-up · [Findings](REPORT.md) · [Parent survey](../../../RESULTS.md) · [Archive inventory](../REPORT.md)

## What is independent

The parent search used the same Gaia DR4 astrometry. The new folds test prediction conditional on selecting these stars and their published K2 solutions. The ground RV tables are independent of Gaia, although they were already inspected in the initial archive check. The new APOGEE reductions reuse spectra in the archive. The Kounkel comparison uses overlapping visits. The four StKM spectra helped constrain the physical models themselves. Comparisons between fitted models, especially after selection, are sensitivity checks. There is no calibrated discovery probability here.

The three types of evidence answer different questions. A signal may improve a fit at a selected period, fail to reappear when period selection is repeated, and be inconsistent with the RV amplitude of the measured primary. A binary plus another binary can have three internal orbits. Finding three visible stars alone does not establish three orbits.

## Data provenance

- The six source IDs and original candidate parameters are in [inits.json](raw/inits.json). Read IDs as strings. Keys hd, gj, nu, long, tau and st denote HD 100269, GJ 490 A, ν¹ Col, HD 188164, V1096 Tau and StKM 1-1369, respectively.
- [Gaia DR4 along-scan positions](https://gaia.aip.de/metadata/gaiadr4/epoch_astrometry/) and [epoch RVs](https://gaia.aip.de/metadata/gaiadr4/rvs_epoch_parameters_single/) came from Gaia@AIP. The data originate from ESA Gaia and DPAC. SJTU π job 52749420 retrieved the six-star data and job 52750090 ran the full 30-case comparison with Python 3.11.7. See the [data log](raw/52749420.out), [fit log](results/pi/52750090.out) and [partial local repeat](results/partial_replay.txt) and [fit output](results/pi/joint.csv). The local partial repeat agreed to 0.1 in ΔBIC for the first 18 HD 100269 and GJ 490 A cases before being stopped. The analysis uses the complete π run.
- The [ESA archive](https://gea.esac.esa.int/archive/) CCD product was reduced separately. All 599 transit IDs matched, with maximum absolute along-scan difference 2.35 × 10⁻⁸ mas or less. The two copies of the SB2 series matched on 67 transit IDs with velocities within 0.000004 km/s. These checks address the reduction and file integrity. Both copies come from Gaia. See [replay](results/replay.txt), [counts](results/checks.log) and [parent reduction](../../../METHODS.md). The 236 accepted single-line epochs include 64 for StKM already treated in its dedicated analysis. HD 188164 uses the 67 pairs, without stacking single and paired measurements.
- The [Hipparcos-2 intermediate data](https://www.cosmos.esa.int/web/hipparcos/interactive-data-access) are from the 2014 Java archive. [Hipparcos match table](../results/hipparcos.csv). The [35 ground RVs](raw/literature_epochs.csv) come from [Tokovinin 2022](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/163/161&HIP=56282) and [Sperauskas et al. 2019](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2bA/626/A31/table2&Name=HIP%2063253).
- [SDSS DR17 apVisit URLs](queries/sdss.txt) and [spectral data conventions](https://www.sdss4.org/dr17/irspec/use-radial-velocities/). [Kounkel et al. 2021](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/162/184&ID=2M04132722%2b2816247) supply the overlapping component list. The four [LAMOST MRS](https://www.lamost.org/dr9/v1.1/doc/mr-data-production-description) files use IDs 716005105 (MRS.fits), 857005105, 883505105 and 884805105 from the [LAMOST archive](https://www.lamost.org/dr9/v1.1/medspectrum/fits/716005105), replacing the final path element with the observation ID. The [ESO UVES product](https://dataportal.eso.org/dataPortal/file/ADP.2021-12-08T10:52:01.924) is ADP.2021-12-08T10:52:01.924. [UVES archive conventions](https://www.eso.org/sci/observing/phase3/data_releases/uves_echelle_v1.1.pdf). The [PHOENIX model](https://arxiv.org/abs/1303.5632) uses 4,000 K, log g = 4.5, solar metallicity, ACES-AGSS-COND-2011, with its vacuum wavelength vector. The FITS headers are preserved.

## Model checks

**Repeated search.** In each star, successive 30-day bins from the first visit are assigned cyclically to five folds. Each test fold is omitted before calibration, two-orbit fitting, ranking periods and optimizing the three best separated seeds. The catalogue periods, phases and eccentricities initialize K2. No K3 seed or grid location comes from the full-data screening result. Search from 10 days to the smaller of 1,500 days and 80% of training span using the original circular and eccentric template bank. The best converged training fit by weighted residual sum predicts the withheld observations. For the constrained fourth and sixth scan harmonics the training posterior mean is used in prediction. The error ratio is the sum of squared, uncertainty-weighted prediction errors for K3 divided by that for K2. Aggregate ratios sum the numerator and denominator separately across converged folds. The ±5% criterion is used only after fitting. Unconverged attempts remain in [blind.csv](results/blind.csv) for auditing. Overlapping training sets, incomplete period coverage and local optimization preclude interpreting the fraction of successful folds as a probability. A failed period search does not exclude every orbit at that period.

**Joint fit.** Time is in days from J2017.5. Each orbit has nonlinear period, eccentricity and mean phase, four projected sky coefficients and two RV coefficients. The initial comparison shares timing across data sets and leaves amplitudes independent. Each instrument has its own constant. The HD 188164 spectroscopic data constrain the common motion of the pair, with its 14.986-day velocity difference absorbed by one fitted mixing coefficient. Both old astrometric orbits remain in the fit. For the other three stars, the same RV quadratures apply across instruments. Known frequencies move by at most 0.35 inverse spans or 35% of frequency, whichever is smaller. The extra frequency is local to ±0.25 inverse spans, widened to ±0.43 for HD 188164. The default eccentricity ceilings are 0.97 on the existing orbits and 0.88 on the candidate.

The scan models use free third and fifth harmonics plus one of the following choices.

| Model | Additional scan terms |
|---|---|
| field | Fourth and sixth harmonics marginalized with means and robust scatter from 20 magnitude, colour and gate controls |
| free | Free fourth and sixth harmonics |
| wide | Free fourth, sixth, seventh and eighth harmonics |

Add the larger of 0.08 mas and catalogue jitter in quadrature to each Gaia positional uncertainty. Single-line RV floors are 0.20 km/s for Gaia and GJ 490 A ground RVs and 0.05 for HD 100269 ground RVs. The joint SB2 error uses a 0.45 km/s floor with approximate 0.4 and 0.6 weighting. First fit the K2 model, then inflate the Gaia uncertainty scales independently by a factor of at least one using the whitened K2 residual RMS. Freeze those scales for each comparison. The joint statistic is χ²(K2) − χ²(K3) − k ln N, where k = 9 for independent amplitudes and 7 for a physically linked candidate. N counts data rows. Positive favors adding the candidate. The parent survey used a profiled scatter statistic, so its ΔBIC values are on a different footing. A change in a particular data set's χ² after a joint refit includes the effect of changing both old orbits.

**Hipparcos.** Add the tabulated residual to the five-parameter catalogue prediction at each scan, translate to the Gaia tangent-plane reference, and propagate with a shared position, proper motion, parallax and orbital coefficients. For positive-error rows include a common 0.8 mas term per satellite orbit and frame allowances of 2 mas and 0.7 mas/yr per axis. Scale formal scan errors by 2 for HIP 63253 and 1.5 for HIP 26412 because of the special solutions. These choices are illustrative. They do not reconstruct a component-specific Hipparcos solution, repair the Java rejection records, model perspective acceleration or calibrate passband-dependent photocentres or full frame rotations. No HGCA likelihood is added. The with/without comparison is a sensitivity test.

**Physical consistency.** For HD 100269 and GJ 490 A the candidate's sky ellipse, parallax and RV describe a common three-dimensional Keplerian orbit. Test both node signs and a face-on start. The old orbits retain free coefficients. This tests assigning all candidate displacement to the monitored primary with negligible extra light. A luminous subsystem or blended RV can violate that assumption. The physical fits use no orientation prior or dynamical stability constraint. The tilt column is the acute angle from face-on. Both the geometry and the sign and scale of the line-of-sight derivative were checked numerically. The tighter tests use 0.60 for HD's candidate or 0.90 for GJ's inner orbit. The GJ free-scan K2 null exceeds 0.90, so that particular tighter comparison is omitted. A separate set of GJ runs caps the candidate itself at 0.60. Local optima and boundary fits are retained with flags. In joint and physical tables, bound indices 0–1 refer to the K2 frequencies, 2–3 to their eccentricities, 4–5 to their phases, and 6–8 to candidate frequency, eccentricity and phase.

**RV-only.** The nominated timing is fixed in these checks. Fit the offsets and the first two RV terms, add either two free quadratures, a circular signal or a single sky-aligned coefficient, and penalize by the actual number of extra coefficients. The sky coefficient has free sign. The tabulated dark amplitude uses the full screening photocentre ellipse. Group successive observations within two days per instrument. Use 6,000 group sign reversals of null residuals and leave one group out at a time. Each group has equal weight in the reported held-out RMS. The sign test is conditional on fixed elements, fitted nuisance parameters and symmetric noise. It does not account for target or period selection. The 11 ground measurements of GJ 490 A have only three residual degrees of freedom in the larger RV model.

**HD 188164.** Fit γ = v₂ + α(v₁ − v₂), together with the 648-day RV term, then compare linear, quadratic and 1,500-day alternatives. Try all pairs, deleting the first day, and absolute separations above 20 or 35 km/s. The standalone fit uses a 0.30 km/s floor. Cauchy reweighting uses 0.65 km/s. Errors on slopes come from deleting one integer-day group at a time.

## Spectra and forecasts

**V1096 Tau.** Mask bad pixels, sky and telluric absorption in each APOGEE visit, transform wavelengths with the archived velocity correction, and fit sums of positive Gaussian broadening kernels on two empirical templates. Train and test on alternate 90-pixel blocks, swapping halves. Select visits with more than 2% error reduction for three profiles versus two in both directions with both templates. This working cut is descriptive. The shared-profile fit learns widths and the side-to-central ratio from those visits, assumes equal side weights and widths, and fits the central velocity, side midpoint and unsigned split at all ten dates. Unresolved splits are model-dependent. The circular alias scan minimizes the residual of the absolute velocity difference. There is no secure orbital cycle count.

For the optical comparison fit the blue and red windows separately and together, excluding strong Hα and suspect pixels. Shift the archived UVES topocentric air wavelengths to vacuum and apply the header heliocentric correction of +12.899 km/s. LAMOST wavelengths already include the correction. Use an approximate instrumental Gaussian width, a single synthetic template, and side widths shared in each fit. Require 500 valid pixels per arm, which excludes the blue arm and joint comparison on MJD 59237. Optical improvements compare three profiles with one in sample. Treat the resulting velocity splits as diagnostics only.

**StKM 1-1369.** Reuse the field-calibrated physical solutions for the full data and five withheld intervals per architecture in the [original analysis](../../../../field-test/RESULTS.md). Reintegrate to visit times. Halving the 2+2 time step from 0.025 to 0.0125 d changes the C−A forecasts by at most 0.000021 km/s. That checks integration precision only. For four APOGEE spectra shift into the primary rest frame, intersect clean pixels, remove visit means and the primary template depth, shift and width directions. Project out the B and C light-ratio directions before testing C motion between the two models. The injection is a linear matched-filter calculation using the fitted residuals. Draw 4,000 sign vectors on 66 contiguous groups of usable pixels, with the same sign across visits per block. Recovery means the unit signal plus resampled noise exceeded the one-sided 95th percentile of the sign null. Five template choices are correlated. It is a power diagnostic conditional on the existing fits.

The ten-date design samples 16 UTC daily from 15 April to 31 July 2027. A window requires separation of C from both A and B of at least 2 km/s in all 12 fits. For every pair of one triple and one 2+2 solution, compute the norm of the predicted C−A difference after removing a constant and linear drift. Score a schedule by the smallest norm among all 36 comparisons. Choose two interior dates per window, then maximize the score after losing the worst whole window, breaking ties by nominal score. The per-visit equal independent error giving a nominal separation of three noise units is the norm divided by three. No refitting of the underlying orbits, ephemeris posterior, extraction biases, visibility, daylight, weather or Moon model enters this calculation. The earlier six-night comparison used an offset alone for optimization. Its slope and day-shift tests are recorded separately.

## Replay

From `k2a0-k3/` run `python3 verify_followup.py` to check the frozen tables. The [offline replay](../../../../README.md) works in a temporary directory and needs no spectrum downloads. It rechecks the CCD reduction, archive inventory, velocity diagnostics and cadence, then checks the joint-fit and prediction statistics against the saved fits.

For new reductions, use a clean working copy. The following commands rebuild tables in place. Keep the parent survey, original `nbody/` inputs and `field-test/` together. Begin in `k2a0-k3/` with an isolated Python environment and a C++17 compiler.

```sh
python3 -m pip install -r requirements-followup.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
bash field-test/run.sh --check
cd survey/validation/ground/deep
python3 src/verify.py
python3 src/prepare.py
```

The six-star [input tables](raw/) are included. To compare a fresh archive delivery, use `bash src/run.sh validation/ground/deep/src/epochs.py` from the side-0 survey directory after `src/double.py fetch` has retrieved `raw/sb2.parquet` as described in the [cluster instructions](../../../README.md). The new extracts go to `survey/deep6/`. Compare their identifiers, units and times to the stored extracts before using them.

### Orbital fits and prediction

From `deep/` run the following steps to refit the candidate models and repeat all 30 training-set period searches. `src/joint.py` writes `results/joint.csv` and `results/joint.json`. The subsequent scripts use [the archived π reference](results/pi/joint.csv) and its parameter vectors for comparison. Solver termination can depend on the platform and numerical libraries.

```sh
python3 src/joint.py
python3 src/external.py
python3 src/binary.py
python3 src/physical.py
python3 src/limits.py
python3 src/blind.py
```

### Optional spectral reductions

The [download manifest](queries/spectra.json) records the public URLs and SHA-256 digests for 28 files, about 63 MiB in total. The downloader verifies existing observations before use. It leaves differing files untouched and reports any missing or changed archive product. Use `--group stkm`, `--group tau` or `--group optical` for a subset. The first two groups include their empirical templates. The 41-day predictions need the integrator and saved fits set up above.

```sh
python3 src/get_spectra.py
python3 src/get_spectra.py --check-only
python3 src/spectra.py
python3 src/decompose.py
python3 src/tau.py
python3 src/optical.py
python3 src/stkm.py
```

### Cadence, figures and local reader

The following steps also work with the included reduced spectral products. The figure script writes `results/blind_summary.csv` from the individual folds. The final command builds a local `index.html` with four embedded plots, verifies the links and tables, and records local checksums. The 2027 dates compare model predictions. Check visibility and instrument assumptions for a specific observatory before scheduling.

```sh
python3 src/cadence.py
python3 src/paired.py
python3 src/checks.py
python3 src/figures.py
python3 src/publish_local.py
```

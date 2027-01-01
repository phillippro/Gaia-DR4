# Gaia DR4 mutual inclinations

[English report](Gaia_DR4_Mutual_Inclinations.pdf) · [Published curves](published_cdf.csv) · [Common fits](common_models.csv) · [Solar injections](recovery.csv) · [Earlier inner-mass study](Mass_Study.pdf)

[Stellar obliquity and inner–outer orbital tilt](../obliquity/outer-companions/mutual_inclinations/) examines a separate sample of hosts with spin–orbit measurements.

## How unusual is the Jupiter-Saturn alignment?

[**Eccentricity and mutual inclination in 82 detected pairs**](solar-system-coplanarity/eccentricity/) uses joint RV, Gaia DR4 and Hipparcos orbit constraints. It compares the Jupiter–Saturn tilt with total orbital excitation. Both angular models leave the alignment frequency uncertain at the 5% threshold. [Methods](solar-system-coplanarity/eccentricity/METHODS.md) · [Host intervals](solar-system-coplanarity/eccentricity/tables/orbit_posteriors.csv) · [Offline viewer](solar-system-coplanarity/eccentricity/output/Solar-comparison.html)

### Earlier comparisons of published distributions

The fraction of **selected giant-planet pairs** with mutual inclination at most 1.25° depends strongly on the population family. Evaluating three published curves at their central parameters gives 16.87%, 6.64% and 0.84%. These are derived values. At 15° the corresponding fractions are 77.93%, 68.27% and 70.29%. None describes the fraction of all stars with eight Solar System analogues.

Even on the same 44 hosts, the half-normal yields 5.92% and the Fisher family yields 0.75%. A double Rayleigh gives a median of 1.99% with a conditional 95% interval of 0.62% to 27.44%. Changing its width prior to log-uniform moves the median to 10.76%. There is no calibrated rarity estimate at 1.25°.

At 5 pc, 90 of 2,048 tilted injections and 91 of 2,048 coplanar controls reject the common pole. The tests use the actual schedules of eight targets and simulated Gaussian noise. They cannot establish that a solar twin at an arbitrary sky position is measurable. The joint orbit recovery is conditional on known periods, eccentricities, phases and distance.

The [Solar System coplanarity audit](solar-system-coplanarity/) compares model assumptions and outlines a joint test of the Jupiter–Saturn alignment, inner-planet inclinations and orbital tilts relative to the invariable plane.

[Does a separate cold population improve prediction?](solar-system-coplanarity/analysis/) · [中文报告](solar-system-coplanarity/analysis/REPORT_CN.md) · [Comparison figure](solar-system-coplanarity/analysis/results/comparison.png)

Across 14 constant-selection checks, neither two-Rayleigh model improved on a half-normal in leave-one-host-out prediction. The study also tests five hypothetical selection curves and examines transit multiplicity in a separate 28-host sample.

## Reproduce the Solar System analysis

Run from this directory in a fresh Python 3.10+ environment. The supplied designs suffice for all commands below. The seed is fixed by template and phase. Numerical details can vary across BLAS implementations.

```sh
python -m pip install -r requirements.txt
python solar_population.py
python solar_recovery.py
python positive_control.py
python -m unittest -v
python report.py
```

The default full run uses 128 independent rotations per template and phase. A quick run with `python solar_recovery.py --n 16` replaces the output CSVs. Rerun at full size before testing or generating the PDF. The report checks default-run counts.

### Giant-pair data

- [Handley et al.](https://arxiv.org/abs/2612.06266) (H, Tables 2 and 3), [Lammers et al.](https://arxiv.org/abs/2612.06296) (L, Figure 4) and [Kalinowski and Albrecht](https://arxiv.org/abs/2612.15394) (K, Figure 3). The tables use the v1 summaries and rounded central parameters available in December 2026.
- [giant_pairs.csv](giant_pairs.csv) contains 91 transcribed rows with median and lower and upper deviations in degrees. [overlap.csv](overlap.csv) matches aliases including 14 Her and HD 145675, GJ 849 and HIP 109388. Multiple GJ 876 rows are retained in the source table. We use b-c for H and K and the one L estimate per host. Figure labels are matched at host level, so identity of every pair in higher-multiplicity systems is not guaranteed.
- [solar_population.py](solar_population.py) fits finite two-sided likelihoods to rounded posterior quantiles with the paper's interim prior included during reconstruction. The hierarchical integral uses each likelihood once. [quantile_audit.csv](quantile_audit.csv) records the largest absolute deviation from the three cumulative probabilities per estimate. This approximation cannot recover joint posterior samples, secondary modes or survey selection.
- [common_models.csv](common_models.csv) has fractions on 0 to 1. F025, F50 and F975 are quantiles of the model CDF evaluated at 1.25°. Gaussian denotes a zero-centred normal truncated to 0–180°. Mixture denotes ordered Rayleigh scales and a uniform weight. The scale bounds are 0.1° and 60°. Only compare dlnZ values within the same sample, likelihood approximation and width prior. The KHL sequence keeps the K estimate where available, then H, then L. HLK and LKH change this priority. The common subsets contain the same 12 hosts. The audit variant drops reconstructions with cumulative errors above 0.03. The nores variant omits GJ 876, HD 82943, HD 128311 and HD 37124. The drop rows remove one host at a time.
- [published_cdf.csv](published_cdf.csv) evaluates the reference distributions directly. The last three columns use alternative fits reported by the same authors. The L single-Rayleigh width is rounded to about 10°. These curves are independent of the quantile reconstruction.

### Schedule-based injection and recovery

- [cadences.csv](cadences.csv) gives the schedule counts and DR4 source IDs. Read IDs as strings. The input data comprise 860 Hipparcos-2 abscissae, 4,782 selected Gaia CCDs grouped into 544 field-of-view transits and 931 RV times. Eight independent schedules provide distinct sampling windows. All simulated planets and white noise replace measured signals. The 0.05 mas Gaia, 2.16 mas Hipparcos and 1 m/s RV floors are assumptions. Formal errors and the scan law are held fixed across distances.
- [solar_elements.csv](solar_elements.csv) uses JPL [mean elements](https://ssd.jpl.nasa.gov/planets/approx_pos.html) at J2000 (AU and degrees) and [GM values](https://ssd.jpl.nasa.gov/astro_par.html) in km³/s². [make_design.py](make_design.py) computes two Kepler signals and an eight-planet REBOUND IAS15 injection. Each epoch is evaluated at its observation time before the nuisance fit and compression.
- [solar_design.npz](solar_design.npz) stores weighted QR factors. A key starts with the zero-based row in cadences.csv and a phase index for a 0, 7, 17 or 26 year shift. The base, noHip and floor100 blocks contain two sky-axis copies of the seven position columns. The rv block has seven velocity columns. Columns are two in-plane basis functions per giant plus three components of the eight-planet stellar trajectory. The QR factors reproduce projected inner products, allowing exact independent Gaussian-noise draws for the likelihood contrasts. They contain no measured RVs or astrometric residuals.
- [solar_recovery.py](solar_recovery.py) starts the two fits from a common geometry. It uses 40 local damped steps per fit and profiles amplitudes from 0.05 to 20 times the injected values. Recovery tests a shared orbital pole against independent ones. The 0°, 1.251865°, 10° and eight-planet injections share the same noise within each baseline experiment. Variants use the first two. The longRV variant adds a synthetic monthly series with 480 visits starting 14 yr before J2000, 0.3 m/s precision and its own offset.
- [recovery.csv](recovery.csv), [orientations.csv](orientations.csv) and [by_template.csv](by_template.csv) give distance, viewing and schedule summaries. Each row uses its own 95th percentile of even-draw null improvements as cut. The n test cases are odd draws. Columns ending in p measure null rejections. The gain and loss counts compare tilted and flat decisions under paired noise. The hit columns require absolute angular error below 1°. Median and quantile columns describe fitted angles in degrees. Bound columns count the fraction at amplitude limits.
- sep is the whitened separation of the tilted and fixed flat signals. near is the separation from a feasible refitted common-pole rival. The oracle and rival_power columns average the optimal simple-versus-simple power at a pointwise 5% false-alarm probability. These diagnostics differ from the pooled calibrated test. [positive_control.csv](positive_control.csv) validates the fitter after dividing all errors by artificial factors of 100 and 1,000.

### Rebuild the designs from an external archive

The original measurements are excluded from this repository. The optional step `python make_design.py "$ARCHIVE" "$PILOT"` requires the original file layout. Each row of `$PILOT/epoch_data_audit.csv` supplies target and source_id. The target name substitutes for HOST in these inputs.

- `$ARCHIVE/HOST/HOST_hip2.abs` has a one-line header followed by BJD, orbit ID, epoch, parallax factor, east and north scan components, residual and standard error in mas.
- `$PILOT/HOST_epoch_astrometry.xml` is a Gaia DR4 epoch VOTable for the matching source. [fetch_epochs.py](fetch_epochs.py) checks IDs and converts the selected AL measurements to transit means.
- `$PILOT/HOST_rv.csv` requires dataset, time_bjd and erv in m/s. Duplicated dataset and time pairs are removed.

Credit ESA Gaia, DPAC, Hipparcos, the original RV observers, JPL and REBOUND. The simulated schedules do not implement magnitude-dependent precision, correlated residuals, frame errors or a selection correction.

## Earlier study of inner planet mass

This separate analysis uses transiting inner planets with astrometrically constrained outer companions. The data boundary and retrieval notes below apply only to that study.
[English research note, 22 December 2026](Mass_Study.pdf) · [Host inventory](coverage.csv) · [Orbit diagnostics](orbit_screen.csv) · [Population results](hierarchy.csv)

Does the mass of the innermost transiting planet predict the angular spread of outer orbits after accounting for inner period, compact multiplicity and outer eccentricity?

**The current evidence is inconclusive.** In 22 systems with nominal inner masses, a tenfold mass increase gives a scale ratio of 0.71 (95% credible interval 0.32 to 1.43). The probability of a negative slope is 85.1%. The Bayes factor for adding the mass term is 0.83. At a 0.3 Jupiter-mass split the giant-to-small ratio is 0.82 (0.31 to 2.56) for those same 22 systems and 1.03 (0.39 to 3.38) for all 28 with six proxy classifications.

**Data boundary.** The 49-host inventory is a literature union. No new Gaia epoch time series from these targets entered this release. There are 26 conditional RV fits, ten including Hipparcos-2 IAD. Five use a published DR4 inclination, including two with Hipparcos. The population calculation uses 28 DR4-based angular summaries, with five locally fitted eccentricities. Both the measurements and the selection differ between the source papers. No correction for the selection function is included.

### Reproduce the analysis

Run from this directory with Python 3.10+ in an isolated environment.

```sh
python -m pip install -r requirements.txt
python -m unittest -v
python population.py
python mass_report.py
```

The default calculation needs only the committed tables. The tests cover geometry, normalization, ID matching, transit aggregation, repeat integration, a deliberate rejection of catalogue inputs as epochs, and recovery from **synthetic** RV, Hipparcos and Gaia data. The separate planning calculations in `inclination.py` remain available. Their F-test power estimate assumes Gaussian offsets and does not describe catalogue completeness.

### Read the results

- [hosts.csv](hosts.csv) identifies the 35 Xiao, 21 Dai and 13 Masuda systems before deduplication. [coverage.csv](coverage.csv) records DR3 IDs, 16 literature or cached DR4 associations, Hipparcos IDs, unvetted file counts and periods. Keep source IDs as strings. Raw counts can include multiple reductions or aliases. Missing files describe the local archive only.
- [orbit_screen.csv](orbit_screen.csv) gives accepted row counts, baseline in reference cycles, orbit status and conditional estimates. Count RVs in rows with a populated period for fitted totals. The 17 `screen` entries pass only coarse checks. Six have a partial reference orbit and three hit limits or convergence flags. The other 23 are unfitted. Treat Hipparcos-only angular constraints with caution when the isotropic prior dominates. The two node maxima do not establish precise node measurements.
- [constraints.csv](constraints.csv) gives one entry per adopted host. M uses the unsigned outer inclination offset in degrees with a symmetrized catalogue error. D uses the rounded minimum from a figure, assigning 0.5 degrees to labels below one degree. X adds six older systems for a separate sensitivity check. The D angular error is **assumed** to be 5 degrees, varied to 2, 10 and 15. `b_deg` is the unsigned inner departure from edge-on, set to zero when unavailable. `multi` includes a transit candidate for TIC390586021 and the compact RV architecture of HD73344. `transit_multi` is stricter. Missing masses are excluded from continuous fits. Six low-mass proxies in the 28 come from radii or upper limits.
- [conditional.csv](conditional.csv) stores relative log likelihoods on an inclination grid for pi Men and HD50554, averaged over node at fixed spectroscopic elements with the DR4 inclination constraint included. No isotropic inclination prior is included in this file. The conditional variants **replace** those hosts' literature terms.
- [hierarchy.csv](hierarchy.csv) reports medians, central 68% and 95% limits, probability of a negative coefficient, log evidence difference against the matched no-mass model, and importance-sampling effective sizes. `mass_dex` is the continuous fit, `known_mass_split` is the same-sample split and `primary` is the extended split. Rows with `alpha` use a mass power law and report the ratio per decade. The other ratios compare giant versus smaller hosts. Compare evidence only within each row, since the observed variables or sample may change between rows.
- The default scale model uses an axisymmetric von Mises-Fisher distribution and marginalizes the sky node. The prior table is on page 3 of the report. The optional source offset has standard deviation 0.7 in log scale. Eccentricity checks use nine truncated-normal quantiles with a default uncertainty of 0.1 where missing. Mass and inner inclination errors, covariance of orbital elements, stellar contamination and selection effects remain unresolved. All 11 giant hosts are singles. A mass effect among compact multis cannot be estimated directly.

### Refit from original data

The external RV and IAD files are not redistributed. Set `ARCHIVE` to an existing input root. The catalogue-assisted screening run is

```sh
mkdir -p work
python orbits.py "$ARCHIVE" --out work/screen.csv --curves work/grids.csv
python population.py --orbits work/screen.csv --curves work/grids.csv --output work/check.csv
```

The expected RV layout is `HOST/HOST_INSTRUMENT.dat` or `.vels` with one header and three leading columns (BJD, velocity in m/s, uncertainty in m/s). Reduced dates are offset by 2400000. Use HD39091 for pi Men. Hipparcos-2 files `HOST/HOST_hip2.abs` have a header then BJD, orbit number, years from epoch, parallax factor, east and north coefficients, residual and uncertainty in mas. The companion `HOST_hipgaia.hg123` supplies parallax in column six of its first data row. A HIP alias is also checked for IAD. Review the seed list and harmonic periods before extending to further hosts. Use `--without-drift` to repeat the TOI-1736 diagnostic.

The following commands separate a future epoch run from all published results.

```sh
python fetch_epochs.py work/gaia
python orbits.py "$ARCHIVE" --coverage work/gaia/resolved.csv --gaia work/gaia --no-summary --out work/epoch_fits.csv --curves work/epoch_grids.csv
python population.py --orbits work/epoch_fits.csv --curves work/epoch_grids.csv --joint-only --output work/joint.csv
```

The archive client checks the DR3 neighbourhood and requires a unique probable DR4 neighbour consistent with any pre-existing ID. Inspect the separation and identity manually before scientific use. Raw ESA CSV, XML VOTable or single-file ZIP responses can be placed under `work/gaia/raw/<DR4_ID>.<extension>` with `work/gaia/neighbours.csv` for `--offline` use. The neighbour table needs decimal-string columns dr3_source_id and source_id, probable_match and parallax in mas. Missing or ambiguous cases are flagged in resolved.csv after a successful TAP step. An incomplete batch exits nonzero. Review it before fitting. The live connection was unavailable in this run. Offline conversion was checked against a separate DR4 VOTable (53 transits, 471 accepted CCDs).

The converter averages AGIS-used AL CCDs per transit, converts barycentric TCB to TDB, and adds an illustrative 0.10 mas transit floor. The screen fits one Keplerian and independent linear nuisance terms for each astrometric mission. It does not yet use long-baseline absolute proper motions. `--joint-only` requires both mass classes, actual measurements in all three channels, a passed screen, metadata and a grid for every included host. It rejects the bundled catalogue-only data. The fitting code needs an RV period seed. Targets without RVs require a separate astrometry-only analysis. A final study needs calibration covariance, full orbital posteriors and injection-recovery selection tests.

### Input references

- [Xiao et al. 2026](https://doi.org/10.3847/2041-8213/aea15e), Tables A1 and E1. The original projected-width comparison used 19 hosts.
- [Masuda](https://arxiv.org/abs/2612.07913), Tables 1 and 2. Use DR4 angles, with literature eccentricities where available. [Dai, Wang and Li](https://arxiv.org/abs/2612.10883), Figure 1. Prefer M for six overlaps except in explicit sensitivity tests.
- Periods and IDs use an archived [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/) snapshot and Hipparcos crossmatches. Nominal inner masses and transit inclinations use [exoplanet.eu](https://exoplanet.eu/) entries from February 2024 where available. TOI-2295 and TOI-2537 use NASA Science and [Heidari et al.](https://www.aanda.org/articles/aa/pdf/2025/02/aa51519-24.pdf).
- Additional mass measurements in Earth units are 6.26 for [WASP-132 c](https://arxiv.org/abs/2406.15986), 28.1 for [TOI-1533 b](https://arxiv.org/abs/2606.30799) and 9.8 for [TOI-756 b](https://arxiv.org/abs/2510.14927), converted with 317.828 Earth masses per Jupiter mass. The outer DR4 signal for TOI-756 is distinct in period from the known 150-day planet. Its uncertain identification is tested in `mass_drop_ambiguous`. The 19-host preliminary run before these additions is `mass_legacy19`.
- Credit [ESA Gaia](https://www.cosmos.esa.int/web/gaia), [DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium), Hipparcos, the underlying RV observers, NASA and CDS when using the measurements. The CSV products are exploratory diagnostics.

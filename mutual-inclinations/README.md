# Gaia DR4 mutual inclinations

[English research note, 22 December 2026](Gaia_DR4_Mutual_Inclinations.pdf) · [Host inventory](coverage.csv) · [Orbit diagnostics](orbit_screen.csv) · [Population results](hierarchy.csv)

Does the mass of the innermost transiting planet predict the angular spread of outer orbits after accounting for inner period, compact multiplicity and outer eccentricity?

**The current evidence is inconclusive.** In 22 systems with nominal inner masses, a tenfold mass increase gives a scale ratio of 0.71 (95% credible interval 0.32 to 1.43). The probability of a negative slope is 85.1%. The Bayes factor for adding the mass term is 0.83. At a 0.3 Jupiter-mass split the giant-to-small ratio is 0.82 (0.31 to 2.56) for those same 22 systems and 1.03 (0.39 to 3.38) for all 28 with six proxy classifications.

**Data boundary.** The 49-host inventory is a literature union. No new Gaia epoch time series from these targets entered this release. There are 26 conditional RV fits, ten including Hipparcos-2 IAD. Five use a published DR4 inclination, including two with Hipparcos. The population calculation uses 28 DR4-based angular summaries, with five locally fitted eccentricities. Both the measurements and the selection differ between the source papers. No correction for the selection function is included.

## Reproduce the analysis

Run from this directory with Python 3.10+ in an isolated environment.

```sh
python -m pip install -r requirements.txt
python -m unittest -v
python population.py
python report.py
```

The default calculation needs only the committed tables. The tests cover geometry, normalization, ID matching, transit aggregation, repeat integration, a deliberate rejection of catalogue inputs as epochs, and recovery from **synthetic** RV, Hipparcos and Gaia data. The separate planning calculations in `inclination.py` remain available. Their F-test power estimate assumes Gaussian offsets and does not describe catalogue completeness.

## Read the results

- [hosts.csv](hosts.csv) identifies the 35 Xiao, 21 Dai and 13 Masuda systems before deduplication. [coverage.csv](coverage.csv) records DR3 IDs, 16 literature or cached DR4 associations, Hipparcos IDs, unvetted file counts and periods. Keep source IDs as strings. Raw counts can include multiple reductions or aliases. Missing files describe the local archive only.
- [orbit_screen.csv](orbit_screen.csv) gives accepted row counts, baseline in reference cycles, orbit status and conditional estimates. Count RVs in rows with a populated period for fitted totals. The 17 `screen` entries pass only coarse checks. Six have a partial reference orbit and three hit limits or convergence flags. The other 23 are unfitted. Treat Hipparcos-only angular constraints with caution when the isotropic prior dominates. The two node maxima do not establish precise node measurements.
- [constraints.csv](constraints.csv) gives one entry per adopted host. M uses the unsigned outer inclination offset in degrees with a symmetrized catalogue error. D uses the rounded minimum from a figure, assigning 0.5 degrees to labels below one degree. X adds six older systems for a separate sensitivity check. The D angular error is **assumed** to be 5 degrees, varied to 2, 10 and 15. `b_deg` is the unsigned inner departure from edge-on, set to zero when unavailable. `multi` includes a transit candidate for TIC390586021 and the compact RV architecture of HD73344. `transit_multi` is stricter. Missing masses are excluded from continuous fits. Six low-mass proxies in the 28 come from radii or upper limits.
- [conditional.csv](conditional.csv) stores relative log likelihoods on an inclination grid for pi Men and HD50554, averaged over node at fixed spectroscopic elements with the DR4 inclination constraint included. No isotropic inclination prior is included in this file. The conditional variants **replace** those hosts' literature terms.
- [hierarchy.csv](hierarchy.csv) reports medians, central 68% and 95% limits, probability of a negative coefficient, log evidence difference against the matched no-mass model, and importance-sampling effective sizes. `mass_dex` is the continuous fit, `known_mass_split` is the same-sample split and `primary` is the extended split. Rows with `alpha` use a mass power law and report the ratio per decade. The other ratios compare giant versus smaller hosts. Compare evidence only within each row, since the observed variables or sample may change between rows.
- The default scale model uses an axisymmetric von Mises-Fisher distribution and marginalizes the sky node. The prior table is on page 3 of the report. The optional source offset has standard deviation 0.7 in log scale. Eccentricity checks use nine truncated-normal quantiles with a default uncertainty of 0.1 where missing. Mass and inner inclination errors, covariance of orbital elements, stellar contamination and selection effects remain unresolved. All 11 giant hosts are singles. A mass effect among compact multis cannot be estimated directly.

## Refit from original data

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

## Input references

- [Xiao et al. 2026](https://doi.org/10.3847/2041-8213/aea15e), Tables A1 and E1. The original projected-width comparison used 19 hosts.
- [Masuda](https://arxiv.org/abs/2612.07913), Tables 1 and 2. Use DR4 angles, with literature eccentricities where available. [Dai, Wang and Li](https://arxiv.org/abs/2612.10883), Figure 1. Prefer M for six overlaps except in explicit sensitivity tests.
- Periods and IDs use an archived [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/) snapshot and Hipparcos crossmatches. Nominal inner masses and transit inclinations use [exoplanet.eu](https://exoplanet.eu/) entries from February 2024 where available. TOI-2295 and TOI-2537 use NASA Science and [Heidari et al.](https://www.aanda.org/articles/aa/pdf/2025/02/aa51519-24.pdf).
- Additional mass measurements in Earth units are 6.26 for [WASP-132 c](https://arxiv.org/abs/2406.15986), 28.1 for [TOI-1533 b](https://arxiv.org/abs/2606.30799) and 9.8 for [TOI-756 b](https://arxiv.org/abs/2510.14927), converted with 317.828 Earth masses per Jupiter mass. The outer DR4 signal for TOI-756 is distinct in period from the known 150-day planet. Its uncertain identification is tested in `mass_drop_ambiguous`. The 19-host preliminary run before these additions is `mass_legacy19`.
- Credit [ESA Gaia](https://www.cosmos.esa.int/web/gaia), [DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium), Hipparcos, the underlying RV observers, NASA and CDS when using the measurements. The CSV products are exploratory diagnostics.

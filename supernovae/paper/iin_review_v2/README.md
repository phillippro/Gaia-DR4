# How Fast Can a Dust Echo Brighten?

**SN 2015da and SN 2017hcc · Discussion draft v2 · 29 December 2026**

[Read the Letter](output/pdf/SN2015da_SN2017hcc_ApJL_review_v2.pdf) · [Download the LaTeX project](output/pdf/SN2015da_SN2017hcc_v2_source.zip) · [Edit the manuscript](main.tex) · [Input provenance](sources.csv)

The previous combined Letter is preserved in the sibling directory iin_combined. This version associates simultaneous Gaia RP line measurements with the decline in G and tests the interpretation of delayed infrared emission. The byline is reserved for author agreement.

## Principal findings

- **Gaia measures the fading of the line and the rest of the band on the same transits.** In SN 2015da the Hα blend accounts for 11.7% of the interpolated G decline from days 245 to 610. Changing its template gives 10.5–14.8%. Comparing the two real visits bracketing the first date with day 612 gives 9.8% and 19.2% over the corresponding intervals. The light left after subtraction includes other lines, continuum and host light. Using interpolated line luminosities from Tartaglia et al. gives 16.2%. SN 2017hcc lacks RP coverage near day 245.
- **During the infrared rise** (days 351–518), the paired Gaia visits give a blend share of 12.2 ± 3.8% of the G decline. The blend retains 61 ± 10% and the rest of G retains 36 ± 2%. See the reference template, rise interval, in [partition.csv](results/partition.csv). These formal errors exclude cadence and shared calibration effects.
- **A simple growing screen fails the color test.** Both events became bluer. A fixed intrinsic spectrum following an n = 7 interaction law would redden as additional foreground dust accounts for the g decline. Spectral evolution, patchy obscuration and dust formation remain possible.
- **Delayed light has timing and color constraints.** If every shell fades locally after d, complete spherical shells give F(b) ≤ F(a)(b−d)/(a−d). At d = 150 days the SN 2015da W1 rise exceeds this ceiling at central fluxes. A second inequality uses the maximum W1/W2 ratio of grains far enough away to respond after a delay exceeding a−d. It permits arbitrary angular structure under the stated heating and temperature assumptions. Calibration and date selection affect both tests.
- **Compact emission has an independent area limit.** At 53.2 Mpc, 2300 km/s and 1800 K, the inner disk supplies at most 45% of day-518 W2. At 34.8 Mpc, enforcing the observed W1 flux as well gives an 88% grey ceiling. Under the fully grey, two-component hypothesis the necessary W1 bounds overlap at 40–53% at 53.2 Mpc. That overlap is conditional on central measurements and model choices. It has no probability interpretation. Non-grey grains can remove the lower requirement.

- **Different dust configurations reproduce the same light curves.** We tested 60 combinations of geometry, composition, heating history, component strength, grid and photometric reduction. Two illustrative non-grey echoes fit all 38 forced fluxes in SN 2015da, one with no compact emission and the other with a prescribed 40% of the observed day-518 W1 flux in compact emission. These tests demonstrate the limits of a two-band interpretation.

## Running the analysis

**Quick check.** After extracting the archive, run `python -B verify.py` from this directory with a standard Python 3 interpreter. This verifies the line contribution starting from the individual RP fits, reconstructs the NEOWISE covariance and checks the 60 model summaries and 14 graphite optimizations against the supplied tables. It takes a few seconds and requires no third-party packages.

**Full rebuild.** Use Python 3.12 and the packages listed in `requirements.txt`. The numbers and figures can be generated offline from the included measurements and response matrices. Building the Letter also needs pdfLaTeX and standard TeX packages. The AASTeX 7.0.2 class is included. From this directory, run the following commands as needed.

```sh
python -B check.py
python -B reproduce.py --analysis-only
python -B reproduce.py
```

The first command checks inputs, the second runs the analysis and figures, and the third also checks the numerical results and produces the PDF. Keep assertions enabled. Run `python -B build.py` to compile the manuscript alone with the included figures. The compiler checks its log after three passes. Local caches stay under `tmp/`.

The manifest `SHA256SUMS` records the exact distributed files. Verify it on a fresh extraction with `shasum -a 256 -c SHA256SUMS` before regenerating files. Derivatives can vary at the final printed digits, in choices between equivalent optimizers, in document timestamps or in font rendering.

## Data and methods

The order throughout is SN 2015da, SN 2017hcc. Times are rest-frame days from (MJD 57030.445, z = 0.0067) and (MJD 58027.4, z = 0.0168). Luminosity distances are 53.2 and 72.9 Mpc, with 34.8 Mpc tested separately for SN 2015da. Keep Gaia IDs as integers or strings. `inventory.csv` documents the 25 input tables inherited from the joint analysis. `sources.csv` gives all 64 inputs with SHA-256 hashes, original locations relative to the paper directory or archive links. Product paths and terms of use belong to the credited archives.

| Calculation | Code | Key outputs under `results/` |
| --- | --- | --- |
| Gaia detector-level measurements | `measure.py`, `line_response.py` | `rp_absolute.csv`, `window_fluxes.csv`, `line_changes.csv`, `G_share.csv`, `line_recovery.csv` |
| Paired G and RP subtraction | `partition.py`, `audit.py` | `partition.csv`, `paired_rp_visits.csv`, `paired_endpoints.csv` |
| Ground-based comparisons | `measure.py`, `ground.py`, `crosscheck.py` | `ground_windows.csv`, `ground_pairs.csv`, `ground_epoch_check.csv`, `ground_partition.csv`, `ground_hcc.csv`, `ESO_sources.csv` |
| MUSE extraction and sky registration | `muse.py`, `register.py` | `MUSE_alignment.csv`, `MUSE_registration.csv`, `MUSE_apertures.csv`, `MUSE_injection.csv` |
| Color and energy comparisons | `optical.py`, `colour_check.py` | `screen.csv`, `gi_epochs.csv`, `colour_hosts.csv`, `luminosity_scales.csv` |
| Temperature, size, grain and CO sensitivity | `thermal.py` | `radii.csv`, `compact_limits.csv`, `grain_limits.csv`, `sublimation.csv`, `thermal_uncertainty.csv` |
| Shell timing and central component bounds | `mixture.py` | `mixed_bounds.csv`, `mixed_errors.csv`, `echo_tests.csv`, `mixtures.csv` |
| Color of delayed light and date selection | `delays.py` | `echo_colour.csv`, `selection.csv`, `echo_colour_errors.csv`, `echo_colour_pairs.csv` |
| Late flux fits with correlated errors | `late.py` | `late_replay.csv` |
| Forward models and independent checks | `examples.py`, `examples_audit.py` | `example_models.csv`, `example_curves.csv`, `example_components.csv`, `example_reintegration.csv` |
| Mass of pre-existing graphite | `mass_budget.py` | `echo_mass_plotted.csv`, `echo_mass_grid.csv`, `echo_mass_components.csv` |
| Figures and manuscript | `figures.py`, `build.py` | Three vector figures under `figures/` and the Letter in `output/pdf/` |

### Interpreting the tables

**Gaia.** We include the four archive VOTables, the original retrieval hashes, cached per-transit response matrices, spline and line coefficients and a GaiaXPy response operator. Check `data/gaia_sources.json` for ESA URLs and the hash of the calibration library. Regenerating the matrices from the full calibration library is a separate upstream reduction. `audit.py` checks the native G VOTables, the response input and library hashes and all 1120 line fits in ten templates. `F14` is observed flux in units of 10⁻¹⁴ erg s⁻¹ cm⁻². `L41` uses the stated extinction and distance in units of 10⁴¹ erg s⁻¹. `Q` divides F14 by the G rate in thousands of electrons per second. `G_share.csv` reports a projected line fraction using GaiaXPy, with the flat-flux filter conversion as a separate consistency check. There are 112 reference RP transits, 39 in the comparison windows. Multiple CCD samples in a transit share an observation.

**External spectroscopy.** The SN 2015da check uses Table 5 of [Tartaglia et al. (2020)](https://doi.org/10.1051/0004-6361/201936553), adopting the luminosity units of their Figure 14 and recomputing rest days from JD. For the 29 RP transits paired to their nearest spectrum within 15 rest days, we group by 12 distinct ground epochs before summarizing the ratio. The day-518 pair differs by a factor of 4.2. Interpolating the published ground luminosities at days 245 and 610 with the same distance, extinction and count conversion gives a separate estimate of the line contribution. The alternatives in `ground_partition.csv` vary the bracketing spectra. Eight NTT/EFOSC2 spectra of SN 2017hcc within 15 rest days of RP are included with both the native and rescaled fluxes. The grism 11 and 16 spectra use r and i photometry from [Moran et al. (2023)](https://doi.org/10.1051/0004-6361/202244565). They represent four groups of observations. Large scale factors and sparse photometric coverage limit their precision. ESO programs 199.D-0143(H), 1103.D-0328(B).

**MUSE.** ESO program 0103.D-0440(A), cube ADP.2019-08-20T14:23:58.078. `data/MUSE_58692.fits` is the ESO SODA cutout over 6260–7080 Å and a radius of 0.0014 degrees around the catalog position. White-light image ADP.2019-08-20T14:23:58.079 shares its sky coordinates. The six interior [PS1 DR1](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/II/349?format=html&tex=true) objects more than 12 arcsec from the SN with measured i and both coordinates within 27 arcsec of the target set a median translation. One is diffuse. Dropping any one leaves a registration residual below 0.15 arcsec. This is an instrumental registration check. `MUSE_apertures.csv` uses the broad-emission centroid for the science measurement. The unregistered catalog aperture is a diagnostic. The cube’s diagonal variance excludes spatial covariance and calibration errors. `MUSE_spectrum.csv` flux densities are in 10⁻²⁰ erg s⁻¹ cm⁻² Å⁻¹.

**Photometry.** `matched_bands.csv` uses the forced W1 dates. `luminosity_scales.csv` reports erg s⁻¹. Table 1 uses the `aperture` rows without extinction correction. The additional rows change the optical gri integration only. The G quantities use total flux and the extinction test uses the printed pivot wavelengths from the SVO filter profiles. In `screen.csv` select days 245 and 610, the wind law and RV = 3.1. The nearest-color calculation is independent of time interpolation. In the host calculation, the late photometry provides a scale for residual contamination under a common-background assumption.

**Infrared.** The package starts from NEOWISE-R visit photometry with scan noise vectors, the frame manifest and the 60 reduction variants. It does not contain all input image pixels. The paired published data and the forced photometry share exposures. Published dates and fluxes are used for absolute day-518 limits. We retain the original catalog entry at MJD 58225.2 in the source table and exclude it in the fits because it has no matching image visit. In the simulation the additional visit-floor and band-wide calibration terms are in magnitudes. The selection test is conditional on the specified dust model, target and onset. It replays the centered Gaussian maximum with an independent seed. The earlier and replayed W1 exceedance frequencies agree within Monte Carlo sampling noise.

**Dust.** WISE flux densities are catalog mJy relative to CALSPEC Vega. `R16` denotes 10¹⁶ cm, `L43` denotes 10⁴³ erg s⁻¹. The grain data are [Draine’s tabulated absorption efficiencies](https://www.astro.princeton.edu/~draine/dust/dust.diel.html). `extra_W2` is a trial fraction in a hypothetical additional component. A temperature above the cap diagnoses tension with the model. The unconstrained Planck capacity can exceed unity. A physical fraction cannot. The examples in `mixtures.csv` check only the timing and area inequalities, with no color condition on the echo. The stronger `echo_colour.csv` treats the delayed color explicitly and the grey compact lower bound applies only to the stated two-component grey test. Appendices A–D of the Letter describe the remaining assumptions.

### Two ways to produce the same infrared rise

The two illustrative solutions are runs 36 and 40 in `results/example_models.csv`. Both use the aperture fluxes at 19 NEOWISE visits at 53.2 Mpc. They are deliberately flexible examples. In run 40 we prescribe the day-518 compact signal as 40% of the **measured** W1 flux. The `W1_share` and `W2_share` columns refer to shares of the **predicted** flux. `W1_target` and `W1_share` can therefore differ. Runs using the six matched pairs from the literature share frames with the forced measurements.

- The illuminating source rises linearly from zero to 6.2 × 10⁴³ erg s⁻¹ on day 30 or 100, then declines linearly to the day-150 normalization in [Tartaglia et al.](https://doi.org/10.1051/0004-6361/201936553). From days 150 to 290 the trial luminosity is 9.59 × 10⁴⁹ × (t/s)^(-0.92) erg s⁻¹. The continuous slope thereafter is −3.98 in log space. We extrapolate this envelope to test possible histories. A fixed 10,000 K spectrum sets the grain heating.
- An echo cell covers one interval in the cosine of the angle to the line of sight at a particular radius. Its delay is uniform between `lo` and `hi` in rest days. We sample 48 or 64 logarithmically spaced radii between 15 and 2900 light-days. We allow grey grains and graphite and silicate grains of 0.01, 0.1 and 1 μm. A grain must survive the peak with ceilings of 1800 K for grey grains and graphite, 1500 K for silicates. We integrate the delayed, optically thin emission through the WISE responses. For each of N = 1, 12 or 24 equally sized sectors, the sum of the intercepted fractions is at most 0.30/N. N = 1 gives complete shells.
- The illustrative compact source contributes zero at the first two measured dates. It reaches 1800 K on the third date b, at radius 2300 km s⁻¹ × b. Its projected area fraction stays fixed, and the temperature evolves as 1800 [L(t)/L(b) × (b/t)²]^(1/4) K. Its bolometric share plus the total pre-existing interception is below unity. We neglect mutual shadowing, self-absorption, dust evolution in the echo and heating by reradiated light. The compact prescription tests an allowed emitting area without inferring when dust actually formed.
- We minimize the largest absolute residual in units of each marginal error, including the additional 0.05 mag visit term. We then minimize echo interception within 0.98 of each error, reserving 0.02 for independent integration. If this is infeasible we keep the best achievable tolerance plus 10⁻⁵. `minimax` gives the first optimum, `maxdev` the largest residual of the retained example. We check both linear programs for primal and dual feasibility and a small duality gap. The examples use many adjustable cells. They have no model probabilities and do not account for correlations in a likelihood. Appendix C treats the dependence between measurements in the tests across dates.
- `examples_audit.py` recomputes the 36 fits that allow all grain types and multiple sectors. It changes integration from log wavelength to dimensionless photon energy, uses a finer temperature grid and integrates at 0.125-day steps instead of 0.5 day. It reconstructs the compact flux from the emitting area and luminosity fraction. It checks the material temperatures, power constraints and maximum change in units of the measurement errors, and verifies every 24-sector case with grain mixtures against every flux.

For a check on correlated measurement errors, `verify.py` uses Cholesky factorization of each band's visit covariance. For runs 36 and 40 the full squared residual norms are 35.07 and 34.46 over the 38 fluxes. Diagonal covariance gives 33.01 and 32.51. These are descriptive checks at the retained solutions, which were selected using marginal errors. Neither the number of active cells nor 38 is an appropriate number of degrees of freedom for a goodness-of-fit test.

### How much graphite is needed?

This check concerns **pre-existing** graphite. It assigns no mass to the compact component. Runs 36 and 40 select only graphite from the full library. They minimize echo interception subject to residual tolerances. They contain 1.124 and 1.122 solar masses of graphite, mostly in 1 μm grains. Distances from the source run from 0.29 or 0.36 pc out to 2.43 pc. Such dust could be interstellar. We cannot associate the entire budget with a progenitor wind.

For spherical grains at radius r, with size s and solid density ρ, the source-averaged opacity is 3⟨Qabs⟩/(4ρs). Multiply the intercepted fraction by 4πr² and divide by this opacity to obtain the optically thin mass. We assume 2.2 g cm⁻³ for graphite, a value also used in [A&A 648, A87, p. 5](https://www.aanda.org/articles/aa/pdf/2021/04/aa40033-20.pdf#page=5). The mass scales linearly with that choice. The script checks this conversion against the number of grains and an independent quadrature.

In a separate linear program, `mass_budget.py` minimizes total graphite mass with the same 24 sectors, a 10,000 K heating spectrum and no extra W2 source. The table reports solar masses at 53.2 Mpc for 48 radii and a day-30 peak. Each row is a new optimization using the indicated prefix of the 19 forced visits. The tolerance applies to each marginal flux error. We reserve 0.02 of an error for numerical integration in the near-one-error case.

| Visits | Last day | Tolerance | Echo alone | Compact W1 target of 40% |
| ---: | ---: | ---: | ---: | ---: |
| 7 | 1236 | 0.98 | 0.0133 | 0.0120 |
| 12 | 2166 | 0.98 | 0.0490 | 0.0475 |
| 15 | 2686 | 0.98 | 0.0733 | 0.0718 |
| 19 | 3412 | 0.98 | 1.1054 | 1.1039 |
| 19 | 3412 | 2.00 | 0.0556 | 0.0543 |

Replacing 48 with 64 radii gives 1.010 and 1.008 solar masses at the tighter tolerance over all visits. Moving the heating peak to day 100 at 48 radii gives 1.231 and 1.230. These numbers are **conditional minima on discrete graphite grids**. The change when the last four visits enter the fit, and the effect of relaxing the tolerance, limit their physical interpretation. We infer neither a measured mass nor a confidence bound. The echoes assume an extrapolated driving light curve, fixed grains and negligible shadowing. Additional late heating, CO emission or a different grain distribution could alter the mass substantially.

All observations, software, calibration data and catalog material retain their original credits and terms. See `references.tex` and the acknowledgments. No author identities, sign-off or external submission are implied.

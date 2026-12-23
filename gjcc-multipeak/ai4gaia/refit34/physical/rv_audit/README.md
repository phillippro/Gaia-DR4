# External checks on the two priority candidates

Run each Python script from this folder with requests, NumPy, pandas and SciPy. Online public responses are cached under raw/. VizieR and TAP can be slow or temporarily unavailable. The small result tables are included for offline use. The three scripts do not enter each other's results into any likelihood.

## Host masses and prior reports

Run `python stellar_check.py`. The 4 arcsec VizieR queries use the two DR4 coordinates. Check the returned Gaia identifiers as decimal strings.

- [Warfield et al. 2024, APO-K2 II](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/167/208/table1), record 3386, matches 3675257498632709248 by exact Gaia EDR3 identifier and APOGEE 2M12435260-0831484 at 0.7 arcsec. EPIC 228758894 is a red giant with seismic frequencies 146.0 and 12.51 microhertz (peak and large separation), mass 1.10 ± 0.05 solar and radius 5.05 ± 0.07 solar. These are catalogue estimates. Unresolved companions and seismic scaling systematics could broaden their errors. APO-K2 I uses the same data. [Birko et al. 2019](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/158/155/table6) already flagged the matching RAVE source as a spectroscopic binary candidate. This reuses RAVE and Gaia.
- For 1956818887114347904, [de Laverny et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/711/A54/table1) give 0.893 ± 0.225 solar masses. [SHBoost](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=V/160/shboost) gives 1.115. These use Gaia DR3. Use as sensitivity checks only.

## Repeated spectra

Run `python archive_checks.py`. SDSS APOGEE DR12–17 plus DR20 represent the same four visits for the first target. RAVE DR5 and DR6 represent the same five visits. Compare arithmetic means and sample dispersions in km/s across versions. Never concatenate releases. The SDSS DR20 square has half-width 0.001 degrees. LAMOST DR12 v0 low and medium resolution searches use 0.0014 degree cones. The ESO ObsCore test uses a 0.003 degree half-width on centres, which can miss off-centre fibres. No new independent measurements were identified in these checks.

## Instrumental offsets

Run `python field_calibration.py`. Match APOGEE DR17 plate 5627 and RAVE DR6 field 1239m08 at the actual target visits to comparison stars in a 5 degree cone around (190, −8) degrees. The DR3 screen requires RUWE below 1.4, at least five RV transits, RV error below 1 km/s and variability p above 0.05. Match DR4 within 0.5 arcsec after propagating DR3 positions. Require DR4 RUWE below 1.4 and RV error below 1 km/s. Match ground positions within 1 arcsec of propagated J2000 positions. Exclude the target.

Offsets are ground minus Gaia RV in km/s. Report the median of one median per star, scaled median absolute deviation and an illustrative error on the median. Ground minus DR4 gives +0.009 (62 stars, scatter 0.353) for APOGEE and −0.329 (41 stars, scatter 0.641) for RAVE. These samples contain real binaries. Differences across dates, target spectra and release versions justify broad offset priors. Do not use the small formal error of a field mean as a prior width for one star.

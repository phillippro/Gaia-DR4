# Velocity checks for the 34 period-boundary targets

The fit inputs are **both** [rv_epochs.csv](rv_epochs.csv) and [rv_rave.csv](rv_rave.csv). Concatenate the 698 and 6 rows once. There are 704 distinct measurements of 23 stars. Twenty-two have repeated RVs. The single LAMOST epoch of 972786972737597696 cannot constrain a slope with a free offset. Eleven stars have no accepted epochs in the searched catalogues. The [coverage table](rv_coverage.csv) tracks all 34. Keep source IDs as int64 or strings and region codes as strings.

## Data sources and quality cuts

- [Gaia DR4 RVS](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html) supplied 1,482 single-line entries by exact source ID, including metadata-only transits. We kept 678 valid finite measurements with positive error and no emission or suspected SB2 flag, then removed 11 with RV outlier status 1, 4, 5, 6, 9, 11, 13 or 15. The remaining 667 velocities cover 22 stars. The [full audit](rv_rvs_audit.csv) includes rejected rows. The DR4 all_source_rvs table lists no positive double-lined fractions among these 34 stars, with 10 values missing. The median or systemic RV, catalogue trend and individual transits are dependent.
- [SDSS DR17](https://skyserver.sdss.org/dr17/) apogeeVisit provided 13 visits on three stars. We searched coordinate boxes of half-width 0.004° in RA and 0.002° in Dec, then required separation below 1 arcsec, S/N above 10, positive vrelerr and a finite plausible vhelio. Six visits have persistence warnings (STARFLAG 512 or 1024), the other seven have zero flags. The [DR20](https://skyserver.sdss.org/dr20/) Milky Way Mapper APOGEE query reproduced the same 13 visits using Gaia DR3 IDs. Only DR17 enters the fit. MWM BOSS added 13 epochs for 1261146777727192704 using XCSAO, separation below 1 arcsec, zero zwarning_flags, S/N above 10 and correlation R above 6.
- [LAMOST DR11](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/162) supplied three MRS RVbr1 coadds with fRVbr zero and two LRS LASP RVs. We searched 5 arcsec, required separation at most 1 arcsec and the same stored Gaia DR3 number, and kept one row per observation. MRS arms and subexposures are not counted twice. Each measurement belongs to a different star. See the [SDSS and LAMOST audit](rv_ground_audit.csv).
- [RAVE DR6](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=III/283/ravedr6) added five 2009 visits of 3675257498632709248 and one 2004 visit of 4882168460137571584, requiring separation below 1 arcsec, correlation R and S/N both above 20, and positive HRV error. See the [RAVE audit](rv_rave_audit.csv). The only [GALAH+ DR3](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/MNRAS/506/150/spect) match, 3675159676456863616, had Flagsp 256 and was excluded. Both surveys used 5 arcsec cones. These checks do not cover every spectroscopic archive or every release.

Dates use barycentric JD in TCB. Gaia obs_time_rv already includes light travel time, so only 2,455,197.5 days are added. Ground dates approximate the observation midpoint at the geocentre using Astropy. APOGEE uses the DR17 JD as UTC. BOSS uses the midpoint of tai_beg and tai_end in TAI seconds since MJD zero. RAVE uses the midpoint of UTC start and stop. LAMOST uses the middle of the listed MJD with up to half a day of uncertainty. This timing convention is intended for long periods. Velocities and formal errors are in km/s and retain native survey zero points. Account for instrument offsets and excess scatter before combining them, especially for APOGEE. Geometrical matches can fail for crowded or rapidly moving sources.

## Velocity-only checks

[Robust slopes](rv_trends.csv) compare a line to a constant with Student-t errors, four degrees of freedom and an illustrative 0.5 km/s floor added in quadrature. The final columns show the slope range with one 365.25-day block removed in turn. Blocks start at JD 2457388.5 plus integer years. Fit gains are twice the change in log likelihood. This is an internal diagnostic using the same RVS observations as the joint fit.

[Comparison stars](rv_controls.csv) come from the first Parquet row group of each of the two leading targets' sky regions. We exclude all 34 targets, require at least four years of coverage, and match count and median formal uncertainty within a factor of two. Both comparison samples have median slopes below 0.021 km/s/yr, far smaller than the two target slopes near +0.815 km/s/yr. In region 31211, 24/1,022 controls match or exceed both the absolute slope and likelihood gain of 1956818887114347904. In region 612, 17/1,241 do so for 3675257498632709248. The field populations include real binaries. These rates describe the field and cannot be used as false-alarm probabilities. This test addresses a shared drift across the region. It cannot exclude source-specific systematics.

## Reproduction

From this directory use Python 3.12 with NumPy, pandas, Astropy, PyArrow and requests. To run the trend check offline copy rv_epochs.csv and rv_trends.py into a new working directory and run the latter. To re-query the archives, start with a fresh directory as shown below. The download needs HTTP byte-range support and enough temporary space for sparse Parquet files. Public services can change and the preparation asserts the original counts to flag drift.

```bash
mkdir -p replay
cp rv_hosts.csv replay/
cd replay
python -B ../rv_download.py
python -B ../rv_prepare.py
python -B ../rv_trends.py
python -B ../rv_controls.py
python -B ../localcheck.py
```

Credit ESA/Gaia/DPAC, SDSS and the APOGEE and BOSS teams, LAMOST, RAVE, GALAH, and CDS/VizieR. Positions and mean velocities in rv_hosts.csv are drawn from the original GJCC v0.6 pilot field selection. No mean velocity is appended as an extra epoch.

[Local residual test](localcheck.csv). For each target transit, subtract the median of control-star residuals within 0.02 days on either side. Subtract each control star’s own median RV first. All 96 transits across the two leading sources have at least five control measurements. This is a sensitivity test on the same spectra.

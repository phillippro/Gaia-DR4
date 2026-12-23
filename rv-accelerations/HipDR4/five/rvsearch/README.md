# Additional RV measurements for five HipDR4 targets

The 2026-12-23 archive search returned **nine usable published velocities for two stars**. [extra_rv.csv](extra_rv.csv) preserves the original instrument values from [Soubiran et al. (2018), VizieR J/A+A/616/A7, rvstdmes](https://doi.org/10.26093/cds/vizier.36160007). HIP identifiers and positions agree within 1 arcsec. The velocities and their formal errors are in km/s. Dates are the published integer JD values plus 2,400,000, with about a day of time resolution. The data are suitable for a long-period analysis. The catalogue mean combines these measurements and would double-count them.

| HIP | ELODIE K0 | SOPHIE G2 | Comment |
| --- | ---: | ---: | --- |
| 62350 | 1 | 4 | Three SOPHIE dates in 2009 and one in 2017 |
| 70253 | 1 | 3 | Three SOPHIE dates span 33 days in 2012 |
| 46754, 72933, 89558 | 0 | 0 | No entries for these stars in this catalogue |

## Calibration

See [offsets.csv](offsets.csv) for the sensitivity tests. From the 4,813 stars and 71,225 observations in the standard-star catalogue, exclude the targets and retain the G2 mask on SOPHIE and K0 on ELODIE. For each star and instrument era take the median RV. Compare these medians for stars observed in both eras, giving each star equal weight. The sign in the table is first minus second. The scaled MAD measures star-to-star scatter including variability and measurement error. It can inform a sensitivity test for a new target. It is much larger than the formal uncertainty on the mean offset.

At Johnson B−V 0.55–0.75 and a [SOPHIE split at JD 2455730](https://arxiv.org/abs/1311.5271) the median differences and 1.4826 MAD in m/s are

| First | Second | Stars | Median | Scaled MAD |
| --- | --- | ---: | ---: | ---: |
| SOPHIE post | SOPHIE pre | 417 | 8.0 | 25.2 |
| ELODIE | SOPHIE pre | 473 | −58.0 | 43.7 |
| ELODIE | SOPHIE post | 501 | −62.0 | 47.4 |

Only two independent offsets are needed for three eras. The third pair is a cross-check. The [published colour law](https://arxiv.org/abs/1804.09370) predicts SOPHIE minus ELODIE of about +65 and +55 m/s at the two targets' J−K colours. Applying both corrections would count the same information twice.

The file also tests a coarse 2455700 cut, a second break at JD 2456274 (S1 between the changes) and a wider colour interval. The formal-error cut of ≤4 m/s for SOPHIE leaves a post-minus-pre shift of +8.0 m/s with 23.7 m/s scatter in 402 controls. The published G2 mask identifies the CCF template only. HR/HE configuration is unknown and cannot be inferred from the errors. Independent zero points and an extra noise term should be tested, especially for singleton epochs.

## Spectra and catalogue coverage

[archives.csv](archives.csv) uses a 0.01667° radius around the Gaia DR4 positions. Proper motion to J2000 changes the positions by less than 6 arcsec. ESO and CADC use footprint intersection and KOA uses pointing coordinates. Products can be duplicated across services.

- ESO raw and ObsCore yielded no matching spectra. CADC returned the previously covered APOGEE star HIP 46754 and a low-resolution SDSS spectrum offset by about 58 arcsec from HIP 72933. Neither adds new high-precision RVs.
- Keck HIRES returned five raw frames tagged H126244. The FITS headers confirm four iodine exposures and one stellar template at R = 71,700, dated April 1999 to January 2000. [hires.csv](hires.csv) records the observing programmes N19H and N21H (D. Latham), exposure metadata and file hashes. The level-1 lists contained calibration lists and QA text only. A full iodine reduction with wavelength and instrumental profile calibration would be needed to use these spectra. No velocity from them enters the fit. KPF and NIRSPEC cones were empty.
- [catalogues.csv](catalogues.csv) records match counts and nearest positions in the first target table of each VizieR collection queried. The search covers the California Legacy Survey, Lick, LCES, HARPS RVBank, Sozzetti, Nidever, Soubiran (2013), HARPS-TERRA and Luck (2017). The [Luck stellar abundance entry](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/153/21) for HIP 62350 has stellar parameters only. In LCES 42 target rows lack coordinates. We also checked names against 5 HIP and 4 HD identifiers.
- The [OHP SOPHIE](https://atlas.obs-hp.fr/sophie/) and [ELODIE](https://atlas.obs-hp.fr/elodie/) services returned HTTP 403 with an internal-network restriction. [DACE](https://dace.unige.ch/) spectroscopy searches returned HTTP 503. Coverage beyond the published lists is undetermined.

## Reproduction

Use Python 3 with pandas, NumPy, requests and Astropy. From this directory run the following command to repeat the searches and retrieve the five raw science frames. Use a fresh cache for a new observation date. Add `--standards-only` for the velocity measurements and zero-point controls alone.

```bash
python survey.py --cache /tmp/hipdr4-rv-cache --out /tmp/hipdr4-rv-new
```

The output is separate from the frozen tables. The cache contains external survey data and should stay outside the repository. Service errors and changed results require review. This calculation makes use of the Keck Observatory Archive operated by W. M. Keck Observatory and NExScI under contract with NASA, CDS VizieR, the ESO Science Archive Facility and CADC. Cite the original survey teams and PI when using the data.

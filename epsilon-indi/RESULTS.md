# The mass ratio of ε Indi Ba and Bb

[Three-source fit and recovery tests with further imaging](../brown-dwarfs/epsilon-indi-checks/README.md) · [Reproduce the astrometry](../brown-dwarfs/companion-data/README.md)

[Follow-up search for satellites around Ba and Bb](SATELLITES.md)

**23 December 2026 · Observational fit with a conditional uncertainty analysis**

A joint fit to Gaia DR4 and VLT/NACO gives **q = M(Bb)/M(Ba) = 0.7908**. Refitting all other parameters until χ² rises by one gives **0.7840–0.7976**. The fit uses 102 component visits from Gaia and 32 relative positions from [Chen et al. (2022), Table 3](https://arxiv.org/pdf/2205.08077#page=8). The Gaia-only fit gives 0.7902.

The original q = 0.1 result came from an approximate scan that included shared image peaks and allowed unconstrained curvature in the motion of the barycentre. The tests below separate those effects. The [student example](README.md) remains available for practicing with simulated data.

![Relative orbit, residuals, original scan and refitted mass ratio](results/orbit.png)

## Observations and selection

The [Gaia DR4 epoch astrometry data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) defines the local tangent points, scan directions, observation times and flag meanings. We obtained the catalogue rows and individual along-scan CCDs through the [Gaia Archive](https://gea.esac.esa.int/archive/) on 23 December 2026. The [summary](results/summary.json) records exact queries, hashes, runtime versions and fitted parameters. Credit for Gaia data belongs to ESA/Gaia/DPAC. See [Gaia acknowledgements](https://www.cosmos.esa.int/web/gaia/credits).

| Component | Gaia DR4 source ID | Finite AF measurements | AGIS used | Selected AF | Selected visits |
|---|---|---:|---:|---:|---:|
| Ba | `6412596012147286784` | 838 | 752 | 497 | 57 |
| Bb | `6412596012148550528` | 726 | 644 | 389 | 45 |

The first pass matched 82 pairs within 30 seconds and 0.05° in scan direction. The [pair audit](results/pair_audit.csv) retains the exact transit IDs and flag decisions. Read the IDs as strings. The pairs fall into three disjoint groups.

- **8 blended pairs** have one peak assigned to both sources. Neither component has any AF measurements used by AGIS in these pairs. These measurements cannot supply two resolved positions.
- **29 multipeak pairs** share transit IDs, but their peaks are distinct. They are useful for a separate check. Against the fit that excludes them, their Bb residual RMS is 5.81 mas, compared with 2.40 mas in the single-peak sample. Ba has RMS values of 0.98 and 1.03 mas respectively.
- **45 pairs** have separate, single-peak windows. We retain these and 12 additional Ba visits. Every finite AF measurement in the downloaded sample has gate code zero.

For the main analysis we require at least three AGIS-used AF centroids per source visit, exclude blended and multipeak records, and leave the sky mapper out. We project each CCD first, then take visit medians. Carrying the median CCD uncertainty into the visit weight avoids an assumed square-root gain from correlated CCDs. The [residual table](results/residuals.csv) includes the held-out multipeak visits, identified by the multipeak column.

## Why the first mass-ratio scan failed

We reproduced all 701 scores from the repository's original scan before applying any cuts. Each entry below is the q that minimizes that same projected-barycentre statistic. Only the sample and the two acceleration columns change. Compare the minima within each curve. The absolute scores across different samples have different numbers of observations.

| Original statistic | Pairs | Free two-axis acceleration | Zero acceleration |
|---|---:|---:|---:|
| All | 82 | 0.100, lower limit | 0.432 |
| At least three AGIS-used CCDs on each component | 74 | 0.542 | 0.792 |
| Separate single-peak windows | 45 | 0.658 | 0.788 |

Dropping the eight blends removes the boundary minimum. Even for the 45 best pairs the quadratic terms absorb substantial orbital curvature. A separate two-coordinate Keplerian orbit constrains this trade-off. [Original diagnostic minima](results/original_diagnostic.csv)

## Joint orbit

We rotate each local along-scan vector into Ba's east, north and radial basis, subtract its projection onto the common origin and retain its two sky coefficients. The inputs use the epoch table's ra0 and dec0, which can differ from the source catalogue positions. Time is J2010.0 plus the CCD's TCB offset and barycentric correction, converted to Julian years. We use each component's own scan angle and parallax factor. The small-angle transformation is first order.

For the relative displacement **r** = Bb − Ba and mass fraction f = q/(1+q), the component offsets from the common barycentre are −f **r** and (1−f) **r**. The shared parameters are position and proper motion at J2017.5 and one parallax. We apply the leading perspective correction using −40.035 km/s from the [DR4 resolved-pair table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_performance_verification/ssec_dm_resolved_pair_orbit.html) and a rounded 275 mas for that small correction alone. The catalogue mass ratio, orbital elements and parallax are left out of the objective.

The NACO measurements span 2004.730–2013.431. We fit their radial and transverse coordinates in the measured position-angle frame, propagating the separation and angle errors to first order. Their two published uncertainties are assumed independent. At each trial period, eccentricity, periastron time and q, weighted least squares solves for the five barycentre parameters and four projected orbit coefficients. We choose the periastron cycle near 2010. Multiple initial conditions give the same local solution.

For a simultaneous pair the covariance has diagonal entries σᵢ² + c² and off-diagonal entry c². A singleton retains the same marginal variance. **c = 0.5 mas is a working assumption**. We have no independent field-star calibration of this term. We use Cholesky whitening, fit all 166 scalar measurements with 13 parameters and obtain χ² = 92.47 for 153 degrees of freedom. The low reduced χ² of 0.60 is consistent with conservative errors. We leave them unscaled.

| Parameter | Joint fit | 16th–84th percentiles from residual resampling |
|---|---:|---:|
| M(Bb)/M(Ba) | 0.7908 | 0.7858–0.7965 |
| M(Bb)/M(total) | 0.44158 | 0.44003–0.44335 |
| Parallax (mas) | 274.835 | 274.622–275.028 |
| Period (yr) | 11.02073 | 11.01897–11.02246 |
| Eccentricity | 0.54066 | 0.54039–0.54095 |
| Relative semimajor axis (mas) | 661.585 | 661.180–661.972 |
| Ba mass (Jupiter masses) | 67.17 | 66.86–67.47 |
| Bb mass (Jupiter masses) | 53.12 | 52.89–53.35 |

The semimajor axis is the largest singular value of the projected orbit matrix. We apply Kepler's third law with a in au and period in years, taking 1 solar mass as 1047.35 Jupiter masses. The mass intervals are conditional on the adopted plate scale, error model and fit.

The [q profile](results/profile.csv) refits the remaining parameters at fixed q. A separate wild bootstrap draws one random residual sign per time block, placing a break after gaps longer than seven days. Each simultaneous Gaia pair and each two-coordinate NACO epoch share a sign. The 1,000 replicates use 31 Gaia blocks and 29 NACO blocks with seed 1223. These percentiles describe sensitivity to the observed residuals. Both uncertainty estimates omit unknown long-term calibration offsets, unmodelled image biases, and correlations between observing runs.

## Checks that could change the interpretation

- **Source assignment.** A fit to Gaia alone predicts the earlier NACO relative positions with a two-dimensional RMS of 4.26 mas. Reversing the components raises it to 1,489 mas. This check uses the NACO data only after the Gaia fit.
- **Sample and shared noise.** Keeping only the 45 pairs gives q = 0.7859. Restoring the 29 multipeak pairs gives 0.7922 and raises reduced χ² to 3.46. Varying c from 0 to 1 mas gives 0.7904–0.7914. Leaving out each Gaia Julian year in turn gives 0.7886–0.7931. Omitting the perspective term gives 0.7939.
- **Wide primary.** Allowing arbitrary acceleration gives q = 0.7494 and an acceleration of 1.43 mas/yr² for a χ² improvement of 2.69 with two extra parameters. At the [projected separation of about 1,459 au](https://arxiv.org/pdf/0811.0588#page=1), even a conservative assumed primary mass of one solar mass gives an acceleration scale of only 0.0051 mas/yr² at 275 mas. Applying that scale in each cardinal direction shifts q by at most 0.00011. The main fit therefore keeps the perspective term and sets the extra acceleration to zero. Any large additional physical acceleration would require revisiting the fit.
- **External comparisons.** The [DR4 resolved-pair query](https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+%2A+FROM+gaiadr4.resolved_pair_orbit+WHERE+source_id+IN+%286412596012147286784%2C6412596012148550528%29) gives q = 0.79022 ± 0.01005. [Chen et al., Table 4](https://arxiv.org/pdf/2205.08077#page=14) give a fractional mass of 0.4431, corresponding to q = 0.79565. Each comparison shares observations with the joint fit. Agreement cannot establish the absolute calibration independently.

[All sensitivity fits](results/sensitivity.csv) · [Model implementation](indi_model.py) · [Data selection](indi_data.py)

## Reproduction

Run from the epsilon-indi directory in the full checkout. The original downloader uses the shared archive.py. The run_indi.py script loads the published PDF and catalogue comparison if absent. Cache files stay in the ignored observed directory. Only the small derived outputs go under results.

~~~bash
python3 -m pip install -r requirements.txt
python3 download.py --out observed
python3 run_indi.py --plot
python3 -m unittest -v test_indi
python3 test_demo.py
~~~

For offline replay after both downloads use the following commands. A new output directory keeps the supplied results intact.

~~~bash
python3 download.py --offline --out observed
python3 run_indi.py --offline --plot --out replay
~~~

The tests cover the coordinate sign, the covariance for both pairs and singletons, exact recovery of a synthetic orbit, consistency of the saved tables, the original observed scan, the joint and Gaia-only solutions from multiple starting points, and the resampling groups. Four tests require the observation cache. The original test_demo.py exercises the separate fixed-axis simulation.

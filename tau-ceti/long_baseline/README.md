# τ Ceti · What does the Hipparcos–Gaia discrepancy mean?

23 December 2026 · HD 10700 · HIP 8102 · Gaia DR4 2452378776434477184  
[Comparison figure](results/baseline.png) · [Catalog solutions](results/solutions.tsv) · [Proper-motion tests](results/endpoints.tsv) · [Reproduction](#reproduction)

[Joint RV and astrometry search](results/rv_long/README.md) · [Imaging forecast](results/imaging/README.md) · [Roman](results/imaging/roman/README.md) · **[Imaging calculator](https://phillippro.github.io/Gaia-DR4/tau-ceti/)**

**A companion on a long orbit is possible. The discrepancy by itself is weak evidence for one.** Hipparcos-2 has the larger departure from the 26.25-year motion. At the Gaia end the residual is 0.069 mas/yr before the bright-star correction and 0.055 mas/yr after it. Of 80 other stars of similar brightness and color, 50 have a corrected DR4 residual at least this large. The two missions supply too little evidence to infer a period or a mass.

This study addresses a different question from the [100–1,000 day Gaia search](../validation/BRIGHT.md). A period much longer than Gaia's observing window can appear as a shift in its fitted proper motion. We tested the motions at both endpoints against what the two positions predict, and projected circular signals with periods of 5–120 years through the actual scan windows.

![Hipparcos and Gaia proper-motion anomalies, field comparison and injection scale](results/baseline.png)

## 中文摘要

从 1991.25 年到 2017.5 年，τ Ceti 的赤经和赤纬自行分量分别变化 −0.756 和 +0.665 mas/yr。恒星接近太阳系产生的透视加速度及局部坐标轴的变化可解释其中约一半。以两个历元的位置推算运动后，偏差主要在 Hipparcos-2 端。Gaia DR4 端偏差为 0.069 mas/yr，经过亮星样本校正后为 0.055 mas/yr，折合横向速度约 0.95 m/s。80 颗未参与定标的对照星中，50 颗的偏差至少同样大。长周期伴星仍有可能，但目前无法据此确认轨道或推断质量。

## Where the discrepancy occurs

The raw change in the catalog proper motions is (−0.756, +0.665) mas/yr, in east and north. About half is expected from rectilinear motion, (−0.367, +0.316) mas/yr. τ Ceti is approaching, so the same transverse velocity subtends a growing angle. The local east and north axes also rotate as the position changes. We included both effects.

| Quantity | East | North |
|---|---:|---:|
| Hipparcos-2 motion, J1991.25 | −1721.050 | +854.160 |
| Expected motion at Hipparcos from both positions | −1721.501 | +854.478 |
| Gaia DR4 motion, J2017.5 | −1721.806 | +854.825 |
| Expected motion at Gaia from both positions | −1721.868 | +854.795 |

All values are in mas/yr. East is μ<sub>α*</sub>, which includes cos δ. The following residuals are transported to the Gaia tangent plane. Each p-value tests both sky components together with their covariance. The formal errors omit between-catalog systematics.

| Catalog pair | Endpoint tested | East (mas/yr) | North (mas/yr) | χ², 2 dof | p |
|---|---|---:|---:|---:|---:|
| Hipparcos-2 and DR4 | Hipparcos-2 | +0.451 ± 0.181 | −0.318 ± 0.151 | 13.13 | 0.0014 |
| Hipparcos-2 and DR4 | DR4 | +0.062 ± 0.035 | +0.031 ± 0.032 | 3.45 | 0.178 |
| Original Hipparcos and DR4 | Hipparcos | −0.342 ± 0.835 | −0.442 ± 0.807 | 0.38 | 0.826 |
| Original Hipparcos and DR4 | DR4 | +0.039 ± 0.042 | −0.003 ± 0.040 | 0.97 | 0.615 |

The Hipparcos reductions share observations. The original solution has much larger errors. It cannot independently confirm the apparent Hipparcos-2 anomaly. The DR4 and Hipparcos-2 parallaxes agree after allowing for the distance change (difference −0.110 ± 0.182 mas).

For nearly constant sky acceleration, the Hipparcos and Gaia residuals should be approximately equal and opposite. Fitting two acceleration components improves χ² by only 2.94 with formal Hipparcos-2 and DR4 errors (p = 0.23) and still leaves χ² = 13.61 for two degrees of freedom. A constant acceleration does a poor job of explaining the formal discrepancy. A companion with a period comparable to the baseline, or one near periastron, can violate the constant-acceleration approximation. [Acceleration tests](results/acceleration.tsv) · [Full covariance](results/residual_cov.tsv)

## Why the choice of calibration matters

The earlier project transformed Hipparcos through two VLBI reference frames to a DR3 convention. For this star that procedure shifts the Hipparcos position by approximately (+1.80, −5.27) mas. Applying the same correction to the DR4 comparison gives a residual (+0.130, −0.170) mas/yr. With the earlier 2.16 mas and mas/yr extra uncertainties on Hipparcos, the nominal p is 0.048. Omitting that extra uncertainty after shifting the position makes the discrepancy look much stronger. This test reproduces a local implementation of [Feng et al. (2024)](https://arxiv.org/abs/2402.04919). It extrapolates a pre-DR4 recipe.

We tested that extrapolation against a separate DR4 comparison field. The 1,218 unique Hipparcos–DR3 matches with DR3 G between 2.8 and 4.8 include τ Ceti, the 83 earlier matched stars and eight other pilot stars. We reserved the target and both earlier samples for checks, leaving 1,126 other stars for the frame analysis. Of those, 1,000 supplied usable DR4 and Hipparcos five-parameter information. The losses were 33 unmatched DR4 IDs, 91 unsuitable Hipparcos solutions and two Gaia solutions without complete astrometry. We used 788 with ordinary Hipparcos solution code 5, F2 ≤ 3 and Gaia RUWE ≤ 1.4. Of the 83 held-out comparison stars, 80 supplied both motions.

For each endpoint we fitted a three-component sky rotation to the residual field by robust regression, using one Huber weight per star after accounting for the formal covariance. This model measures a large-scale residual pattern. It does not distinguish between catalog orientation and spin, or identify which mission caused an offset.

| DR4 comparison | τ Ceti amplitude | Median for 80 other stars | Other stars at least as large |
|---|---:|---:|---:|
| Catalog positions as published | 0.069 | 0.082 | 47/80 |
| Earlier local frame transformation | 0.214 | 0.172 | 19/80 |
| Bright-star field correction | 0.055 | 0.072 | 50/80 |

These are proper-motion amplitudes in mas/yr. The field correction at τ Ceti is (+0.0076, +0.0354) mas/yr at the Gaia end. The resulting vector (+0.0545, −0.0048) mas/yr corresponds to about 0.95 m/s in transverse speed. At the Hipparcos end the corrected vector is (+0.386, −0.114) mas/yr, smaller in amplitude than 59 of the 80 comparison stars. Fitting all 1,000 stars or only the 167 quality-selected stars with DR4 G < 4 changes the Gaia-end correction by less than 0.005 mas/yr per component.

The comparison field contains real binaries. Its scatter is a conservative sensitivity check. Even restricting the comparison to 61 quality-selected stars with a small EDR3 acceleration statistic (χ² < 5.991), 35 have at least as large a DR4 residual and 42 have at least as large a Hipparcos residual. This last selection uses overlapping Gaia observations.

For an illustrative noise model we divided the field median of the covariance-normalized two-dimensional residual lengths by the Rayleigh median. The resulting standard-error multipliers are 2.68 for Hipparcos and 1.86 for Gaia. Including the within-endpoint uncertainty of the field fit from 500 star bootstraps gives a constant-acceleration estimate of (+3.5 ± 4.8, −0.1 ± 4.5) μas/yr². Individual accelerations in the field, small-scale sky correlations and uncertainty in the fitted scatter limit this interpretation. These are exploratory choices. The empirical ranks above avoid treating the field scatter as a known Gaussian measurement error.

[Reference stars](results/comparison_stars.tsv) · [Frame parameters](results/frame.tsv) · [Held-out comparisons](results/frame_scores.tsv) · [Low HGCA subset](results/hgca_subset.tsv) · [Field acceleration](results/frame_acceleration.tsv)

## Earlier Gaia releases and the scans

- The earlier [DR2 proper-motion anomaly](https://arxiv.org/abs/1811.08902) deserves separate treatment. Using the published Hipparcos-2 position, the east residual is −7.77 ± 1.30 mas/yr in DR2, +0.107 ± 0.179 in DR3 and +0.062 ± 0.035 in DR4. The DR2 parallax also differs from Hipparcos-2 by 3.52 ± 0.54 mas after propagation. A smooth decades-long acceleration by itself would have difficulty producing this change over two years. The Gaia releases have different observing windows and overlapping data. We compare each release separately.
- The [HGCA EDR3 catalog](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/ApJS/254/42?format=html) gives HIP 8102 χ² = 2.043 for two degrees of freedom (p = 0.360) using its calibrated motions. This [published comparison](results/published_hgca.tsv) already includes its own geometric correction. We do not apply it again. See [Brandt (2021)](https://arxiv.org/abs/2105.11662). The DR4 archive queries returned no entry in the main or supplementary acceleration, two-body or multiple-orbit tables. Catalog absence has no assigned detection significance.
- The [DR4 all-source astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_astrometry.html) gives `rv_used_in_astrometry = 0` for this source. Reprojecting a rectilinear star with −16.597 km/s at the actual CCD times gives a within-mission proper-motion bias of +0.0085 to +0.0123 mas/yr east and about −0.0027 mas/yr north. Allowing for the fitted position as well gives an adjusted DR4 departure of 0.059–0.063 mas/yr before the field correction. The calculation approximates the weighting and color fit and does not reproduce the Gaia global solution. [Within-mission effects](results/mission_perspective.tsv) · [Systemic velocity sensitivity](results/perspective.tsv)
- A direct fit for a quadratic displacement in both components used the 59 Gaia visits in 30 time groups. With the earlier external along-scan correction, 4,174 of 10,000 median-CCD null draws and 5,736 inverse-variance null draws produced at least as much improvement. Group signs are randomized at CCD level. The short span limits sensitivity to weak curvature. The additional along-scan correction and the large-scale field correction describe different effects. We do not stack the epoch and catalog estimates as independent observations. [Curvature](results/gaia_curvature.tsv) · [Epoch fits](results/epoch_estimates.tsv)
- The local file has 72 Hipparcos-2 scans, all with positive errors, while the catalog gives F1 = 1%. Scan 27 in orbit 664 has a −4.79 mas residual with 0.70 mas uncertainty. Its removal alone reproduces the five normal equations to 0.0013 mas or mas/yr. Its rejection is inferred from the fit. We use the published Hipparcos motion throughout, and check both 71- and 72-scan windows for orbital response. The original Hipparcos check uses the FAST–NDAC covariance for 41 records in 21 orbits. [Deletion test](results/hip_deletion.tsv) · [Original Hipparcos check](results/hip1_check.tsv)

## How large could an orbital signal look?

We projected circular displacements through the observed scan times, directions and parallax fits. Then we recomputed the motion from the two displaced positions. The table gives the DR4 endpoint response for a hypothetical dark companion of one Jupiter mass around a 0.8 solar-mass star. Each period uses 8,192 isotropic orientations and uniform phases. These are simulated amplitudes before noise, with no model of flux contamination.

| Period | Relative semimajor axis | Median DR4 anomaly | 10th–90th percentile |
|---|---:|---:|---:|
| 10 yr | 4.31 au | 0.606 mas/yr | 0.302–0.740 |
| 20 yr | 6.84 au | 0.504 mas/yr | 0.245–0.592 |
| 50 yr | 12.60 au | 0.527 mas/yr | 0.260–0.608 |
| 100 yr | 20.01 au | 0.264 mas/yr | 0.133–0.305 |

The observed 0.055 mas/yr is small compared with most of these examples. Projection, orbital phase, eccentricity and the finite observing windows can suppress a signal. No planet exclusion limit follows from this table. [Simulations](results/orbit_response.tsv) · [Linear response matrices](results/window_matrices.tsv)

## Methods and provenance

In units of the Gaia distance, place the star at unit vector nG at Gaia and q nH at Hipparcos. With elapsed Julian years T and radial velocity at the Gaia epoch, q = (1 − T vᵣ ϖ / 4.74047046) / (nH · nG), with parallax in radians and velocity in km/s. The chord velocity is (nG − q nH)/T. Project it onto each local basis, dividing by q for Hipparcos. Compare with both measured proper motions in the same tangent plane. The adopted velocity comes from the local PEXO input. Replacing it by the HGCA value of −16.68 km/s changes the DR4 residual amplitude by less than 0.001 mas/yr.

The calculation follows [Gaia's rectilinear space-motion model](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_intro/ssec_cu3ast_intro_motion.html). A separate ERFA propagation agrees to better than 0.001 mas at the Hipparcos epoch. Finite differences propagate both five-parameter covariance matrices and their shared position contributions into both residuals. We use the Hipparcos-2 upper triangular weights following [Michalik et al., Appendix B](https://arxiv.org/abs/1407.4025), with the published standard errors. The Hip2_U variant keeps the larger reconstructed errors where appropriate. We treat Gaia and Hipparcos catalog measurement errors as independent before forming the residuals.

The analysis uses ESA/Gaia/DPAC DR2, DR3 and DR4 data, ESA Hipparcos, van Leeuwen's Hipparcos re-reduction, CDS VizieR and the EDR3 HGCA. Field velocities use DR4 where available, then the HGCA, and otherwise 0 ± 50 km/s. The [fixed field](field.tsv) records original DR3 identifiers as strings. The [manifest](inputs.json) gives 28 query URLs, input timestamps, counts and digests.

## Reproduction

Run in `tau-ceti/long_baseline` with Python 3.9 or newer. The verification command downloads missing files and reuses verified cached inputs. The basic rerun covers the target catalog and sky calibration. The supplied results also contain the mission projections from the local Hipparcos scan file.

~~~bash
python3 -m pip install -r requirements.txt
python3 verify_inputs.py
python3 run_long.py --offline --out work/catalog_replay
python3 -m unittest -v test_long.py
~~~

For a full scan rerun, fetch the [original Gaia inputs](../validation/inputs.json) using `../validation/fetch.py`, retain its bright-star calibration table and supply the separate Hipparcos-2 intermediate file. The delivered tables can be checked without a velocity file. For the optional EDR3 subset check, use an export with the original HGCA column names.

~~~bash
python3 ../validation/fetch.py
python3 run_long.py --offline --hip /path/to/HD10700_hip2.abs --out work/replay
python3 hgca_check.py /path/to/HGCA_vEDR3.csv --out work/replay
~~~

## Reproduce the imaging forecast

The [orbital search](results/rv_long/README.md) includes aggregate sinusoidal fits for the imaging scenarios. The raw velocity series and local observation caches remain separate. Use the fit summaries and the astrometry tables above to rebuild the direct imaging estimates from this directory. No downloads are required after installing the dependencies. The complete run uses 1,048,576 samples per scenario.

~~~bash
python3 imaging.py
python3 imaging_geometry.py
python3 imaging_plot.py
python3 imaging_view.py
python3 -m unittest -v test_imaging.py test_long.py test_roman.py
node test_imaging_view.js work/imaging/explore.html
~~~

The generated files go to `work/imaging/`. The [published copy](results/imaging/explore.html) runs offline in a browser. Node.js is only needed for the JavaScript tests. The [Roman model instructions](results/imaging/roman/README.md#reproduce-locally) describe how to regenerate the 5σ curves. The calculator uses the shipped curves by default.

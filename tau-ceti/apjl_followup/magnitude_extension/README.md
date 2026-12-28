# Brightness, calibration and annual orbital solutions

28 December 2026 · Supporting analysis for [the Letter](../Letter.pdf), [Figure 2](../figures/census.pdf) and [Evidence](../Evidence.pdf), pages 41–49.

The parallax difference, the orientation of a published orbit and the measured position offset are separate observables. This directory addresses the connection among them, the limits of a correction learned from other stars and the dependence on magnitude. The final velocity test uses only the dates and velocities of the public ESPRESSO19 series.

## What the tables measure

* **C** is a signed cosine on the actual along-scan (AL) visits. Remove the two position columns, two proper-motion columns and parallax from both a published orbit and a negative constant. C is the cosine between what remains. Positive C favors the direction expected for a negative AL bias. The orbit and directions alone determine C. An intercept fitted to measured residuals uses additional information.
* **S** uses a uniform grid and two sky coordinates. The comparison track is the unit solar direction projected on the tangent plane and turned through 90 degrees. The column removed for parallax uses the barycentric Earth position. This is an approximate 66-month geometry for catalog-wide checks. It lacks Gaia's actual scan times and directions. S and C can have different signs.
* **D** is the orbital parallax minus the single-star AGIS parallax divided by the quadrature sum of the two reported errors. Their covariance is unknown. The statistic describes the scale of the discrepancy. Use the single-source solution in `all_source_astrometry`. Some adopted entries in `gaia_source` already include the orbital parallax. This analysis is motivated by [DR4 Figure 11.9](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_qa.html#fig:cu4nss_astrobin_orbplxedr4) and uses its own selection, binning and statistic.
* **Offset** is the signed AL intercept estimated from measured positions while fitting the five sky columns. A field difference is field 2 minus field 1. This subtraction cancels a common offset. It tests dependence on the optical path and observing circumstances. The sign convention for the field difference is independent of that for C.
* **Velocity floor** is the minimum possible RMS of a dark-companion circular orbit at the measured dates after removal of specified velocity constants, minimizing over every phase. The calculation holds the angular scale, inclination and parallax fixed. The lower bound on residual RMS follows from the reverse triangle inequality.

## Selection and audit

The plans have local SHA-256 checksums. They record the sequence of analyses within this project. None has an independent preregistration timestamp. The bright results and the period counts were already known when planning the extension. No tuning of the external calibration uses these samples.

1. [Plan](Plan.md) defines the fainter selection. The two OA tables yield 19,569 distinct solutions in [210,510) d. The main run has 19,348, including 22 brighter than G = 6 and one without G. Thus the fainter main sample contains **19,325**, one fewer than the preliminary count obtained by subtraction in [Direction](Direction.md). The supplementary run has 221, with 125 brighter than G = 6 and 96 fainter. We never assign the missing magnitude to a bin.
2. Central means [310,410) d. Adjacent means [210,310) or [410,510) d. The 350–380 d check uses the same endpoint convention. The 576 fainter orbit targets comprise 96 supplementary sources and 480 main sources. Within each main magnitude stratum we take the 64 lowest SHA-256 ranks for central periods and 32 for adjacent periods combined. The exact byte string is `orbit28:` followed by the decimal identifier in ASCII. Keep IDs as strings. The sample is stratified and has no sky completeness interpretation.
3. We selected 96 sources with public epoch astrometry by ascending `random_index` in each of [6,9), [9,12), [12,15), [15,18) and [18,∞). The first stratum used a split query after a timeout. All 346 candidates below random index 4,000,000 were sorted. All first 132 had the epoch flag. The 96th had index 1,139,766. This recovers the same first 96 as the direct join. Four matches to the full period census in [6,9) and one in [12,15) were excluded without replacement. The 475 remaining candidates include 11 two-parameter catalog solutions. Quality cuts are applied after retrieval.
4. [Pairs](Pairs.md), [additional diagnostics](Diagnostics.md), [color](Colour.md) and [time splits](Repeat.md) document checks on the distinct bright field sample. The original time split fit a common CCD sky before dividing the visits. Here the two halves start with independent CCD fits. Offsets, time splits and paired field differences can all contain noise and astrophysical motion. We use stars as the sampling unit for intervals. Conditional intervals omit shared calibration uncertainties. The 58 stars that trained the model and the 58 in-range stars in the pair transfer test are disjoint.
5. [Coverage](Coverage.md) describes the added phase-independent velocity test. The standard and telluric-corrected reductions share exposures. Measurements in the earlier 2018 configuration remain in the original review on page 17. The velocity floor uses only the specified 113 later nights.

## Findings from the scan comparison

All 576 selected fainter orbit targets passed the scan projection check and contributed 48,559 visits. All 475 separate field targets had public observations. Twenty-four had fewer than 20 usable visits. The 451 retained field stars supplied 36,138 visits. The 1,051 pre-cut AF counts match the underlying single-star records. The original 147 bright OA orbits are retained for the comparison of measured and uniform directions.

* Across central periods, the uniformly sampled sky cosine and the actual scan cosine have the same sign for 63/68 bright, 278/320 fainter main and 55/56 fainter supplementary orbits. The latter two groups have median absolute scan cosines of 0.498 and 0.885. The supplementary group contains 42/56 orbits at 350–380 days, compared with 103/320 in the stratified main sample. These groups have different distributions of periods and brightness.
* The positive scan counts are 161/320 and 35/56. With fixed fractions sampled in each stratum, the first count weights all five magnitude bins equally. It is not a catalog-wide rate. Near the sign boundary the two projection methods can disagree.
* In the central main sample the predicted parallax change has the observed sign in 310/320 cases. Median absolute observed and predicted differences are 306 and 310 µas. The median absolute residual is 17 µas. Use `median_abs_C`, `median_abs_S`, `n_near`, `matches` and `med_abs_resid` in [the summary](data/alignment_summary.tsv) to inspect these comparisons.
* In the separate field sample the nominal median intercept intervals include zero in all five bins. Median-CCD central peak counts are 46 without the fitted intercept and 45 with it. Fourteen leave and 13 enter. Weighted CCDs give counts of 52 and 42. These tests use the location of a maximum without a detection cutoff.
* At 6 ≤ G < 9 the field 2 minus field 1 difference is +5.6 µas for median CCDs and +2.4 µas for weighted CCDs. The latter interval includes zero. For the same 92 stars, the median fitted common intercept in the original five-columns-plus-constant model is +0.4 µas. The difference and the common term have distinct interpretations.

## Reproduce

Use the Python versions listed in [requirements.txt](../requirements.txt). All commands below start in `apjl_followup`. Unless explicitly invoked with `--get`, the scripts do not contact the archive.

```sh
python3 magnitude_extension/verify_extension.py
python3 magnitude_extension/inputs.py
python3 reproduce.py extension render paper
python3 verify.py --pdf
```

The first command uses reduced data only. The second checks 118 public responses, 30 from TAP and 88 epoch packets. The full replay requires the original [inputs](../Reproduce.md), the retained 58-star calibration, and the cached extension responses. In a fresh numerical rebuild, run the original census, astrometry, field and ground-velocity reductions first, as done by `python3 reproduce.py all`. For a standalone repeat of the extension on a supplied offline kit, run `python3 reproduce.py sky extension` if the unpacked bright-star epoch cache is absent.

The new [input ledger](sources.json) gives each request, byte count, digest and a second digest over sorted CSV records. It excludes failed or partial requests and derived joins. `python3 magnitude_extension/inputs.py --get` requests missing responses, verifies IDs and content before accepting them, and never overwrites existing files. An archive that returns the same records in a different row order is reported separately. Raw observations remain outside Git. See [ESA Gaia Archive](https://gea.esac.esa.int/archive/) for access and attribution.

## Reduced tables

The files in [data](data/) are UTF-8 tab-separated tables with headers, except the query ledgers in JSON. Blank measurements denote unavailable results. The standard units are days for periods, decimal Julian years from J2017.5 for `year_offset`, magnitudes for G and color, mas for archive angular elements, µas for fitted intercepts and RMS differences, and m/s for velocities. Model fractions and cosines are dimensionless.

| Files in `data/` | Purpose |
|---|---|
| `sample.tsv`, `catalog_frame.tsv`, `field_roster.tsv` | Hash ranks, parent counts and every field draw before exclusions |
| `queries.json`, `split_queries.json`, `extra_queries.json`, `join_queries.json`, `field_jobs.json` | ADQL and epoch requests including the direct and split first-bin definitions |
| `sky_directions.tsv`, `sky_summary.tsv`, `sky_intervals.tsv` | Both-coordinate calculation, grid sensitivity, counts and the narrower period check |
| `parallax_sample.tsv`, `parallax_summary.tsv` | The plan's original 723-source diagnostic |
| `parallax_full.tsv`, `parallax_full_summary.tsv` | Follow-up with every solution in the selected class and range. These give the numbers in the Letter. |
| `epoch_catalog.tsv`, `orbit_stars.tsv`, `orbit_visits.tsv`, `scan_summary.tsv` | Nominal elements, coverage audit and measured scan geometry for fainter orbital solutions |
| `alignments.tsv`, `alignment_summary.tsv` | C, S, D and expected parallax shift in all matched orbit samples, including the 147 bright stars |
| `field_stars.tsv`, `field_visits.tsv`, `faint_field_summary.tsv` | Counts before and after the visit cut, offsets, errors, maxima and attrition in the fainter fields |
| `faint_pairs.tsv`, `faint_pair_summary.tsv` | [Exploratory comparison](Contrast.md) of the two fields at G ≥ 6. Both reductions use the same cuts as the bright sample. `pairs` counts all eligible visit pairs and `pairs_used` counts those from stars contributing at least five. |
| `pairs.tsv`, `pair_summary.tsv` | Original bright field sample, two reductions and sensitivity to time order, row, sky fit and triplet construction |
| `held.tsv`, `held_summary.tsv` | Time-group deletion prediction and omission of the specified subset of AF9 observations |
| `transfer.tsv`, `transfer_summary.tsv` | Comparison of field differences to a visit correction trained on other stars |
| `colour_field.tsv`, `colour_summary.tsv`, `colour_orbits.tsv` | Color response, differential saturation and bounded sensitivity of the orientation diagnostic |
| `repeat_halves.tsv`, `repeat_summary.tsv` | Within-star time split with independent CCD fits and transfer of the residual offset |
| `velocity_bound.tsv`, `velocity_curve.tsv` | Lower bounds with the period interpolation allowance and the phase envelope for plotting |

## Interpretation and sources

The [epoch astrometry conventions](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html), [CCD mask and color factors](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) and [pseudocolor prior](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_cali/ssec_cu3ast_cali_source_pseudocol.html) specify the released quantities. The observation filters in [the supplementary processing](https://arxiv.org/abs/2612.02820) motivate separate summaries. [The astrometric solution](https://arxiv.org/abs/2612.03167) motivates the AF9 sensitivity test. The material supplements the credits and authorship disclosure in the Letter. The measurements cannot identify a unique physical origin for the common AL term. An actual binary can also align with that direction.

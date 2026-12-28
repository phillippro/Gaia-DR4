# Annual astrometry across the Gaia DR4 magnitude range

28 December 2026 · Research draft

[Letter](../Letter.pdf) · [Six-page evidence note](output/pdf/Evidence.pdf) · [Editable manuscripts](output/Annual_orbits_TeX.zip) · [Figure 2](paper/figures/range.pdf) · [Earlier orbit and RV tests](../README.md)

**Does a measured along-scan offset predict the direction and amplitude of an annual orbit?** The negative offset in the brightest field stars predicts the sign of all 28 earlier bright supplementary orbits. At 4 ≤ G < 5 the field median is positive, yet orbit signs split equally. At G ≥ 6 we find high geometric sensitivity near one year without a common direction across the broad sample.

| Comparison | Result | Data |
|---|---|---|
| Additional coverage | 1,609 of 1,632 sources pass, yielding 130,546 visits. All counts before the visit cut agree with the underlying single-source solution. | [Audit](results/audit.tsv) |
| Field stars | Median offsets of +27.3 µas at 4–5 and −10.5 µas at 5–6. A second sample at 6–7 gives −1.0 µas, compatible with zero. | [Ten bins](results/field_stats.tsv) · [Repeat](results/confirmation.tsv) |
| Main processing, G ≥ 6 | The median absolute alignment is 0.411 at 310–410 days and 0.108 in adjacent windows. In the central interval 123/240 have the bright-star sign. | [Actual scans and rotations](results/new_rotations.tsv) |
| Exploratory comparison at 9 ≤ G < 12 and 350–380 days | Among the 43 orbits with semimajor axis below five formal errors, 40 share the bright-star sign. The field correction changes their fitted amplitudes by a median absolute 0.68% of the published amplitude. | [Separate samples](results/scale_check.tsv) · [Precision groups](results/strength.tsv) |
| Prediction in withheld time groups | At G ≥ 6 the median RMS gain from earlier field medians is 0.026 µas. The 95% interval includes zero. | [Forecast tests](results/forecast_summary.tsv) |

The fields contain possible companions. The 350–380 day test was prompted by the catalog analysis. The formal-precision split was examined after that test. Neither classification of particular systems nor the cause of the preferred sign follows from these counts.

## Check the results offline

Run from `tau-ceti/apjl_followup/across_G`. Before regenerating any files, verify the frozen snapshot with `shasum -a 256 -c SHA256SUMS` on macOS or `sha256sum -c SHA256SUMS` on Linux.

```sh
python3 check_summary.py
```

This quick check needs only Python's standard library. It recomputes key medians, signs and fixed-orbit sensitivity from individual sources. For the numerical analysis, use a writable copy with the [tested versions](requirements.txt) in an isolated environment. We used CPython 3.9. Keep string identifiers intact and use Python without optimization flags because the numerical checks rely on assertions.

```sh
python3 -m pip install -r requirements.txt
python3 audit.py --tables
python3 replay.py --tables --no-tex
```

The table replay uses the supplied fits, visit rows and held-out error tables. It recomputes orbital projections, control distributions, field statistics and figures. It checks the metadata and counts without requiring the original epoch packets. It does not refit the individual CCDs or cross-validation folds. Running the full set of simulations can take several minutes.

## Start again from the CCD data

Git stores the small catalog frames, reduced tables, visit records, original request URLs and packet checksums. The 136 large DataLink responses stay outside Git. To get them from ESA, verify and run the full analysis, use the following commands in the same folder.

```sh
python3 fetch_epochs.py --get
python3 fetch_epochs.py
python3 replay.py --no-tex
```

The downloader needs curl and internet access. It resumes missing packets, preserves existing files, and accepts a reordered response only if restoring the original transit order and line endings reproduces the exact recorded SHA-256. A changed or unavailable upstream product can prevent the CCD replay. The offline table route remains available. The full replay refits every new CCD series and withheld group. If you already have the offline archive, use its verified `raw/*.csv.gz` files directly.

## Compile the paper

`python3 replay.py --paper` builds both manuscripts with three pdfLaTeX passes. TeX Live and the AASTeX dependencies are required. The unmodified class is bundled. The [source package](output/Annual_orbits_TeX.zip) also works independently. The figures and text are snapshots. Check numerical values again after changing inputs. `python3 replay.py` without flags runs both the full analysis and typesetting.

## What was new

Design.md fixes the first field and orbit tests. Interpretation.md documents later controls. Focus.md records selection after the sky-only result was known. Confirmation.md documents the independent 6–7 check after the first 96 stars were inspected. The local hashes record file identities, without independent registration or time stamping. No early stopping on epoch outcomes and no replacement for failed coverage. Exact tests treat signs as independent. Star bootstraps omit common calibration uncertainty. All ranges include the lower endpoint and exclude the upper one unless explicitly stated. Final open-ended labels use the upper bound 25 in the selection. The 6–7 check stays out of the original ten-bin test.

* 384 bright and 576 fainter field selections, 360 main-run orbits by broad period bins, 216 in a targeted follow-up, then 96 additional field stars. The new 1,632 IDs and all 2,230 previous IDs are disjoint. The 576 newly scanned orbit solutions were in the catalog study, so they are new only for their epoch geometry. Field stars are not certified single stars. They can have real orbital motion.
* Results are per star unless explicitly stated. The AL intercept, gain, projected RMS and equivalent offset are in microarcseconds. The catalog angular semimajor axes and parallaxes are in mas. For the focused sample, center or central in **derived** orbit and control tables indicates 350–380 days. Its other group comprises the rest of 310–410. In the original focus input, near is this narrower indicator. In windows.tsv the labels always refer to physical windows. The full main-run view there is sky-only. No selected follow-up is pooled into a representative actual-scan fraction.
* Reference signs in field_stats.tsv denote positive offsets. Orbit signs denote alignment with a **negative** offset. In amplitude.tsv, delta is the change in fitted signed coefficient from subtracting the new field median in the corresponding magnitude bin. Below G=4 it uses an old median. The column b_cancel is the offset that would remove one full unit of amplitude along that particular fixed orbital track. It is distinct from the least-squares equivalent offset. Near orthogonality makes b_cancel arbitrarily large.
* Early and late fits split at 2017.5. Each cross-validation fold in forecast.py omits a complete time group, refits the CCD model and predicts every visit of that group. Gain is raw minus corrected RMS. The per-target free fit can remove true motion. The noise control conditions on fitted nonlinear elements without detection thresholds, astrophysical orbits, correlated errors or catalog selection. It does not estimate the false-positive rate.

## Provenance

Public products come from the [ESA Gaia Archive](https://gea.esac.esa.int/archive/). Epoch DataLink URLs are archived in inputs/{bright,faint,orbit,focus,check}.json. The fetcher places 136 verified, gzip-compressed CSV responses under `raw/`. The individual packet ledgers in results contain uncompressed bytes, SHA-256, row count and solution ID. The catalog inputs use gaiadr4.gaia_source, all_source_flags, all_source_astrometry and main and supplementary NSS products. inputs/catalog_requests.json contains equivalent ADQL requests for the split selection. Some were executed as TAP asynchronous jobs. The 7–9 frame comes from the previous random-index pool with new flag checks. inputs/single.json and checkrequests.json cover the underlying single-source count checks. The adopted gaia_source count can refer to a different model. The single-source count is compared before requiring five CCDs per transit. Data credit goes to ESA/Gaia/DPAC and the national institutions supporting DPAC through the Gaia Multilateral Agreement.

The table replay is self-contained from the supplied parent products. The earlier astrometry, RV, Hipparcos, image and calibration studies are inherited, including three paper figures. Reproducing those prior studies from their own raw inputs requires the parent project. The parent data and code fingerprints are in inputs/parent*.json and inputs/parallax_parent.sha256. stage.py, stage_shape.py and parts of select_new.py are optional exporters requiring that source tree. They are not run during replay. The census contains IDs from both periods where applicable in the parent 210–510 day selection. Membership checks use the stored hash order, census and previous-ID exclusions. roster.py rebuilds the fainter candidate tables. focus_select.py and confirm_select.py --select reconstruct follow-up memberships from the archived frames. These selection scripts overwrite their corresponding snapshots, so run them on a copy.

## File guide

* [results/audit.tsv](results/audit.tsv), `*_packets.json` and `*_fits.tsv` give coverage, including failures. `results/*_visits.tsv.gz` are the retained visit rows.
* field_stats.tsv, quality.tsv, contrasts.tsv and octant.tsv summarize the main fields. earlier_field_stats.tsv contains the predictions learned on other stars. confirmation.tsv and check_* isolate the second-stage data.
* motion_summary.tsv reports the fitted circular projection and forecast_summary.tsv the separate withheld-time test. Do not interpret fitted RMS as out-of-sample prediction.
* `*_rotations.tsv`, `focus_rotation.tsv`, `swap_*.tsv`, `noise_*.tsv`, `shapes.tsv` and `shape_stats.tsv` separate direction, magnitude of alignment, sky linkage and covariance. In shape_stats.tsv, outside excludes the first two scan sets and therefore includes the later focused set.
* focus_checks.tsv, focus_fisher.tsv and windows.tsv give sensitivity and counts. 'D' is (OA minus single-source parallax) divided by the quadrature sum of quoted errors. The estimates share data. axis5 uses formal axis/error at least five.
* The code uses NumPy, SciPy, pandas and Matplotlib. OpenAI Codex assisted with the analysis, checks and writing. This is a working draft for scientific review.

The formal precision split is exploratory. In strength.tsv "low" means semimajor axis below five times its formal error. "outside" excludes both broad and targeted scans. In that set only the uniform-sky sign is available. "otherG" removes 9–12, and its actual-scan column covers the earlier and new broad sets. scale_check.tsv verifies the amplitude changes and leave-one-group sign counts of the comparison in Figure 2f. The three samples in this panel are disjoint. The sky-only result motivated the targeted study, so they cannot be treated as three blind replications.

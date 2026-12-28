# Verification record

28 December 2026 · Research draft

The current nine-page Letter uses the magnitude comparison in Figure 2. The parent rerun below concerns the earlier numerical analysis and 49-page supplement. For the additional 1,632 sources, see the [packet and visit counts](across_G/results/audit.tsv), [table replay](across_G/README.md) and [case-level amplitude test](across_G/results/scale_check.tsv). The [instrument analysis](mechanism/README.md) has a separate table audit.

## Scope

A second run of the same programs tests reproducibility. Alternative numerical implementations test the calculations. Neither can establish the astrophysical nature of a particular orbit or independently validate the Gaia image calibration.

### Checking the public tables

We ran `python3 replay.py --tables --no-tex` from a separate copy of `across_G/` without the large ESA epoch packets. The replay uses the saved fits, visits and withheld prediction errors. Of the 59 files in `results/`, including those used as inputs, 57 retained identical bytes. In [confirmation.tsv](across_G/results/confirmation.tsv) and [forecast_summary.tsv](across_G/results/forecast_summary.tsv), 23 values changed by less than 1.1 × 10⁻¹¹ µas when recomputed from the rounded per-source tables. The reported numbers and sign counts were unchanged. Check the [snapshot hashes](across_G/SHA256SUMS) **before** regenerating products.

We separately checked the archived contents of all 136 DataLink requests against the packet ledgers. A fresh request for `faint_045.csv` also reproduced the archived SHA-256. Availability and exact formatting of future archive responses may change. The [reproduction guide](across_G/README.md) distinguishes the table checks from a full CCD refit.

### Fresh analysis directory

* The original numerical sequence was repeated in an isolated directory containing the 248 audited core inputs and dependencies, four frozen request lists, the three existing ExoFit exports, the literature originals for extraction and the unmodified AASTeX distribution. The 48 steps from literature extraction through the field tests, followed by the annual-orbit inventory, reproduced all 146 original files in `out/` byte for byte.
* The extension uses 30 new TAP responses and 88 epoch packets containing 1,051 distinct sources. We verified the requested source IDs, unique transits, response sizes and file digests. The [ledger](magnitude_extension/sources.json) stores a second digest over sorted decoded records for each file. The [selection records](magnitude_extension/README.md) distinguish planned comparisons from exploratory checks.
* The [reduced output inventory](results.sha256) includes the observation summaries, derived tables, query lists, standalone HTML, figure PDFs and LaTeX tables. The comparison covers the separate extension and render runs. Among the 221 products dated 26 December, 217 are unchanged. The earlier census figure includes a field test. Two table labels and the viewer now describe the restricted population within the study.
* The paper and supporting analysis were compiled in the two directories. We compare pages by text, link positions and rendered appearance, allowing for compilation metadata. The 18 individual fit pages retain their original order and fits.

The full offline archive retains the numerical literature extractions and the optional ExoFit outputs. It omits the original articles and the private package. The numerical replay does not rerun ExoFit. See [Reproduce.md](Reproduce.md).

### Arithmetic and physical tests

| Target | Test |
|---|---|
| Catalog selection | Count period components and distinct sources separately. Recompute the conditional odds ratio and Fisher test. Check the overlap of the 28, 17, 14 and six-star selections by integer-string identifier. |
| Sign and geometry | A second eccentric-anomaly solution and true-anomaly projection reproduce C in all 165 listed tracks. Direct projections check the response of all 226 scan patterns to a synthetic AL constant. |
| Correction | Evaluate the earlier portable implementation on 10,653 visits of 165 stars in two CCD reductions. The largest difference in predicted visit shift is below 0.0000001 µas. These 165 stars form a different set from the 165 displayed tracks on 150 stars. |
| τ Ceti | Start with 522 CCDs. Regenerate 59 visits and the predictions for all 30 omitted time groups. Recompute the 385.2-day projection, including the power denominators. |
| Common orbit | Check orthogonality and equal lengths of the three-dimensional displacement vectors and the separate block contributions. An independent inclination and node search, 149,400 directions followed by local refinement, reproduces all 14 selected gains to better than $10^{-9}$. |
| Randomization | Recompute all nine count intervals from the 29,997 simulation rows. An independent angular search for 18 selected threshold comparisons gives the same decisions. See [Joint_null.md](Joint_null.md). |
| Prediction on later data | Re-evaluate the nominal phase and the 363.58-day forecast on 113 later ESPRESSO nights, allowing a new constant only. |
| ExoFit | Compare the astrometric reductions at fixed periods for five stars, three calibrations and two CCD methods. The package shares the input data. |
| Magnitude extension | Recompute all 11-, 21- and 41-neighbor field predictions with self-exclusion. Use the independent projected sky model to check the six β Herculis reductions at the spectroscopic ephemeris. |
| Fainter sample | Check 19,569 sky directions on two grids. Solve Kepler’s equation independently by bisection and compare a Cartesian calculation on all 723 entries in the scan comparison. Test the projection of an omitted orbit onto parallax. |
| Field offsets | Recover individual intercepts and field differences from the visit tables. Use the two fields in chronological order and again in field order. Recompute the period grid directly for a subset of stars in every magnitude interval. |
| Velocity phase | Check both data products and both offset designs with direct singular-value decompositions on a shifted grid. Verify the interpolation allowance and the reverse triangle inequality. |
| Viewer | Node's VM exercised 165 projections, 44 selectable common fits, 132 data panels, seven filters, the period and rotation controls, the six field settings and four CSV exports. The maximum difference in C versus Python was below $10^{-12}$. Separate HTML and CSS parsers reported no syntax errors. The charts were rendered directly from their SVG. A native Safari preview timed out, so final live browser behavior remains unverified. |

### Packaging

* The editable source packages were compiled in isolated directories. The Letter embeds the numerical table and references. The supplement includes only the figures and TeX files used by the compiler.
* The portable example is tested after extraction, including its corrected visit output. The self-contained viewer and all four CSV exports are tested separately.
* The full archive includes a root `SHA256SUMS` file listing all other entries. Check that manifest **before** running any scripts that replace files. A macOS command from the extracted root is `shasum -a 256 -c SHA256SUMS`. The separate [results record](results.sha256) covers reduced outputs and excludes the date-bearing manuscript and evidence PDFs.
* Verify with `python3 verify.py --pdf` and `node check_inspector.js` from the analysis directory. The scripts check the stated snapshot and deliberately stop on discrepancies. The exact environment and software versions are in [Reproduce.md](Reproduce.md).

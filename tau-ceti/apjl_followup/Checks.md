# Verification record

26 December 2026 · Internal reproducibility check

## Scope

This record distinguishes independent arithmetic checks from a replay of the same code. A successful replay checks computational reproducibility on the tested environment. It cannot validate the data-generating assumptions, remove shared Gaia calibration effects or replace scientific review.

### Fresh analysis directory

A separate directory was populated with pinned public data packets, four request ledgers and the required files from the earlier study. It had its own output, temporary and plotting directories. The program rebuilt the inputs to the literature comparisons from the Hekker and Galland originals available locally. It ran the census, epoch reductions, space and ground velocities, common-orbit fits, annual profile and injection experiments. The field, harmonic, optional ExoFit, joint randomization and control calculations were run separately in the same directory. These steps correspond to the stage list in [Reproduce.md](Reproduce.md). Some groups were executed concurrently. The comparison did not assume identical wall-clock times or log files.

* The input audit found 248 matching data and dependency files with no mismatch. The three original literature files and the official AASTeX archive also passed their local checks. The full Hipparcos 2007 parent distribution is unnecessary once the 13 selected records are available.
* Before rendering, all 145 generated or retained numerical and request files compared byte for byte. These include the four frozen request ledgers. The [147-solution table](out/annual_orbits.tsv) is produced in the rendering stage.
* All 221 files in [results.sha256](results.sha256) agree byte for byte between the two builds. This covers 138 TSV tables, eight query ledgers, 45 generated LaTeX files, 29 vector figures and the self-contained interactive HTML.
* The two builds of the eight-page Letter and the 40-page evidence companion agree in extracted text and rendered pixels on all 48 pages, including the 18 fitted tracks. The contents trees and link destinations agree. The Letter contains 106 links and the companion 216. All 25 bibliographic entries are cited. Creation timestamps are excluded from the comparison.

The default offline replay retains the published-data extractions and optional ExoFit results. Literature originals and the private package are excluded. [Reproduce.md](Reproduce.md) gives the separate paths for repeating those two steps.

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
| Viewer | Node's VM exercised 165 projections, 44 selectable common fits, 132 data panels, seven filters, the period and rotation controls, the six field settings and four CSV exports. The maximum difference in C versus Python was below $10^{-12}$. Separate HTML and CSS parsers reported no syntax errors. The charts were rendered directly from their SVG. A native Safari preview timed out, so final live browser behavior remains unverified. |

### Packaging

* A temporary directory outside the replay tree was populated from the compressed input portion of the kit and a copy of the reduced analysis. It verified the 248 input files and official AASTeX ZIP, rebuilt both small archives byte for byte, compiled the standalone Letter, ran the small example and passed the numerical and PDF checks. No private ExoFit source or original literature files were used for that installation test.
* The editable Letter export compiles with pdfLaTeX and no external bibliography. The stand-alone example needs Python and NumPy only. Both small ZIP files run checks when created.
* The full archive includes a root `SHA256SUMS` file listing all other entries. Check that manifest **before** running any scripts that replace files. A macOS command from the extracted root is `shasum -a 256 -c SHA256SUMS`. The separate [results record](results.sha256) covers reduced outputs and excludes the date-bearing manuscript and evidence PDFs.
* Verify with `python3 verify.py --pdf` and `node check_inspector.js` from the analysis directory. The scripts check the stated snapshot and deliberately stop on discrepancies. The exact environment and software versions are in [Reproduce.md](Reproduce.md).

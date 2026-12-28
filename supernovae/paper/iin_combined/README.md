# Where Does the Shock Power Go?

Combined author-review Letter on SN 2015da and SN 2017hcc, 28 December 2026.

[Read the six-page Letter](output/pdf/Type_IIn_combined_ApJL.pdf) · [Edit the AASTeX manuscript](main.tex) · [Matched measurements](matched_bands.csv) · [Table provenance](inventory.csv)

The timing of the optical decline in SN 2015da is consistent with a steady wind. The amount of fading requires the fraction of shock power observed in G to change under the assumed shock laws. Hα-region emission persists well into the decline. The infrared brightens during part of that decline, but unknown delays prevent a direct energy balance. A separate brightness test asks whether the obscuring dust inferred from Hα can produce all of the infrared emission.

## What changed

The original optical Letter supplies the comparison of decline timing and amplitude, the shock conversion constraints, and the Gaia red photometer (RP) spectral fits. The infrared revision supplies the deterministic timing checks, NEOWISE measurements, complete-shell inequality, selection tests, compact-dust limits and radius fits. We keep the object order SN 2015da then SN 2017hcc throughout the combined manuscript.

The new calculation in Table 1 pairs each object's two W1 visits with interpolated Gaia fluxes on the same rest-frame dates. The change in W1/G is 5.36 for SN 2015da and 10.51 for SN 2017hcc. The corresponding ranges are 4.01–6.27 and 2.35–15.62 if each interpolated flux stays within its bracketing measurements. The ranges overlap. A 131-day gap brackets the second W1 epoch of SN 2017hcc. Both ratios refer to intervals selected after inspecting the data. Neither is a bolometric energy fraction.

## Offline use

Extract the complete folder and work from it. The source archive includes the three vector plots and the unmodified AASTeX 7.0.2 class. Open main.tex as the primary document. To check the supplied files before a rebuild, use the following commands on macOS.

```sh
shasum -a 256 -c SHA256SUMS
python3 check.py
python3 build.py
```

The checks use the Python standard library. The manuscript needs pdfLaTeX with the usual AASTeX dependencies and amsmath. The build runs three passes, checks the log and writes the PDF under output/pdf. Use a copy for rebuilding, since the PDF timestamp or typesetting can change with the environment. To regenerate all three figures as well, install requirements.txt in an isolated Python 3.12 environment, run the following commands and review the new figures.

```sh
python3 check.py --write
python3 figures.py
python3 build.py
```

## Reproducing the numerical comparison

- **Table 1 and Figure 1.** check.py groups consecutive G transits no more than one rest-frame day apart and takes the larger of the empirical and propagated standard errors of the mean. It recovers both decline fractions on all 1,080 phase choices and compares the old and revised tables for G, g, r and i. The age grid is shared by the two drafts. Figure 1 uses the original photometric Monte Carlo intervals and the original RP templates. The RP ordinate is a blend index. A host spectrum would be needed to separate host dilution from line evolution.
- **Table 1 and Figure 2.** matched_bands.csv is calculated directly from phot.csv and forced_visits.csv with the selected W1 times and scan errors in clock.csv. The columns G_a_left through G_b_right are the bracketing visit ages in rest-frame days. G_a and G_b include host light and use electrons per second. C is the ratio of the two band changes. Its formal error combines the W1 fractional error with the two independent G interpolation errors in quadrature. The endpoints use different G visits. The bracketing ranges enumerate all four limiting endpoint pairs at fixed measured fluxes, independently of those errors. M150 is the maximum W1 rise for the specified complete shells whose local emission ceases to rise by day 150. The 171-pair test is sensitive to the added per-visit error. It does not establish asymmetry.
- **Figure 3.** Day 518 uses the published absolute flux scale and extrapolates the velocity in Chugai's day-810 line fit. The brightness ceiling is divided by measured W2 without truncation at unity. At 34.8 Mpc a value of 1.05 means the single-band limit permits all the flux. The grey model additionally respects W1. The later test uses eight W1/W2 pairs for SN 2015da, with no backward extrapolation. The 20% W2 case is a sensitivity experiment. The broadband fluxes do not identify CO.

## Scope and sources

The archive contains 25 input and result tables for checking the Letter, a derived two-row table, and the scripts for joining the observations, plotting and typesetting. It depends on existing reductions. The upstream raw images, calibration libraries, full dust grids and image-processing pipelines remain in the parent projects. Use their instructions to redo those reductions. From the original project tree the two sources are paper/iin and paper/earlier_followup. Both have their own README and verify.py. Both verification suites passed on the local snapshot. The full upstream processing was not rerun for this combination.

Each input in inventory.csv has an original path relative to paper/ and a SHA-256 digest. Only use collect.py in the original directory structure to intentionally refresh the snapshot and bibliography from the two parent analyses. Keep long transit and source identifiers as text or 64-bit integers. The observational data retain their original credits and terms. See references.tex for literature, data and software citations.

This is a working manuscript for author review. Authorship, affiliations, scientific approval, archival deposition and permissions for public redistribution remain with the authors. No external submission has been made.

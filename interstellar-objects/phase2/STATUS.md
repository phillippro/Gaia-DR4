# 2026-12-23 · Review of the eight priority tracks

## Findings

- Original baseline preserved. The 40 earlier alerts and eight earlier provisional ground associations have separate roles. This review concerns the eight high-slope poor fits in inputs/priority.csv.
- 17 positions, 99 raw CCD rows, 71 accepted rows, 15 qualifying slopes, 69 single-row omissions. One further two-point slope is fragile. One position has no standard CCD observations.
- Six proposed associations strongly favour a split (log10 B above 3 in all eight settings). The result for -4159224401 depends on curvature and -4168496208 has one measured slope. Neither has a validated orbit.
- At -4165652495 the first and second positions recur in six and seven other windows. Both appear at both original scan epochs. The first AL slope is robust to CCD deletion, but the evidence for motion in isolation changes sign between assumed linear photocentre drift scales of 1 and 2 mas/s. Keep the two positions separate. The neighbour at G=16.76 is a testable source of bias.
- Keep transit 66409161580277857 of -4172920543 for recovery work. It has a 29-second AL slope of -4.011 mas/s and no DR3 neighbour within 7 arcsec. The second position and one surviving alternative have catalogued counterparts. The other six planned field windows gave no nearby rows within 15 arcsec of the first position. Lack of field records does not establish a detection limit.
- Reprocessed ITF, UnnObs and CmtObs. None of the 32 full-chain trials passed. Four single-visit trials fit, but all failed the held-out position. YCB46B4 misses by 436 and 508 arcsec. The independent JPL check of 2016 YV31 shows a spurious linkage. The local shifted control passes 171 of 192 trials. The 5-degree prefiltered MPCORB scan has no close nominal match. No interstellar trajectory established.

## Reproduction and files

From interstellar-objects run `python3 start.py --fit` and `bash phase2/replay.sh`. See [dependencies, query parameters and data dictionary](README.md). The offline replay includes the startup check. Use a separate writable checkout. The report generator retains the seven baseline pages and adds six pages. It includes narrative tied to this dated run.

- [All 17 visits](results/Gaia_ISO_8_sources.csv), [summary](results/sources.csv), [all deletions](results/loo.csv), [Bayes factors](results/models.csv), [strict subset](results/strict.csv), [drift sensitivity](results/drift.csv), [comparison samples](results/comparison.csv).
- [Figures](figures/), [field windows](observations/gaia_windows.csv), [neighbours](results/neighbors.csv), [alternative positions](results/alternatives.csv), [ground fits](results/ground_fits.csv), [held-out integrations](results/heldout.csv), [JPL checks](results/jplcheck.csv), [archive responses](observations/).
- Run `python3 phase2/tests/test_review.py` for five tests of stationary and moving slopes, a bad CCD, cancellation of a common offset, synthetic model comparisons, real data, ground fits and Horizons. Verification included all 222 baseline checksums, the startup suite and four representative orbit fits. The comparison samples are diagnostic only.

## Remaining work

1. For transit 66409161580277857 propagate admissible states with range, range rate and poorly constrained across-scan velocity. Test independent exposures beyond the local ±7-day cones. A one-visit fit and a ground tracklet can be highly degenerate.
2. For -4165652495 obtain calibrated windows or independent high-resolution astrometry if available. Test a two-source PSF with scan-dependent truncation and an optional third moving source. The linear jitter scales in the present model are sensitivity tests. Calibrate them with a sample matched in scan geometry, magnitude and crowding.
3. The search covers selected public records. Four of five contemporaneous DECam cutouts failed, a PS1 query needed a smaller radius and one SIA response hit 10,000 rows. NumObs was only partially streamed and excluded. The MPCORB search cannot exclude all uncertain or perturbed orbits. Review the remaining field alternatives, especially crowded fields, before extending to group B. Avoid any abundance or discovery claims without a calibrated selection function.

# Gaia DR4 snow-line study

24 December 2026 · Follow-up to the [original catalogue analysis](https://github.com/phillippro/Gaia-DR4/tree/276237137fd00f856f264c757869f0c2f315faac/gold/snowline)

**The peak in detected orbital periods persists across stellar masses. The evidence for a peak that tracks the snow line is weak.** Among 339,385 nearby stars we find 448 OpenOrbit candidates with no warnings and fitted masses of 5 to below 20 Jupiter masses. Across host masses of 0.6–1.4 solar masses, the high-to-low ratio of peak periods is 0.97 (95% host bootstrap interval 0.88–1.06). The nominal snow-line model uses a radius of 2.7 au per solar mass. Before selection, its predicted period ratio is about 1.62.

As a check on smoothing, direct Gaussian sums at radial widths of 0.04, 0.075 and 0.10 dex give nearby high-to-low period ratios of 0.910, 0.965 and 0.976 for OpenOrbit and 1.035, 1.037 and 1.042 for Gaia NSS. The main study uses the middle width on a fine period grid.

The measured periods put 204 of those 448 candidates in the central band. We expect about 207 if we exchange periods among comparable detections. A second component at the nominal snow line, alongside a common period peak, improves predictions in only 27–28% of 462 ways to group the sky regions. The partitions reuse the same stars. That percentage measures sensitivity to the choice of regions.

For 10 to below 20 Jupiter masses alone, the [nearby OpenOrbit subset](selection/results/heavy_observed.tsv) has a much less certain ratio of 1.26 (0.73–2.18), consistent with either scale. Gaia NSS gives 0.98 (0.89–1.13) in this companion range. The two selections share 150 stars.

The observations seldom recover accurate periods on the far side of the line around higher-mass stars. The simulations often miss a moderate input peak even when we know where to look. We therefore cannot translate the weak mass trend in the catalogue into an intrinsic formation law.

## Where to start

* Read the [selection report](selection/output/pdf/Snowline_selection_EN.pdf) for the survey, period recovery, selection limits and comparison of mass scalings. See [the results and source data](selection/README.md), [the two-component analysis](selection/mass_mix/README.md) and [the Gilbert et al. cross-match](selection/gilbert.md).
* Read the [wide-orbit report](outer_orbits/output/pdf/Outer_orbits_EN.pdf) for ten fits with velocities, Hipparcos and Gaia. The [case studies](outer_orbits/README.md) and [inventory](outer_orbits/inventory/README.md) examine which companions belong in the eccentricity comparison and where new velocities would help. These targeted observations are separate from the survey evidence.
  For eccentricity precision, [HD 68988 c](outer_orbits/inventory/README.md#observing-priorities) has the largest fractional gain in the five-year, 6 m/s design. The estimated absolute gain is close to that of HD 72659 c once the larger orbit simulations are included.
* For the original samples, see [host mass](host_mass/README.md), [eccentricity](eccentricity/README.md) and [period recovery](recovery/README.md). Several samples share stars, observation times or measurements. Combining their likelihoods as independent surveys would count information more than once.

## Reproduction

For a quick check without installing packages, run `python3 -B check_summary.py` in this directory. The [short script](check_summary.py) uses only the Python standard library. It recomputes peak locations directly from the period tables, the exact expected band counts, both catalogue selections’ overlap and the prediction scores’ signs. It also checks the eccentricity contrasts against integrated group memberships. It does not regenerate orbit solutions.

The [selection guide](selection/REPRODUCE.md) describes the reduced data, native OpenOrbit searches and table checks. The [wide-orbit guide](outer_orbits/REPRODUCE.md) gives commands for the orbit integrals and observing forecasts. The [reproduction guide](REPLAY.md) distinguishes the checks available in Git from those that require the separate frozen inputs. The separate original catalogue package has its own Python environment.

[OpenOrbit](https://arxiv.org/pdf/2612.30798) and [Gaia NSS](https://arxiv.org/pdf/2612.02820) have measurable overlap in the nearby census. Only the public OpenOrbit procedure was run on the injected orbits. The [Gilbert et al.](https://arxiv.org/pdf/2612.37650) comparison uses their published classifications and summary values. The [Cui et al.](https://arxiv.org/pdf/2603.01808) comparison has incomplete information about target selection and follow-up. None of these comparisons establishes an occurrence rate.

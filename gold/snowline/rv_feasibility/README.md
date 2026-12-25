# Testing the snow line with velocities and astrometry

24 December 2026 · Observational feasibility study

**Start the next search from the RV target list.** The California Legacy Survey (CLS) has planet candidates on both sides of the 1,400-day feature. The Gaia DR4 time series are available for most of their hosts even when OpenOrbit reports no orbit. The RV data alone do not yet establish a local snow-line excess.

## What we can fit now

We identified 546 [CLS targets](https://arxiv.org/abs/2105.11583) with stellar mass 0.6–1.4 solar masses and log g above 3.9. The catalogue includes 87,771 velocities for these targets and the median time span is 21.5 years. The [matching audit](results/targets.tsv) links 493 by name, position and parallax. The remaining 53 need review. Of these, **490 have 84,612 velocities and 36,502 retained Gaia DR4 visits** in total, with at least 13 visits per star. We have historical [Hipparcos–Gaia motion measurements](inputs/motion.tsv) for these stars. Keep all 546 in the survey analysis, accounting for unobserved data. Five Gaia identifiers changed between releases.

Of the 490 with at least 13 retained visits, 16 have an OpenOrbit entry of any kind. The [coverage tables](results/coverage.tsv) show 348 of the 493 passing matches in the earlier nearby Gaia parent sample. Three are among its 448 selected OpenOrbit candidates. Separate the shared stars when testing predictions and count each measurement once.

## Published companions across the full range

At published RV minimum masses from 0.3 to below 20 Jupiter masses, 84 catalogue companions around 61 stars fall between 0.1 and 20 au. We included the known and candidate entries labelled K and C by the survey. We linked 82 of the orbits on 59 stars to Gaia and HGCA. These are existing detections. The ranges below describe orbital separation, without implying a measured temperature.

| Distance | Published RV orbits | With matched astrometry | Similar OpenOrbit period | RV recovery for 0.3–5 Jupiter masses | RV recovery for 5–20 Jupiter masses |
|---|---:|---:|---:|---:|---:|
| [0.1–1 au](results/warm_targets.tsv) | 20 | 18 | 0 | 85% | 93% |
| [1–5 au](results/intermediate_targets.tsv) | 49 | 49 | 6 | 66% | 88% |
| [5–10 au](results/cold_targets.tsv) | 10 | 10 | 0 | 30% | 68% |
| [10–20 au](results/cold_targets.tsv) | 5 | 5 | 0 | 11% | 39% |

A similar period means agreement within 20% of the RV catalogue value. Among the 59 matched RV hosts, only seven have an OpenOrbit entry. None of the 18 matched inner or 15 outer RV periods has a corresponding period in OpenOrbit under this criterion. Six of 49 intermediate periods agree. The [recovery columns](results/rv_recovery.tsv) use the public CLS simulations, requiring recovery, a period error at most 5% and a fitted minimum mass in the same range. The columns describe the RV search on its eventual observing schedules. The OpenOrbit count is a cross-match, so the two measures cannot be subtracted or multiplied to estimate joint completeness. The studies use overlapping data.

**Why fit the time series?** All 15 RV companions at 5–20 au have 47–150 retained Gaia measurements. The time span covers a median of 25% of the nominal outer period, with a maximum of 41%. The RV baseline spans at least one nominal revolution for seven of the 15. Only HD 145675 has an OpenOrbit entry. Its 1,716-day period agrees with the 1,766-day inner RV orbit and is much shorter than the 24,712-day outer RV estimate. The [joint analysis by Handley et al.](https://arxiv.org/abs/2612.06266) puts the outer period near 14,716 days. Treating partial orbits as exact radii can materially move companions between bins.

For a first validation set, HD 168443 tests the simultaneous recovery of a 58-day orbit and a 1,750-day orbit. HD 145675 tests a partial outer orbit. HD 13931 has 66 velocities covering 1.79 nominal revolutions and 100 Gaia visits covering 0.41 revolutions, with no OpenOrbit entry. For a new observation, the earlier 10-system forecasts favour HD 68988 c for fractional gain in eccentricity precision. These named systems are useful for checking the method. Use a separately held-out target sample for population inference.

## Is there an RV excess?

The nominal line sets a = 2.7 M⋆ in au and solar masses. We used the same three equal log-width intervals as the Gaia study. The central interval is within ±0.075 dex in orbital radius. Each adjacent interval covers the next 0.15 dex on its side.

| RV minimum mass | Just inside | At the line | Just outside | Hosts across the three bands |
|---|---:|---:|---:|---:|
| 0.3 to below 5 Jupiter masses | 13 | 5 | 12 | 27 |
| 5 to below 20 Jupiter masses | 1 | 2 | 1 | 4 |
| Combined | 14 | 7 | 13 | 31 |

Applying the [original mass limits](results/census.tsv) to RV minimum masses leaves four orbits in these bands. The 34 orbits in the broader comparison give no obvious narrow excess at the nominal line. The three RV recovery fractions for the broader selection are 77.7%, 73.6% and 66.6% in order. Excluding hosts in the 448-star Gaia selection gives [14, 5 and 13](results/stability.tsv) within the matched sample. A wider central interval and correspondingly wider adjacent intervals give [12, 14 and 13](results/bands.tsv). A fixed 1,400-day centre at the original width gives 9, 11 and 10. The set of orbits changes with the definition. The data do not establish a deficit either. A broad enhancement across several au, as in [Fulton et al.](https://arxiv.org/abs/2105.11584), is compatible with these findings.

**The limiting group is 0.6–0.8 solar masses.** Only one published companion meets the extended cut in 0.1–20 au around 142 such stars. In the two higher groups the counts are 31 and 52. Every one of the 12 low-mass stars with both a velocity trend and large proper-motion difference has a published stellar fit or a possible co-moving neighbour.

The [planning calculation](results/power.tsv) uses one fixed peak with a height twice the local background, a Gaussian width of 0.075 dex and a prespecified one-sided 5% test. With a flat background in log radius and the measured RV reference response, its power is about 30% for 34 independent local companions. Roughly 150 would give about 80% power for that particular single test. The actual data contain 31 distinct systems. The calculation is optimistic for unknown centres, multiple stellar groups and a fitted selection function. The benchmark counts companions in the three bands. A survey design must model the number of targets and the distribution of their observing schedules separately.

## How to search for more companions

* **Fit the entire target sample.** Start with RV-only, astrometry-only and joint fits. Preserve baselines, instrument changes, activity indicators, noise, parallax, perspective acceleration, luminous companions and multiplicity. Use one Keplerian orbit per physical companion across both instruments. Fit Hipparcos data or a calibrated historical constraint with the appropriate covariance. Avoid double-counting Gaia through overlapping catalogue summaries. Retain RV-only information when inclination is uncertain. Refit residuals for additional companions.
* **Use both positive and negative controls.** Among 69 published RV trends, 50 pass the astrometric identity checks. A [joint screen](results/review.tsv) finds 42 with HGCA χ² above 25. [An et al.](https://arxiv.org/abs/2508.08374) already report stellar fits on 27 and substellar fits on five other hosts. Eight further stars have possible [co-moving neighbours](results/neighbours.tsv). The remaining two have imaging reports for [HD 180684 B](https://arxiv.org/pdf/2010.11866#page=8) and [HD 19467 B](https://arxiv.org/abs/1311.0280). These associations do not prove what caused each signal or rule out additional planets. All 42 need explicit companion checks.
* **Calibrate the joint search.** Inject the same physical orbit into both time series on the actual dates. Draw true masses, random orientations, phases and eccentricities. Include additional inner planets, binaries, no-companion controls and the observed follow-up rules. Record which object and which period were recovered, including the four combinations of detection and non-detection. Repeat end to end. Preserve limits from partial orbits and calibrate when an apparent mass moves between classes.
* **Test the physical explanation out of sample.** Define the primary true-mass range before fitting. Retain a separate lower-mass comparison motivated by the [different mass and eccentricity populations](https://arxiv.org/abs/2612.37650). Fit occurrence per log radius with a flexible smooth turnover, a fixed period, a fixed physical radius and a snow-line component that can coexist with a common period peak. Compare the nominal linear relation, a free mass exponent and [disk models with an evolving ice line](https://arxiv.org/abs/0710.1065). Marginalize over stellar mass, metallicity and disk scatter. A convincing result should predict unseen survey data and recover the input slope in simulations. A change in radius forced by Kepler’s law at constant period cannot by itself identify the formation mechanism.
* **Expand the low-mass sample first.** Seek documented target lists, including non-detections and selection histories, from independent long-running RV programmes such as [HARPS](https://arxiv.org/abs/1109.2497). Prioritize K dwarfs, deduplicate stars, split at the survey level and preserve programme-specific sensitivities. Focus new velocities on partial outer orbits and systems where competing models predict the largest differences. For occurrence inference, retain the untriggered stars and distinguish follow-up from the original search.

[Methods and reproduction](METHODS.md) · [Study inputs](inputs/) · [Results](results/)

The delivered work is a feasibility study with actual data, catalogue comparisons and a planning calculation. The 546-star joint orbital search, joint injections and population inference remain to be performed.

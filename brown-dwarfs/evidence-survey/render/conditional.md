## 10. How much motion can the stellar planet hide?

**Absolute information makes the two hosts distinguishable.** An orbit inferred from B−A alone has four sky coefficients. At the same period the corresponding motion on A can absorb all four. We repeated that test at 17 periods for 14 systems and two alternative reductions. Relative B−A alone left zero independent coefficients in all 272 cases. With the full available data, 271 recovered all four. The exception was HD 206505 at ten days, with only two. Recovering a coefficient means it can be estimated. It may still have a very large uncertainty.

### A peak can require an impossible satellite

We scanned 10–1,000 days and used 8,192 noise trials per fit, repeating each trial with an additional random stellar planet. The statistic in each trial is the highest peak over the searched grid. A separate fit with no extra stellar motion checks the frequency-matched control. The table allows additional stellar motion at the trial frequency. Restrict the putative satellite to at most 10% of the B subsystem.

| System | Free period, d | Implied mass, Jupiter units | Mass cap | New peak, d | Noise tail | With planet on A |
|---|---:|---:|---:|---:|---:|---:|
| HD 72946 | 45.91 | 58.2 | 6.90 | 289.2 | 6.41% | 32.76% |
| HD 206893, revised | 14.76 | 3.0 | 1.60 | 15.8 | 50.35% | 61.49% |
| HD 206893, original | 15.80 | 5.1 | 1.62 | 485.2 | 6.47% | 16.81% |
| HD 4747 | 14.58 | 338.4 | 6.68 | 1,000.0 | 12.05% | 32.16% |
| Gl 758 | 122.58 | 481.7 | 3.60 | 844.0 | 29.01% | 56.70% |

At **HD 72946**, the unrestricted 45.91-day maximum had a nominal search probability of 0.85% before accounting for additional systems. Its mass is incompatible with the satellite search. After imposing the mass cap, even the strongest peak in the revised search occurs often in simulations. A planet at an unrelated period can leak through a same-period fit. None of the 32 mass-limited comparisons meets the nominal 1% threshold. The [calibrations](results/host_peaks.csv) use a fixed Gaussian covariance and a local expansion around each fitted system. The [fixed-period checks](results/host_measured.csv) and [nonlinear comparisons](results/host_nonlinear.csv) show why the approximation needs checking, especially with few images.

### Physical stellar orbits and the HD 206893 upper bound

A freely scaled apparent stellar orbit can predict an unobserved radial velocity. Require that the displacement and velocity of A come from a **single circular orbit** with arbitrary orientation, period 10–1,000 days and mass up to 13 Jupiter masses. Cover the gaps between sampled stellar frequencies by bounding how much the predicted signal can change within each interval. At each specified satellite period, project the resulting conditional 99% confidence set onto satellite mass.

| Satellite period | Revised images | Original images | Omit Gaia A | Omit A velocities | Double image errors | Omit MJD 60127 |
|---|---:|---:|---:|---:|---:|---:|
| 100 d | 1.59 | 1.95 | 2.51 | 1.67 | 2.63 | 1.75 |
| 171.4 d | 1.59 | 1.51 | 2.30 | 1.59 | 2.38 | 1.67 |
| 500 d | 0.92 | 1.10 | 1.82 | 0.92 | 1.53 | 2.22 |
| 600 d | 0.80 | 1.04 | 1.66 | 1.10 | 1.25 | 0.90 |
| 800 d | 1.15 | 1.51 | 1.98 | 1.39 | 1.70 | 1.22 |

All entries are upper endpoints in Jupiter masses for a **circular, faint satellite**. Each column refits the known system. The limits condition on the adopted noise, mass scale and locally linearized wide orbit in that fit. They apply at the stated period. They do not give simultaneous coverage across satellite periods or orbit families. The original and revised images share observations.

At 600 days the revised numerical bracket is 0.79779–0.79912. A 0.1 mas common error within each GRAVITY night raises the ceiling to 1.27. A freely fitted stellar sky ellipse with independent velocity coefficients gives 1.52 on the sampled frequencies. At 800 days on **PZ Tel** the physical orbit requirement lowers a formal ceiling from 29.15 to 8.71, still above the 6.97 Jupiter mass search range. The measurements do not give a useful exclusion there.

[Physical limits](results/host_continuous.csv) · [Eccentricities and phases](results/host_shape_summary.csv) · [Hierarchy conditions](results/host_geometry.csv) · [Interactive comparisons](REPORT.html#limits)

### What changes if either brown dwarf can host a satellite?

For **ε Indi**, a circular orbit at 100 days gives conditional upper limits of 1.45 and 1.65 Jupiter masses on Ba and Bb respectively if only one body wobbles. Allowing independent motion on the other dwarf at a grid of periods gives 3.22 and 3.07. The integrated comparison in section 4 tests a restricted mass and period region with a different orbital prior. The two results answer different questions. The [earlier ε Indi analysis](https://github.com/phillippro/Gaia-DR4/tree/770f1ab16a9a784b001313a66a3a7505d5ae119f/brown-dwarfs/epsilon-indi-checks) shares eight input files. We reproduced twelve [overlapping calculations](results/host_indi_replay.csv) to within 0.1% before changing the model. The [380 tests](results/host_indi.csv) include separate choices of Gaia weighting and imaging calibration.

## 11. One Jupiter mass on an eccentric orbit

At 600 days with A’s additional planet circular, the weakest ceiling over tested phases rises from 0.80 to 0.90, 1.04 and 1.83 Jupiter masses for satellite eccentricities 0, 0.2, 0.4 and 0.8 respectively. The last value exceeds the nominal search range. We converted selected solutions into physical three-dimensional trajectories, tried both choices for the line-of-sight orientation and refit the known bodies to the observed epochs. The test includes dynamical interactions. The companion spectra were reserved for a separate score.

| Case | Eccentricity | B and c images | A astrometry | A velocities | Mass constraint | B spectra | Total change |
|---|---:|---:|---:|---:|---:|---:|---:|
| 7 | 0.40 | +8.40 | +8.04 | −1.85 | +0.03 | −0.25 | +14.36 |
| 13 | 0.80 | −5.31 | +5.68 | −1.23 | +0.11 | −0.29 | −1.05 |
| 24 | 0.80 | −2.04 | +4.21 | −1.68 | 0.00 | −0.07 | +0.41 |
| 47 | 0.75 | −1.47 | +4.21 | −1.71 | 0.00 | −0.08 | +0.94 |

A positive change favors the known system. The sum includes the change in χ² and the change in −2 log score for one KPIC velocity difference and the 2025 HiRISE profiles. In case 13 Gaia contributes +4.80 and Hipparcos +0.88. Absolute astrometry genuinely distinguishes the hosts. Here, the image improvement nearly compensates the stellar penalty. The two velocity markers have an uncertainty of about 1.91 km/s on their difference, too large to settle this comparison.

We attempted 51 configurations. One encountered a close approach before completing prediction at the observed dates. Two more failed the first integration screen. Of ten selected joint cases with a total change at most +2, **five completed 100,000 years at two numerical tolerances**. Two others gave conflicting outcomes. Only four of the five kept every sampled pericentre above 0.01 au. The integrations omit tides and relativity. They cannot demonstrate long-term survival over the system age.

**Case 24** is a useful counterexample to a blanket exclusion. Its 5.66 Jupiter mass planet on A has a period of 191.44 days. Its satellite around B has one Jupiter mass, a period of 600 days and eccentricity 0.8. Together they cost +0.41. Holding these particular inner orbits fixed, the stellar planet alone costs +19.10 and the satellite alone +12.06 after refitting the known system. This example passes both longer integrations with sampled pericentres above 0.020 au. The search deliberately selected near-cancelling trajectories. Their scores give no discovery probability. The physical marginal likelihood still gives no preference for adding the satellite.

[All attempts](results/host_examples.csv) · [Separated data contributions](results/example_costs.csv) · [Spectroscopic predictions](results/example_spectra.csv) · [Long integrations](results/example_span.csv) · [Forecasts](results/example_separation.csv)

## 12. A choice of measurements for the next observing seasons

The best calendar depends on the question. With the number of visits fixed at 16, we scored 5,418 candidate calendars across 14 systems and tested the selected dates on fresh simulated orbits and noise. The table gives the fraction of eligible 0.4 Jupiter mass injections with a significant peak and a recovered period within 10%. Assume an additional stellar planet is possible, a period uniform in log from 60 to 650 days, independent 30 µas errors on each input per axis and a nominal single-target 1% threshold.

| Observable | Original three seasons | Revised three | Revised four |
|---|---:|---:|---:|
| Gl 758, A + (B−A) | 65.6% | 76.2% | 77.1% |
| HD 206893, A + (B−A) | 33.9% | 49.9% | 58.0% |
| HR 7672, A + (B−A) | 26.2% | 43.0% | 47.7% |
| HD 33632, A + (B−A) | 17.4% | 29.9% | 36.1% |
| HD 206893, (B−A) − (c−A) | 16.4% | 33.5% | 34.7% |

For **HD 206893** the last row gives an alternative if a precise absolute position of A is unavailable. Measure both B and c relative to A at the same time. The stellar displacement cancels in the difference. Uncertainty in c’s own orbit reduces the information, and the closest existing pair is 32 days apart. The revised three-season design recovers 59.0% at 171.4 days by this method, compared with 64.0% through the signed sum. At 500 days the revised four-season results are 32.5% and 95.2%. The methods share the B measurement. A joint fit must retain its covariance.

For the four specific, more massive cases in section 11, power to detect **any unexplained motion** reaches 90% in the four-season test if both simultaneous relative positions have independent errors at or below about 48 µas per coordinate. With absolute A and B−A the corresponding figure is about 111 µas. Those numbers describe four selected trajectories under a stable reference frame. A blind period search is harder. Separate position offsets per season lower the 60–650 day recovery on HD 206893 from 58.0% to 32.1% for the sum, and from 34.7% to 7.3% for the difference.

**Observing priorities.** Keep CD−35 2722 B first for independent velocity and line-shape measurements. Gl 758 is the most sensitive of the 14 targets for the simulated broad-period comparison. For HD 206893, pair the sky measurements with velocities of B over multiple seasons. A single season can lose nearly all the velocity difference to a zero point and slope. For the revised four-season HD 206893 calendar the first proposed dates are 29 April, 26 July, 16 September and 19 November 2027. These are visibility windows. No time has been booked and instrumental feasibility remains to be established.

[Interactive calendars](REPORT.html#timing) · [Exact times](inputs/sum_extended.csv) · [Period recovery](results/sum14_calendar_summary.csv) · [Relative contrast](results/contrast_calendar_summary.csv) · [Four-orbit precision test](results/contrast_sensitivity.csv) · [Methods 117–128](METHODS.md)

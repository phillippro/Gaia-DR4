# HD 4113 • What can new HARPS velocities test?

**Observing forecast · 25 December 2026**

[Observing note](HD4113_HARPS_forecast.pdf) · [Proposed visits](harps_2027.csv) · [Forecast comparisons](designs.csv) · [Input archive check](eso_position.csv)

The useful measurement is the shape of the stellar velocity curve around the September 2027 periastron. Four new velocities could halve the timing uncertainty. The two competing imaging solutions predict almost the same changes in stellar velocity. A new relative position of C, together with better measurements of b's astrometric reflex motion, would be more informative for the orbital geometry.

## Practical recommendation

Use the same HARPS configuration on **27 and 28 September and 1 and 2 October 2027** around 05:00 UTC. The Chilean nights start on the preceding calendar dates. Favor 27 September and 2 October if only two nights are possible. Four consecutive nights from 28 September through 1 October also give an expected timing error near 1.8 h. These forecasts are conditional on receiving usable data. No observing request has been submitted.

The H fit predicts periastron on 28 September at about 05:40 UTC, with a central 68% range of approximately 02:30 to 08:55 UTC. The planet's stellar RV signal peaks almost two days later. A target list or exposure time should be checked with the instrument team. Retain the barycentric exposure times, wavelength solution, pipeline version, uncertainties, line bisectors, profile widths, activity indices, simultaneous reference or sky setup, and drift information. Revisit timing if earlier RVs become available.

An [ESO raw archive](https://archive.eso.org/programmatic/) position query on 25 December 2026 identified one HARPS science exposure labelled HIP3391 from 22 November 2015, programme 096.D-0402(A). See [query](position_query.txt) and [answer](eso_position.csv). No velocity was inferred from the inventory. ESO documented a [2020 offset](https://www.eso.org/sci/facilities/lasilla/instruments/harps/news.html) and expects another after the [June 2026 fibre exchange](https://www.eso.org/sci/facilities/lasilla/instruments/harps/news/harps_upgrade_2026.html). Without a validated cross-era tie, the old spectrum alone does not establish the new zero point. The [normal Period 118 deadline](https://www.eso.org/sci/publications/announcements/sciann17811.html) has passed. The [call](https://www.eso.org/sci/observing/phase1/p118/CfP118.pdf) offers HARPS only in visitor and designated visitor modes. Section 4.7.1 describes a coordinated HARPS/NIRPS time share arranged before proposal submission. For September 2027 check whether an approved programme can accommodate this target within its authorized scope.

## How to interpret the numbers

We use the [public-input orbit fits](../README.md) and their [Kozai–Lidov classifications](../DYNAMICS.md). H uses four remeasured SPHERE H2 positions. L uses two published positions. The other observations overlap, including 459 public stellar RVs, calibrated Hipparcos and Gaia astrometry and two GRAVITY positions. We process the 19,200 joint draws per fit separately.

- **Observable.** The stellar RV is the sum of two Jacobi Keplerian reflex velocities. The inner periapse argument is stellar and the outer argument is relative. The calculation is cross-checked against the barycentric stellar velocity. In this model the sky node is absent from the line-of-sight velocity. RV measurements can still update correlated quantities in the joint posterior.
- **New zero point.** The forecast discards the constant component using orthogonal contrasts, equivalent to integrating out one flat instrument offset. A single new velocity then carries no orbit information on its own. A future change of instrument configuration could require more offsets.
- **Noise.** For the main calculation the covariance in (m/s)² is 4 times the identity plus 4 exp(-|Δt|/5 days). The independent component includes instrumental errors and any rapid variability. These are planning assumptions. An optimistic 1 m/s independent case and a 4 m/s independent case with the same correlated component give about 0.9 and 2.1 h respectively for the four selected visits. No HARPS precision was fitted for this star.
- **Optimizing cadence.** [Date search](date_search.csv) compares all two- and four-date combinations from 23 September to 6 October at 05:00 UTC. The objective is estimating periastron time for H under the stated covariance. Alternating chains train a linear estimator. The other chains test its expected squared error, integrated analytically over the noise. The [design table](designs.csv) averages both splits. Columns beginning with H or L report forecast RMS errors, including the RMS error of the binary libration indicator in the KL column. For the actual simulated posterior probabilities use [simulations.json](simulations.json).
- **Posterior simulation.** For the four-night plan we generated 4,096 prospective datasets from each fit, stratified by the periastron time of the injected draw. Each was compared against all retained draws under the free-offset Gaussian likelihood. The reported 1.6 h is the square root of the mean conditional variance. The H mutual inclination uncertainty remains about 16.2 degrees. The central 68% of predicted updated H libration fractions is about 69.3% to 70.1%, near today's 69.6%. This is uncertainty about the *effect of a future measurement*. It cannot measure formation probabilities.
- **Comparing H and L.** For design purposes we assign equal weights to the two fitted predictive distributions. Four RVs give 50.6% expected optimal classification accuracy in the empirical mixture. A separate [sky calculation](sky_comparison.json) using the closer predicted median gives 97.1% for one unbiased relative position on 15 August 2027 with independent 2 mas errors per coordinate. The medians differ by 8.22 mas. These are prospective success rates under specific decision rules. They cannot establish odds for either fit from existing observations. Even a precise measurement of C alone cannot establish KL excitation.
- **Longer monitoring.** In the illustrative 34-visit case, six seasonal visits each year from 2027 through 2031 plus four visits on 26 and 28 September and 2 and 4 October 2027 give about 55% predictive discrimination with a stable zero point. This example uses the `four_flanks` schedule for the passage. The recommended `preferred4` dates come from the separate timing optimization. Future absolute astrometry or additional imaging could change this result.
- **Interactions.** [A separate check](interaction.json) integrates 960 states per fit from epoch JD 2460627.661 using REBOUND IAS15 and the inner 1PN correction. The median peak-to-peak difference between direct and Keplerian stellar RVs across the four visits is 0.84 m/s, with median noise-weighted significance near 0.28 after removing the offset. The second check replaces the node of b by a random angle before repeating the direct integrations. The two Keplerian predictions for each such pair agree identically. This test uses the same osculating initialization without refitting the historical observations. Its differences include short-period effects and relativity. Several physical effects can produce such differences.

The [visit grid](visits.csv) takes 26 September at 05:00 UTC as its common reference. The [recommended table](harps_2027.csv) and the [curve](curve.csv) take 27 September at 05:00 UTC. Each difference is formed within a draw before taking quantiles. Velocity intervals show the model spread alone. La Silla geometry uses [ESO's telescope coordinates](https://eso.org/sci/facilities/lasilla/telescopes/3p6/overview.html). Offline Astropy ephemerides and estimated future Earth orientation suffice for planning. Refresh barycentric corrections with up-to-date timing data for science reductions.

## Reproduction

From `hd4113/student/harps`, check the published tables with Python 3.9 or later. The default check uses the standard library and requires no downloads.

```sh
python3 -S verify.py
```

To regenerate the calculations, first follow the [student workflow](../README.md#recompute-the-posteriors-from-public-inputs) through the full `analysis/kozai.py` run. The forecast reads H and L from `hd4113/calibration/work/inference/samples/` and requires the matching classifications in `hd4113/student/work/kozai/`. The quick dynamics test does not create them. The loader checks the input draw order, integrator source and settings. These working files are excluded from Git.

Use a working copy to preserve the published results. From `hd4113/student/harps` run

```sh
python3 -m pip install -r requirements.txt
sh ../../calibration/dynamics/build.sh
python3 forecast.py
python3 simulate.py
python3 curve.py
python3 interaction.py
python3 note.py
python3 verify.py --samples
```

The first two scripts compute the [ephemeris](ephemeris.json), [current dispersions](before.json), candidate schedules and posterior forecasts. The next two compare sky predictions and test the effect of interactions. The final check also verifies the posterior identities and recalculates the predicted velocity changes at the four proposed visits. To rerun with new data, regenerate the [student results](../results/) as well. A new fit can change the best dates.

The dynamics build needs C and C++17 compilers and REBOUND 4.6.0. The chart uses ReportLab, Matplotlib fonts and PyMuPDF. Some Astropy releases emit future Earth-orientation and leap-second warnings in offline mode. The intended precision of this forecast is minutes to hours. The exercise excludes weather losses, precision changes from starspots or flares, unknown companions and calibration changes between the proposed visits.

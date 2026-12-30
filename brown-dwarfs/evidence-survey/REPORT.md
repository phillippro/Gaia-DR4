# Which body is moving?

**A joint search for companions to brown dwarfs** · 30 December 2026

[Interactive results](REPORT.html) · [Printable report](REPORT.pdf) · [Methods](METHODS.md) · [Inputs and references](SOURCES.md) · [Reproduce the analysis](REPRODUCTION.md)

## Findings

**No new exomoon is secure in this analysis.** A roughly 170-day variation is measured in CD−35 2722 B. A planet around A cannot directly produce that variation in the spectrum of B. On the **same 22 nights**, the satellite Bayes factor changes from **75.9** with rigid shifts to **0.040** with changes in width and asymmetry coupled to velocity. An external spectral template gives **4.68**. The outcome depends strongly on the spectral model. The exposures overlap [the discovery data](https://doi.org/10.1038/s41586-026-10751-w). The satellite interpretation needs an independent test.

**HD 206893 shows why absolute astrometry matters.** We recovered the missing Gaia series for the star. On a common orbital range, stellar velocities and Gaia jointly favor assigning a forced wobble to B by 2.24 to one. The physical comparison against the known system gives B/0 = 0.962 and AB/A = 0.991. An additional orbit on B is unnecessary.

**The 600-day mass constraint depends on the orbit.** With revised HD 206893 positions, a faint circular satellite and one possible circular planet around A, the conditional 99% upper mass is 0.80 Jupiter masses. Omit the Gaia astrometry of A and it rises to 1.66. An eccentric satellite of one Jupiter mass can still fit in an interacting system. Sections 10–12 compare [the measured limits](results/host_continuous.csv), [longer integrations](results/example_span.csv) and a second way to cancel the stellar motion using [simultaneous astrometry of c](results/contrast_calendar_summary.csv).

**The search covers 89 systems, 69 with two Gaia tracks.** Among 86 reference comparisons the largest B/0 is 1.171 (GQ Lup) and the largest AB/A is 1.131 (AL 189). We assess CD−35 2722, the Gl 229 binary and the J2325 blend separately. The sample includes unconfirmed companions and objects near the stellar boundary. It cannot support an occurrence-rate estimate. **ε Indi Ba/Bb and G 210−26 B** place useful constraints on massive satellites in restricted period ranges.

**The clearest independent test on a stellar host is J1351.** Three APOGEE visits cut the 1.26-day period share within the stellar model from 6.28% to 0.25%. On J1316 the candidate transit periods depend on the extraction and neither has convincing support from the other surveys. Sections 5–7 describe the wider sample and the new joint tests.

**Where to look.** The [interactive explorer](REPORT.html) compares transits, line-shape treatments, period recovery and possible observing programs. The [full index](results/overview.csv) gives each system’s Gaia IDs, period range and source row. The [public repository](https://github.com/phillippro/Gaia-DR4/tree/main/brown-dwarfs) contains the earlier work. This analysis is in the local `evidence-survey` directory.

## 1. What the absolute astrometry adds

Let A be the primary and B the imaged companion. We fit a wide orbit and known companions in every hypothesis. The signs of a short-period displacement can be checked before any statistical comparison.

| Measurement | Additional body around A | Additional body around B |
|---|---|---|
| Gaia along-scan position of A | Project the wobble of A | Zero direct effect |
| Gaia along-scan position of B, if resolved | Zero direct effect | Project the wobble of B |
| B relative to A | Subtract the wobble of A | Add the wobble of B |
| Another body c relative to A | Subtract the same wobble of A | Zero direct effect |
| Stellar or companion radial velocity | Changes A's velocity | Changes B's velocity |

These predictions hold at fixed subsystem mass and wide orbit in the hierarchical approximation. They apply to the measured light centroid. If the inner object is luminous, its flux can reduce or reverse the photocentre excursion. A relative orbit can be copied between hosts by changing the sign of the displacement. Absolute astrometry, velocities, or a third object's position can then reject one copy. Sparse sampling, orbital inclination, blending and covariance with proper motion determine how much information survives.

**Why Gaia A was missing in the first HD 206893 fit.** The original request failed during DNS resolution (curl error 6). The first search missed the local [batch a102.parquet](https://github.com/phillippro/Gaia-DR4/blob/90359cd1e0169e15730e90cedb4ce2149b37d736/rv-accelerations/HipDR4/al/a102.parquet). The exact source ID is `6843672087120107264`. We recovered it and independently checked [the epoch data](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html). Of 96 transits, 56 passed the working cut, with 476 CCD observations. All 56 identifiers match the earlier reduced series. The largest difference is 0.000187 mas. See the [replay](results/gaia_replay.csv) and [earlier retrieval record](../host-test-gaia/METHODS.md). The fit uses A's epoch data and 51 Gaia radial velocities. It has no separate absolute track for HD 206893 B.

### How to read the comparisons

0 means the known system with no extra body. A and B add an inner orbit on the named host. AB adds both. Each ratio is a **Bayes factor**, the likelihood integrated over the stated priors for the numerator divided by that for the denominator. A factor near one can mean that the data have little sensitivity. AB/A is the test for a satellite after allowing an unknown stellar planet. For CD−35 2722 we also quote (Z_B + Z_AB)/(Z_0 + Z_A), with equal prior weight on the two choices for A. Satellite occurrence is a separate prior. A hypothetical 1% prior would rise to 43.3% under the rigid 24-date fit but fall to about 0.04% under the 22-date shape-coupled fit. Neither calculation corrects for selecting this target after the discovery.

## 2. CD−35 2722 B

### Distinct observations and rigid-spectrum extractions

We matched 21 of 22 public nights to the 23 published measurements. Adding only the two publication-only nights, 11 January and 10 February 2026, gives 24. The extra pair contributes one velocity difference with its own zero point. We use two Gaia tracks, relative imaging including our GRAVITY reduction, and velocities of B. Each extraction has its own fit. We average over seven specified noise models with equal prior weight. Each row gives a different use of the same observations.

| Reduction | A/0 | B/0 | AB/A | B/A | B with A marginalized | Range over repeats | 104–123 d |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Joint spectrum | 0.477 | 69.3 | 89.0 | 145.4 | 75.7 | 61.8–100.3 | 0.37% |
| Empirical template | 0.553 | 62.6 | 53.4 | 113.2 | 59.3 | 46.9–83.3 | 0.67% |
| Synthetic template | 0.897 | 13.8 | 9.158 | 15.4 | 11.6 | 6.8–16.2 | 30.39% |

The joint extraction infers a common spectrum, continuum, atmospheric terms and velocities together. Its satellite solution gives a period of **169.4 [166.5, 172.3] d**, a dark companion mass of **0.71 [0.53, 1.09] Jupiter masses**, an RV semiamplitude of 227 [191, 279] m/s and a reflex semimajor axis of 0.178 [0.139, 0.276] mas. Values in brackets are 16th–84th percentiles conditional on a companion. The synthetic template leaves appreciable probability near 110 days.

**The information comes mainly from B's velocities.** With 22 nights, the log evidence increase attributable to sky data in the joint extraction is 0.037, including 0.010 from Gaia. The sky data contribute a factor of only 1.038. A stellar planet cannot produce a short-period velocity of B in this model. A moving spectral line pattern on B, instrument effects or an inadequate noise model can still imitate a satellite.

We also learned templates without one observing season, fitted the orbit without that season and tested its predictions. The three groups held out 11, 9, 2 nights. Their individual predictive factors are 99.91, 25.08, 4.17. These tests share training data and must be read separately. The original Gaia XML ordering affected a grouped-only sensitivity calculation. The corrected runs sort the transits before grouping.

[Distinct-night accounting](results/cd_unique.csv) · [Evidence](results/cd24_odds.csv) · [Posterior intervals](results/cd24_posterior.csv) · [Sky contribution](results/cd_angular.csv) · [Withheld seasons](results/cd_seasons.csv) · [Noise sensitivity](results/cd24_noise.csv) · [Occurrence assumptions](results/cd24_priors.csv)

### The largest uncertainty is what moved the lines

Moving an entire absorption line changes its apparent velocity. Changing one wing of the line can also move the estimated velocity. A planet around A has no direct way to do either to B. The distinction matters for interpreting the 169-day signal.

For the **22 dates with public spectra**, we measured a translation, a symmetric distortion and an asymmetric distortion together. We allowed every date its own translation before looking for any period. The asymmetric changes peak at **165.5 days**, close to the **168.4-day** peak of the rigid shifts. A smooth correlated-noise model produces an equally high peak somewhere in the search in 15% of simulations. The period match on its own is inconclusive.

The table shows how the satellite odds change when the apparent translation can also track measured distortions. “Neither” still measures and adjusts both distortions in the pixels. It fixes both additional velocity responses at zero. The rigid fit in the previous table used only translations and included two more dates.

| Velocity response allowed | B/0 | AB/A | B with A marginalized | Range over repeats |
| --- | ---: | ---: | ---: | ---: |
| Neither | 765.3 | 722.1 | 748.7 | 596.3–910.2 |
| Symmetric changes only | 284.5 | 138.7 | 212.9 | 183.4–264.2 |
| Asymmetric changes only | 0.033 | 0.035 | 0.033 | 0.022–0.048 |
| Both | 0.038 | 0.042 | 0.040 | 0.036–0.042 |
| Both, narrower slope prior | 0.029 | 0.026 | 0.028 | 0.021–0.034 |
| Both, wider slope prior | 0.039 | 0.041 | 0.040 | 0.030–0.052 |
| Both, 3.5 km/s kernel | 0.031 | 0.046 | 0.036 | 0.036–0.037 |
| Both, 2 km/s kernel | 0.065 | 0.059 | 0.063 | 0.060–0.067 |
| Rigid, reoptimized | 59.9 | 41.1 | 52.1 | 39.8–58.8 |
| Neither, reoptimized | 827.6 | 1,244 | 990.7 | 740.1–1,277 |
| Both, reoptimized | 0.050 | 0.042 | 0.047 | 0.037–0.053 |

The fitted response to the asymmetric component is **-0.53 [-0.57, -0.50]** in the reference basis without a satellite. The same distortion model without a satellite has log evidence 13.4 above an uncoupled satellite fit. Across the two slope priors and the different kernel widths, allowing asymmetry changes the conclusion. Within the coupled model alone, the 95th percentile of satellite mass *if present* is 0.87 Jupiter masses. The shape family was developed on these spectra, so this number is model-dependent.

**What supports the line-shape interpretation?** The two telescope nods give a correlation of 0.945 in the odd distortions. When a complete season is withheld from template learning, a rigid shift measured in one wavelength half correlates with asymmetry in the other at −0.82 and −0.91, depending on direction. Reoptimizing the full model on 562,376 pixels reproduces the asymmetric variation with correlation 0.998. A separate injection test recovers 97.5–102.7% of imposed shifts when the response is fixed. This checks local sensitivity to a real translation.

**What remains uncertain?** The independent 1800 K synthetic template gives much weaker evidence for asymmetric changes. The pixel tests share the observing conditions and some calibration information. Their agreement cannot tell us whether the cause is B’s atmosphere, instrumental response or the way the spectrum is inferred. A smaller orbital signal might coexist with any of these.

| Additional check with both slopes | B/0 | AB/A | B with A marginalized |
| --- | ---: | ---: | ---: |
| Short wavelengths, separate predictor | 0.062 | 0.032 | 0.049 |
| Long wavelengths, separate predictor | 0.150 | 0.164 | 0.156 |
| Odd orders, separate predictor | 0.109 | 0.099 | 0.105 |
| Even orders, separate predictor | 0.040 | 0.023 | 0.033 |
| External synthetic spectrum | 4.540 | 4.887 | 4.680 |

[Velocity and shape series](results/cd_doppler_nights.csv) · [Model comparisons](results/cd_doppler.csv) · [Full pixel refits](results/cd_nonlinear.csv) · [Separate nods](results/cd_nod_differences.csv) · [Separate wavelengths](results/cd_profile_splits.csv) · [Injections](results/cd_doppler_injections.csv) · [Period tests](results/cd_doppler_period.csv)

### Does a second spectrograph resolve the ambiguity?

A [Keck/KPIC observation](https://arxiv.org/pdf/2511.19588#page=13) of the velocity of B relative to A supplies an independent date. With the quoted 100 m/s error and no additional offset the 24-night factor rises from 75.7 to 86.3. The 22-night coupled result moves from 0.0396 to 0.0406. Uncertain zero points weaken this comparison. The [offset tests](results/cd_kpic.csv) use that datum once.

### Can a line correction erase a real orbit?

Use the exact [published waveform](https://github.com/kevinmhoy/Nature_Hoy-2026/blob/fd648c9d06069b0d3f45415f27a15a39435c8e8c/Keplerian_Fitting/datalogs/CD352722/Updated_Open_K2_Priors/k1/tables/param_minimal.dat) at 171.112 d. Protect this waveform by projecting it out before learning the line correction. Then estimate its signed amplitude. Values are in m/s, with one standard deviation. The published series has 23 dates and the other reductions have 22. The first column holds the observing nights fixed. The four low measurements were identified retrospectively.

| Spectrum | Same 21 nights | All available | Omit four lows |
| --- | ---: | ---: | ---: |
| Published RVs | 320 ± 22 | 320 ± 20 | 232 ± 58 |
| Rigid spectrum | 216 ± 24 | 222 ± 24 | 128 ± 64 |
| Empirical shapes | 106 ± 68 | 120 ± 70 | 44 ± 94 |
| Nonlinear fit | 112 ± 70 | 131 ± 71 | 47 ± 95 |
| Observer frame | 167 ± 121 | 209 ± 126 | 120 ± 140 |
| External spectrum | 289 ± 52 | 303 ± 48 | 248 ± 106 |

For the empirical shape fit on 22 nights, conditional measurement noise accounts for 24 m/s and uncertainty in the correction and noise parameters for 65 m/s in quadrature. The published phase was selected from these data. This test measures how much of that pattern different reductions retain.

We also inserted opposite signed shifts into **562,376 actual spectral pixels**, relearned the templates and repeated the extraction. A true 318 m/s displacement produced a 308 m/s change under the coupled model with a 250 m/s amplitude prior. A zero-centroid asymmetric distortion with a 650 m/s shape coefficient produced 258 m/s of apparent displacement. Its measured asymmetry has the opposite sign from the real one when the velocities have the same sign. This particular distortion alone cannot explain both observations. A different response to activity or a real orbital contribution remains possible.

A [rotation check](results/cd_spin.csv) integrates all phases at 2–15.6 hours and at 10–300 days, including the finite integrations. The slow signal wins by 9.06 log units for the published velocities and 7.36 for the rigid reduction. But the odd line change also prefers slow variability by 9.20 log units. Rejecting a coherent rapid sinusoid does not establish an orbital origin.

[Protected amplitudes](results/cd_clock_protected.csv) · [Proper amplitude priors](results/cd_clock.csv) · [Pixel injections](results/cd_clock_response.csv) · [Sign check](results/cd_clock_phase_response.csv)

### Do all the lines of B move together?

An orbit should shift the lines together. The [new test](results/cd_color_lines.csv) gives each wavelength a score based on how strongly the line changes its velocity information between 1,700 and 1,900 K in model spectra. It measures differences after giving every night its own common velocity, line depth and shape. A negative number means a **smaller** signed velocity amplitude in lines whose sensitivity increases at higher temperature. These are m/s per standard deviation of the score, at the published 171.112-day phase.

| Pixel fit | 22 nights | Omit four lows |
| --- | ---: | ---: |
| Baseline fit | -28.2 ± 7.4 | -22.0 ± 20.6 |
| Clearer pixels | -27.2 ± 8.3 | -8.6 ± 22.9 |
| Observer model | -21.5 ± 8.6 | -6.9 ± 21.9 |
| Wider errors | -14.6 ± 9.4 | 7.4 ± 23.2 |
| Long wavelengths | -33.3 ± 8.6 | -24.6 ± 23.8 |
| Short wavelengths | -7.2 ± 15.9 | -6.9 ± 43.4 |
| Omit reddest order | -8.4 ± 10.1 | -10.8 ± 27.8 |

The apparent difference survives tightening the atmospheric transmission cut from 90% to 97%. It weakens when omitting the reddest order, omitting the four lows, or allowing larger observer and detector residuals. An [injected common velocity](results/cd_color_injections.csv) of 318 m/s gave only 0.35 m/s in this diagnostic. A 100 m/s differential shift gave 94.1 m/s.

The effect has limited specificity. With every detector allowed its own other changes, **94 of 511** deliberately [misaligned labels](results/cd_color_offset.csv) give a larger standardized difference. The blind 10–800 day [search](results/cd_color_period.csv) of the initial linear measurement peaks at 13.17 d, with a tail fraction of 0.20 under independent noise. This is a warning about wavelength dependence. It neither independently confirms a 171-day clock nor establishes a particular atmospheric mechanism.

[All nonlinear refits](results/cd_color_nonlinear.csv) · [Shape freedom](results/cd_color_profiles.csv) · [By detector](results/cd_color_segments.csv) · [Annual controls](results/cd_color_controls.csv)

### Can a rotating surface mimic the orbital signal?

One simple brightness difference between the two halves of the disk can shift the centroid. It predicts the wrong sign for the observed line asymmetry. A flexible model of four rotating strips on each side can match the velocity, skew and a temperature-sensitive response both with and without the proposed orbital motion. Yet each fitted surface predicts a **positive** change of velocity with wavelength, where we measure a **negative** change. Learning a surface in one half of the spectrum also fails to predict the other half.

Require the same surface and velocity to explain both halves of the spectrum. Allow surface contrasts to change with wavelength. The table shows the larger loss in the two bands after inserting and measuring the fitted map. In this example a value below 33.80 fits inside the two reference uncertainty regions.

| Maximum change of a local mixture weight | No orbital shift | Published shift of 318.48 m/s |
| --- | ---: | ---: |
| 50% | 77.64 | 29.65 |
| 70% | 28.68 | 27.62 |

The shift helps under the more restrictive surface model. At the larger cap either shift fits. When changing the local line spectrum, four of eight models admit both shifts, two admit just the published shift and two admit neither at 70%. The surface changes were allowed to follow the proposed 171-day waveform. They would require a physical mechanism to stay coherent for so many rotations. A model passing this test is a possible explanation of the selected statistics. It has no measured prior probability here.

[Line measurements](results/cd_surface_steps.csv) · [Withheld coefficients](results/cd_pattern_held.csv) · [Common surface test](results/cd_split_replay.csv) · [All bounds](results/cd_split_tests.csv) · [Methods 102–104](METHODS.md)

### Do two proposed satellites survive each other’s gravity?

The [preprint](https://arxiv.org/pdf/2607.05193#page=7) gives a 169.45- and 87.46-day pair. The authors’ [updated two-orbit solution](https://github.com/kevinmhoy/Nature_Hoy-2026/blob/fd648c9d06069b0d3f45415f27a15a39435c8e8c/Keplerian_Fitting/datalogs/CD352722/Updated_88_day_K2/k2/tables/param_minimal.dat) gives 171.45 and 87.35 days. We first reproduced all 23 velocity residuals of the updated solution. We then let both proposed satellites perturb each other. A limit based on the host star's tide alone does not test those interactions.

For a 31-Jupiter-mass subsystem seen edge-on, initializing the archived solution at the first observation changes the predicted velocities by **271 m/s RMS** if the satellites move in the same direction and **25 m/s** if their orbital angular momenta point in opposite directions. In a separate circular phase grid at the preprint periods and amplitudes, 6 of 256 same-direction starts and all 256 opposite-direction starts met our finite 1,000-year retention criterion. Those counts describe the particular grid.

We therefore refitted the published velocities with the interactions included. Each row is an example found by local optimization, with the same observation errors, fitted zero point and fixed jitter. The two-orbit examples kept both semimajor axes within 20% at the ends of integrations 1,000 years forward and backward. The velocity data overlap the spectroscopy above. These χ² comparisons are separate from the joint Bayes factors.

| Velocity fit | Outer days | Inner days | Parameters | χ² |
| --- | ---: | ---: | ---: | ---: |
| One eccentric orbit | 171.58 | — | 6 | 17.24 |
| Two circular, same direction | 170.80 | 70.25 | 7 | 19.55 |
| Two circular, opposite directions | 172.61 | 87.29 | 7 | 18.16 |
| Eccentric outer, opposite directions | 175.22 | 87.44 | 9 | 13.59 |
| Both eccentric, opposite directions | 175.28 | 88.44 | 11 | 11.72 |

A single eccentric orbit fits these velocities at least as well as either circular pair shown. The surviving same-direction example shifts to about 70 days for the inner orbit. Opposite directions can retain a period near 87 days. The eccentric examples improve the residuals with more parameters. Neither the orbital directions nor a second satellite are established. These finite integrations neglect the host star's tide and cannot show survival over the system's age.

[Phase tests](results/cd_mutual.csv) · [Archived solutions](results/cd_archived_dynamics.csv) · [Nodal angles](results/cd_archived_angle_bins.csv) · [Interacting fits](results/cd_refit_dynamics.csv) · [Forward and backward checks](results/cd_refit_checks.csv)

### A test on six reserved observing dates

The [six additional CRIRES+ dates](spectral/future_spectra.csv) run from 8 March to 5 November 2026. Their scheduled public releases are in March–November 2027. We used their times for prediction. We rehearsed a six-date reduction on older spectra, preserving the independent velocity zero point, the even and odd profile measurements and their full covariance.

At a nominal 1% false-positive threshold, the [simulated test](spectral/profiles/predictive_linear.csv) distinguishes an uncoupled satellite from the coupled no-satellite model about 99% of the time for steady or representative historical shapes. It falls to 34% if profile changes closely imitate the orbital prediction. When *both* models allow a velocity response to line shape, power for the remaining satellite is only 4–5%. The practical goal for those dates is to test what explains the large velocity excursions. A small moon would remain hard to detect.

[Independent reducer](spectral/reduce_reserved.py) · [Predictive score](spectral/score_profiles.py) · [Three-run calibration](spectral/linear_forecast.py)

### Planning a separate observing campaign

The seven dates in section 9 are preferred for testing the host. These earlier power calculations assume a rigid spectrum. The proposed spectroscopy dates at Paranal are **5 and 20 January, 5 March, 5 September, 20 October and 20 December 2027**. The simulations assume an instrument with a stable velocity zero point and 50 m/s formal errors on B. They include posterior uncertainty and additional scatter. The comparison uses a nominal 1% false-positive rate estimated on simulated controls. The power in each column refers to a distinct test.

| Add two relative positions | Dates in 2027 | Power against no B orbit | Power against short alias |
| --- | ---: | ---: | ---: |
| Spectra only | — | 36.8% | 80.1% |
| 100 µas per coordinate | 09-05 and 11-05 | 51.1% | 80.6% |
| 30 µas per coordinate | 09-05 and 10-20 | 76.6% | 80.7% |

The 30 µas case is an optimistic precision target. Some simulated predictions in this case have few effective supporting draws. The 100 µas case provides a less demanding comparison. The forecasts condition on the data already used to propose these dates and require separate validation with independent measurements. Instrument availability, allocation and achieved precision remain open.

[Visibility and sky conditions](spectral/design_dates.csv) · [Power and calibration](results/design_refine_power.csv) · [Numerical reliability](results/design_refine_fits.csv)

### Predictions for a common spectrograph

Subtract the velocity of 5 January from that on each later date. The middle column describes physical motion. The last two columns include the conditional noise and 50 m/s formal error on both visits. These differences share a reference date. Their errors are correlated.

| Later date | Physical median (m/s) | Observed median (m/s) | Observed 90% interval (m/s) |
| --- | ---: | ---: | ---: |
| 2027-01-20 | -83 | -97 | -258 to 66 |
| 2027-03-05 | -241 | -255 | -666 to 206 |
| 2027-09-05 | -111 | -113 | -555 to 298 |
| 2027-10-20 | 88 | 92 | -194 to 326 |
| 2027-12-20 | -49 | -46 | -235 to 138 |

[All predicted differences, including alternate periods and sky positions](results/reserved_contrasts.csv)

## 3. HD 206893 and the host ambiguity

**With separate physical priors, the known system suffices.** A/0 is 0.618, B/0 is 0.962 and AB/A is 0.991. These [reference fits](results/sky_velocity.csv) allow c to orbit the star. They include 56 Gaia positions and 51 Gaia radial velocities of A, other stellar velocities, Hipparcos scans, relative imaging, and the companion spectroscopy available for this test. We used the likelihood across each of [22 reconstructed GRAVITY fields](results/hd206893_fields.csv), 13 on B and nine on c. Several measurements of c have competing positions. Fitting the entire field lets those alternatives enter once each, replacing the previous point locations.

### Is the same angular wobble equally plausible on either body?

Take any trial orbit in B−A and put exactly the same trace on the opposite host. Reverse its sign and scale its mass using the two different subsystem masses. The residual on B−A is then the same at fixed wide-orbit parameters. A’s absolute positions retain the displacement only under the A hypothesis. Its velocities probe the line-of-sight motion. They can be insensitive to a nearly face-on orbit. Relative observations of c also respond to A. This is why the two hosts need not fit equally well.

| Selection | A/0 | B/0 | B/A | Gaia A | Hipparcos A | RV A | c−A | ln(B/A) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Shared orbit range | 0.464 | 1.037 | 2.239 | 0.127 | -0.001 | 0.678 | 0.003 | 0.806 |
| 470–540 days | 0.511 | 0.896 | 1.740 | 0.370 | -0.008 | 0.180 | 0.012 | 0.554 |
| 277.59 days † | 0.011 | 0.968 | 99.5 | 2.587 | -0.157 | 2.230 | -0.060 | 4.600 |

In this [transfer test](results/matched_attribution.csv), the last five columns use natural logarithms. We average the four channels’ contributions over every order of adding them to the relative-motion fit. The signed shares sum to the total before rounding. B/A is the geometric average across runs. The separately summarized A/0 and B/0 need not divide to exactly this value. The transfer uses the same orbital range for the two hosts. Its purpose differs from the physical search in the preceding paragraph.

- **Shared range.** Require the orbit to fit the adopted size limits on both sides. The two largest contributions are 0.678 log units from stellar velocities and 0.127 from Gaia. The stellar data can separate the origins even though the B model barely improves on 0.
- **470–540 days.** Relax the size cuts to test the previously discussed signal. Here Gaia provides more of the separation. The interval was selected after examining the data.
- **277.59 days.** Fix the period and require an appreciable amplitude, equivalent to 1.2–2.6% of the B-subsystem mass. The dagger flags sensitivity to the numerical integration. A large B/A here mainly rejects the imposed alternative on A.

A [separate integration](results/assign_temper.csv) includes the B spectra, inserts the extra orbit into the base solution and compares the estimate from the reverse direction. The forward and reverse estimates are cross-checks of the same ratios.

| Selection | A/0 | B/0 | B/A forward | B/A reverse |
| --- | ---: | ---: | ---: | ---: |
| Shared orbit range | 0.441 | 1.026 | 2.327 | 2.664 |
| 470–540 days | 0.515 | 0.850 | 1.649 | 1.406 |
| 277.59 days | 0.012 | 0.911 | 78.4 | 85.5 |

### What changes when a period or reduction is selected?

An early 500-day concentration was sensitive to the July 2023 GRAVITY observation at MJD 60127. In that fit, removing the observation reduced the probability in the window from about 53% to about 2%. In the reconstructed survey the 0.6–1 Jupiter mass, 60–130 day [cell](results/mass_period.csv) gives B/0 of 1.77 under one calibration and 0.76–0.86 under three alternatives. The wider search shows no comparable preference. These cases share science exposures and should be compared separately.

### Predict Gaia positions from the other observations

Withhold the stellar Gaia sky data from the orbit fit. Remove the six fitted frame directions from the data and each predicted track. Under the known system the RMS drops from 371 to 65 µas. In an independent-noise simulation with the fitted orbital uncertainties, **96.6%** of blind searches reached at least the observed maximum. At specified periods 277.59 and 500 d the tail fractions are 0.531 and 0.386. A small measured peak is compatible with the predicted stellar motion. A satellite acting only on B would not be directly visible in this series.

We repeated the prediction on twelve other stars. These are simulation upper-tail fractions under the adopted noise model, each with a frequency search where appropriate. HR 7672 has more total scatter than expected, but the largest peak as a fraction of the total is unexceptional. Several stars show unusually low scatter. The peak fraction helps check whether a conservative noise scale has hidden a prominent periodic component. PZ Tel has 64 visits in this stricter control and 69 in the reference survey.

| Star | Visits | Before (µas) | After (µas) | Total scatter p | Peak p | Peak fraction p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HD 206893 | 56 | 371 | 65 | 0.963 | 0.966 | 0.875 |
| HD 984 | 49 | 76 | 57 | 0.952 | 0.778 | 0.303 |
| HD 4747 | 71 | 251 | 49 | 0.955 | 0.971 | 0.863 |
| HD 13724 | 83 | 150 | 62 | 0.706 | 0.964 | 0.976 |
| HD 19467 | 121 | 53 | 52 | 0.686 | 0.887 | 0.868 |
| HD 33632 | 89 | 70 | 54 | 0.901 | 0.946 | 0.873 |
| HD 72946 | 69 | 728 | 66 | 0.555 | 0.741 | 0.764 |
| HD 112863 | 48 | 1108 | 92 | 0.918 | 0.988 | 0.972 |
| PZ Tel | 64 | 66 | 56 | 0.987 | 0.895 | 0.399 |
| HD 176535 | 73 | 137 | 49 | 0.838 | 0.714 | 0.507 |
| Gl 758 | 110 | 83 | 43 | 0.999 | 0.999 | 0.919 |
| HR 7672 | 88 | 543 | 70 | 0.022 | 0.348 | 0.797 |
| HD 206505 | 77 | 222 | 41 | 1.000 | 1.000 | 0.712 |

### Why a summary of Gaia can miss the information

Inject a stellar displacement into the withheld visits at the real scan angles and dates. Compare the individual transits with three successive, overlapping catalogue-like fits to those same measurements. Keep their covariance. Each cell gives **individual visits / three summaries**. These are simulated summary products constructed for the comparison.

| Period (d) | Scale (µas) | Shared noise (µas) | Known orbit | Blind detection | Period recovered |
| --- | ---: | ---: | ---: | ---: | ---: |
| 500 | 50 | 30 | 90.4% / 81.0% | 10.0% / 4.9% | 1.7% / 0.1% |
| 500 | 100 | 30 | 99.2% / 95.2% | 72.1% / 35.4% | 44.1% / 1.8% |
| 500 | 100 | 80 | 92.7% / 84.6% | 14.1% / 7.8% | 3.4% / 0.2% |
| 277.59 | 100 | 30 | 99.2% / 90.6% | 70.8% / 15.7% | 47.1% / 1.2% |
| 365.25 | 100 | 30 | 96.4% / 85.1% | 49.5% / 8.0% | 29.0% / 0.5% |
| 500 | 200 | 30 | 100.0% / 99.8% | 99.8% / 93.3% | 94.6% / 24.8% |

With a known waveform, choose which host produced it, giving each equal prior probability. For blind detection, search 10–1,000 days and require a peak exceeding the 99th percentile of simulated null maxima. Recovery additionally requires a period within 10% of the true one. At 500 days, 100 µas and 30 µas shared noise the three-summary detection rate varies from 24% to 45% across fits. [Across all thirteen stars](results/held_transfer_periods.csv), median period recovery at that setting rises from 2.9% with summaries to 58.0% with epochs. The injection changes the stellar sky data alone. A real stellar planet would also affect the other channels. The percentages measure the information in the withheld data under the stated conditions.

[Transit predictions](results/held_gaia_curves.csv) · [Prediction scores](results/held_gaia.csv) · [Noise-scale check](results/held_scale.csv) · [Gaia transfer simulations](results/held_transfer.csv) · [Compression in the orbit fits](results/compressed.csv)


## 4. The full comparison

The 89 systems include 20 with a single Gaia track and 69 with both components measured. The reference rows represent 7,110 A transits and 4,483 B transits. They retain each system’s original survey model. Later checks in Sections 5–7 use different image and velocity information. The three rows marked ‡ are interpreted separately. The dagger marks the 4 comparisons with a numerical caution on at least one factor. A dash for Gl 229 points to the specific binary analysis below. For CD−35 2722 the table uses the 24-night rigid spectrum. See Section 2 for the much weaker result when velocity responds to asymmetry.

| Target and evidence source | Days | Gaia A / B | A/0 | B/0 | AB/A |
| --- | ---: | ---: | ---: | ---: | ---: |
| [HD 206893](results/sky_velocity.csv) | 10–1000 | 56 / 0 | 0.618 | 0.962 | 0.991 |
| [HD 4747](results/spectrum_alias_joint.csv) | 10–1000 | 71 / 0 | 0.320 | 0.953 | 1.006 |
| [HD 984](results/sky_velocity.csv) | 10–1000 | 49 / 0 | 0.641 | 0.972 | 0.951 |
| [HR 7672](results/sky_velocity.csv) | 10–1000 | 88 / 0 | 0.669 | 0.846 | 0.841 |
| [Gl 758](results/all_targets.csv) | 10–1000 | 110 / 0 | 0.101 | 1.008 | 1.005 |
| [HD 72946](results/spectrum_alias_joint.csv) | 10–1000 | 69 / 0 | 0.603 | 0.867 | 0.823 |
| [HD 13724](results/stellar_combined.csv) | 10–1000 | 83 / 0 | 0.542 | 0.975 | 0.936 |
| [HD 33632](results/all_targets.csv) | 10–1000 | 89 / 0 | 0.386 | 0.999 | 1.003 |
| [HD 19467](results/all_targets.csv) | 10–1000 | 121 / 0 | 0.184 | 0.993 | 0.994 |
| [Gl 229](results/all_targets.csv) ‡ | 10–1000 | 174 / 0 | — | — | — |
| [PZ Tel](results/all_targets.csv) | 10–1000 | 69 / 0 | 0.808 | 0.963 | 0.908 |
| [HD 176535](results/all_targets.csv) | 10–1000 | 73 / 0 | 0.244 | 0.999 | 0.999 |
| [HD 112863](results/all_targets.csv) | 10–1000 | 48 / 0 | 0.307 | 0.999 | 1.001 |
| [HD 206505](results/all_targets.csv) | 10–1000 | 77 / 0 | 0.309 | 0.999 | 0.999 |
| [HD 4113](results/all_targets.csv) | 10–1000 | 76 / 0 | 0.114 | 0.998 | 0.998 |
| [GQ Lup](results/all_targets.csv) | 10–1000 | 70 / 0 | 1.038 | 1.171 | 1.122 |
| [HD 1160](results/all_targets.csv) | 10–1000 | 56 / 0 | 0.947 | 0.880 | 0.880 |
| [HR 3549](results/all_targets.csv) | 10–1000 | 85 / 0 | 1.027 | 0.974 | 0.977 |
| [HIP 64892](results/hip64892_update.csv) | 10–1000 | 64 / 0 | 0.928 | 0.982 | 0.992 |
| [HIP 81208](results/all_targets.csv) | 10–1000 | 44 / 0 | 1.032 | 1.023 | 1.022 |
| [CD−35 2722](results/cd24_odds.csv) ‡ | 10–800 | 84 / 16 | 0.477 | 69.3 | 89.0 |
| [SCR J1845−6357](results/scr_odds.csv) | 10–300 | 102 / 25 | 0.545 | 0.987 | 1.026 |
| [AL 189](results/wide_odds.csv) | 300–2000 | 65 / 50 | 0.436 | 1.121 | 1.131 |
| [Königstuhl 1](results/wide_odds.csv) | 10–1000 | 93 / 35 | 0.512 | 0.930 | 0.889 |
| [GJ 1048](results/wide_odds.csv) | 10–1000 | 89 / 68 | 0.627 | 0.860 | 0.909 |
| [2M1510](results/wide_odds.csv) | 10–1000 | 83 / 85 | 0.587 | 0.891 | 0.922 |
| [J1559+4403](results/hierarchy_odds.csv) | 10–1000 | 87 / 66 | 0.872 | 0.898 | 0.931 |
| [J1633−6808](results/hierarchy_odds.csv) | 10–1000 | 175 / 139 | 1.877 | 0.665 | 0.662 |
| [SCR 0838-5855 B](results/dipd_summary.csv) | 10–300 | 62 / 60 | 0.756 | 0.906 | 0.901 |
| [2M1520-4422 B](results/renew_odds.csv) | 10–300 | 55 / 53 | 2.045 | 0.958 | 0.952 |
| [2M1707-0558 B](results/paired_odds.csv) | 10–300 | 43 / 26 | 1.316 | 0.944 | 0.945 |
| [SIPS J2045-6332 B](results/paired_odds.csv) | 10–300 | 87 / 76 | 0.804 | 1.020 | 1.011 |
| [2M0915+0422 B](results/paired_odds.csv) | 10–300 | 38 / 30 | 0.977 | 1.001 | 1.005 |
| [L 347-72 B](results/paired_odds.csv) | 10–300 | 79 / 52 | 0.390 | 1.019 | 1.011 |
| [2M0219-3925 B](results/paired_odds.csv) | 10–300 | 111 / 24 | 0.609 | 1.000 | 1.001 |
| [Delorme 1 (AB)b](results/paired_odds.csv) | 10–300 | 23 / 29 | 0.986 | 0.999 | 1.000 |
| [FU Tau B](results/paired_odds.csv) | 10–300 | 71 / 61 | 1.068 | 1.001 | 1.000 |
| [G 196-3 B](results/paired_odds.csv) | 10–300 | 101 / 91 | 0.352 | 0.986 | 0.990 |
| [G 203-50 B](results/paired_odds.csv) | 10–300 | 80 / 72 | 0.448 | 0.959 | 0.959 |
| [G 210-26 B](results/paired_odds.csv) | 10–300 | 222 / 220 | 0.417 | 0.919 | 0.894 |
| [HD 89744 B](results/renew_odds.csv) † | 10–300 | 64 / 59 | 0.003 | 1.066 | 1.059 |
| [HD 221356 D](results/contrast_summary.csv) | 10–300 | 51 / 31 | 0.310 | 0.993 | 0.994 |
| [G 239−25 B](results/marginal_moon.csv) † | 10–300 | 79 / 33 | 2.382 | 0.893 | 0.886 |
| [2MASS J0719−5051 B](results/extended_survey.csv) | 10–300 | 79 / 81 | 0.463 | 1.134 | 1.068 |
| [LHS 5166 B](results/extended_survey.csv) | 10–300 | 120 / 118 | 0.357 | 1.017 | 0.979 |
| [HD 107692 outer source](results/contrast_summary.csv) | 10–300 | 107 / 87 | 0.375 | 0.963 | 0.962 |
| [β Cir B](results/renew_odds.csv) | 10–300 | 124 / 95 | 0.509 | 0.961 | 0.959 |
| [LP 465−70 B](results/extended_survey.csv) | 10–300 | 73 / 75 | 0.509 | 0.949 | 0.945 |
| [LP 216−41 B](results/extended_survey.csv) | 10–300 | 94 / 92 | 0.626 | 0.974 | 0.986 |
| [V478 Lyr B](results/extended_survey.csv) | 10–300 | 105 / 87 | 0.364 | 1.122 | 1.078 |
| [J1743+8526](results/extended_survey.csv) | 10–300 | 72 / 67 | 0.382 | 1.016 | 1.023 |
| [HD 37216 candidate](results/renew_odds.csv) † | 10–300 | 64 / 55 | 0.678 | 0.961 | 0.967 |
| [DENIS J2200−3038 B](results/extended_survey.csv) | 10–300 | 54 / 49 | 0.951 | 1.001 | 0.999 |
| [Luhman 16 AB](results/twin_odds.csv) | 10–300 | 56 / 50 | 0.273 | 0.310 | 0.271 |
| [ε Indi Ba/Bb](results/indi_odds.csv) | 10–180 | 57 / 45 | 0.516 | 0.545 | 0.575 |
| [ASAS J212528-8138.5 / 2M2126-8140](results/cold_index.csv) | 10–300 | 36 / 50 | 1.029 | 0.998 | 0.998 |
| [G 124-62A / G 124−62 BC (3008)](results/cold_index.csv) | 10–300 | 47 / 19 | 0.983 | 1.001 | 1.000 |
| [HD 253662 / HD 253662 B](results/cold_index.csv) | 10–300 | 57 / 36 | 0.860 | 1.003 | 1.002 |
| [LP 192-58 / J0019+4018](results/cold_index.csv) | 10–300 | 114 / 69 | 0.790 | 1.004 | 1.001 |
| [HIP 2397 B](results/cold_index.csv) | 10–300 | 65 / 61 | 0.732 | 0.949 | 0.950 |
| [2MASS J00301179-3740483 / J0030-3739](results/cold_index.csv) | 10–300 | 73 / 68 | 0.923 | 1.009 | 1.015 |
| [HD 8291 / HIP 6407 B](results/cold_index.csv) | 10–300 | 53 / 49 | 0.887 | 0.994 | 0.997 |
| [Gaia DR3 565989347158652288 / J0138+8110B](results/cold_index.csv) | 10–300 | 84 / 78 | 0.905 | 1.001 | 1.007 |
| [2E 477 / J0147+3453](results/cold_index.csv) | 10–300 | 67 / 67 | 0.873 | 1.014 | 1.013 |
| [GD 280 / J0154+4819B](results/cold_index.csv) | 10–300 | 115 / 98 | 0.977 | 0.996 | 0.997 |
| [Gaia DR3 77216369452027776 / J0207+1355](results/cold_index.csv) | 10–300 | 50 / 43 | 0.859 | 0.990 | 0.989 |
| [LP 312-49 / J0858+2710](results/cold_index.csv) | 10–300 | 70 / 66 | 0.871 | 0.986 | 0.989 |
| [HD 76945 / J0900+3205](results/cold_index.csv) † | 10–300 | 62 / 41 | 1.204 | 1.001 | 1.000 |
| [HIP 54597 / J1110−2925](results/cold_index.csv) | 10–300 | 63 / 53 | 0.882 | 0.997 | 1.005 |
| [Gaia DR3 3698398541904761600 / J1212+0007](results/cold_index.csv) | 10–300 | 48 / 35 | 0.922 | 1.002 | 1.002 |
| [[SLS2012] PYC J12195+0154 / J1219+0154](results/cold_index.csv) | 10–300 | 47 / 49 | 0.912 | 0.993 | 0.994 |
| [Gaia DR3 5863122429179888000 / J1256-6202](results/cold_index.csv) | 10–300 | 100 / 51 | 0.999 | 1.000 | 1.000 |
| [BD+42 2363 / J1300+4214](results/cold_index.csv) | 10–300 | 130 / 128 | 0.763 | 0.983 | 0.990 |
| [SDSS J130432.93+090713.7 / J1304+0907](results/cold_index.csv) | 10–300 | 70 / 69 | 0.871 | 0.995 | 0.994 |
| [HD 116012 / J1320+0409](results/cold_index.csv) | 10–300 | 55 / 46 | 0.660 | 0.977 | 0.979 |
| [HIP 66074 / G 255−34 B](results/cold_index.csv) | 10–300 | 86 / 79 | 0.711 | 0.984 | 0.990 |
| [UCAC4 070-020389 / J1347-7610](results/cold_index.csv) | 10–300 | 96 / 24 | 0.737 | 1.010 | 1.005 |
| [UCAC4 660-056582 / J1351+4157](results/cold_index.csv) | 10–300 | 61 / 101 | 1.296 | 0.984 | 0.986 |
| [Gaia DR3 6246004126341956864 / J1617-1858](results/cold_index.csv) | 10–300 | 47 / 47 | 0.916 | 0.995 | 0.998 |
| [GJ 618.1 B / J1620−0416](results/cold_index.csv) | 10–300 | 75 / 64 | 0.730 | 1.004 | 1.008 |
| [HD 149361 / J1632+3505](results/cold_index.csv) | 10–300 | 88 / 91 | 0.730 | 0.943 | 0.939 |
| [HD 164507 / J1800+1505](results/cold_index.csv) | 10–300 | 78 / 67 | 0.903 | 1.029 | 1.038 |
| [Wolf 1554 / J2211-1008](results/cold_index.csv) | 10–300 | 48 / 45 | 0.843 | 1.027 | 1.035 |
| [2MASS J23225240-6151114 / J2322-6151](results/cold_index.csv) | 10–300 | 98 / 71 | 0.782 | 1.001 | 0.999 |
| [Gaia DR3 1938529473261040640 / J2325+4608B](results/cold_index.csv) ‡ | 10–300 | 209 / 121 | 0.970 | 0.995 | 0.995 |
| [LT Uma / LT UMa B](results/cold_index.csv) | 10–300 | 86 / 85 | 0.738 | 0.984 | 0.983 |
| [TYC 813-243-1 / SDSS J084457.38+120825.4](results/cold_index.csv) | 10–300 | 59 / 62 | 0.894 | 0.987 | 0.983 |
| [ATO J199.1400+57.6089 / SDSS J131633.79+573549.1](results/cold_index.csv) | 10–300 | 94 / 92 | 1.011 | 1.014 | 1.017 |
| [USco 1610−1913 B](results/cold_index.csv) | 10–300 | 58 / 56 | 1.010 | 1.000 | 1.000 |

The [full index](results/overview.csv) identifies which result was selected, why it was selected and where to look up the fitted values. A zero in the transit column means that component lacks a separate accepted Gaia series in the fit. Ranges and sensitivity differ. For HD 4113 the target is C, for HD 221356 it is D and in ε Indi the two components are Ba and Bb.

### What can the 25 paired-track targets actually exclude?

The 14 pairs of the first extension and [11 additional pairs](results/extended_survey.csv) let us test each host separately. The three [blended controls](results/overview_blended.csv) had two or fewer usable B visits under the default cut. They do not enter the 55-system count. Some of the other secondaries have uncertain masses or membership.

For 24 of 25 pairs, the [strongest circular peak on B](results/pair_peak_test.csv) is too large for a dark satellite to explain fully, at the adopted masses, fractional mass at most 0.10, eccentricity at most 0.8 and a frequency within half an inverse baseline of the peak. G 239−25 is the exception. Its peak has a Gaussian noise tail fraction of 0.57. A smaller satellite could remain hidden in any system. The minimum Gaussian probability for a peak on B after the frequency search is 0.0116 for L 347−72, before allowing for the number of targets.

The six pairs below have the highest 100–300 day period recovery at the 10% mass scale. Compare with a **2.2% median** over all 25. The first three period columns require the strongest peak to be on B, above the threshold and within 10% of the true period. The last column allows a second motion on A and applies the calibrated B-only test.

| Pair | Nominal B mass (Jupiter) | 10–30 d | 30–100 d | 100–300 d | 100–300 d with planet |
| --- | ---: | ---: | ---: | ---: | ---: |
| G 210-26 B | 50.0 | 2.7% | 34.2% | 93.9% | 91.9% |
| G 239−25 B | 96.0 | 1.2% | 14.6% | 63.6% | 60.3% |
| LHS 5166 B | 50.0 | 0.2% | 2.1% | 51.6% | 52.4% |
| 2MASS J0719−5051 B | 60.0 | 0.0% | 2.2% | 46.4% | 47.1% |
| V478 Lyr B | 60.0 | 0.0% | 0.4% | 21.1% | 22.9% |
| SCR 0838-5855 B | 75.9 | 0.1% | 0.2% | 15.3% | 16.8% |

**G 210−26 B** provides a mass-specific check. For a total mass of 75 Jupiter masses and a 4–5 Jupiter mass satellite at 100–300 days, AB/A is 0.024. Alternative scan and acceleration models give 0.013–0.057. The mass conversion depends on age. A strong 0.303-day TESS signal [comes from a nearby eclipsing binary](results/g210_tess_location.csv). It cannot date the host.

**HD 107692** illustrates the danger of a single abnormal image. For a companion scale of 80 Jupiter masses the 4–5 Jupiter mass, 100–300 day factor B/0 changes from 4.26 to 0.59 on allowing a position bias at large measured image gradients and extra dispersion on incomplete scans. This is a calibration sensitivity. A unique pixel correction is not established.

**G 239−25** has two Keck reductions of overlapping exposures. With the additional SOPHIE velocities A/0 is 2.38 or 1.11 depending on which Keck velocities are used. The [satellite factors](results/marginal_moon.csv) are 0.89 and 0.89 without a stellar planet and 0.89 and 0.87 with one. Its inferred mass favors a stellar secondary.

**2M1707−0558** illustrates a known stellar signal. Including the primary’s catalogue ephemeris [changes the residual A/0](results/paired_odds.csv) from about 1,273 to 1.32. AB/A is 0.94. **HD 89744** includes both established b and the long-period c model in the reference comparison. A further short-period stellar object is strongly constrained by velocities. The reference B test remains close to one.

[Source identities](extended/targets.csv) · [Absolute-track simulations](results/extended_recovery.csv) · [CCD image checks](results/window_screen.csv) · [Image-model sensitivity](results/contrast_summary.csv) · [G 210−26 intervals](results/g210_regions.csv)

### Additional imaging systems

Reintegrating the narrow stellar velocity periods together with the companion spectra gives B/0 and AB/A of **0.953 and 1.006** for HD 4747 and **0.867 and 0.823** for HD 72946. For HD 4747 the companion spectra lower AB/A by 6%. For HD 72946 the change is under 1%. The systemic velocity and noise of A enter the spectral prediction at each orbit. [Joint likelihoods](results/spectrum_alias_joint.csv) · [Period intervals](results/spectrum_alias_modes.csv) · [Integration checks](results/spectrum_alias_checks.csv)

- **HD 4747** gives B/0 close to one with three complete GRAVITY fields. Examine the [adjacent-night velocity check](results/kinematics.csv) before assigning any short displacement to an inner companion. A narrow error ellipse at a single interference maximum can be misleading.
- **HD 4113** uses the additional inner orbit of the known planet Ab in the wide fit. C is the substellar target. [Adding a component to C with a second stellar planet in the model](results/both4113.csv) gives AB/A close to one. Numerical path agreement is less precise than that apparent small departure from one.
- **HD 13724** begins with just three historical imaging observations. For the first two GRAVITY visits, MJD 59840 and 60132, a simultaneous fit of the fields gives B/0 = 1.01. The two routes to AB disagree by up to 1.36 in log evidence. Interpret small differences cautiously. [Held-out predictions](results/field_prediction.csv) and [full fields](results/map_odds.csv) share the wide orbit.
- **GQ Lup** includes spectroscopy of B. [A direct decomposition](results/gq_attribution.csv) compares the contributions of the imaging, stellar and companion data. Its broad reference search gives B/0 = 1.17 and AB/A = 1.12. A separate [prediction for MJD 59805](results/gq_prediction.csv) starts at B/0 = 0.827 with that date withheld. Reinstating its published ellipse gives 0.946. Replacing it with the field from four science pointings and 0.2 mas registration noise gives 0.869. The trials share the same exposures. Accretion can also change the lines in this young system.

### Independent Gaia tracks

- **SCR J1845−6357** has a strong local preference for putting a prescribed 72-day signal on B. That solution was selected using these data and needs a large inner mass fraction. In the wider mass and period search, B/0 is close to one. See the [local experiment](results/scr_matched.csv), [binary alternatives](results/scr_subpair.csv) and [blind fits](results/scr_odds.csv).
- **AL 189 B** has long-period structure near two years. A binary, a coherent oscillator and slow astrometric errors are competing interpretations. A luminous secondary changes how the centre of light moves. [Local control stars](results/al_field.csv), [out-of-sample checks](results/al_out_of_sample.csv) and [velocity dates](results/al_by_pair.csv) quantify these alternatives. A useful spectrum must identify the component whose velocity is measured.
- **Königstuhl 1 B** has 35 working transits across a long central gap. The long-period model explores 10–8,000 days. Its binary branch has a typical period near 2,830 days, longer than the 1,858-day observing span. It implies a companion of order 19 Jupiter masses. With independent observing blocks it is strongly favored over rectilinear motion. Its advantage disappears when other models can reproduce the curvature.

| Alternative noise and motion models | Small companion / 0 | Binary / 0 |
| --- | ---: | ---: |
| Independent blocks | 7.225 | 15,358 |
| Also correlated errors | 0.872 | 2.516 |
| Also acceleration and jerk | 0.861 | 0.752 |
| Same, with infrared check | 0.868 | 0.700 |

The binary gained 22.95 in summed log predictive density on four withheld time intervals relative to the straight-line model. A smooth curve gained 22.63. Each predicted all four intervals better than a straight line. The small difference cannot establish the orbit. [Prediction by interval](results/k1_blocks.csv) · [Noise alternatives](results/long_mixtures.csv)

- **GJ 1048, 2M1510, J1559+4403 and J1633−6808** extend the independent-track test. The last two include the known astrometric subsystem on A and shared Gaia errors. [Paired solutions](results/hierarchy_odds.csv) and [signal recovery](results/hierarchy_power.csv) show why host discrimination depends on the individual scan dates and the mass regime.

### Gl 229 B requires a different hypothesis

[Gl 229 B is a close binary](https://www.nature.com/articles/s41586-024-08064-x). The relevant test here puts an extra body around **both Ba and Bb**. The existing 12-day orbit is included throughout. Any companion of a single member would require a separate stability model. The initial single-B survey row cannot answer this question.

Seven paired velocities of Ba and Bb constrain the motion of their barycentre. We fit the pairs directly and re-evaluate the interferometric closure phases. With the same calibration model, the pair-only dynamical mass changes as more dates enter. The rows below have a common 300 m/s velocity error per night and allow correlated phases within a night. They use barycentric times and the fixed preliminary parallax. The three rows are nested subsets.

| Last interferometry | Files | Nights | Period (d) | Ba+Bb (Jupiter masses, 16th–84th) |
| --- | ---: | ---: | ---: | ---: |
| April 2024 | 22 | 5 | 12.12925 | 68.44 [67.27, 69.59] |
| December 2024 | 28 | 6 | 12.13044 | 68.19 [67.04, 69.35] |
| February 2025 | 36 | 7 | 12.13141 | 67.39 [66.57, 68.20] |

The mass difference between the wide and tight orbits motivates two distinct tests. Does the wide orbit require extra dynamical mass? Is there independent periodic motion of the Ba–Bb barycentre? Changes in interferometric scale or a shift of the relative orbit can also affect the inferred mass.

Compare a model with an interacting third body to one that allows a mass discrepancy without orbital motion of the pair. The [joint re-evaluation](results/gl_refit_common.csv) gives factors of 4.69 if the common nightly velocity error is zero, 0.21 at 300 m/s, and 0.46 after integrating a half-normal error prior with that scale. These comparisons have numerical warnings. The sign of the preference changes under credible error models. A mass discrepancy alone does not establish an orbit. A possible 122-day planet on the star requires its own annual-window check.

[Inner orbit by data selection](results/gl_inner_dates.csv) · [Resolved host alternatives](results/gl_host_odds.csv) · [Stellar controls](results/gl_A_control.csv) · [Observing window](results/gl_instruments.csv)

### ε Indi Ba and Bb

Here A and B denote the two brown dwarfs. We fit their two absolute tracks and 101 relative coordinates. The distant star constrains distance separately. The wide search gives 0.516 for an extra orbit on Ba and 0.545 on Bb. A restricted test reveals which measurements actually constrain a satellite. The first three rows test **1–1.8 Jupiter masses at 60–130 days**, with interactions included. The last two change one range at a time.

| Measurements | Satellite around Ba | Satellite around Bb |
| --- | ---: | ---: |
| Gaia alone | 0.5105 | 0.6433 |
| Gaia and NACO | 0.0321 | 0.0162 |
| All data | 0.0289 | 0.0118 |
| All, 10–40 d | 0.5156 | 0.4113 |
| All, 0.3–1 Jupiter mass | 0.4418 | 0.3853 |

The last full-data comparison in the nominal range disfavors those satellites by factors of about 35 on Ba and 85 on Bb. Most of the additional constraint comes from the NACO imaging. The Ba result weakens when we vary CCD weights. The period and mass interval was examined during the search. These conditional comparisons should not be read as a universal mass limit.

[Physical ranges](results/indi_mass_comparison.csv) · [Imaging contributions](results/indi_image_gain.csv) · [Dynamical checks](results/indi_survival.csv)

### Luhman 16

**Luhman 16** has two nearby brown dwarfs, so either component can host a smaller companion. We fit the common orbit with the additional 2018, 2019 and 2022 HST visits, the two absolute Gaia tracks (56 and 50 transits), relative ground-based images and eleven nights of differential velocities. The working likelihood downweights outliers while allowing correlated excursions in simultaneous scans. A broad 10–300 day search gives A/0 = 0.27, B/0 = 0.31 and AB/A = 0.27. The 95th percentiles of mass conditional on the single-companion models are 0.19 on A and 0.20 on B Jupiter masses. These depend on the log-uniform prior on inner mass fraction from 0.001 to 0.10.

An additional [97-day mode](results/twin97.csv) is sensitive to the inclusion of early blue-filter HST images and to the selected period range. Its prior mass is only 2.7% of the broad 10–300 day search. The early 28-, 46- and 214-day peaks do not survive as compelling evidence under the joint orbit. The [evidence comparisons](results/twin_odds.csv) include noise models, Gaia selections and choices of period range. [Conditional distributions](results/twin_intervals.csv) and [path checks](results/twin_runs.csv) report numerical scatter.

The last three HST visits change B/0 from 0.295 to 0.310, a held-out factor of 1.052. We checked the measurement procedure against the earlier visits. The [comparison with and without the later visits](results/twin_predict.csv) uses each exposure once.

## 5. The 34 additional pairs

These fields add 2,589 primary and 2,181 companion transits, 1,981 nearly simultaneous pairs of measurements and 709 stellar velocities across 21 fields. We verified the Gaia archive records against a second extraction, then fitted the absolute motion of each source with a common distance and correlated errors where appropriate. Some sources have multiple components or poor image quality. J2325 is a blend control. The tabulated initial survey fits and the more specific analyses below reuse measurements and must be interpreted separately.

The wide sample spans B/0 of 0.943–1.029 and AB/A of 0.939–1.038. Its typical posterior 95th percentile on satellite mass is **99.0% of the corresponding prior percentile**. Such a limit is dominated by the assumed mass distribution.

### Host assignment and discovery give different answers

Inject 2,048 signals per system, period band and mass setting at the true visit times. Two comparisons supply the exact orbital waveform and choose between two models with equal prior odds. The last column searches both stars over unknown periods, requires a peak over the calibrated threshold and recovery of the injected period to 10%. The middle columns are medians over the 102 system and period cells in the shared-error analysis. The last column gives the **best** cell, including chance period matches.

| Input mass | Choose B over matched A | Choose B over zero | Best blind recovery |
| --- | ---: | ---: | ---: |
| 1 Jupiter mass | 61.9% | 51.7% | 4 / 2,048 |
| 3% of B | 68.0% | 52.4% | 4 / 2,048 |
| 10% of B | 92.5% | 57.9% | 126 / 2,048 |
| 20% of B | 99.3% | 65.4% | 1,251 / 2,048 |

The 20% experiment is a large-mass stress test of the small-mass approximation. The stellar copy can also exceed a planet mass. At fixed displacement the planet on A often predicts a much larger detectable stellar velocity. Rejecting it still leaves the no-extra-body hypothesis. In an experiment with HD 164507, even pure noise almost always preferred B over the imposed stellar orbit by more than 100 to one for the tested one-Jupiter-mass, 100–300 day signals.

[Additional targets](results/cold_index.csv) · [Gaia replay](cold/raw_check.csv) · [All 1,836 experiments](results/cold_injections.csv) · [False-alarm calibration](results/cold_calibration.csv) · [Methods 60–67](METHODS.md)

### Tests of individual systems

* **HIP 54597.** TESS measures a 2.347718 d dip of about 160 ppm. Every tested spatial reduction favours A over B. A blend near A remains possible. The stellar velocities favour a term at the prescribed time by 7.52. A matched astrometric displacement favours B over A by 158 to one, with a numerical caution on the stellar denominator. But B/0 is 0.99964. Allowing the transit signal and another planet on A changes the additional satellite factor to just 1.00078. [Locations](results/toi_sources.csv) · [Four orbits](results/hip54597_four_contrasts.csv)
* **HD 164507.** The 19.357 d peak implies roughly 2 mas if unrestricted. For the nominal 80–83 Jupiter mass host a dark 13 Jupiter mass perturber gives about 0.20 mas. The apparent peak also fails to predict withheld blocks of visits in an unrestricted search. Adding an independent planet on A changes the log increment for B from 0.0503 to 0.0505. [Scale check](results/benchmark_masses.csv) · [Pixel analysis](results/hd164507_windows.csv)
* **HD 76945.** Slow motion on A changes an apparent periodic peak. The long orbit depends on the treatment of older positions and calibration. Adding an orbit to B gives only about 0.002 in log evidence. [Longer periods](results/cold_long.csv)
* **G 124−62 BC, J1347 and J1316 B.** The Gaia image shape is useful when B is itself a pair. The two candidate hosts predict distinct changes in the absolute position and internal separation. The ratios for adding a satellite to either resolved member range from 0.955 to 1.047 in the reference nonlinear tests. [Methods 71–79](METHODS.md)
* **J2325.** All 209 retained A transits carry a blending or multiple-peak flag. Treating another catalogue entry as independent would reuse observations. Scan-angle terms change the apparent 161 d modulation. Adding stellar spectra to the image model supplies very little extra leverage on a satellite. [Methods 80–92](METHODS.md)
* **USco 1610−1913.** The close primary binary affects the separation assigned to B. The two Kepler target names share detector pixels. Compare the spatially resolved modulations and the dedicated injection tests before treating a periodicity as motion of B. [Methods 46–50](METHODS.md)

## 6. Independent velocity information on both sides

We searched [SDSS DR17](https://www.sdss4.org/dr17/) for 158 Gaia sources across the survey. The 31 infrared visits of ten objects include six already used in J1559. For each new time series use a separate spectrograph zero point, estimate the error floor from other stars on the observed plates, and preserve the orbital direction across instruments. The velocity reductions for a given observation are alternatives.

### J1351+4157

Three archival APOGEE visits of the primary vary by only 27 m/s before calibration. We used 77–84 comparison stars for each pair of dates and a floor of 85 m/s. Each row uses the same two absolute position series, the same 70 Gaia stellar visits and a 1–13 Jupiter mass prior. The last host comparison imposes the same relative wobble. The warning column applies to that matched calculation.

| Gaia RV input | A/0 before | A/0 after | B/0 after | AB/A after | Matched B/A | Warning |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Published velocities | 1.386 | 0.316 | 0.950 | 0.948 | 8.365 | yes |
| Gl 752 spectrum | 0.751 | 0.272 | 0.949 | 0.951 | 14.712 |  |
| J1 spectrum | 0.709 | 0.266 | 0.951 | 0.950 | 15.313 |  |
| w21 spectrum | 0.749 | 0.270 | 0.952 | 0.953 | 14.769 |  |

With the Gl 752 template the matched B/A reaches 14.71. B/0 in that same restricted comparison is 0.994. APOGEE rejects many stellar orbits while barely changing evidence for a satellite.

The two narrow Gaia peaks provide a direct prediction test. For each frequency within 1/1,900 cycles per day of the selected peak, integrate the same orbital and noise model. The shares below are fractions of the stellar model's probability over period, conditional on a planet. The last column is the multiplier on the stellar factor within the chosen interval.

| Period, days | Gaia reduction · visits | Share before | Share after | Multiplier |
| --- | ---: | ---: | ---: | ---: |
| 1.2608 | Published · 70 | 6.2770% | 0.2535% | 0.0092 |
| 1.7799 | Published · 70 | 0.1679% | 0.0118% | 0.0160 |
| 1.2608 | Published · 57 | 1.4595% | 0.0783% | 0.0120 |
| 1.7799 | Published · 57 | 2.8091% | 0.0142% | 0.0011 |
| 1.2608 | Gl 752 · 70 | 0.9405% | 0.0353% | 0.0136 |
| 1.7799 | Gl 752 · 70 | 0.1590% | 0.0109% | 0.0249 |
| 1.2608 | Gl 752 · 57 | 0.3042% | 0.0210% | 0.0240 |
| 1.7799 | Gl 752 · 57 | 0.3521% | 0.0111% | 0.0110 |

The 1.26-day published-velocity result uses a second integration with more proposals in the narrow region. Its seemingly large conditional factor of 371 drops to 3.41 with APOGEE and varies with the adopted error floor. These windows were selected with Gaia. The broad-domain factors in the previous table include the cost of searching other periods.

[Plate controls](results/sdss_plate.csv) · [Integrated ratios](results/infrared_change.csv) · [Timing intervals](results/sdss_alias_change.csv) · [Refinement](results/sdss_focus_change.csv) · [Methods 105–106](METHODS.md)

### Five more stellar velocity tests

| System | New visits | Gaia A / B | A/0 before | A/0 after | B/0 after | AB/A after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| FU Tau | 3 | 71 / 61 | 1.087 | 0.939 | 1.001 | 1.001 |
| LP 465−70 | 5 | 73 / 75 | 0.601 | 0.339 | 0.946 | 0.949 |
| J0207+1355 | 6 | 50 / 43 | 0.865 | 1.041 | 0.989 | 0.988 |
| Wolf 1554 | 2 | 48 / 45 | 0.844 | 0.766 | 1.028 | 1.027 |
| TYC 813-243-1 | 3 | 59 / 62 | 0.900 | 0.744 | 0.986 | 0.987 |

The main calculation retains the original prior and adds pericentre and planetary mass restrictions. Two FU Tau visits are flagged. LP 465−70 has a weak visit and TYC 813-243-1 has a close image. In J0207, a different noise assignment gives A/0 of 10.69, but 10 of 36 controls are at least as discrepant and independent detector fits give A/0 of 0.705. None of these changes supplies convincing evidence on B. [Controls](results/sdss_external_ranks.csv) · [Alternative fits](results/sdss_joint_selected.csv)

### Five companions with repeated optical spectra

The 11 coadded spectra combine 49 red exposures. We retained their individual times. Comparisons of 482 other stars give a −15.13 ± 0.60 km/s offset for a common change of spectral classification between SDSS and BOSS. After correction J1316 B's apparent −13.87 km/s change becomes +1.25 ± 10.66 km/s. These velocities are too noisy to test most satellite orbits.

| System | Spectra | Exposures | Multiplier on AB/A | 1 Jupiter mass envelope |
| --- | ---: | ---: | ---: | ---: |
| LP 216−41 | 2 | 7 | 1.00690 | 0.976–1.070 |
| LP 312−49 | 2 | 7 | 0.99873 | 0.980–1.000 |
| HD 149361 | 2 | 7 | 0.99545 | 0.896–1.000 |
| TYC 813-243-1 | 3 | 21 | 0.99518 | 0.917–1.000 |
| J1316+5735 | 2 | 7 | 0.99846 | 0.975–1.000 |

The envelope bounds the multiplier for any allowed sky orientation at periods of at least ten days and eccentricities at most 0.8, with a free velocity offset and equal orbital signs. It assumes one moving spectrum. LP 216−41 has a questionable match and a numerical caution. LP 312−49 has a longer orbit on B. TYC 813-243-1 and J1316 may contain blended sources.

**TYC 813-243-1 combines all four measurement types.** The 59 A and 62 B Gaia positions and 13 Gaia stellar velocities give a reference AB/A of 0.983. Including three infrared measurements of A gives 0.987 on the full prior. Then adding three optical spectra of B yields 0.982. A satellite remains unconstrained.

[Calibrations](results/sdss_op_scatter.csv) · [Coadds](results/sdss_op_dates.csv) · [Both sources](results/sdss_op_combined.csv) · [Methods 107–109](METHODS.md)

## 7. Does the same dip recur in another survey?

The first TESS search on B in J1351, J2325 and J1316 gives no convincing transit. A 14.33 d timing in J1316 partly coincides with an event in the 68.98 d archive alert on A. The older sector also contains a brightening located near A. The aperture throughput makes the full alert depth hard to assign to B. Including the high-background images and a nearby source moves the leading deficit to 9.19 d. There B fades while the neighbour brightens, leaving a combined deficit of just 1.93 standard errors.

The table uses the two selections from overlapping TESS images. The two blind-search tails compare to the largest peak under 0.45 and 2 d block sign changes. The ZTF test remeasures flux on archived images even when the target drops below the catalogue limit. Its field tail allows the same improvement at any tested position. The last columns add Gaia at the **same draw** of conjunction time as the ZTF prediction, assuming one Jupiter mass, a circular transiting orbit and a separate planet allowed on A.

| Days | TESS tails | ZTF factor | ZTF field tail | Gaia multiplier | Joint external factor |
| --- | ---: | ---: | ---: | ---: | ---: |
| 9.18769 | 0.083 / 0.113 | 1.939 | 0.333 | 0.99986–0.99990 | 1.9383–1.9384 |
| 14.32656 | 0.074 / 0.089 | 0.790 | 0.966 | 0.99959–0.99982 | 0.7896–0.7898 |

Both joint factors condition on the local TESS times. They exclude any discovery evidence from TESS. The expected sky amplitudes of 10–15 µas are below the sensitivity of these data. The expected semiamplitudes of about 0.51–0.66 km/s refer to an individual member of B. Resolved spectroscopy could test this scale.

In 128 simulated transits for a 50 Jupiter mass source at 24 electrons/s, the search recovered 17 at a radius ratio of 0.20 and 69 at 0.30. With random inclinations the corresponding recovery estimates are 1.2% and 3.6%. The search cannot rule out small moons. The assumed source brightness, inclination and identity matter.

[TESS searches](results/tess_transits.csv) · [Restored images](results/reopened_null.csv) · [Neighbour check](results/selected_channels.csv) · [Transit recovery](results/tess_recovery.csv) · [Forced flux](results/forced_phases.csv) · [Joint results](results/timing_ranges.csv) · [Methods 93–101](METHODS.md)

## 8. What would improve the search?

The following are **simulated recoveries**, conditional on an unseen stellar planet also being present. They use the existing observing dates plus new visits to B. The precision column gives µas per sky coordinate and m/s per B velocity. For each design, 1,024 injections are compared to a blind search calibrated at a nominal 1% false-positive rate per target and design. Period recovery requires a detection within 10% of the injected period.

| Host | Jupiter masses / days | Visits / seasons | Precision | Sky | Velocity | Joint | Correct period |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HD 206893 | 0.4 / 500 | 12 / 2 | 50 | 37.9% | 69.7% | 61.6% | 44.9% |
| HD 206893 | 0.4 / 500 | 16 / 3 | 30 | 32.1% | 94.0% | 71.0% | 62.7% |
| Gl 758 | 1 / 100 | 16 / 3 | 100 | 89.0% | 85.7% | 97.0% | 87.5% |
| HD 13724 | 1 / 171.4 | 16 / 3 | 50 | 86.2% | 93.4% | 97.8% | 84.5% |
| HD 4747 | 1 / 277.59 | 16 / 3 | 50 | 93.7% | 66.9% | 97.3% | 87.3% |

[All 624 designs](results/schedule_choices.csv) · [False alarms](results/false_positives.csv) · [Model and assumptions](METHODS.md)

**First priority** is independent spectroscopy of CD−35 2722 B distributed across the competing orbital phases. Pair it with same-frame relative astrometry when the predicted precision is attainable. Use an unchanged velocity reference across seasons, or measure the inter-season offset. The March-to-October 2027 velocity difference is particularly useful for separating the two period ranges.

**For HD 206893**, observe B and c relative to A on the same dates and continue the stellar velocities. A motion on A enters both relative vectors with the same sign. Obtain resolved B velocities where feasible. **For Gl 229**, first check the relative astrometric scale and obtain independent, well-calibrated velocities of both Ba and Bb. For the curved Gaia tracks, longer time coverage and velocity information are more decisive than a finer period grid.

The simulations use an approximate linearized search around the wide orbit. Specific visits require feasibility checks. The 624 designs share data and assumptions. They provide comparisons and their nominal per-design thresholds are not a survey discovery threshold.

## 9. A direct experiment to separate A and B

For a new observing program I would prioritize **Gl 758** for a sensitive general test, **HD 206893** for a test of the specific host ambiguity, and **CD−35 2722** to determine whether the spectral variations accompany sky motion. The assumed astrometric precision needs independent verification on each pair.

### Measure A and B minus A at the same time

An absolute position of A plus a relative position of B minus A gives the absolute position of B in the same tangent plane. Any stellar wobble cancels in the sum. The relative series by itself can assign the same displacement to either body with opposite signs. Preserve the raw covariance, including cross terms, and avoid adding the sum as another observation of the same data. [Equations, assumptions and tests](HOST_SUM.md)

In the initial 20 imaging data sets, **none of the 164 relative measurements had a Gaia A visit within a day**. Only ten were within a week. The smallest nominal gaps are 1.83 days for Gl 758, 9.87 for HD 206893 and 12.23 for CD−35 2722. Gaia also measures one projected coordinate per scan. The existing fits evaluate the predicted orbit at the actual times of both instruments. [Epoch audit](results/image_epoch_summary.csv)

### Seven visits for CD−35 2722

Two separate criteria selected the same [Paranal windows in 2027](results/cd_sum_visits.csv) when protecting against a lost visit. They are **5 February, 5 March, 5 April, 5 September, 5 October, 20 November and 20 December**. Both searches compare 1,716 calendars on the February–December menu before testing on separate integrations of the previous data. The earlier January schedule tests a rigid spectral model. These new comparisons allow measured velocities to respond to line width and asymmetry.

The first experiment pairs resolved velocities of B with relative positions. The target family has a period of 150–200 days and mass fraction at least 1.5%. The broad family allows a wider prior. Formal velocity errors are 50 m/s, including covariance with shape where used. The table reports recovery with empirical changes in line shape and healthy data. A known loss is the worst single omitted visit for that row. The final column gives the largest validation false-alarm rate across the tested controls with all visits, including up to one unidentified bad night.

| Measurements | Target | With one known loss | Broad | Peak false alarm |
|---|---:|---:|---:|---:|
| Spectra and line shape | 24.7% | 18.8% | 5.5% | 1.31% |
| Relative only, 100 µas | 37.8% | 22.4% | 5.2% | 1.06% |
| Velocity and 100 µas | 37.7% | 22.1% | 5.1% | 1.05% |
| Shape, velocity and 100 µas | 51.7% | 33.6% | 7.9% | 1.36% |
| Shape, velocity and 30 µas | 99.5% | 97.3% | 26.6% | 1.15% |

Calibration matters. With 100 µas positions and an uncertain additional noise floor, a separate test recovers the target in 33%, 44% and 50% with zero, six and 24 independent controls. Even the last test can falsely flag 10.7% of cases when **two** dates have unrecognized 0.5 mas errors. [Spectral tests](results/cd_risk_summary.csv) · [Calibration study](results/cd_precision_summary.csv)

The second experiment uses only simultaneous astrometry. Assume independent 30 µas measurements per coordinate of A and B minus A, giving 42.4 µas for their sum. Remove a quadratic per coordinate and common parallax. At a single-test 1% threshold, integrating over the weighted orbit states gives **77.95%** power for the target and **12.14%** for the broader family. The target rate is 77.96% without a further stellar planet and 77.98% with one. Assign the same relative signal to a stellar planet of at most 13 Jupiter masses and 1.00% pass. Measuring A seven days late raises this to 6.76%. Symmetric observations seven days either side give 1.10% at the same effective precision.

A known loss of 5 September reduces target recovery to 48.9% in the resampled calculation. Requiring the signal to survive **every** single-visit deletion gives 33.2% even on clean data. This is the cost of protecting against an unknown corrupted date. The two observing experiments share data and use different nulls. Their success rates cannot be multiplied. [Timing and model weights](results/cd_sum_weights_summary.csv) · [Weather losses](results/cd_sum_conditional.csv) · [Unrecognized defects](results/cd_sum_unknown.csv)

### The same test on 14 imaging systems

Use 16 prospective visits over three seasons with independent 30 µas errors in each channel and coordinate. At this precision, wide-orbit uncertainty alone would make a simple quadratic trigger on **99.25% of simulated HD 206893 controls**. Learn the uncertain directions of the wide trajectory from older data, remove them, and calibrate the remaining statistic with a 5 µas bound on the training residual norm. All mean null rates per validation set were below 1% in the [model checks](results/sum14_modes_nulls.csv).

The 171.4-day injections below are a common benchmark across the 14 systems. “Pass” gives the fraction of the 0.4 Jupiter mass trials passing an approximate Hill and mass-ratio screen. Power on B is conditional on this screen, at each mass separately. The alternate solution uses another integration or reduction. The stellar copy has the same relative motion as the 0.4 Jupiter mass signal and requires an equivalent planet of at most 13 Jupiter masses on A. The last column gives the smallest tested mass in Jupiter masses reaching 80% power in every main validation set with at least half eligible and 500 eligible per set. A dash marks an unavailable comparison or unmet criterion.

| System | Directions removed | Pass | B at 0.4 | Alternate | Copy on A | B at 1 | First 80% |
|---|---:|---:|---:|---:|---:|---:|---:|
| Gl 758 | 2 | 100.0% | 99.1% | 99.1% | 0.99% | 100.0% | 0.4 |
| HD 206893 | 2 | 100.0% | 79.5% | 79.8% | 0.99% | 100.0% | 0.7 |
| HR 7672 | 1 | 100.0% | 58.1% | 58.0% | 0.99% | 100.0% | 0.7 |
| HD 33632 | 2 | 100.0% | 50.8% | — | 0.99% | 99.9% | 0.7 |
| HD 4747 | 8 | 37.1% | 38.8% | 38.9% | 0.99% | 98.7% | — |
| HD 72946 | 6 | 56.8% | 16.8% | 16.7% | 0.99% | 97.2% | 1.0 |
| HD 13724 | 1 | 100.0% | 14.8% | 16.0% | 0.99% | 95.8% | 1.0 |
| HD 19467 | 0 | 100.0% | 12.8% | — | 0.99% | 94.3% | 1.0 |
| HD 176535 | 1 | 100.0% | 8.1% | — | 0.99% | 86.1% | 1.0 |
| HD 4113 | 0 | 100.0% | 7.9% | — | 0.99% | 85.2% | 1.0 |
| HD 112863 | 2 | 100.0% | 5.9% | — | 0.99% | 74.8% | 1.5 |
| HD 984 | 0 | 100.0% | 5.7% | 5.8% | 0.99% | 73.7% | 1.5 |
| PZ Tel | 0 | 100.0% | 5.1% | — | 0.99% | 62.6% | 1.5 |
| HD 206505 | 0 | 100.0% | 3.8% | — | 0.99% | 52.6% | 1.5 |

These are probabilities of flagging residual motion in simulated observations. A period or orbital origin still has to be demonstrated. Short-lived surface structure, blends or calibration errors can move the measured light. The threshold refers to a single prespecified test. [Plan and error choices](results/sum14_modes_summary.csv) · [All masses](results/sum14_modes_power.csv) · [Dates](inputs/sum_dates.csv) · [Methods, sections 110–116](METHODS.md)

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


## 13. Four velocities to test the surviving configurations

**First establish whether a repeatable velocity of B is achievable.** The [two historical KPIC points](inputs/kpic_marks.csv) reconstructed from a published figure have approximate errors of 1,640 and 980 m/s. The proposed 150 m/s per visit is an ambitious performance target. At 500 m/s, even the four specific examples below trigger the test only 8–9% of the time. Check repeat exposures, independent spectral orders, telluric residuals, stellar leakage and line profiles before relying on the forecast.

### What the observations would test

Four [interacting configurations](results/example_span.csv) with a planet around A and a one-Jupiter-mass satellite around B fit the historical data closely and passed the longer numerical checks with a pericentre margin. They have a satellite period of 600 days, eccentricity between 0.75 and 0.80 and a nearly edge-on satellite orbit. Their [velocity amplitudes](results/rv_example_scale.csv) on B are much larger than those on A. These are examples selected from the fits. Their frequency among real systems is unknown.

Measure **the resolved velocity of B** in a consistent barycentric convention. Using the difference between B and A would put the unknown stellar reflex motion back into the measurement. The suggested midpoints at Paranal are hypothetical. Times are given to reproduce the calculation.

| Visit | UTC date | UTC time | Weight |
|---|---|---|---:|
| v₁ | 2027-04-29 | 09:11:36.960 | −1 |
| v₂ | 2027-10-02 | 01:41:36.960 | +1 |
| v₃ | 2028-04-28 | 09:11:36.960 | +0.86659911 |
| v₄ | 2028-10-25 | 00:56:36.960 | −0.86659911 |

Calculate **D = (v₂ − v₁) − 0.86659911 (v₄ − v₃)** in m/s. Subtraction within a season removes a constant offset for that season. Scaling by the ratio of elapsed times cancels a common linear drift. A change in calibration within either season can survive this subtraction. Use the actual barycentric midpoints and repeat the predictions if dates change. For unequal or correlated errors, propagate the full covariance through the weights and recalibrate the thresholds.

### How to interpret the result

Nine representative fits without a satellite predict D between −137 and −131 m/s. The four [selected solutions](results/rv_short_designs.csv) predict +982, −1,286, −1,263 and −1,276 m/s in case order 21, 24, 47 and 49. With independent Gaussian errors of 150 m/s per visit, D has a measurement error of 281 m/s. For this one test, flag **D below −857 or above +594 m/s**. We used [16,384 propagations](results/rv_short_cloud.csv) with and without an extra planet on A to set and check the boundaries. The largest predicted false-alarm probability across the validation fits is 0.98%. Those fits reuse the observations.

At this precision the [chance of flagging each example](results/rv_short_power.csv) is 91.7–93.7%. For a separate Kepler model with the same mass and period, [random orientations and phases](results/rv_short_orientation.csv) give only 22–24% at the three tested high eccentricities. A quiet result would therefore disfavor the four particular configurations while leaving many others open. An outlier calls for more dates to establish periodicity and independent checks of spectral variability and calibration.

### If the calibration can drift

A constant velocity offset in each season cancels. A changing offset within the season can bias D. If independent checks bound that remaining bias by H, move the lower boundary down by H and the upper boundary up by H. The bound is on **the combined velocity D**, in addition to the per-visit random error. For example, a maximum 50 m/s change within each season implies a bound of 93.3 m/s on D. Rounding this up to 100 m/s gives a useful planning case.

**Aim for 125 m/s random error per visit if the bias in D is bounded by 100 m/s.** The resulting thresholds are −836 and +574 m/s. The least favorable of the four examples still has 90.6% power, and the largest validation tail is 0.53%. At 150 m/s per visit with the same bias allowance, power falls to 74.8% for the weakest case. Establish the precision and calibration bound separately. No such bound has yet been demonstrated here.

[Explore the forecast](REPORT.html#velocity) · [Vary the bias allowance](REPORT.html#calibration) · [Precision targets](results/rv_short_precision.csv) · [Dates and fallback options](results/rv_short_dates.csv) · [All 315 choices](results/rv_short_ranks.csv) · [Validation by group](results/rv_short_tests.csv) · [Methods 129–131](METHODS.md)


---

[Analysis map](README.md) · [Numerical checks and assumptions](METHODS.md) · [Run and data provenance](REPRODUCTION.md) · [Source inventory](SOURCES.md)

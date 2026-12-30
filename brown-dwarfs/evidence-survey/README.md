# Which body is moving?

A joint search for exomoons and other companions to brown dwarfs · 30 December 2026

[Interactive results](REPORT.html) · [PDF](REPORT.pdf) · [Full text](REPORT.md) · [Methods](METHODS.md) · [Observational sources](SOURCES.md) · [Reproduction](REPRODUCTION.md)

**No secure new exomoon emerges from the observations.** The [89-system index](results/overview.csv) includes 69 systems with Gaia positions of both sources and 11,593 accepted astrometric transits. The sample includes young objects, candidates and sources near the stellar boundary. The 89 systems have different selection criteria and detection sensitivities.

- The [occurrence pilot](population/README.md) uses 22 selected systems. It tests the frequency of massive, faint satellites and finds little sensitivity at the reported HD 206893 B candidate mass and period.
- The [three ESO proposal drafts](observing-proposals/README.md) describe resolved spectroscopy of CD−35 2722 B, a short HD 206893 pilot and a longer monitoring programme. The [planning guide](observing-proposals/output/pdf/guide.pdf) compares the visits and exposure times. No proposal has been submitted.

**For HD 206893 B, the conditional 99% upper mass at 600 days is 0.80 Jupiter masses** on the revised positions if both inner orbits are circular. Omitting the absolute Gaia observations of A raises it to 1.66. A one-Jupiter-mass eccentric satellite and a planet on A can still fit the data. [Case 24](results/example_costs.csv) costs only 0.41 score units relative to the known system and passes [two 100,000-year integrations](results/example_span.csv). The examples were selected using the observed positions. They show why an exclusion needs explicit assumptions.

**A [four-visit test on HD 206893 B](RV_PLAN.md)** would flag the four selected eccentric examples with 92–94% probability if resolved velocities reach 150 m/s per visit. At the same mass and period it flags just 22–24% of randomly oriented and phased Kepler orbits at the three tested high eccentricities. [Vary the precision and geometry](REPORT.html#velocity). If a residual calibration error of up to 100 m/s in the combined velocity is possible, [allow for it in the thresholds](REPORT.html#calibration) and aim for 125 m/s per visit to retain 90% power for the selected cases. The historical observations have much larger errors.

[Explore the host and mass tests](REPORT.html#limits) · [Compare 16-visit forecasts](REPORT.html#timing) · [Read the full analysis](REPORT.md) · [Offline checks and archive instructions](REPRODUCTION.md)

## Start with the scientific question

| Question | Result or entry point |
|---|---|
| Can absolute astrometry tell which body moves? | Yes, when the observing dates, scan directions and precision are informative. [HD 206893](results/sky_velocity.csv) gives B/0 = 0.962 and AB/A = 0.991. Assigning the **same forced relative displacement** to B instead of A is favored by 2.24 to one. This is a different comparison. |
| Where was Gaia A? | An early retrieval failed. The recovered Gaia record of HD 206893 A has [56 accepted transits from 476 CCD samples](provenance/gaia/206893_qc.csv) plus 51 accepted Gaia velocities. [Retrieval and verification](SOURCES.md) |
| What is happening on CD−35 2722 B? | The signal at about 170 days is in the spectrum of B. On identical nights the preference for a satellite depends strongly on how the profiles change. Read [the case study](REPORT.md) and [the spectral tests](METHODS.md), especially sections 18–26 and 102–104. |
| Are any masses constrained? | [ε Indi Ba and Bb](results/indi_regions.csv) constrain a 1–1.8 Jupiter mass body between 60 and 130 days. See also the G 210−26 analysis in Methods 17. These are conditional on the selected orbit and noise models. |
| Can one prevent a stellar planet from mimicking the satellite? | In a common tangent plane add A’s absolute position to B minus A at the same instant, propagating the covariance. [Worked example and program](HOST_SUM.md). In HD 206893, two simultaneous relative positions can also yield [B relative to c](results/contrast_calendar_summary.csv). |
| What can new observations achieve? | In the [offline explorer](REPORT.html#sum) change the precision and calendar. See [blind period tests](results/sum14_blind_focus.csv) and [visibility](inputs/sum_dates.csv). These dates are proposed windows and the future measurements are simulated. No telescope time has been booked. |

The [ranked comparisons](results/overview.csv) exclude CD−35 2722, the known Gl 229 binary and a blended measurement of J2325. Among the 86 remaining systems the largest satellite Bayes factors are 1.171 for GQ Lup relative to the baseline and 1.131 for AL 189 when a possible planet on A is already allowed. The reference hypotheses differ by target. The largest ratio alone cannot be interpreted as the significance of a survey discovery.

## Compare the 14 observing programs

[The 14-target table](results/followup.csv) places existing Bayes factors and mass-limited peak tests beside simulated period recovery, sorted by the revised four-season recovery rate. The forecast uses 16 positions of A and B−A, 30 µas independent errors per coordinate, a 0.4 Jupiter mass satellite and a log-uniform period between 60 and 650 days. The leading rates are 77.1% on Gl 758, 58.0% on HD 206893, 47.7% on HR 7672 and 36.1% on HD 33632. The rates are conditional on eligible injections and the assumed observing errors. They do not rank the probability of a satellite being present.

Columns ending in `right` require a significant peak within 10% of the injected period. The `family` column uses a threshold adjusted for 14 targets and `season_offsets` allows an independent origin in each season. The observed peak columns refer to a separate same-period stellar nuisance scan. See [the observing times](inputs/sum_extended.csv) and [the full design grid](results/sum14_calendar_summary.csv). For HD 206893 compare [the two-relative-position alternative](results/contrast_calendar_summary.csv).

## Read the comparisons

**A** denotes the stellar host or reference source. **B** denotes the resolved companion, with the individual object identified in the table. **0** contains the specified known system. The columns `A0`, `B0` and `AB_A` give evidence ratios for adding a planet to A, adding a satellite to B, or adding a satellite when a possible planet on A is already present. A ratio near one usually indicates that the observations do little to constrain the new orbit. A high B/A ratio can result entirely from poor predictions on A. Look at B/0 and AB/A as well.

Keep Gaia source and transit identifiers as text. The `source` column leads to the underlying comparison and `ids_source` to the identification record. `definition` and `note` state what was fit. Alternative reductions, repeated samplers and derived contrasts share observations. Never multiply them as independent detections. The [separate blended rows](results/overview_blended.csv) are diagnostic records outside the 89 systems.

## Find the underlying work

- [Methods](METHODS.md) gives the measurement equations, priors, numerical checks, controls and detailed data links. [Source map](SOURCES.md) relates observations to the archives. [Reproduction](REPRODUCTION.md) distinguishes the offline audit from rerunning the scientific likelihoods.
- [Survey totals](results/overview_counts.csv) and [source selection](scripts/survey_index.py) define the population. [Verified calculations](validation/recheck.csv) compare the compiled likelihood against separate dense-matrix evaluations.
- [Slurm summary](operations/summary.csv), [job ledger](operations/ledger.csv) and [rerun audit](operations/retry_checks.csv) track the research jobs on SJTU π 2.0. The ledger is a historical record. It includes failed attempts and superseded choices.
- The [parent project](https://github.com/phillippro/Gaia-DR4/tree/main/brown-dwarfs) also holds the earlier Gaia survey. Keep the neighboring folders when downloading this analysis so the data links and integrity checks work offline.

Open `REPORT.html` in a browser with JavaScript enabled. The charts and controls run offline. Links to external archives still need network access. The PDF contains the main tables and a linked contents page. The complete numerical record is in the linked CSVs.

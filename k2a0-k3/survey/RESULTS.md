# Third-orbit search across all 1,102 K2A0 systems

Gaia DR4 · 30 December 2026 · SJTU π and Siyuan-1

**No new companion is confirmed.** The eccentric search found **47** converged signals with ΔBIC above 20. **21** lie outside the 34-source shortlist from the archived circular search. These are changes in screening status for stars the earlier study examined.

[Open the interactive catalogue](output/explorer.html) · [Additional flags](output/additional_signals.csv) · [All strong signals](output/strong_signals.csv) · [All 1,102 sources](output/all_systems.csv) · [Methods and thresholds](METHODS.md)

**Follow-up.** [Archive matches for 48 targets](validation/ground/REPORT.md) and [six detailed tests](validation/ground/deep/REPORT.md) re-evaluate these signals. The prediction tests here start near a nominated period. Repeating period selection on the training observations increased the total held-out error for each of the six stars.

## What held up

Of the 47 strong signals, 35 retained ΔBIC above 10 with free scan terms and a period within 5 percent. 40 had an active bound on at least one fitted parameter. 3 passed the conditional prediction check. 28 passed the shared-timing test, which can still be driven by astrometry. 3 cleared the survey-wide sign-test threshold. None passed the noise, scan and prediction checks together with all fitted parameters away from their bounds.

The original 41-day target, **Gaia DR4 1310908754150989824**, gave 41.208 days. Its ΔBIC fell from 9.7 with the calibration prior to -5.4 with free scan terms. The joint fit gave -3.1. The [earlier dedicated study](../field-test/RESULTS.md) tested luminous 2+2 models and field-matched calibration. The survey fit serves a different purpose and cannot settle that system's architecture.

### Survey-wide sign-test flags

| Gaia DR4 source | P₃ (d) | e₃ | ΔBIC | Free | Joint | Main cautions |
|---|---:|---:|---:|---:|---:|---|
| 2053347177588115584 | 67.052 | 0.87 | 59.9 | 61.0 | — | fit boundary, known harmonic, limited RVs |
| 6423735473686817664 | 1500.000 | 0.88 | 55.6 | 48.5 | — | period limit, eccentricity limit, known harmonic, limited RVs |
| 2907602738096182784 | 23.944 | 0.88 | 21.2 | 22.5 | 7.5 | 0/4 survived |

**Gaia DR4 2907602738096182784** is the 23.944-day lead. Its position and identifier match [ν¹ Columbae, HD 37430, in SIMBAD](https://simbad.idia.ac.za/simbad/sim-id?Ident=%40817223&Name=%2A+nu.01+Col&submit=submit). The old circular peak was 12.103 days. The eccentric peak improved all five held-out groups after additional optimization. The summed weighted prediction error was 44.7 percent of the two-orbit error. The signal nevertheless fails several checks.

- Fresh projected sign trials gave survey-wide probability proxies of 0.0042 with the control prior and 0.0063 with free orders 4 and 6. Independent Gaussian trials gave 0.5801 and 1.0000. The more flexible scan model reduced ΔBIC to 0.91. These results are sensitive to assumptions about measurement noise. [Additional simulations and prediction trials](output/targettest.json)
- The AL plus RV fit gave ΔBIC 7.51. The 66 measured velocities added −0.17 to the fit gain before the parameter penalty. The fitted sky ellipse, interpreted as the orbit of the measured star around a dark companion, predicts a semi-amplitude of 12.84 km/s. Fitting that waveform's amplitude to the velocities gave 0.48 km/s. The predicted signals for the two node choices raised RV RMS from 1.86 to 4.92 or 5.32 km/s. This disfavors the simple dark-companion interpretation. [Velocity check](output/rv_consistency.json)
- A repeat local fit ran into the adopted eccentricity ceiling. All four conditional 3+1 integrations stopped early. A luminous subsystem would require a different model. Treat this as an unresolved astrometric signal.

**Gaia DR4 2053347177588115584** gave 67.052 days, very close to the 66.789-day catalogue orbit. The frequency difference corresponds to only 0.11 cycles over the observed span. The enormous fitted 32 mas semimajor axis is incompatible with the adopted stellar hierarchy. Only one of five withheld groups improved, and total held-out error increased by 57 percent. Its trial-corrected estimate of 0.042 has a Monte Carlo upper bound of 0.077. Treat it as a degenerate fit to the known period.

For **Gaia DR4 6423735473686817664**, the grid produced one exceedance in 131,071 extended sign trials. The search-wide probability proxy is 0.0168, conditional on the projected noise model. The orbit reached 1500 days and e = 0.88, both search limits. Extending the period range moved a local optimum to 2,692 days, beyond the 1,896-day baseline. The [broader profile](output/period_profiles.csv) is flat across much of the long-period range. With the control prior, quadratic acceleration gained 74.7 BIC points versus 57.5 for the best profiled orbit. With free scan terms these gains were 63.6 and 50.5. **Treat this as an acceleration candidate with an unresolved period.** The separate NSS SB2 solution is near 14.986 days. Its paired velocities do not provide an independent long-period measurement.

## Which targets changed

26 of the original 34 remained above threshold. 8 dropped below it. The 21 additions include 8 previously unfinished solutions and 1 previously out-of-band case. See the [comparison table](output/comparison.csv). The table below includes every additional flag. Free and joint columns are ΔBIC under the alternative scan model and the AL plus single-line RV model respectively.

| Gaia DR4 source | P₃ (d) | e₃ | ΔBIC | Free | Joint | Main cautions |
|---|---:|---:|---:|---:|---:|---|
| 1367428393462172416 | 71.520 | 0.88 | 186.0 | 174.7 | — | fit boundary, known harmonic, noise test, limited RVs |
| 513881777436692992 | 13.306 | 0.88 | 145.7 | 173.2 | 179.2 | fit boundary, other NSS period, known harmonic, noise test |
| 1322713832541086848 | 14.770 | 0.88 | 131.4 | 141.2 | 123.4 | eccentricity limit, known harmonic, noise test |
| 5438849612435714944 | 221.120 | 0.88 | 77.9 | 79.5 | 70.2 | eccentricity limit, other NSS period, known harmonic, noise test, 0/4 survived |
| 2053347177588115584 | 67.052 | 0.87 | 59.9 | 61.0 | — | fit boundary, known harmonic, limited RVs |
| 6423735473686817664 | 1500.000 | 0.88 | 55.6 | 48.5 | — | period limit, eccentricity limit, known harmonic, limited RVs |
| 4731137206483614848 | 14.213 | 0.88 | 43.5 | 47.7 | 26.3 | eccentricity limit, noise test, 0/4 survived |
| 958480814631891072 | 10.898 | 0.81 | 41.7 | 21.3 | — | fit boundary, noise test, limited RVs |
| 1537565036037353728 | 57.688 | 0.49 | 34.6 | 39.9 | 29.6 | fit boundary, other NSS period, known harmonic, noise test, 0/4 survived |
| 6520085883789923072 | 10.763 | 0.88 | 32.7 | 30.9 | 10.2 | eccentricity limit, noise test |
| 3237675505981334272 | 15.928 | 0.88 | 30.7 | 22.5 | 28.8 | eccentricity limit, noise test, 0/4 survived |
| 6018442259203588736 | 10.221 | 0.88 | 28.9 | 20.5 | 23.7 | eccentricity limit, noise test |
| 3657850030540805504 | 11.008 | 0.88 | 28.8 | 37.4 | — | eccentricity limit, scan sensitive, noise test, limited RVs |
| 5184145854075768960 | 12.580 | 0.37 | 26.5 | 16.5 | 4.4 | fit boundary, noise test |
| 4766524678986437504 | 99.302 | 0.88 | 24.9 | 23.5 | 20.4 | eccentricity limit, scan sensitive, noise test, 0/4 survived |
| 4342808867990667904 | 11.057 | 0.56 | 22.6 | 63.6 | 27.8 | fit boundary, noise test |
| 2153306661580717568 | 41.714 | 0.88 | 22.4 | 22.2 | 21.8 | fit boundary, noise test, 0/4 survived |
| 2169747731974937728 | 25.825 | 0.53 | 22.0 | 14.9 | 22.4 | fit boundary, noise test, 0/4 survived |
| 163233981593016064 | 10.282 | 0.83 | 21.5 | 6.0 | 22.4 | fit boundary, scan sensitive, noise test |
| 2907602738096182784 | 23.944 | 0.88 | 21.2 | 22.5 | 7.5 | 0/4 survived |
| 901336721434004096 | 11.862 | 0.88 | 20.9 | 10.0 | 19.8 | fit boundary, known harmonic, noise test, 0/4 survived |

## Coverage and limitations

| Measurement or test | Result |
|---|---:|
| Unique targets on π and Siyuan-1 | 551 + 551 |
| Astrometric visit counts matching the archive | 1,102 / 1,102 |
| Astrometric visits | 99,339 |
| Converged before additional retries | 989 |
| Converged after retries | 1,102 |
| Of 55 archived problem cases, now converged | 55 |
| Raw and selected single-line RV epochs | 43,056 / 36,098 |
| Shared-timing single-line fits converged | 908 |
| Insufficient or absent single-line coverage | 194 |
| Single-line fits still under review | 0 |
| Double-line measurements and usable pairs | 2,615 / 2,610 |
| Systems with both double-line fits converged | 68 |
| Systems integrated under four node choices | 980 |
| Systems outside the adopted physical model | 122 |
| Systems with at least one survivor and ≥5 outer cycles | 110 |
| Source-specific injection trials | 211,584 |

The mean period recovery at 1×, 2× and 4× residual RMS was **9.6%, 35.3% and 59.1%**. Missed companions are plausible even at the largest injected amplitude. These are projected-search recovery fractions for the chosen injection distribution.

The short integrations assume a one-solar-mass primary, three dark companions and nested orbits. A luminous 2+2 system can fail this test even when physically stable. Full physical posteriors, independent observations and a literature-wide novelty check are outside this screening result. The [extra NSS solutions](output/NssTwoBodyOrbit.csv) are useful for checking period overlaps. Import source IDs as text to preserve all digits.

[Reproduction and provenance](README.md) · [Held-out predictions](output/validation_folds.csv) · [Slurm receipts for π](logs/hpc_slurm.psv) · [Slurm receipts for Siyuan](logs/sy_slurm.psv)

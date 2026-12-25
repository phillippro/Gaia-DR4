# Looking for exomoons around Gaia-resolved brown dwarf companions

[Independent imaging and velocity tests](../companion-data/REPORT.md) · [ε Indi Ba and Bb](../epsilon-indi-checks/README.md) · [Reproduction guide](../REPRODUCE.md)

24 December 2026 · Gaia DR4 epoch astrometry

**We found astrometric signals but no credible exomoon.** Gaia supplied usable astrometry for **132 ultracool components in 113 systems**, including **60 components in 45 formal Gaia resolved pairs**. The other 72 are catalogued separately from their likely companions. The 82-day wobble of **2M1510 B** is the most interesting short-period feature on a likely brown dwarf. Its best-fitting orbits conflict with independent velocities. Two longer signals stand out in [measurements of the separation between components](RELATIVE.md). The one in **SDSS J1316+5735** comes mainly from the brighter M3 star. In **2MASS J17264054−2237529** the faint source moves more than the adopted satellite model allows.

**Gaia could easily miss smaller moons.** With the actual visit times and scan directions, the combined search recovered **0 of 253,952 simulated Neptune-mass signals**. At one Jupiter mass and 100 days, it recovered 11 of 32,256 injections. All 11 were on the same target.

[Read the report](output/pdf/gaia-companion-search.pdf) · [Which are brown dwarfs?](HOSTS.md) · [Explore the sources offline](results/explorer.html) · [45 Gaia resolved pairs](results/gaia_pairs.csv) · [132 searched components](results/searched.csv) · [7,694 Gaia visits](results/astrometry.csv) · [5,638 matched measurements](results/relative_visits.csv) · [All candidates and controls](results/all_sources.csv) · [Methods](METHODS.md) · [Tables and reproduction](TABLES.md)

![Observed peak amplitudes relative to the largest permitted dark satellite signal, and simulated recovery at 300 days](results/overview.png)

## What was resolved?

Gaia resolves the **wide components** as different sources. We looked for much smaller unresolved motion of the light from each candidate host. A separate Gaia ID for a wide companion does not establish a moon or determine the companion's mass.

| Selection | Components checked | Searched | Usable Gaia transits |
|---|---:|---:|---:|
| [Published companions](https://arxiv.org/abs/2408.07024) and Gaia resolved-pair catalogues | 115 | 81 | 5,123 |
| [Additional nearby pairs](results/near_pairs.csv) | 4 | 4 | 450 |
| [Additional Gaia RP temperature matches](results/xp_pairs.csv) | 5 | 5 | 253 |
| [Additional UltracoolSheet systems](https://zenodo.org/records/15802304) | 12 | 9 | 518 |
| Core subtotal | 136 | 99 | 6,344 |
| [Further Gaia resolved pairs](results/additional_sources.csv) | 42 | 33 | 1,350 |
| **Distinct candidates** | **178** | **132** | **7,694** |

* In the [core search](results/companions.csv), 27 of 99 components have a Gaia joint solution with their chosen counterpart. Another 33 from the wider selection have joint solutions. The other 72 have distinct positions and consistent parallaxes and motions under the adopted cuts. Filter the [searched list](results/searched.csv) by `gaia_pair=True` for the narrower Gaia definition. Always import Gaia identifiers as text.
* These are brown dwarfs **and candidates**. The wider selection includes late M stars, sources near the hydrogen-burning boundary, possible planetary-mass objects and unresolved multiples. Spectral type and temperature alone do not establish mass. The survey is incomplete and biased toward sources bright enough for optical astrometry.
* The 7,694 transits combine 66,948 accepted CCD measurements. We used one along-scan measurement per transit. Compare the measured residuals against the [fitted orbit](results/astrometry_fits.csv) by opening **Measured visits and fitted motion** for any searched target in the [explorer](results/explorer.html). Of the 132 components, 107 supply enough single-peak visits and 25 require some multipeak visits. The [subset tests](results/subsets.csv) repeat the comparison both for joint pairs and for 70 sources with single-peak data and an explicit good catalogue reliability flag.
* Of 46 exclusions, 26 failed a pair or identification check and 20 lacked sufficient measurements or coverage. Examples are GD 165 B with 12 visits and AB Pic b with 13. [The separate studies of ε Indi and Luhman 16](HOSTS.md#why-ε-indi-and-luhman-16-are-special) include ground-based or HST measurements.

[The host guide](HOSTS.md) separates spectroscopically supported brown dwarfs from objects near the stellar boundary and compares the sensitivity for each component. The [core and supplementary circular search](results/expanded.csv) covers 126 components with an adopted mass scale. Six core sources with unresolved multiplicity or ambiguous component assignment enter only the unrestricted search. The initial 93-source analysis, the seven benchmark components and the broader tests use different trial counts. The [guide to the tables](TABLES.md) identifies each comparison.

## Did any signal survive the survey?

The narrower question is what Gaia found among components of formal resolved pairs. Of 60 searched components in 45 pairs, 57 in 44 pairs had a usable individual mass scale. **None passed the 1% survey threshold under both noise models in any of the four tests.** The same component, 2M1633−6808 B, led each search at 31.96 days. Its signal weakens substantially after subtracting the primary.

| Search in formal Gaia pairs | Hosts | Grouped probability at the top peak | Gaussian probability | Passing both |
|---|---:|---:|---:|---:|
| [Circular](results/expanded_formal.csv) | 57 | 14.69% | 0.07% | 0 |
| [Circular and eccentric, 13 templates](results/expanded_shapes_formal.csv) | 57 | 4.27% | 0.01% | 0 |
| [Shared parallax, circular](results/expanded_joint_formal.csv) | 57 | 14.71% | 0.05% | 0 |
| [Shared parallax, 13 templates](results/joint_shapes_formal.csv) | 57 | 4.41% | 0.03% | 0 |

These probabilities compare each maximum to 9,999 simulated surveys per noise law across all periods, templates and hosts in its row. The grouped test allows nearby visits to share errors. The Gaussian test assumes independent visits. These searches reuse the same observations.

In the broader sample, **J1726** alone passed both common-score thresholds in the [126-host circular](results/expanded.csv) and [126-host eccentric](results/expanded_shapes.csv) searches. It reached the maximum permitted displacement in both. No candidate passed both thresholds in either 124-host joint search, [circular](results/expanded_joint.csv) or [allowing eccentricity](results/joint_shapes.csv). The [two remaining targets](results/expanded_joint_inputs.csv) had no usable reference visits.

### What changes when we subtract the other star?

We ran a fresh period search on 5,638 differences between nearly simultaneous measurements. Of the 108 distinct pairs with two usable time series, 102 had enough matched observations. The [six excluded pairs](results/relative_inputs.csv), five of them formal, had at most four unambiguous matches each. Each eligible pair enters once. **No formal Gaia pair passes both 1% thresholds.** The strongest formal peak moves to 6.16 days in 2M1633−6808, with no reliable prediction on omitted data.

| Search in matched observations | Pairs | Top peak | Grouped | Gaussian | Pairs passing both |
|---|---:|---|---:|---:|---:|
| [Formal, circular](results/relative_formal.csv) | 39 | 2M1633, 6.16 d | 3.60% | 0.12% | 0 |
| [Formal, 13 shapes](results/relative_shapes_formal.csv) | 39 | 2M1633, 6.16 d | 7.10% | 0.15% | 0 |
| [All, circular](results/relative.csv) | 102 | J1316, 1,900 d | 0.15% | 0.01% | 2 |
| [All, 13 shapes](results/relative_shapes.csv) | 102 | J1316, 1,900 d | 0.03% | 0.02% | 2 |

In the broader comparison, **SDSS J1316+5735** and **J1726** both pass the common-score thresholds. We tested which component could predict the changes in separation when we omitted one group of visits at a time. For J1316, motion of the M3 reference reduced the prediction error by 48.1%. A long orbit on the ultracool star reduced it by only 2.5%. For J1726, predictions from the faint source reduced the error by 63.2%. The unconstrained orbit there is too large for our satellite model. Both forecasts are sensitive to how we model the motion over longer gaps. [Which star moved?](RELATIVE.md) · [Test on omitted visits](results/attribution.csv)

## Which brown dwarfs are worth checking?

The seven benchmark components below provide a small, interpretable comparison. They occupy six systems. The final two columns show the **single-target** false-alarm probabilities after searching 1–300 days with the nominal mass limit. Peaks are grid values, including when many noise realisations fit better. A dagger means the fitted amplitude reached the imposed ceiling.

| Component | Gaia DR4 ID | Separation | Visits | Peak in days | Grouped | Gaussian |
|---|---|---:|---:|---:|---:|---:|
| [2M1510 B](WIDE.md), wide tertiary | 6212595980924278144 | 6.76″ | 85 | 82.07 | 3.81% | 3.64% |
| [G 196−3 B](https://arxiv.org/abs/astro-ph/9811413), young L3 | 824017070904063488 | 16.07″ | 91 | 139.92 | 19.77% | 77.17% |
| [β Cir B](https://arxiv.org/abs/1509.09226), L1 | 5877057330286155648 | 217.62″ | 95 | 52.11† | 75.03% | 47.21% |
| [G 203−50 B](https://arxiv.org/pdf/0808.1575#page=8), blue L5 | 1341903196662424320 | 6.46″ | 72 | 76.56† | 32.95% | 63.39% |
| [SCR J1845−6357 B](https://arxiv.org/abs/0706.3824), T6 | 6439125097428575360 | 1.46″ | 25 | 149.65 | 12.00% | 28.36% |
| [2M0915+0422 A](https://arxiv.org/pdf/1612.02824#page=79), L6 | 579379032258351488 | 0.62″ | 38 | 46.24† | 87.27% | 80.43% |
| 2M0915+0422 B, L6 / L7 | 579379032258066432 | 0.62″ | 30 | 251.55 | 0.29% | 32.13% |

The grouped test resamples blocks of nearby visits and the Gaussian test assumes independent errors. Each has 9,999 simulated searches in the primary run. The two columns can differ substantially. A low rate in one column is insufficient. See [benchmark results](results/constrained.csv) and [survey-wide probabilities](results/combined.csv).

### Examples with Gaia joint resolved-pair solutions

In the [shared-parallax tests](results/expanded_joint_formal.csv), we fit both components' sky motions together and search for a third orbit on one component at a time. Of 60 targets that Gaia lists in resolved pairs, 57 have an adopted individual host mass. The comparisons below use their named test and sample. The original [24 core hosts](results/resolved_formal.csv) are a subset.

* **[2M1520−4422](https://arxiv.org/abs/astro-ph/0611697)** is a spectroscopically resolved L1.5 + L4.5 pair. Gaia separates the two by 1.00″. We retained 55 and 53 single-peak transits. The best short-period joint fits after modelling wide motion are at 53.32 and 21.72 days. Even the smaller individual grouped and Gaussian probabilities of the two are 5.84% and 10.45%.
* **[2M1707−0558](https://arxiv.org/abs/astro-ph/0608143)** has an M9 and an L3 at 1.20″. Gaia gives 43 and 26 single-peak visits. The secondary's published model mass straddles the stellar boundary. Fitting the catalogue signal on A leaves no compelling short-period perturbation on either component. Gaia flags B's catalogue astrometry.
* **SCR 0838−5855 B**, DR4 `5302788969816553472`, has a nominal [resolved-orbit mass](results/dynamical_screen.csv) of 0.0703 solar masses, about 74 Jupiter masses. Its separation is only 0.44″ and 50% of the catalogue image fits show multiple peaks. A [joint binary check](results/scr_search.csv) gives no significant secondary perturbation. The same analysis of SCR J1845−6357 B incorporates four imaging epochs and yields grouped and Gaussian probabilities of 89.60% and 9.32%.
* The extension includes Gaia pairs at **0.207″**, **0.370″** and **0.288″** linked to 2MASSW J0228110+253738, 2MASSI J0428510−225323 and 2MASS J13120707+3937445 in the [UltracoolSheet](https://zenodo.org/records/15802304). The literature classifications near L0 may describe combined light. Both components of each pair have sufficient coverage but five of these six time series require multipeak visits. [Individual measurements and flags](results/additional_sources.csv)
* **[DENIS 2200−3038](https://arxiv.org/abs/astro-ph/0510579)** has 54 and 49 visits and a 0.98″ separation. The M9 + L0 pair provides a positive control through a 206-day inner binary on A, discussed below.

### Other targets

* **Delorme 1 (AB)b**, **FU Tau B**, **USco 1610−1913 B** and **2M1559+4403 B** supply 27, 61, 56 and 66 usable visits respectively. None passes. The first is near the planetary-mass boundary and Gaia flags its astrometry. FU Tau B's unrestricted 1.12-day peak is much too large for a satellite. [Literature identifications](sheet_hosts.csv) · [Separate search](results/ucs_search.csv)
* **SIPS J2045−6332** has two Gaia detections 0.79″ apart, DR4 `6450595924277607040` and `6450595924275742848`. The table preserves the UCDC labels J2045−6332 and J2045−63322. Both show null results. [Imaging](https://arxiv.org/abs/1712.04788) and [spectral decomposition](https://arxiv.org/abs/2611.21986) support a close binary. A dedicated [joint search](results/sips.csv) varied both host masses and their relative acceleration. None of six tests passed. For one Jupiter mass at 300 days around the brighter component, [simulated recovery](results/sips_recovery.csv) changes from 94% in the young model to 15–20% in the older models. These tests use a separate within-system threshold.
* Nearby additions include **G 210−26 B**, the **HD 107692** faint companion and **2MASS J07111405−3001156**, the last with an RP temperature estimate near 1,607 K. These are useful classification targets. The possible companion only 0.53″ from LSR J0124+6819 is especially uncertain. [Infrared identifications](results/near_infrared.csv)

## What produced the strongest peaks?

**2M1510 B, 82.27 days.** The 0.650 mas local fit would imply 8.93 Jupiter masses around a 41.79 Jupiter mass host if the companion is dark. The seven-target false-alarm probabilities are 3.99% grouped and 10.76% Gaussian. They are 100% and 87.70% in the 93-target short search. The [126-target circular search](results/expanded.csv) returns 82.07 days and 0.641 mas on its grid, with probabilities of 100% and 94.03%. Some field and instrument corrections improve the result, but allowing correlations between visits removes the apparent significance. Three [Keck velocities of the wide source](https://arxiv.org/pdf/2001.07175#page=33) span only 0.8 km/s, compared with about 4 km/s predicted at those epochs by the nominal orbit. A fresh search over eccentric orbits improves predictions in all five omitted intervals. Four training sets favour about 82 days. The fifth favours 163 days. With correlated errors, **22.89%** of seven-target simulations gave a [prediction gain](results/forecast.csv) at least as large as the observed 20.5% improvement. The full-series eccentric template predicts a 5.81 km/s span. Averaged over orbits with correlated error models, the Gaia and Keck data together give likelihood ratios of 0.31–1.03 for a companion relative to the baseline. [Detailed tests](WIDE.md)

**2M1633−6808 B, 32.00 days.** The 0.287 mas fit would imply 3.91 Jupiter masses at the assumed host mass. Of the 93 core sources with a mass scale, only this one has its highest unrestricted 1–300 day peak inside the broadest allowed amplitude. Its short-search probabilities are 24.92% grouped and 0.05% Gaussian. The 126-target circular search gives **18.98% grouped and 0.08% Gaussian** at 31.96 days. The [test of 57 hosts in formal pairs](results/expanded_formal.csv) gives 14.69% and 0.07%. The [joint eccentric fit](results/joint_shapes_formal.csv) gives 0.280 mas and a dark-companion mass of 3.82 Jupiter masses at the assumed host mass. Subtracting the primary reduces the score at this period, shape and phase from 8.30 to 0.39. The dominant period shifts in four of five joint fits. The M8.5 host's substellar status also depends on its age. [Comparison with 2M1510 B](WIDE.md) · [Joint fits](results/pair_checks.csv)

**2M0915+0422 B, 251.55 days.** The small grouped probability for this individual target disappears after accounting for seven benchmark targets. Jointly fitting both components also gives no convincing evidence of motion at this period. [Pair checks](results/pair_checks.csv)

**DENIS 2200−3038 A, about 206 days.** The strongest unrestricted peak in the survey reaches the 0.01% simulation floor under both noise laws. It recovers the catalogue's 205.72-day non-single-star signal. A free eccentric refit gives 206.01 days, eccentricity 0.56 and 3.78 mas. The Gaia mass-range lower endpoint is about 59 Jupiter masses. This is a binary-scale signal. [Catalogue fits](results/catalog_checks.csv)

**2MASS J17264054−2237529, roughly 957–1,221 days.** This is the strongest unexplained long-period motion. Its significance and preferred period depend on the interval and the drift model. At the primary distance, simple dark-orbit fits around a 50 Jupiter mass host imply about 20–26 Jupiter masses. In the [126-target circular search](results/expanded.csv) the orbit reaches the amplitude ceiling at 980.96 days. The common-score probabilities are 0.01% under each noise model, while the alternative rank test gives 1.21% and 1.24%. In the [124-target joint fit](results/expanded_joint.csv), the common-score probabilities rise to 11.98% grouped and 0.09% Gaussian. In the [matched measurements](results/relative_shapes.csv), a 966.98-day eccentric peak has probabilities of 0.74% and 0.06% across 102 pairs. Its best unrestricted amplitude of 5.65 mas exceeds the 3.80 mas ceiling at that period and shape. A [test on omitted visits](RELATIVE.md#does-a-larger-orbit-predict-the-next-set-of-measurements-better) finds that even a one-Jupiter-mass orbit around the nominal host barely helps predictions. Larger displacements help substantially, but the preferred size and period change with the fitted trend. The crowded field, uncertain host classification and incomplete phase coverage leave the cause unresolved. [Full analysis and nearby-star tests](J1726.md)

Two weaker long signals in **2M0525−7425 B** and **L 347−72 B** peak near 749 and 449 days. Their two-cycle survey-wide grouped probabilities are 2.53% and 3.50%. Circular fits at the primary distances imply about 38 and 28 Jupiter masses for the same illustrative host. [Long-orbit checks](results/long_checks.csv) · [Model dependence](results/long_physics.csv)

## Independent checks on published signals

* **G 196−3 B.** The [tentative near-infrared signal](https://arxiv.org/pdf/1406.1345#page=14) was about 11 mas at 228.46 ± 14 days. Gaia gives just 0.42 mas eastward and a 0.73 mas projected semimajor axis at that period. Searching the published interval gives 47.60% and 79.84%. Gaia does not reproduce the infrared motion. The passbands differ. [Period profiles](results/g196_band.csv) · [Trials](results/g196_test.csv)
* **HD 206893 B.** The [tentative VLTI/GRAVITY signal](https://arxiv.org/abs/2511.20091) concerns the directly imaged companion at about 0.27″. Our [filtered catalogue query](results/ucs_screen.csv) returned only its primary. There is no test of the companion's astrometry here. [Selection details](HOSTS.md#two-reported-exosatellite-candidates)
* **CD−35 2722 B.** Only 16 visits pass the imaging cuts. We tested an [independent velocity template](../../cd-35-2722/README.md). Its edge-on prediction is 0.224 mas at 171.50 days. Grouped injections recover it in 102 of 9,999 trials for B alone. With separate noise scales for A and B, the ratios of the integrated likelihoods with and without the signal are 1.05 and 1.04 for linear and quadratic drift respectively. Gaia provides little leverage on this candidate. [Targeted check](results/cd_check.csv) · [Noise scales](results/cd_scales.csv)

## What the null result covers

We used [Gaia DR4 epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html), refitting position, proper motion, parallax, colour and wide motion at every trial period. The unrestricted search is a control for binaries, aliases and systematics. We tested dark companions on circular and eccentric orbits and limited the mass to the smaller of **13 Jupiter masses and 30% of the host mass**. This generous ceiling is an analysis choice. It does not identify how a companion formed. In the core sample, 75 of 93 individual tests use an illustrative 50 Jupiter masses. All 33 additional photometric candidates use that scale. We kept an independent set of ten objects identified only by a low nominal Gaia mass with the `MROnly` flag out of the survey. Nine supplied [control time series](results/additional_controls.csv).

A credible detection would need a plausible amplitude, a survey-wide false-alarm probability below 1% under both noise models, and stability under changes in the analysis. Three checks address dependence on the choices above.

1. Varying the masses, allowing the largest possible displacement at any host mass, or capping the mass ratio at 10% or 1% produces no credible result. The most favourable grouped survey probability across these five separate maximum-score tests is 1.45%, for the known DENIS signal. The [mass table](results/mass_scenarios.csv) also adjusts ranks for trying all five assumptions.
2. [Refitting the entire projected ellipse](results/optimal.csv) inside the permitted amplitude changes the winning grid period in 28 of 93 cases. It gives no simultaneous detection. This remains true after [fitting short catalogue orbits](results/optimal_residuals.csv) for HD 221356 D, 2M1707−0558 A and DENIS 2200−3038 A. In that test the 32-day peak on 2M1633 B still has a grouped survey probability of 14.62%.
3. For **periods below one day**, the highest mathematical upper bound on the attainable score is 3.77, below the optimised survey thresholds of 8.38 grouped and 5.74 Gaussian. This covers any shorter circular period under the same mass, baseline and common-score rules. It is a limit on the evidence available in these measurements. The [derivation](METHODS.md) explains why no arbitrarily fine short-period grid is needed.

### Would Gaia have seen a moon if one were there?

For 2M1510 B, a Neptune-mass satellite on a 100-day orbit would move the host by just **5.1 microarcseconds**, compared with a typical 674 microarcseconds of uncertainty per Gaia visit. Even supplying the complete waveform in advance would give only 1.12% detection probability at a 1% false-alarm threshold in the idealised independent-error model. The most favourable target among the 126 with a mass scale reaches just 2.10% at this period. [Expected sizes and idealised sensitivity](results/scales.csv) · [Calculation](METHODS.md#expected-angular-signal-and-idealised-power)

The following [simulated orbits](results/expanded_recovery.csv) use the actual visit times, scan directions and uncertainties. Each eligible host gets 256 random orbital orientations and phases per period and mass. We added noise resampled in groups of visits, refitted the baseline, and searched blindly across all three windows. A successful recovery must pass the 1% thresholds under both noise laws and return the correct frequency to within half a cycle over the observing span. We injected only orbits within the mass ceiling and with at least two observed cycles. [All periods](results/expanded_sensitivity.csv)

| Injected mass | Period | Correct recoveries | Targets with ≥50% recovery |
|---|---:|---:|---:|
| Neptune mass | 7–800 d, eight periods | 0 / 253,952 | 0 at every period |
| 1 Jupiter mass | 30 d | 0 / 32,256 | 0 / 126 |
| 1 Jupiter mass | 100 d | 11 / 32,256 | 0 / 126 |
| 1 Jupiter mass | 300 d | 216 / 32,256 | 1 / 126 |
| 1 Jupiter mass | 800 d | 409 / 29,440 | 1 / 115 |
| 5 Jupiter masses | 100 d | 507 / 30,976 | 1 / 121 |
| 5 Jupiter masses | 300 d | 2,235 / 30,976 | 9 / 121 |
| 5 Jupiter masses | 800 d | 5,330 / 28,672 | 20 / 112 |

At one Jupiter mass, every recovery at 100 and 300 days was on 2M1633−6808 B. At 800 days it recovered all 256 signals, the brighter SIPS J2045 component recovered 99 and G 210−26 B recovered 54. At five Jupiter masses and 300 days all three recovered 100%, while 2M1510 B recovered 35.2%. The median over eligible sources is zero in every cell. Reusing the simulated orientations and noise across periods correlates trials. These counts do not give a population occurrence rate.

For the 57 modelled components in **formal Gaia pairs**, repeating the trial correction for that subset gives 12 of 14,592 recoveries at one Jupiter mass and 100 days and 220 of 14,592 at 300 days. The Neptune-mass recovery count is still zero over 114,176 trials. These are the same injections assessed with a different threshold.

The [core short search](results/combined_recovery.csv), [core two-cycle search](results/long_sensitivity.csv) and [seven benchmarks](results/sensitivity.png) provide separate sensitivity tests with different search spaces. In the two-cycle test the brighter SIPS component also reaches 50% recovery for one Jupiter mass at 800 days. That result depends on the host mass and trials penalty.

**A Jupiter mass at short periods.** Across all 126 individual time series, the largest [upper bound](results/bound_summary.csv) on the score for any circular orbit up to 100 days and at most one Jupiter mass is 7.56. The survey requires 8.59. For any bound eccentricity up to seven days, the corresponding upper bound is 4.29. These calculations include periods between the sampled frequencies. They apply to the actual measurements at the adopted host masses. The injection results above use new simulated measurements.

**What about a much smaller moon?** These numbers bound the strongest score a dark object of the stated mass could achieve in these measured data. Each bound covers any period up to the observed span, including periods between grid points and any bound eccentricity. The threshold is the stricter of the two noise tests in the 13-shape survey. [Results](results/bound_summary.csv) · [Derivation](METHODS.md#how-small-a-signal-could-reach-the-survey-score)

| Measurements | Sample | Earth-mass upper bound | Neptune-mass upper bound | Required score |
|---|---:|---:|---:|---:|
| Individual series | 126 hosts | 0.14 | 6.46 | 9.30 |
| Joint fits with shared parallax | 124 hosts | 0.14 | 5.94 | 8.93 |
| Matched differences | 102 pairs | 0.09 | 4.71 | 7.42 |

Even the most favourable bound for a Neptune-mass satellite falls below the corresponding detection threshold. The same conclusion holds for the smaller formal Gaia samples. This limits the evidence in the measurements at the adopted masses and parallaxes. Smaller moons could still be present.

**Follow-up priorities.** Resolved radial velocities of 2M1510 B and 2M1633 B can test the short candidate periods. J1726 needs resolved spectroscopy and new imaging to establish what is being measured. The long-period motion is interesting independently of the satellite search.

[Reproduction and data dictionary](TABLES.md) · [Numerical validation](results/validation.json) · [Acknowledgements and public data sources](METHODS.md#credits)

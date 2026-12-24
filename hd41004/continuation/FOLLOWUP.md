# HD 41004 · Which observations would settle the orbit?

23 December 2026 · [Original nine-epoch analysis](README.md) · [Methods, inputs and reproduction](METHODS.md) · [Tables](followup/)

**Update of 24 December 2026.** The companion directory `../paper/` now contains the Gaia DR4 detector data analysis, a cross-match of the CORALIE reductions and a draft article. The results below describe the 23 December inputs and simulations.

**The first priority is to calibrate the motion measured in the blended images. For new spectroscopy, preserve a multi-year baseline.** Models with very different periods and inclinations fit the existing data. The strongest new check is the difference between Gaia's proper motion and the average over the Hipparcos–Gaia baseline. Simulated blending can move the prediction by several times the quoted uncertainty. The available data support neither a revised period nor a new mass or exclusion limit for Ab.

## 1. Reconstruct what each satellite measured

For HIP 28393, the [Hipparcos–Gaia Catalog of Accelerations](https://doi.org/10.3847/1538-4365/abf93c) gives a Gaia EDR3 minus long-term motion of **−0.722 ± 0.161 east and +0.042 ± 0.173 north**, in mas/yr. The [two-coordinate check](followup/hgca.json) reproduces the catalogue's χ² of 20.60 for zero difference. This tests the motion of the observed source. The wide A–B orbit, the primary's reflex motion and light from B all contribute to the interpretation.

![Catalogue motion and predictions for four orbits alongside simulated eastward bias at three flux ratios.](followup/proper_motion.png)

The [synthetic image test](followup/hgca_blend.tsv) places both stars in each of 40 predicted Gaia visits. At B/A = 0.05625, fitting one star shifts the inferred east component by −0.395 to −0.408 mas/yr across the four orbits. In the 963-day example the shift ranges from −0.68 to −0.11 mas/yr across the middle 80% of trials with eight visits dropped and pixel phases varied. Fitting two stars removes the bias by construction when the light ratio, trajectory and image profile are exact. With a wider input profile or wrong ratio, some bias returns. These are illustrative images. The actual archive selection and response remain unknown.

An [independent local DR3 export](followup/gaia_quality.json) reports a [renormalised unit weight error](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) of **6.17**, indicating a poor single-source fit. The [second scan forecast](followup/gaia_sampling.tsv) gives a useful check. All 40 of the first forecast’s visits match within 18 seconds, and using only those matches changes the illustrative eastward shift by less than 0.001 mas/yr. Using all 99 candidate visits changes it to −0.613 mas/yr. This comparison isolates sensitivity to the assumed sampling. It cannot explain the measured anomaly by itself.

**Test proposed on 23 December.** Recover the [epoch images and along-scan astrometry](../HD41004-Gaia-DR4/HD41004_images/README.txt) for Gaia source `4794830231453653888` and [independent control stars](../HD41004_Empirical_PSF/README.txt). Use the [window checker](gaia_windows.py) to compare transit IDs, gates and accepted CCD counts with the pilot. Fit both stars with their separation set by the shared orbit, propagate calibration uncertainty, and inject on A and B separately. Withhold whole transit groups when testing the image correction. Compare the inferred motion with the catalogue using matching time coverage. Any joint likelihood must account for observations shared between Gaia releases.

### The period depends on how the astrometry enters

The [Hipparcos-2 check](followup/hipparcos.json) uses 117 real scans in 39 satellite orbits. At 963 days, moving from a nearly face-on orbit to an edge-on orbit changes the predicted stellar semimajor axis from about **0.76 to 0.13 mas**. After refitting nuisance parameters, the [relative-astrometry and RV score](followup/inclination.tsv) changes by only about one. Across all Hipparcos scans the two fixed templates differ by [less than one combined noise standard deviation](followup/hipparcos_contrasts.tsv).

The following local fits all use the same 149 primary velocities, 103 secondary velocities and ten speckle epochs. They omit the 1991 catalogue separation. The catalogue-motion fit and the scan fits use separate likelihoods to avoid counting the same mission twice. Compare scores **within a row**. Lower is better. The independent and correlated error models describe different noise assumptions.

| Astrometric information added | Best free period found (days) | Free RV amplitude (m/s) | Score at 963 days / free |
|---|---:|---:|---:|
| None | 1,071 | 482 | 244.49 / 238.22 |
| Hipparcos scans, primary only | 1,062 | 500 | 397.03 / 386.61 |
| Hipparcos scans, light-weighted | 1,062 | 500 | 397.05 / 386.64 |
| Same, correlation 0.5 within a satellite orbit | 1,062 | 500 | 481.54 / 474.64 |
| Catalogue motion, primary only in both missions | 1,484 | 332 | 252.05 / 239.68 |

The [initial scan fits](followup/hip_joint.tsv) found a 1,058-day solution at 93 m/s. [Additional starts](followup/hip_extra_starts.tsv) and [refits](followup/hip_refined.tsv) found a lower score at 1,062 days, right at the 500 m/s ceiling. The 1,484-day [catalogue fit](followup/hgca_fits.tsv) reaches the eccentricity ceiling of 0.95. These alternatives illustrate the sensitivity to search limits, starting orbits and the measurement model. Their score differences have no calibrated detection significance.

With both missions following A, reducing the eccentricity limit to 0.80 changes the best 963-day RV amplitude from 424 to 72 m/s at a cost of just 0.78 score units. With period free, a 1,511-day solution at 98 m/s costs only 0.04 more than the 1,484-day solution at 332 m/s. Adding the simulated image shift as a sensitivity test yields 71 m/s at 963 days and 99 m/s at 1,464 days with period free. [These refits](followup/motion_stress.tsv) show why the minimum score alone cannot determine the amplitude.

### When the stars' mutual gravity matters

Following the dynamical question raised by [Qin et al.](https://arxiv.org/abs/2507.10653), I compared eleven fitted configurations with a [Newtonian integration of A, Ab and the B system](followup/interactions.tsv). At the historical epochs the change in A's velocity is below **0.24 m/s RMS** for all eleven configurations at both starting epochs. The largest change in relative position is 0.019 mas. This is too small to explain the discrepancy in 2014. For the two original 963-day fits, [periastron shifts by at most 0.105 day](followup/gap_timing.tsv). The predicted passages remain 136 days apart inside the same 242-day gap in the velocities.

**Keep the February 2031 visit flexible.** In the 1,484-day fit with eccentricity 0.95, that visit lands just 1.11 days after nominal periastron. The [three-body predictions](followup/periastron_check.tsv) move periastron earlier by 0.44 or 1.64 days, changing the predicted primary velocity at that visit by −54 or −179 m/s. Two numerical solvers agree within 0.003 m/s for the same initial conditions. The large difference between starting epochs shows why new data and a dynamical refit should set the final observing dates. For the other ten examples the six-visit change after removing a linear drift stays below 0.86 m/s RMS.

**The best-fitting original nine-epoch solution has a physical problem.** All eleven configurations completed a [5,000-year forward integration](followup/encounters.tsv) without passing the chosen distance thresholds. That interval covers just over half the 9,160-year outer period of the original 1,449-day fit. Starting at J2017.5 and [integrating 27,485 years each way](followup/long_orbits.tsv), the wide pair is unbound at both endpoints. Both numerical tolerances give this result.

With a [2002 start](followup/long_epoch_check.tsv), the same fitted elements give a weakly bound wide pair at the backward endpoint. Both forward runs disrupt the original configuration, but they differ in detail. I would set this individual solution aside for velocity forecasts and refit nearby orbits with interactions. The separate 1,484-day catalogue fit has a different wide orbit.

Both original 963-day solutions retain bound inner and outer pairs at the endpoints 42,040 years before and after J2017.5. This test leaves the choice between them open. It cannot exclude a period band or establish lifetime stability.

## 2. Check the archival measurements before combining them

![Speckle separation in 2014, the inclination profile, two proposed observing schedules and their simulated period classification rates.](followup/observing_plan.png)

- **1991.** The compilation lists 535.8 ± 6.3 mas. The [printed Hipparcos main catalogue](https://vizier.cfa.harvard.edu/ftp/cats/i/239/version_cd/docs/volume6.pdf#page=197) and local I/239 mirror give 541 ± 33 mas. Omitting the epoch and fitting at 963 days predicts 577.5 mas. The discrepancy changes from 6.62 to 1.11 quoted errors with the alternative record. Verify which reduction produced the more precise entry before assigning it that weight.
- **2014.** Two [additional speckle measurements](followup/speckle_sources.tsv) bracket the observation. Interpolating their sky positions gives 302.93 mas, about **10.03 mas above** the observed 292.9 mas. Fitting without that epoch predicts 304.27 mas at 963 days and 303.55 mas with period free. A [SOAR calibration review, §2.4](https://arxiv.org/pdf/2605.01487#page=4) flags charge-transfer problems in the relevant runs. Inspect the original images, quadrant and run calibration. The discrepancy alone does not identify its cause. The main tests retain the point.
- **Spectroscopy.** The [VizieR entry for Zucker et al. 2004](https://tapvizier.u-strasbg.fr/viz-bin/VizieR?-meta.foot=&-source=J%2FA%2BA%2F426%2F695) lists 149 rows with columns for both velocities. The local observations cover B at 103 epochs. The [NASA archive](https://exoplanetarchive.ipac.caltech.edu/overview/HD%2041004%20B) lists a 149-point series under both components. Check the remaining 46 against the actual two-column velocity export. A [contamination correction](followup/paired_rvs.json) trained on the early data made the eight later within-night differences worse, increasing RMS from 10.87 to 13.03 m/s. The analysis leaves the velocities unchanged.

## 3. Spread six new velocity measurements across six observing seasons

Search for later spectra first, including the [ESO CORALIE collection](https://www.eso.org/rm/api/v1/public/releaseDescriptions/259). Check for new target epochs, instrument changes and overlapping reductions. If requesting new observations, extract both velocities from each spectrum and retain the bisectors, uncertainties, calibration and instrument configuration. Use a common velocity scale or arrange overlapping observations at any instrument change.

| Illustrative programme | Visits | 10 m/s, linear drift | 20 m/s, quadratic drift |
|---|---:|---:|---:|
| January 2027 to March 2029 | 6 | 38% | 33% |
| January 2027 to March 2032 | 6 | **75%** | **62%** |
| Every February, 2027–2032 | 6 | 75% | 60% |

These are [simulated correct classifications](followup/period_confusion.tsv) for four equally weighted period groups covering 500–1,600 days. Every trial contains a signal. Chance is 25%. The figures describe which group wins under specified assumptions. They give no detection probability for Ab.

**What if the fit returns a period near 963 days?** With 10 m/s errors and a linear drift, the shorter schedule puts 3,423 trials in the 925–1,001-day group. Only 1,171 of those actually started in it (34%). The longer schedule puts 2,135 trials there, with 1,449 correct (68%). It recovers 71% of the 2,048 true members of that group. The first two percentages depend on the equal weights given to the four groups.

The advantage survives [three stress tests](followup/cadence_stress.tsv). With 10 m/s errors and linear drift, the extended schedule scores 72% versus 37% after randomizing the phase in both samples, 72% versus 36% on signals below 100 m/s, and 75% versus 38% after swapping the two integration samples.

The extended example uses **January 2027, February 2028, March 2029, January 2030, February 2031 and March 2032**. The [La Silla windows](followup/cadence_visibility.tsv) are indicative UTC slots. No observations were booked. If only three visits are feasible, the first three can test curvature but classified the period group correctly in only 35% of simulations at 10 m/s. Recompute timing after the first new velocities.

A contemporary resolved position would also anchor the wide orbit. For January 2027 two robust [example predictions](followup/imaging.tsv) put B about 189 mas from A at position angle 135.5°. Their [difference on the sky](followup/contrast.tsv) is just 0.79 mas. A series with consistent scale and orientation calibration would be more useful for separating these orbits than one routine point.

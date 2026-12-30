# Can any of the six Gaia candidates support a third orbit?

**No proposed third orbit is confirmed.** I would prioritize StKM 1-1369 for new high-resolution spectra and V1096 Tau for a component-resolved orbit study. I would downgrade the 108-day GJ 490 A and 97-day HD 100269 signals. Neither period reappeared when the period search was repeated on smaller training sets. The evidence for HD 188164 and ν¹ Col also falls short.

30 December 2026 · [Methods and replay](METHODS.md) · [All 48 archive checks](../REPORT.md) · [Parent search of 1,102 systems](../../../RESULTS.md)

## Does the period return without being supplied?

I assigned successive 30-day blocks to five groups, withheld one group at a time and redid the Gaia astrometric period search using only the remaining visits, with no starting value for the third orbit from the full search. **The three-orbit search had higher aggregate prediction error for every star.** Among 27 converged comparisons, only two recovered a period within 5% of the proposed value and predicted the withheld observations better. One of these was at the 1,500-day search limit.

| Star | Screen period, days | Converged out of 5 | Period recovered | Lower error at recovered period | Total error ratio |
|---|---:|---:|---:|---:|---:|
| HD 100269 | 97.250 | 3 | 0 | 0 | 4.47 |
| GJ 490 A | 107.944 | 5 | 0 | 0 | 1.30 |
| V1096 Tau | 10.282 | 4 | 0 | 0 | 1.47 |
| StKM 1-1369 | 41.208 | 5 | 1 | 0 | 2.04 |
| ν¹ Col | 23.944 | 5 | 1 | 1 | 1.64 |
| HD 188164 | 1,500 limit | 5 | 3 | 1 | 2.04 |

Counts refer to converged comparisons. The last column divides summed weighted squared errors of the newly selected three-orbit fits by those of two-orbit fits. Values below one favor adding an orbit. This tests the search procedure. The ratios can be dominated by individual folds. For V1096 Tau, one fold accounts for 98.6% of the baseline error, and the median fold ratio is 30.4. A particular physical model can predict better when a narrow period range is supplied. The folds share training data, and the original star selection and catalogue K2 solutions remain in use. [Fold results](results/blind.csv) · [Summary](results/blind_summary.csv)

![Period selection and held-out error by target](plots/blind.png)

## StKM 1-1369 warrants a focused observing program

The [dedicated dynamical analysis](../../../../field-test/RESULTS.md) found 12.8% lower held-out astrometric RMS for a 2+2 architecture near **41.37 days** under field calibration. It retained the spectroscopy, used a targeted period range and had a weaker result when the scan harmonics were free. The new astrometry-only search starts across the full period range. The one 41.403-day recovery had 5.36 times the withheld squared error of the two-orbit fit. This limits the discovery claim while leaving the physical hypothesis testable.

I injected the predicted change in component C's velocity relative to A into the residuals of the four existing APOGEE visits. The models differ by only 0.003–0.321 km/s at those times. Allowing uncertain B and C light fractions, the recovery rate was **23–35%** at a one-sided 5% conditional threshold. Four of five template pairs gave observed coefficients above their respective thresholds, but the amplitude ranged from 0.68 to 3.10 times the model prediction. The templates use the same pixels and the existing spectra helped fit the models. Fixing the light fractions gives deceptively high recovery because it also tests the assumed line depths. [Injection results](results/stkm_injection.csv) · [Velocities](results/stkm_velocities.csv)

**A practical next test is to measure C−A repeatedly with the same spectrograph.** The prediction ranges from six fits to each architecture overlap at every one of 210 sampled noons from February to August 2027. The sequence of changes is more discriminating. I tested 1,080 two-night combinations across five windows, requiring separation from both A and B in every fit.

| Suggested 2027 dates at 16 UTC | Smallest model C to A or B gap, km/s |
|---|---:|
| April 21 and 22 | 3.87 |
| May 16 and 17 | 3.79 |
| June 7 and 11 | 3.67 |
| July 3 and 4 | 4.95 |
| July 28 and 29 | 3.99 |

After fitting an arbitrary offset and drift, the least separated pair of predictions differs by a combined 1.35 km/s across these dates. Under independent equal errors that corresponds to about **0.45 km/s per visit for three noise units** with the models fixed. A target of 0.3 km/s provides some margin for a missed night. Losing an entire window cuts the worst-case combined separation to 0.59 km/s. Confirm that blended C velocities can actually be recovered at this precision before committing the full program. These are approximate model windows. Visibility, weather, line broadening and orbital uncertainty need a site-specific check. [Ten dates](results/paired.csv) · [Missed observations and one-day shifts](results/paired.log) · [Six-night alternative](results/cadence.csv) · [Daily predictions](results/window.csv)

![StKM velocity predictions and modeled line separation](plots/stkm.png)

## V1096 Tau shows three line systems

I refit all ten APOGEE visits. Five favor three components over two in both wavelength splits and with both empirical templates. They are **MJD 57682, 58007, 58036, 58499 and 58744**. The last two add epochs relative to the [six-epoch Kounkel table](../results/v1096_components.csv). The nine velocities at the three overlapping triple-lined epochs differ from the published values by 6.0 km/s RMS, with a maximum difference of 10.5 km/s. The weakest of the five visits clears the adopted 2% improvement threshold by only 0.15 percentage points.

The side systems are separated by 127–146 km/s. Their midpoint varies oppositely to the central component, with a fitted slope of −0.99. This is consistent with a close pair moving against a third star. There are only five resolved visits clustered around two velocity states, so I would not infer a mass ratio from that slope.

The 10.282-day screening waveform leaves 65.7 km/s RMS in the modeled unsigned split and 10.8 km/s in the central velocity. The central velocity alone fits the existing 39.515-day timing somewhat better at 8.5 km/s RMS. Several short-period aliases fit the splits, including 0.624 and 0.638 days. The unresolved epochs depend on the profile assumptions. Neither alias is secure. The four LAMOST medium-resolution spectra and one UVES spectrum give no secure additional triple-line epoch. The strongest optical hint occurs in the red arm on MJD 59237, but only 26 usable blue pixels remain. UVES has a dominant blended peak.

[Profile fits](results/tau_lines.csv) · [Component tracks](results/tau_tracks.csv) · [Published comparison](results/tau_compare.csv) · [Period tests](results/tau_timing.csv) · [Aliases](results/tau_aliases.csv) · [Optical tests](results/optical.csv)

![Offset and normalized cross-correlations with fitted component centers, and validation by wavelength block](plots/v1096.png)

The dots indicate fitted component centers on the normalized, vertically offset cross-correlations. The right panel shows the least favorable held-out improvement across both templates and both train/test directions. A useful next observation is a sequence of high-resolution spectra several hours apart on consecutive nights to distinguish rapid motion from daily aliases.

## What the joint fits change

I combined Gaia along-scan positions and velocities with the available Hipparcos scans and dated ground RV series. For HD 100269 and GJ 490 A I also required the candidate's astrometric displacement and the measured star's RV to trace the same Keplerian orbit. Positive ΔBIC favors an extra orbit. These are local model comparisons, with no survey-wide significance assigned.

| Model with Hipparcos and ground RVs | Controls | Free scan terms | Wider scan model |
|---|---:|---:|---:|
| HD 100269, separate sky and RV amplitudes | +13.9 | +15.9 | +15.8 |
| HD 100269, physically linked | +8.8 | +11.3 | +11.8 |
| HD 100269, linked with candidate e ≤ 0.60 | −5.8 | −0.4 | −4.7 |
| GJ 490 A, separate sky and RV amplitudes | +11.2 | +10.7 | −1.2 |
| GJ 490 A, physically linked | +11.3 | +8.9 | +0.6 |
| GJ 490 A, linked with inner e ≤ 0.90 | +7.7 | — | −2.9 |

The missing GJ entry would need a new constrained two-orbit baseline. The nominal baseline there already exceeds the tighter eccentricity ceiling. [All 30 joint comparisons](results/pi/joint.csv) · [Physical solutions](results/physical.csv) · [Eccentricity tests](results/limits.csv) · [RV-only tests](results/rv_checks.csv)

![Physical comparisons and HD 188164 velocity sensitivity](plots/joint.png)

**HD 100269 · HIP 56282.** In the reference fit with independent amplitudes, the sky ellipse implies 11.40 km/s for the measured primary, while its fitted RV semi-amplitude is 0.126 km/s. Requiring consistency changes the ellipse. Across the three scan models the linked orbit lies 1.32–1.46° from face-on and reaches the eccentricity cap of 0.88 every time. Ground RV χ² improves by only 0.33 in the reference fit and worsens in the other two. The [24 published RVs](../results/rv_tests.csv) with the [Tokovinin two-orbit ephemeris](https://iopscience.iop.org/article/10.3847/1538-3881/ac5330) gave ΔBIC −6.07 for the original waveform. A pooled fixed-catalogue RV fit gives +4.20, falling to +0.82 when the largest residual group is omitted. The separate Gaia and ground RV fits both disfavor that waveform. The known multiple system may have a different photocentre from the star measured in RV. The data do not establish a 97-day companion.

**GJ 490 A · HIP 63253.** The linked solution at 108.27 days has K = 1.64 km/s under control calibration. It puts the 22.9-day orbit at e = 0.97 and gains only 1.06 in Hipparcos χ² and 2.87 from the 11 ground RVs. Changing scan terms and the inner eccentricity limit erases much of the evidence. At the original candidate timing, the combined 41 Gaia and 11 ground RVs yield ΔBIC +0.01 with two free quadratures and group-sign p ≈ 0.13. Held-out RMS worsens from 3.89 to 4.61 km/s. A sky-aligned coefficient alone gives +3.96, with K = 1.57 km/s versus the original 11.20 km/s prediction. The [published series](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2bA/626/A31/table2&Name=HIP%2063253) is too sparse to establish the proposed orbit.

**HD 188164 · HIP 98346.** I extracted the common velocity from 67 paired Gaia epochs and refit the approximately 648-day motion. The slope changes from +0.314 ± 0.231 km/s/yr to +0.102 ± 0.077 after deleting the first day. Restricting the robust fit to 50 well-separated pairs on 32 days gives **−0.024 ± 0.121 km/s/yr**. With a 35 km/s separation cut the slope is −0.044 ± 0.095. The 1,500-day term worsens held-out RMS from 0.680 to 0.712 km/s for the 20 km/s cut. All six joint fits disfavor it, even after widening the period range. The period repeatedly hits the screening ceiling. The historical [SB9 systemic velocity](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=B/sb9&Seq=1183) lacks individual dates here, and the two CRIRES nights are still raw archive leads. [Binary fits](results/binary.csv)

**ν¹ Col · HIP 26412.** Only one of five folds recovers the proposed period and predicts better. The two converged joint comparisons give ΔBIC −17.8 and −24.0. Four cases, including all three with Hipparcos, did not converge. I exclude those scores from the conclusion. The 66 Gaia RVs give −7.16 at the original 23.944-day waveform, and the single [dated ground measurement](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2bAS/135/503/table7&HIP=26412) cannot establish that period. A secure joint Hipparcos solution is still missing.

## Publication assessment

I would not submit an ApJL discovery claim on these data. A stronger result would be repeatable component-resolved velocities following the predicted 41-day residual motion, or a phase-connected orbit for V1096 Tau shown to be distinct from the known motions. The current evidence supports a validation study of how the proposed periods respond to period selection, blending and instrumental calibration.

[Analysis assumptions, data links and replay](METHODS.md) · [Numerical checks](results/checks.log)

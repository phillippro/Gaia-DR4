# Evidence for the 41-day candidate in Gaia DR4 1310908754150989824

30 December 2026 • Follow-up to the scan-angle and alias report

**The 2+2 interpretation gains predictive support, but the data do not confirm a second binary.** The 41-day peak remains when the additional scan-angle terms are constrained by nearby stars. Its apparent significance changes sharply with the residuals used to simulate noise. There is still no compelling case for a fifth body.

The [six-star study](../survey/validation/ground/deep/REPORT.md) asks a separate question. With the third period selected anew in each training set, the broad search recovered the nominal signal in only one fold and increased total prediction error. The results below are conditional on a targeted 39–44 day dynamical model.

## What the held-out astrometry says

Each row compares (AB)–C against (AB)–(CD) using five contiguous withheld intervals, 116 positions in total. The four starting points are selected by training loss only. The target and candidate windows had been examined before. All RV, projected spectra and SED data are retained as conditioning observations.

| Scan-angle model | Triple RMS (µas) | 2+2 RMS (µas) | Gain in weighted squared error | Intervals favouring 2+2 |
|---|---:|---:|---:|---:|
| Orders 3 and 5 | 126.0 | 105.7 | +89.35 | 4/5 |
| Orders 3 and 5 with field constraints on 4 and 6 | 119.5 | 104.3 | +64.66 | 4/5 |
| Orders 3, 4, 5 and 6 freely fit | 112.6 | 110.5 | +8.90 | 3/5 |

The primary field-constrained gain is **12.8% in RMS**. The median absolute error barely moves, from 79.5 to 79.1 µas. Improvements in large errors matter most. From earliest to latest, the five contributions are +39.90, +12.55, +8.60, −18.04 and +21.65. The earliest interval contributes 62% of the net gain. Without it the remaining gain is +24.76. The fourth interval strongly favours the triple. The 89 gate-10 visits contribute +29.32, the other 27 contribute +35.35. These are subgroup diagnostics on the same fits.

The field-constrained full-data 2+2 solution has an initial osculating CD period of 41.370 d and a model photocentre semimajor axis of 73.5 µas. The five training fits give 41.266–41.428 d. These are local fits, with no posterior interval implied. Four of the 36 selected solutions reached the extended evaluation limit, including the full-data field 2+2 solution. Excluding all capped fits still gives +65.90 in the main predictive comparison and four wins. See [scores](results/scores.csv), [folds](results/folds.csv) and [per-visit errors](results/predictions.csv).

## What the calibration establishes

The original 116 positions were independently reproduced from 1,030 CCDs. All 60 control stars returned usable data, totalling 6,367 visits. The primary 13 matched controls supplied 1,440 visits. Their four robust coefficient scales range from 3.3 to 7.4 µas. With free scan terms the target triple requires +48.4 µas in cos(4ψ), compared with a range of −8.6 to +13.0 µas in the 13 controls. Even the 2+2 fit requires +26.8 µas. A target-specific image bias is still plausible.

Every target visit had 5–17 broader reference stars within 15 minutes and 5° in scan angle. The median reference residual has Spearman correlation −0.11 with the field-constrained triple residual and −0.05 with the 2+2 residual. There is little indication of a common additive field error. The low-RUWE control sample does not capture all orientation-dependent effects of an unresolved multiple. See [control coefficients](results/coefficients.csv) and [matched epochs](results/coincidence.csv).

## Significance depends on the noise model

The strongest AL residual peaks in the three reference solutions are 41.12–41.14 d after the matched calibration. The broader sample and 46 gate-matched controls also retain a 41-day peak. The fitted dynamical period and residual peak are different estimators. For each representative solution, 4,000 full scans over 2–1,500 d give the following conditional false-alarm rates for the 41-day window.

| Noise construction | Full-band rate |
|---|---:|
| Gaussian errors with field covariance | 0.57–2.27% |
| Gaussian errors and a sampled control-star coefficient vector | 1.00–2.77% |
| Day-sign blocks after free removal of orders 4 and 6, plus sampled coefficients | 0.025–0.050% |
| Same signs and sampled coefficients, leaving extra harmonics in source residuals | 9.52–12.42% |

The last two rows are a paired sensitivity check. The former can remove candidate power before resampling and has only 0–1 exceedances per 4,000. The latter can leave signal in the resampled noise. Neither is a calibrated discovery probability. The range across chains is not a confidence interval. The original target selection and model trials add further uncertainty. See [simulations](results/scans_field.csv) and [paired comparison](results/paired.csv).

Under the 2+2 baseline the joint AL and RV scan prefers 3.896 d for one seed and 7.367 d for the other two. The field Gaussian full-scan rates are 5.07–40.49% for 3.896 d and 10.32–36.34% for 2.341 d. Free sinusoids alone cannot establish an orbit.

## Numerical checks and interpretation

All six full-data fits completed 1,000 simulated years at both time steps. Maximum sampled relative energy error was 6.52 × 10⁻⁶ or smaller. No long-term stability probability follows. Halving the integration step changed the main held-out gain from +64.66 to +64.65. All six original objective vectors matched within 5 × 10⁻¹². Eighteen masking tests verified that altering a withheld AL value does not change training residuals at the tested states.

The strongest next discriminator is an independent test of the predicted CD phase and flux, or a target-specific image model. Using the low-RUWE control scatter alone as an instrument-error bound would overstate the result. The supplied RV model still follows component A and does not resolve line blending.

[Methods and reproduction](README.md) · [Archive queries and data credits](field/provenance.md) · [Verification record](results/verified.json)

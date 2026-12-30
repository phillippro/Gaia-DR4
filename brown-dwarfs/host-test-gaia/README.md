# HD 206893 A had usable Gaia epoch astrometry

**Correction to the host comparison, 24 December 2026.** The direct ESA download failed during hostname resolution. I overlooked a batch of reduced transits in the local HipDR4 archive. It contains **56 distinct measurements of the star** between 26 October 2014 and 11 December 2019. The earlier search for a separately resolved Gaia source at B concerns a different question.

The measurements constrain how far star A can move. **They leave a close match between a smaller stellar planet and a moon around B.** This analysis supersedes the earlier assessment of host preference at the proposed period. It makes no detection claim.

[56 Gaia transits](input/gaia_al.csv) · [Predictions and residuals](output/gaia_models.csv) · [Source and file checks](input/source.json) · [51 Gaia radial velocities](input/gaia_rv.csv)

## What changed in the fit

At the [published trial period of 0.76 years](https://arxiv.org/pdf/2511.20091#page=7), or 277.59 days, compare an extra circular orbit around star A with one around brown dwarf B. Each fit re-estimates the known B and c orbits. A positive score difference favors motion of B. Scores are weighted sums of squares including the stated constraints. Only compare the two alternatives **within each row**, because data and error models change between rows.

| Measurements | Extra orbit on A | Extra orbit on B | A minus B |
|---|---:|---:|---:|
| Earlier imaging and HARPS fit | 84.79 | 79.07 | +5.72 |
| Add 56 Gaia positions and replace the old parallax prior | 143.51 | 142.94 | **+0.57** |
| Also include 51 Gaia velocities with an independent zero point | 197.47 | 196.10 | +1.38 |
| Gaia positions, omit the 2 July 2023 position of B | 121.07 | 128.99 | −7.92 |
| Gaia positions, omit the 8 June 2025 position of B | 143.22 | 134.23 | +8.99 |

![Stellar wobble and host sensitivity to the datasets](output/comparison.png)

Under the stellar-planet hypothesis, the best-fitting reflex semimajor axis of A drops from **0.119 to 0.047 mas**. Keeping the old size while allowing the other orbital parameters to refit raises the score by 46.19. This cost falls to 17.05 with additional noise shared by nearby scans and 8.09 with a large independent noise floor. The older 512-day stellar solution also changes. Its best-fitting axis at the same period shrinks from 0.158 to 0.035 mas. The old size costs 100.23 in the nominal fit.

At 277.59 days, the revised single-host models give different observational predictions.

| Conditional fit | Mass of the extra object | Predicted velocity semiamplitude |
|---|---:|---:|
| Planet around A | 2.84 Jupiter masses | 29 m/s on A |
| Moon around B | 0.53 Jupiter masses | 235 m/s on B |

These are conditional best fits for dark companions, with no mass uncertainty or probability of discovery implied. The B-side total mass refits to 19.16 Jupiter masses in the moon model. The score is 167.89 with the known orbits only. Allowing additional motion on both hosts at the same period gives 129.76 with four extra parameters over either single-host case. Interpreting this last fit physically would require more data and tests of its added complexity.

[Fixed-period solutions](output/fixed.csv) · [Earlier stellar alternatives](output/previous_alternatives.csv) · [Amplitude profile](output/profile.csv) · [Leave-one-out fits](output/influence.csv)

## Why the ambiguity remains

An orbit of A moves the stellar reference for both B and c. An orbit of B affects the B position alone. Gaia follows A, so it can test the stellar explanation directly. The near tie arises after the stellar alternative shrinks and the known orbits readjust. The preference changes sign in tests that omit individual GRAVITY positions, omit groups of Gaia observations, or alter the reduction of the first c measurement.

A new 10–1,000 day search also produces competing periods. The two lowest B scores found are nearly identical at 26.44 and 28.80 days. The best A solution found is an almost face-on 15.85-day orbit requiring about 19 Jupiter masses. It falls outside the usual planetary mass range. The stellar alternative at 279.26 days scores 142.87. These are fit minima, not identified companions. The short-period B peaks depend strongly on the assumed noise. A grouped residual test makes peaks at least as high in 3,132 of 4,999 trials, while ideal Gaussian noise produces none. The baseline model, timing aliases, high leverage of individual observations and instrument systematics matter.

The most direct independent test is **resolved velocities of B** against an external reference at several phases. Measuring B and c relative to A on the same nights would also separate a common shift of A from a wobble confined to B. Their difference cancels the instantaneous stellar displacement, with both known orbits and shared measurement errors still to be modelled.

[Period refits](output/period_refits.csv) · [Noise tests](output/calibration.csv) · [Methods and provenance](METHODS.md)

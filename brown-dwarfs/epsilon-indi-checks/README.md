# Limits on short-period companions to ε Indi Ba and Bb

**25 December 2026 · Gaia DR4 and resolved imaging**

**No short-period companion is securely detected around either brown dwarf.** For a dark companion on a circular orbit of exactly 100 days, the combined observations give conditional 99% upper bounds of **1.46 Jupiter masses for Ba and 1.63 for Bb**. The blind search recovers about 91–95% of simulated two-Jupiter-mass signals at that period under the two Gaussian models with correctly specified covariance. The same tests often miss a one-Jupiter-mass companion.

[How to reproduce the checks](REPRODUCE.md) · [Full RV and imaging analysis](../companion-data/REPORT.md) · [Initial binary fit](../../epsilon-indi/RESULTS.md) · [Initial satellite search](../../epsilon-indi/SATELLITES.md) · [Wider sample](../moons/README.md)

## What the three Gaia sources contribute

[King et al.](https://arxiv.org/pdf/0911.3143#page=22) describe the difficulty of distinguishing companions within roughly 0.4–0.8 au of either dwarf by direct imaging. [Chen et al.](https://arxiv.org/pdf/2205.08077#page=12) measured the wide orbit and component masses with NACO and FORS2. A 100-day inner orbit corresponds to a relative semimajor axis of 0.169 au around Ba and 0.156 au around Bb. The astrometric test looks for the much smaller reflex displacement of the centre of light.

The [joint fit](../companion-data/METHODS.md) uses 83 Gaia visits on A, 57 on Ba and 45 on Bb, together with 43 two-dimensional relative positions and 15 one-dimensional FORS2 projections. Relative imaging measures Bb minus Ba. Reversing the sign of a wobble and assigning it to the other dwarf produces the same relative positions. The two separate Gaia series help resolve this ambiguity. A contributes information about distance, with little change to the short-period bounds.

## How the choice of data affects the bounds

We refit the wide orbit for each selection and use the full fit for a common conversion from angle to mass. Each entry is a pointwise 99% upper bound in Jupiter masses at exactly 100 days. The calculation allows all orientations and assumes one dark companion on a circular orbit, a fixed total subsystem mass and the adopted covariance. The 99% level refers to a Gaussian confidence region for four sky coefficients. Blind detection probabilities require a separate experiment.

| Data or assumption | Ba | Bb |
|---|---:|---:|
| Three Gaia sources alone | 3.46 | 6.82 |
| Images alone, host assigned | 1.79 | 1.53 |
| Gaia and the 32 published NACO positions only | 1.48 | 1.68 |
| **Full fit** | **1.46** | **1.63** |
| Omit ε Indi A and the depth constraint | 1.46 | 1.63 |
| Omit all 37 NACO positions | 3.35 | 5.57 |
| Omit one NACO calendar year at a time | 1.39–1.71 | 1.60–1.96 |
| Include shared NACO calibration errors | 1.46 | 1.66 |
| Double every imaging uncertainty | 2.07 | 2.87 |

NACO supplies most of the sensitivity. Restricting imaging to the 32 published positions changes the bounds by less than 3% on each dwarf. No single NACO year accounts for the result. Adding Gaia helps distinguish the host and tightens the Ba bound. On Bb the image-only bound is slightly tighter. An upper bound can increase when an added data set shifts the best-fit displacement. The earlier Gaia-only Ba value of 3.47 used a slightly different reference mass and parallax.

![Sensitivity of the 100-day mass bounds to omitting data and to nearby trial periods](epsilon_indi.png)

The [54.70-day prediction from Gaia on Ba](../companion-data/results/indi_split_transfer.csv) fails a test against held-out imaging. Holding its four short-period coefficients fixed increases image χ² by 53.1 after fitting the wide orbit. Allowing uncertainty in both estimates reduces the discrepancy to 10.5 for four coefficients. The period was selected from Gaia. The result challenges the particular forecast without excluding every orbit at that period.

[Data selections](epsilon_indi_tests.csv) · [Nearby periods](epsilon_indi_near_100d.csv)

## Independent orbit fit and calibration checks

The [binary fit to all 101 image coordinates](../companion-data/results/indi_split_binary.csv) gives χ² = 39.64 for 94 degrees of freedom. Gaia alone gives 157.42 for 165. Such low image scatter calls for a check of reported uncertainties, shared terms, averaging, and data selection. The nominal confidence calculation treats the covariance as known.

An independent seven-parameter Kepler fit uses the 32 published NACO positions. Using the reconstructed archive midpoints, a fit in separation and wrapped position angle gives 11.01985 years and 661.58 mas, close to the 11.0197 years and 661.58 mas in [Chen et al., Table 4](https://arxiv.org/pdf/2205.08077#page=14). The formal standard errors for period and eccentricity are 0.00762 years and 0.000634, close to the published 0.0076 years and 0.00063. For the angular semimajor axis we obtain 0.41 mas, compared with 0.37 mas in the paper. All quoted errors enter without rescaling. Separation contributes 17.35 and angle 11.35 to χ². The resulting reduced χ² is 0.504 using 64 scalar constraints and 57 degrees of freedom. [Section 6.1](https://arxiv.org/pdf/2205.08077#page=12) quotes 0.77 for the relative orbit and discusses potentially conservative errors. Using the printed years or linearized radial and transverse residuals leaves the fitted value near 0.50. The source of the difference in reduced χ² remains unresolved.

We then left out each of ten calendar years, fit the other published NACO positions, and predicted the excluded year including orbit uncertainty. Learning a common error scale from the training years improved seven individual predictions but lowered the sum of log predictive densities by 1.13. Adding the full seasonal covariance below lowered it by 2.88. The folds overlap in their training data. These small score differences give little reason to shrink all the error bars or assume large shared errors.

[Image scatter](imaging_scatter.csv) · [Time and coordinate checks](naco_timing.csv) · [Excluded-year predictions](naco_predictions.csv)

## Blind search and simulated recovery

We applied the existing Gaussian cutoff of 31.29 in Δχ² to fresh simulations across **both hosts and 4,432 frequencies over 10–180 days**. Each row uses 4,096 noise draws, with draws shared across comparisons. Successful recovery requires exceeding the cutoff, identifying the correct host and locating the injected frequency within half an inverse observing span. The injected orbits have isotropic orientations and random phases. Results are conditional on the selected visits and the locally linearized binary. Entries in the two right columns give **Ba / Bb** for companions at 100 days.

| Simulated noise and its treatment | False alarms with no signal | Recovery of 1 Jupiter mass | Recovery of 2 Jupiter masses |
|---|---:|---:|---:|
| Grouped residual signs | 0/4,096 | 4.1% / 3.1% | 98.5% / 98.1% |
| Adopted Gaussian errors | 0.88% | 11.4% / 12.5% | 94.6% / 93.4% |
| Extra seasonal errors, ignored | 24.05% | 10.0% / 12.0% | 89.4% / 88.3% |
| Same extra errors, included in covariance | 0.83% | 8.6% / 9.5% | 92.9% / 91.5% |

A useful scale comes from the [169-day RV candidate around CD−35 2722 B](https://arxiv.org/abs/2607.05193), whose reported minimum mass is 0.743 Jupiter masses. For an illustrative **true** mass of 0.75 Jupiter masses at 169 days around ε Indi, the matched Gaussian test recovers 17.2% on Ba and 19.5% on Bb. The nominal fixed-period bounds are 1.10 and 1.18 Jupiter masses. This illustrates what could still be hidden. The comparison leaves the unknown inclination, dynamical stability and formation history of real systems open.

The seasonal experiment adds Gaussian errors shared within each NACO year, with standard deviations of 0.1% in scale and 0.05° in rotation, plus a 1.5 mas radial offset shared among the five additional dates. The last two rows use the same simulated data. The last row gives the search the correct covariance. **The 24% is a hypothetical failure mode.** Its relevance to actual observations must be judged from calibration data. No observation establishes errors of that amplitude.

The original grouped-residual procedure calibrates a lower cutoff of 12.62. At that cutoff the fresh grouped trials recover 70.7% / 61.3% at one Jupiter mass. Applying it to the quoted Gaussian noise produces false alarms in 4,052 of 4,096 draws. A large part of the apparent disagreement comes from how the noise model sets the threshold. Using one cutoff exposes that dependence. The common cutoff is conservative for the grouped simulations. It does not give identical false-alarm probabilities across the rows.

**Recovery depends on both mass and period.** With independent Gaussian errors and with the correctly modelled seasonal alternative, recovery lies between 91% and 95% on the two hosts at 100 days. The calculation does not establish uniform sensitivity across nearby periods. Across 95 sampled frequencies between 90 and 110 days, individual 99% upper bounds range from 1.18 to 2.27 Jupiter masses on Ba and 1.33 to 2.16 on Bb.

[All simulation counts and Monte Carlo intervals](blind_trials.csv)

## Interpretation and limits

The absence of a significant signal leaves room for smaller satellites. An eccentric orbit, light from a second body or shared calibration errors can change these bounds. The circular fits do not establish dynamical stability. The [three-body integrations](../../epsilon-indi/satellite_results/dynamics.csv) test specific earlier peaks over a finite baseline. A search with a fitted noise model would need separate simulations to establish coverage and the global false-alarm rate.

In the [wider sample](../moons/results/searched.csv), 124 of 132 target directions had a two-source test. A separate circular search of the individual time series included 126 components with adopted masses. For one Jupiter mass at 100 days, only 11 of 32,256 injections were recovered, all on 2M1633−6808 B. The sum of the measured efficiencies is 0.043 expected recoveries even if every eligible component hosted that signal. These reused-data simulations and the uncertain substellar classifications provide little leverage on the occurrence rate. [Survey sensitivity by period and mass](survey_sensitivity.csv)

Data credits and observing details are in the [measurement methods](../companion-data/METHODS.md) and [survey acknowledgements](../moons/METHODS.md#credits). The analyses use ESA Gaia measurements processed by DPAC, published astrometry, and archival measurements from ESO, HST and JWST.

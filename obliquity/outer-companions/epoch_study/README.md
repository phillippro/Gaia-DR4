# Can surviving outer planets explain stellar obliquity?

**Gaia DR4 epoch astrometry · 28 December 2026 · exploratory analysis**

**The sample gives no clear evidence that large projected obliquities are associated with more long-period astrometric motion.** The search would have found many more signals if most of these systems retained very massive giant planets with periods of a few years. Lower-mass, wider or lost perturbers remain viable.

I fit 24,132 Gaia visits for all 303 hosts from the [catalogue screen](../README.md), without using RV observations or published outer-orbit priors. The 262-host comparison includes stars with no detectable signal. Published inner-system properties can incorporate spectroscopy. I used one projected angle λ per star, the shortest measured orbit, a maximum mean measurement error of 30°, an inner mass below 13 Jupiter masses, G ≥ 6 and image-quality cuts. I excluded the two orbital λ entries in [Vítková et al., Table 4](https://arxiv.org/html/2412.05609v1#S4.T4) for TOI-4504 from the spin–orbit comparison.

[Sample and exclusions](results/selection.csv) · [Follow-up targets](results/targets.csv) · [145 high-sensitivity hosts](results/high_sensitivity.csv) · [Methods and reproduction](METHODS.md)

## Observed motion

| Projected angle | Hosts | Nonannual flags | Rate | Also pass after allowing acceleration |
|---|---:|---:|---:|---:|
| Above 30° in absolute value | 74 | 5 | 6.8% | 1 |
| At most 30° in absolute value | 188 | 11 | 5.9% | 3 |

Fisher's two-sided p is 0.78. A partially pooled logistic model gives a median adjusted odds ratio of **1.37** with a **95% credible interval of 0.39–4.36**. I allowed for angle errors, planet class, stellar temperature, scaled separation, inner mass, distance, stellar and planetary multiplicity, and simulated detection efficiency. Restricting the comparison to signals that also exceed a smooth acceleration gives 0.74 (0.09–4.18). The data allow a substantial association in either direction. [All 20 model specifications](results/association.csv) include equal odds in their 95% intervals.

![Odds ratios across model choices and simulated detection efficiencies](results/obliquity.png)

## What the nondetections tell us

For each star I injected simulated companions into the actual Gaia sampling and repeated the search. Across the primary sample, 799,398 trials met the period and host criteria. The table focuses on **surviving companions with periods of 1.41–5.66 years**. Each row assumes one fixed mass, log-uniform period subject to the period cut, isotropic poles, random phase and eccentricity uniform from 0 to 0.7.

| Injected mass in Jupiter masses | Fraction flagged across primary trials | Expected flags if all 74 larger-angle hosts had one | Conditional upper limit on the fraction of those 74 hosts at 95% |
|---:|---:|---:|---:|
| 1 | 4.2% | 3.4 | Unconstrained |
| 3 | 21.0% | 16.5 | 55% |
| 5 | 37.8% | 26.2 | 37% |
| 10 | 68.3% | 47.5 | 21% |

There were only **five** observed flags among those 74 hosts. I credited every one to the proposed companion population for this test. The [conditional limits](results/conditional_bounds.csv) assume a common occurrence probability within each group, independent hosts and fixed simulated sensitivities. They do not include uncertainty in the noise model or selection for obliquity measurements. The limits apply separately to each mass, with no claim about a broad mass distribution or the fraction of obliquities caused by planets.

The [high-sensitivity sample](results/high_sensitivity.csv) has at least 80% simulated sensitivity to 10-Jupiter-mass companions in this period range. Its rates are 3/36 and 7/109, respectively. GJ 436, GJ 3470 and HAT-P-18 are useful larger-angle comparisons with no flag and high sensitivity even at five Jupiter masses. Such nondetections say little about small companions. [See sensitivity by mass, period and angle group](results/sensitivity_summary.csv).

## Which signals merit follow-up?

The search flagged 24 of the 303 hosts before an annual-period veto. Four have peaks close to one year. Among the remaining 20, nine overlap the earlier review list and 14 have a Gaia main-table acceleration solution. Sixteen still admit a fit at the 25-year search boundary under the descriptive residual criterion. Only five pass the additional test for motion beyond constant acceleration. Both the catalogue and this analysis use the same Gaia measurements.

- **HAT-P-11 and WASP-8** are the most useful large-angle cases to compare. HAT-P-11 has λ = 96° and a strong unresolved trend. Its published joint solution gives a minimum orbital tilt of 32.3° [in Table B2](https://arxiv.org/html/2612.06423v1#A2.T2). WASP-8 has λ = −143° and is the only larger-angle case to pass the acceleration test in the primary sample. Its mass and period remain poorly constrained here.
- **TOI-1130** has λ = 4° for planet c. The full fit favors 2.61 years and a dark-companion mass of 3.27 Jupiter masses. Omitting a fifth of the time span moves the preferred period as far as 23.7 years. [Dai et al.](https://arxiv.org/html/2612.10883v1) also report an outer giant from a joint fit. The astrometry alone does not securely determine its orbit in this analysis.
- **TOI-677 and TOI-559** also pass the acceleration test. TOI-677 admits solutions on either side of 13 Jupiter masses. TOI-559 favors a higher mass. Neither supplies a clean planet-only classification.
- **π Men** is a bright validation target outside the primary sample. The Gaia-only fit gives 5.98 years, e = 0.648, a folded inclination of 63.5° and a dark mass of 11.1 Jupiter masses. The [published joint fit](https://arxiv.org/html/2612.06423v1#A2.T2) gives 5.72 years, 0.641, 62.3° and 11.14 Jupiter masses. The five [time-window refits](results/window_check.csv) span 5.70–6.05 years. The period offset cautions against reading the narrow full-data profile as a confidence interval.

## Interpretation

This is a test for surviving massive companions in a limited period range. Stars, brown dwarfs, perspective acceleration and residual calibration errors can also produce motion. Conversely, a dynamically important planet could be light, distant or already ejected. A small projected obliquity can hide 3D misalignment, and an outer inclination alone leaves the mutual inclination uncertain because the inner orbital node is generally unknown.

A direct dynamical test would ask whether the allowed companion orbits can tilt the inner orbit over the stellar age, accounting for spin evolution, planet–planet coupling, competing precession and tides. That requires defensible orbit distributions and a model of the system before any migration. The current data do not establish the cause of any individual obliquity.

[Detailed Gaia measurements and fits](results/gaia_hosts.csv) · [Final host efficiencies](results/nonannual_efficiency.csv) · [Data provenance](provenance.json) · [Validation](validate.log)

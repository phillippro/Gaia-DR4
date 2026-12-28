# Inclination and obliquity results

[Overview](README.md) · [Methods](METHODS.md) · [Source record](provenance.json) · [Validation log](logs/verify.log)

All entries count systems once within a sample. Different samples share observations and targets. The first two sections describe measured quantities. The final section makes additional assumptions about the missing angles.

## Published orbits

Signed projected stellar obliquity λ, minimum tilt Δ, and inclinations are in degrees. Parentheses give the quoted lower and upper errors. The last column is the median necessary cone opening for the restricted precession model with its central 68% range. It is a prediction conditional on the history. The final three systems exceed the adopted mass cut.

| Inner planet | Outer | Mass (Mⱼ) | λ | Inner i | Outer i | Δ | Required cone |
| --- | --- | --- | --- | --- | --- | --- | --- |
| HAT-P-2 b | c | 11.50 | 0.2 (−12.5, +12.2) | 86.16 | 93 (−35, +32) | 21 (−17, +19) | 18.9 [6.5, 42.8] |
| K2-232 b | c | 8.80 | −11.1 (−6.6, +6.6) | 89.83 | 89.5 (−7.5, +7) | 4.6 (−3.3, +6) | 7.8 [4.6, 11.7] |
| WASP-22 b | c | 5.06 | 22 (−16, +16) | 89.20 | 97 (−22, +19) | 14 (−10, +14) | 19.0 [10.3, 30.2] |
| HD 118203 b | c | 11.84 | −23 (−38, +25) | 88.48 | 91 (−17, +16) | 10.6 (−8.1, +11.1) | 19.5 [9.0, 33.7] |
| π Men c | b | 11.14 | −24 (−4.1, +4.1) | 87.30 | 62.3 (−0.67, +0.67) | 24.75 (−0.68, +0.68) | 25.0 [24.1, 25.8] |
| HAT-P-17 b | c | 2.55 | −27.5 (−6.7, +6.7) | 89.20 | 85.3 (−7.4, +7.6) | 5.4 (−4.2, +6.3) | 15.0 [11.5, 18.4] |
| KELT-6 b | c | 3.96 | −36 (−11, +11) | 88.81 | 90 (−16, +16) | 8.3 (−6.7, +10.4) | 20.8 [15.0, 27.2] |
| HAT-P-11 b | c | 1.98 | 96 (−1.9, +2.1) | 89.03 | 123.8 (−4.4, +3.9) | 32.3 (−4.5, +4) | 46.4 [45.8, 47.2] |
| WASP-8 b | c | 7.93 | −143 (−1.5, +1.6) | 88.55 | 98.8 (−4.1, +3.8) | 7.3 (−4.1, +3.8) | 70.4 [69.2, 71.4] |
| WASP-53 b | c | 16.60 | −1 (−12, +12) | 87.08 | 94.4 (−4.5, +4.2) | 2.3 (−1.6, +3.4) | 5.5 [2.6, 9.5] |
| WASP-99 b | c | 21.50 | −1 (−18, +16) | 88.80 | 92.7 (−3.6, +3.4) | 2 (−1.5, +2.9) | 6.6 [2.9, 12.3] |
| HAT-P-13 b | c | 15.22 | 1.9 (−8.6, +8.6) | 83.40 | 101 (−13, +11) | 6 (−4, +8) | 7.4 [3.7, 15.6] |

[Pairs, mass errors and references](results/joint_pairs.csv) · [Precession thresholds](results/precession.csv) · [Competing spin measurements](../results/angle_measurements.csv) · [Alternative nodes](results/node_examples.csv)

### Tests of projected obliquity against minimum tilt

| Subset | N | Spearman ρ | Nominal p | Kendall τ | Median ρ and 95% of measurement draws |
| --- | --- | --- | --- | --- | --- |
| Outer mass median <13 Mⱼ | 9 | +0.017 | 0.982 | +0.000 | +0.08 [−0.42, 0.62] |
| All joint fits | 12 | +0.375 | 0.229 | +0.290 | +0.27 [−0.19, 0.68] |
| Original giant hosts | 10 | +0.182 | 0.614 | +0.135 | +0.10 [−0.50, 0.66] |
| Giant hosts below mass cut | 7 | −0.357 | 0.444 | −0.333 | −0.11 [−0.75, 0.64] |
| 84th mass percentile <13 Mⱼ | 8 | +0.190 | 0.665 | +0.143 | — |
| Same quality cuts as epoch screen | 7 | +0.071 | 0.906 | +0.048 | — |
| Alternative spin estimates | 9 | +0.200 | 0.613 | +0.167 | — |
| No catalogued stellar companion | 8 | +0.214 | 0.619 | +0.143 | — |

The nominal two-sided p-values assume exchangeable ranks. Removing one planet pair at a time gives ρ between −0.262 and +0.214. For the nine pairs, varying the assumed mass–tilt covariance and selecting below 13 Mⱼ on each draw gives median ρ between +0.05 and +0.17. Every 95% range spans zero.

Changing several spin estimates at once gives a nominal p of 0.043 for all 12, and 0.613 in the nine below the mass cut. The 18 RV-constrained archive systems give ρ = +0.396 and a Monte Carlo p of 0.103. These are exploratory alternatives. The [three true stellar angles in the joint catalogue](results/true_spin_angles.csv) versus Δ give ρ = +0.50 and exact p = 1.00.

[Rank tests](results/rank_tests.csv) · [One host omitted](results/leave_one_out.csv) · [Measurement draws](results/perturbations.csv) · [Mass cuts](results/mass_membership.csv) · [Additional fits](results/secondary_tests.csv) · [Figure-based checks](results/extension_exact.csv) · [All rank placements](results/extension_orders.csv)

### Precision and observing strategy

In 20,000 conditional no-trend replications at the actual nine hosts, the simulated mean ρ is −0.29 with a central range from −0.82 to +0.40. The simulation uses their current angle precision and a common plane dispersion with median 18.6°. The empirical right-tail fraction at the observed ρ is 0.176. A toy model that doubles the tilt scale from 12° to 24° above 30° projected obliquity has mean true-plane ρ near +0.41. The approximate median lower bounds yield a mean ρ near −0.15 at these same errors. The direction of the effect can be obscured.

In a separate planning experiment the errors are equal across hosts. Each entry is the simulated frequency of exceeding the two-sided 5% rank threshold. A third of the stars have larger projected obliquity. The two groups have the stated Fisher scales. These scenarios omit catalogue selection.

| Systems | 12° vs 12° | 12° vs 24° | 12° vs 36° |
| --- | --- | --- | --- |
| 9 | 4.4% | 8.3% | 13.1% |
| 16 | 5.0% | 13.5% | 23.3% |
| 50 | 5.0% | 34.8% | 65.2% |
| 100 | 4.8% | 60.6% | 91.8% |
| 150 | 5.3% | 78.9% | 98.7% |
| 200 | 5.2% | 88.9% | 99.8% |

[Host-specific replications](results/observed_design.csv) · [Approximation checks](results/observed_precision.csv) · [Generic design](results/design_simulation.csv) · [Missing stellar angles](results/missing_angles.csv) · [Hypothetical measurements](results/followup_scenarios.csv)

## Astrometry without outer RVs

Across 16 nonannual motion signals, the median correlation of |λ| with Δ is **+0.22 [−0.20, 0.61]**. Selecting below 13 Mⱼ on each draw gives **+0.34 [−0.31, 0.83]** for a median of 9 systems. The brackets show 95% of draws for these hosts. They omit population sampling uncertainty and the possibility that the motion has another cause.

The orbit summaries show the median and middle 68% under the one-companion model. P is in years, mass in Jupiter masses and angles in degrees. The probability column is conditional on this model. The last column indicates a signal beyond a smooth acceleration in the earlier search.

| Inner planet | Abs. λ | Δ | P | Mass | Below 13 | Curvature test |
| --- | --- | --- | --- | --- | --- | --- |
| TOI-677 b | 0.0 | 2.5 [0.7, 5.3] | 4.7 [4.3, 8.7] | 11.3 [10.2, 16.1] | 72.3% | Yes |
| TOI-3362 b | 1.2 | 24.6 [5.7, 53.7] | 17.9 [10.3, 29.0] | 33.3 [17.0, 59.3] | 7.0% | — |
| TOI-4201 b | 3.0 | 10.8 [1.8, 30.9] | 13.4 [8.2, 23.8] | 25.4 [15.0, 50.4] | 5.1% | — |
| HD 191939 b | 3.7 | 8.6 [1.4, 26.0] | 10.0 [6.3, 19.5] | 1.9 [1.4, 4.0] | 95.1% | — |
| KELT-20 b | 3.9 | 15.9 [4.5, 32.8] | 6.7 [4.7, 13.1] | 8.9 [6.9, 14.1] | 81.6% | — |
| TOI-1130 c | 4.0 | 6.7 [1.4, 16.7] | 2.6 [2.5, 2.7] | 3.3 [2.9, 3.7] | 100.0% | Yes |
| TOI-1937 A b | 4.0 | 10.0 [3.0, 30.0] | 10.8 [6.5, 19.8] | 13.8 [10.9, 29.4] | 42.3% | — |
| TOI-5027 b | 5.9 | 11.6 [3.1, 34.4] | 10.8 [6.2, 21.3] | 11.3 [8.5, 29.3] | 58.5% | — |
| TOI-559 b | 10.0 | 8.5 [2.5, 16.8] | 12.7 [8.2, 21.8] | 24.9 [17.5, 48.6] | 0.1% | Yes |
| K2-232 b | 11.1 | 15.4 [4.7, 39.6] | 8.5 [4.9, 20.5] | 6.8 [4.9, 16.2] | 79.6% | — |
| TOI-2202 b | 26.0 | 42.3 [23.7, 63.8] | 5.1 [4.0, 8.7] | 6.8 [5.1, 9.6] | 92.6% | — |
| TOI-1268 b | 40.0 | 25.2 [6.8, 53.1] | 16.5 [8.7, 29.8] | 4.8 [2.0, 13.0] | 84.0% | — |
| TOI-1842 b | 68.0 | 38.6 [15.4, 61.8] | 15.3 [9.2, 25.1] | 37.0 [19.1, 62.6] | 3.9% | — |
| HAT-P-11 b | 96.0 | 32.3 [10.5, 57.7] | 15.7 [8.8, 29.0] | 2.0 [1.0, 5.4] | 97.2% | — |
| WASP-8 b | 143.0 | 7.1 [3.2, 11.9] | 9.8 [7.1, 13.9] | 12.6 [8.3, 23.9] | 52.2% | Yes |
| HAT-P-7 b | 167.6 | 11.3 [2.6, 39.9] | 10.5 [5.3, 24.1] | 10.4 [6.5, 30.3] | 60.6% | — |

[Final orbit summaries](results/astro_orbits.csv) · [Shared hosts](results/astro_overlap.csv) · [Earlier best orbits](results/gaia_only_profiles.csv) · [Profile sensitivity](results/arc_tests.csv) · [Fit repeatability](results/astro_checks.csv)

| Scenario | N or median N | Median ρ and central 95% of draws |
| --- | --- | --- |
| Reference | 16 | +0.22 [−0.20, 0.61] |
| 25% noise variance shared within visits grouped by time | 16 | +0.18 [−0.25, 0.58] |
| Period ≤25 yr | 16 | +0.23 [−0.20, 0.62] |
| Eccentricity ≤0.6 | 16 | +0.23 [−0.20, 0.62] |
| Extra mass weight proportional to M⁻¹ᐟ² | 16 | +0.24 [−0.19, 0.63] |
| Mass below 13 per draw | 9 | +0.34 [−0.31, 0.83] |
| Beyond simple acceleration | 4 | +0.40 [−0.80, 1.00] |
| Single-star catalogue hosts | 13 | +0.41 [−0.10, 0.78] |
| Inner mass ≥0.3 Mⱼ | 13 | +0.15 [−0.32, 0.61] |
| Exclude shared joint-fit hosts | 13 | +0.30 [−0.19, 0.73] |

Detection simulations on the 16 time series give mean flag probabilities of 28.9% for edge-on outer orbits and 34.6% for face-on outer orbits under the stated broad prior. This difference motivates a selection sensitivity test in the model below.

[Mass subsets](results/astro_mass_checks.csv) · [Priors and noise](results/astro_draw_correlations.csv) · [One host omitted](results/astro_leave_one_out.csv) · [Orientation injections](results/orientation_summary.csv)

| Particles per run | Run A ρ | Run B ρ | Pooled ρ | Largest median i shift | Largest change in mass probability |
| --- | --- | --- | --- | --- | --- |
| 1024 | +0.23 | +0.21 | +0.21 [−0.22, 0.60] | 15.1° | 36.5% |
| 2048 | +0.27 | +0.19 | +0.23 [−0.20, 0.62] | 7.0° | 29.0% |
| 4096 | +0.22 | +0.23 | +0.22 [−0.20, 0.61] | 3.0° | 15.6% |

The two runs at each resolution use independent seeds. Their differences reflect numerical repeatability. Large mass-probability changes indicate individual orbits whose mass classification is unstable.

### Published stellar obliquities in the motion sample

Six hosts have published ψ estimates. Comparing ψ with the Gaia-only median lower bound gives ρ = +0.086 and nominal exact p = 0.919. Propagating uncertainties gives +0.09 [−0.71, 0.83]. Orbit validation and the unknown inner node still matter.

| Inner planet | ψ (°) | Δ (°) | Stellar reference |
| --- | --- | --- | --- |
| HAT-P-11 b | 104.9 (−9.1, +8.6) | 32.3 [10.5, 57.7] | 2023A+A...669A..63B |
| TOI-1842 b | 73 (−13, +16) | 38.6 [15.4, 61.8] | 2023ApJ...949L..35H |
| TOI-4201 b | 21.3 (−12.8, +12.5) | 10.8 [1.8, 30.9] | 2024ApJ...969L..24G |
| HAT-P-7 b | 115 (−16, +19) | 11.3 [2.6, 39.9] | 2014PASJ...66...94B |
| KELT-20 b | 5 (−11, +11) | 15.9 [4.5, 32.8] | 2024A+A...683A...1S |
| TOI-2202 b | 31 (−11, +13) | 42.3 [23.7, 63.8] | 2023AJ....166..266R |

[Angle sources](results/astro_psi_sources.csv) · [Six estimates](results/astro_psi_pairs.csv) · [Alternative ψ and exclusions](results/astro_psi_checks.csv)

## Modelled three-dimensional angles

The first model lets the dispersion of true orbital plane tilts change with projected obliquity. The second integrates over stellar inclination as well, using a spin prior from 233 other stars. A positive slope β means broader plane tilts at higher obliquity. The Bayes factor compares a variable dispersion with a constant dispersion. The two fits overlap and must not be multiplied.

### Plane tilt φ against projected obliquity

The angle difference compares the conditional population median plane tilt at |λ| = 90° with that at 0°. The brackets give 95% credible intervals under the free-slope model.

| Data | N | Pr(β > 0) | Bayes factor | Difference in median φ (°) |
| --- | --- | --- | --- | --- |
| Nine published planet pairs | 9 | 73.4% | 0.82 | +8.5° [−24.5, 46.3] |
| Twelve published companions | 12 | 89.1% | 1.20 | +14.0° [−8.5, 49.4] |
| Seven giant planet pairs | 7 | 58.9% | 0.97 | +0.5° [−8.4, 12.0] |
| Omit HAT-P-11 | 8 | 37.2% | 0.82 | −3.8° [−33.1, 39.4] |
| Gaia only | 16 | 60.0% | 0.78 | +1.1° [−11.8, 42.2] |
| Gaia with detection adjustment | 16 | 59.1% | 0.76 | +1.0° [−10.7, 38.6] |

### Plane tilt φ against true stellar obliquity ψ

| Published orbits | N | Pr(β > 0) | Bayes factor | Population ρ and 95% interval |
| --- | --- | --- | --- | --- |
| Planet pairs | 9 | 83.0% | 1.19 | +0.44 [−0.42, 0.69] |
| Use two reported ψ values | 9 | 79.3% | 0.90 | +0.34 [−0.42, 0.66] |
| Include disputed ψ for HD 118203 | 9 | 72.4% | 0.77 | +0.26 [−0.46, 0.65] |
| All companion masses | 12 | 96.4% | 3.16 | +0.59 [−0.08, 0.71] |
| Giant planet pairs | 7 | 58.8% | 0.97 | +0.15 [−0.63, 0.67] |
| Omit HAT-P-11 | 8 | 57.4% | 0.89 | +0.12 [−0.62, 0.67] |
| Omit π Men | 8 | 91.7% | 2.01 | +0.55 [−0.29, 0.71] |
| Broader aligned spin component | 9 | 76.6% | 0.91 | +0.30 [−0.44, 0.71] |
| Isotropic spins | 9 | 70.2% | 0.89 | +0.25 [−0.61, 0.74] |
| Narrower slope prior | 9 | 71.8% | 1.05 | +0.19 [−0.37, 0.57] |
| Broader slope prior | 9 | 89.0% | 1.39 | +0.58 [−0.40, 0.72] |

| Gaia-only orbits | N | Pr(β > 0) | Bayes factor | Population ρ and 95% interval |
| --- | --- | --- | --- | --- |
| All motion signals | 16 | 55.6% | 0.80 | +0.08 [−0.64, 0.66] |
| Use six reported ψ values | 16 | 65.3% | 0.86 | +0.22 [−0.61, 0.67] |
| Only those six hosts | 6 | 52.9% | 1.01 | +0.00 [−0.63, 0.62] |
| Detection adjustment | 16 | 54.8% | 0.78 | +0.08 [−0.64, 0.65] |
| Omit shared published hosts | 13 | 52.9% | 0.99 | +0.04 [−0.66, 0.67] |
| Single-star catalogue hosts | 13 | 62.8% | 1.14 | +0.26 [−0.65, 0.68] |
| Inner mass ≥0.3 Mⱼ | 13 | 49.2% | 0.77 | +0.00 [−0.65, 0.64] |
| Isotropic spins | 16 | 55.2% | 0.83 | +0.07 [−0.74, 0.76] |

These intervals describe the chosen distribution of acute plane angles and directed stellar obliquities, conditional on the model with a free slope. The assumed spin prior, unobserved nodes and tiny sample all limit interpretation. The prior for population ρ already spans roughly −0.65 to +0.65 at 95%. The result for all companion masses is especially sensitive to the three heavy objects and is not a planet-only inference.

[Spin calibration](results/spin_calibration.json) · [Published projected-angle model](results/population.csv) · [Gaia projected-angle model](results/astro_population.csv) · [Published 3D model](results/spin_joint.csv) · [Gaia 3D model](results/spin_gaia.csv)

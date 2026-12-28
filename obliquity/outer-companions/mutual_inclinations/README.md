# Do more oblique stars have more tilted planetary systems?

**Gaia DR4 · 28 December 2026 · exploratory crossmatch and orbit analysis**

**There is no robust detection of a correlation.** The best documented planet pairs show almost no rank ordering of projected stellar obliquity with minimum inner–outer tilt. Accounting for the unobserved angles allows a positive population trend. The result depends strongly on HAT-P-11 and the assumed spin distribution. The Gaia-only data permit a wide range of outcomes.

[Crossmatch of 303 hosts](results/host_crossmatch.csv) · [Numerical results and host tables](RESULTS.md) · [Methods and validation](METHODS.md) · [Joint fits](results/joint_pairs.csv) · [Gaia-only fits](results/astro_orbits.csv)

![Projected spin angle against orbital tilt for nine pairs, followed by correlations after uncertainty propagation](results/correlation.png)

[Can the perturbers escape Gaia detection?](dynamics/) · [Reproduce all four stages](../REPRODUCE.md)

## What was tested

I took one pair per star, matching the stellar angle to the inner planet. The primary sample comprises nine systems from [Espinoza-Retamal et al., Table B2](https://arxiv.org/html/2612.06423v1#A2.T2) with median outer mass below 13 Jupiter masses. This includes their two smaller-planet benchmarks, π Men and HAT-P-11. HAT-P-2 c straddles that mass threshold. The 12-host comparison includes three heavier companions. The published orbits use Gaia and radial velocities.

- **Measured quantities.** The projected stellar obliquity |λ| and the median minimum mutual inclination Δ give Spearman ρ = +0.017 across nine pairs. The exact two-sided permutation p-value is 0.982. Three systems have |λ| > 30°. One of these three and two of the six remaining systems have median Δ > 20°. Including the three heavier companions gives ρ = +0.375 and p = 0.229. Excluding both smaller-planet benchmarks from the nine gives ρ = −0.357 and p = 0.444.
- **Unequal precision matters.** A typical transit does not fix the inner orbit's sky direction. Two nearly edge-on planets can occupy very different planes. In addition, the least precise outer inclinations often occur at small |λ|. Their estimated minimum tilts are pushed up by taking an absolute difference. With the observed errors and a common underlying tilt dispersion, 17.6% of simulated samples reach or exceed the observed rank correlation. Thus the nominal permutation result needs caution.
- **True angles.** I modelled the unknown orbital nodes and stellar spin inclinations. For the nine pairs the inferred population rank correlation between true stellar obliquity ψ and the acute angle φ between orbital planes is **+0.44 with a 95% credible interval of −0.42 to +0.69** under a working spin distribution fitted to 233 other stars. The Bayes factor for a variable tilt dispersion versus a constant one is **1.19**. Omitting HAT-P-11 lowers the median to +0.12. Substituting two published ψ estimates gives +0.34. With only three literature ψ values, one disputed, a direct three-dimensional population result is out of reach.
- **Additional literature.** Incorporating three same-inner-planet points from [Dai, Wang & Li](https://arxiv.org/html/2612.10883v1#S4.F4) gives ρ = +0.512 and p = 0.053 across 15 systems. This mixes heavier and unclassified companions with planets. Moving those three estimates within their figure bars changes the nominal p-value from 0.025 to 0.123. Removing the three known heavier bodies gives p = 0.115–0.391 across the admissible orders. This is a sensitivity check on overlapping data.

![Measurement-error simulation and population correlations under alternative assumptions](results/inference.png)

## What Gaia contributes without RVs

Only π Men and TOI-677 match astrometric entries in the [Gaia exoplanet candidate table](results/gaia_asoi.csv). TOI-677 is flagged as poorly constrained. The [262-host Gaia epoch screen](../epoch_study/README.md) found [nonannual motion](results/counts.csv) in 5 of 74 hosts with |λ| > 30° and 11 of 188 at smaller angles (6.8% versus 5.9%, two-sided Fisher p = 0.778). I fitted one dark Keplerian companion separately to each of these 16 signals. None of the outer-orbit fits uses an RV prior. The 16 signals include three hosts in the published comparison and are not a confirmed planet sample.

The single best orbits give ρ = +0.61. However, acceptable solutions for 14 systems reached the 25-year limit of the profile search and only four signals passed the extra test against smooth acceleration. After propagating orbital and projected spin uncertainties, the [median rank correlation](RESULTS.md#astrometry-without-outer-rvs) falls to +0.22, with 95% of draws between −0.20 and +0.61. For the same 16 hosts, selecting only draws below 13 Jupiter masses leaves a median of nine companions per draw and a median ρ of +0.34 with a range of −0.31 to +0.83. These intervals describe these particular hosts, conditional on the one-companion model. Noise correlations, stellar companions and incomplete arcs can all matter. Among the six with literature ψ, the rank correlation with the median lower bound is +0.086 (nominal p = 0.919). Only TOI-1130 has at least 70% of the period posterior within 10% of its median.

For a direct comparison with the nine published pairs, the [same three-dimensional model](results/spin_gaia.csv) fitted to the 16 signals gives a median population correlation of **+0.08** (95% credible interval **−0.64 to +0.66**, Bayes factor **0.80**). Correcting for orientation-dependent flagging in an injection scenario leaves the median at +0.08. The two highest-resolution runs agree on the projected rank statistic to 0.01, though the fraction of TOI-677 draws below the mass cut still varies by 16 percentage points.

![Gaia-only posterior constraints and best-fit inclinations](results/gaia_only.png)

## Interpreting the perturbation hypothesis

HAT-P-11 b has |λ| = 96° and a minimum orbital tilt of 32.3°. WASP-8 b has |λ| = 143° with a minimum of 7.3°. The latter does not establish coplanarity. In π Men, a minimum of 24.75° occurs alongside |λ| = 24°. The cases point in different directions. In the independent Gaia-only fits, the median minimum tilt is 32.3° for HAT-P-11, with a 10.5°–57.7° central range, and 7.1° for WASP-8, with a 3.2°–11.9° range. These fits reuse Gaia observations from the published solutions.

A specific model makes a stronger prediction. If the stellar spin started parallel to the inner orbit and stayed fixed while the inner orbit precessed on a constant cone around a fixed outer axis, the actual plane tilt would have to reach **at least about 70° in WASP-8 and 46° in HAT-P-11** using the projected spin angles and the inclination data alone. An independent measurement of ψ adds the necessary condition φ ≥ ψ/2. The published HAT-P-11 value ψ ≈ 105° would require at least about 52° if adopted. These are [model requirements](results/precession.csv). Neither has been measured directly. A future upper bound below the requirement would challenge this simple explanation. Other histories, including stellar torques, scattering, spin precession, tidal realignment and a tilted birth disk, would remain possible.

**Next observations.** WASP-34 b and WASP-67 b have no angle in this crossmatch and outer minimum tilts near 31° and 28°. Include WASP-132 b and HATS-59 b for comparison to reduce selection by tilt. Even assigning both high-tilt hosts 75° ± 10° in a hypothetical follow-up only raises the projected-angle Bayes factor to 1.08. A larger sample with reliable outer orbits, independent stellar-inclination constraints and documented follow-up selection is the more powerful test. [Candidates](results/missing_angles.csv) · [Planning scenarios](results/followup_scenarios.csv)

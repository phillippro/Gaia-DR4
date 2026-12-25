# A search for satellites around ε Indi Ba and Bb

**Follow-up on 25 December 2026.** The [three-source analysis](../brown-dwarfs/epsilon-indi-checks/README.md) adds ε Indi A, more imaging dates and a separate calibration test. The numbers below describe the original two-dwarf search over 1–300 days.

23 December 2026 · Gaia DR4 and VLT/NACO · [Binary fit and input provenance](RESULTS.md)

**No circular companion cleared the 1% global false-alarm threshold over 1–300 days.** A one-Jupiter-mass companion at 100 days was recovered around the correct component in 47% of Ba trials and 43% of Bb trials using resampled residuals. At 30 days those fractions fell below 1%. Much smaller satellites could easily escape this search.

![Periodograms and recovery fractions for Ba and Bb](satellite_results/satellites.png)

The upper panels show the largest improvement in each logarithmic display bin. The search uses every trial frequency. The shaded regions show periods beyond an approximate prograde stability limit. The lower panels show simulations. Each marker gives the lowest tested mass with at least 90% recovery at that mass and every larger tested mass. The white circles use resampled residuals and the orange triangles use Gaussian errors.

## Observed peaks

| Data | Host | Refined period (d) | Grid Δχ² | Refitted Δχ² | Host-only FAP | Two-host FAP |
|---|---|---:|---:|---:|---:|---:|
| Gaia + NACO | Ba | 1.36327 | 13.16 | 13.40 | 12.36% | 13.38% |
| Gaia + NACO | Bb | 1.20025 | 9.40 | 9.42 | 76.96% | 98.42% |
| Gaia alone | Ba | 1.21917 | 13.99 | 14.43 | 4.60% | 4.60% |
| Gaia alone | Bb | 2.76753 | 3.16 | 3.27 | 72.16% | 100% |

FAP is the fraction of noise experiments whose largest **grid** statistic equals or exceeds the observed value, with one added to the numerator and denominator. Host-only FAP includes every period around that host. Two-host FAP includes both hosts and every period, calibrated separately for each dataset. The overlapping Gaia-only analysis is a sensitivity check. FAP does not give the probability that a satellite exists.

- For Ba, the 1.363-day improvement drops from 13.40 to 5.46 using only the 45 pairs, and to 6.43 omitting Gaia's 2019 observations. For Bb, the 1.200-day improvement falls to 2.62 using Gaia alone.
- The leading Gaia-only Ba period moves to 1.219 days. A weaker peak near 54.71 days has a two-host FAP of 13.6%. At that fixed period the improvement falls from 13.05 with Gaia alone to 4.74 with NACO included. The inferred angular semimajor axis changes from 1.53 to 0.40 mas.
- The leading joint peaks have best-fit amplitudes near 0.94 and 0.95 mas. Interpreted literally as dark companions, they would require about 24 and 22 Jupiter masses. Such high mass fractions make the assumption of a dark companion questionable. The Gaia-only Bb maximum would even require more than its entire fitted subsystem mass. The apparent masses in the peak tables are diagnostics of model plausibility. We claim no companion masses.

[Joint periodogram](satellite_results/periodogram.csv) · [Joint peaks](satellite_results/peaks.csv) · [Gaia-only peaks](satellite_results/gaia_peaks.csv) · [Same-period comparisons](satellite_results/crosscheck.csv) · [Data selection tests](satellite_results/sensitivity.csv)

## Binary and satellite fit

We start with the 57 accepted Ba and 45 Bb along-scan visits in the [Gaia DR4 selection](RESULTS.md), plus 32 VLT/NACO relative positions from [Chen et al. (2022), Table 3](https://arxiv.org/pdf/2205.08077#page=8). Each simultaneous Gaia pair has an assumed common error of 0.5 mas. The null model fits a single Keplerian binary, shared position, proper motion and parallax. All fitted satellite signals use one host at a time.

A trial orbit adds four sine and cosine coefficients for the east and north reflex displacements. They project onto the tested component's individual scan axes. NACO measures Bb minus Ba, so a Ba signal enters with a minus sign and a Bb signal with a plus sign. Both coordinates of each NACO observation share a time. We assume uniform rounding within the published 0.001-year time bin and multiply the NACO sinusoid by sinc(0.36525 d / P), with sinc(x) = sin(πx)/(πx). This approximate treatment matters most near one day. We have no individual NACO exposure times.

The primary grid has **27,261 frequencies** uniformly spaced from 1/300 to 1 cycle per day, with spacing at most 1/(5T) for the 5,470-day baseline. A separate Gaia-only grid has 8,692 frequencies. At every host and frequency we whiten the data and template for the shared covariance and solve for the four satellite coefficients while allowing all 13 binary parameters to adjust to first order. We use this same linearized statistic for observations, null simulations and recovery tests.

We then fully refit the nonlinear binary and circular signal at six separated peaks per host in the primary search and three per host for Gaia alone. At the original frequencies the nonlinear and linearized improvements differ by less than 0.004 in χ² for all 12 joint peaks. Local frequency optimization gives the refined values above. Calibration uses the original grid maxima throughout.

## Noise and recovery

The primary wild bootstrap uses 31 Gaia and 29 NACO time blocks. A gap longer than seven days starts a new block. Within a block we apply the same random sign to the whitened null residuals after dividing each by the square root of one minus its regression leverage. This preserves the observed short-term patterns, subject to sign symmetry and independence across blocks. A second experiment generates independent standard Gaussian noise in the whitened coordinates, equivalent to adopting the full stated covariance.

For each noise model we searched 5,000 joint realizations and 2,000 Gaia-only realizations. The joint 99th percentiles were **15.33** for resampled residuals and **35.31** for Gaussian noise. The nominal errors are conservative relative to the fitted residuals (binary reduced χ² = 0.60), and the resampling preserves the observed residual magnitudes. The two experiments give materially different sensitivities. Neither yields a significant peak. [Joint calibration](satellite_results/search.json) · [Gaia-only calibration](satellite_results/gaia_search.json)

### Simulated mass sensitivity

Each of the 11 periods, 17 masses from 0.01 to 13 Jupiter masses, two hosts and two noise models has 256 injections, for 191,488 evaluations. We draw uniform phase and node and uniform cosine of inclination. An independent uniform timing shift is applied to each simulated NACO epoch within its printed bin. Noise, timing and geometry draws are reused across grid cells for paired comparisons. The evaluations therefore share randomness.

For a dark satellite of mass m we hold the fitted outer subsystem mass M fixed, including the satellite. Its reflex semimajor axis in mas is the parallax in mas times (M × P²)^(1/3) × m/M, with M in solar masses, P in years and the mass ratio in common units. The experiment assumes one circular, dark companion, with a coherent orbit across the data span. It samples sky orientations without imposing dynamical survival.

To count as recovered, the highest peak across both hosts must exceed the noise model's global 99th percentile, select the injected host, and fall within 0.5/T in frequency. Aliases and wrong-host detections count as misses. Masses below are the first sustained 90% recovery levels on the tested grid, in Jupiter masses.

| Period (d) | Ba bootstrap | Bb bootstrap | Ba Gaussian | Bb Gaussian |
|---:|---:|---:|---:|---:|
| 1.2 | — | — | — | — |
| 3 | — | — | — | — |
| 5 | 13 | 13 | — | — |
| 10 | 8 | 8 | 10 | 10 |
| 20 | 5 | 5 | 8 | 8 |
| 30 | 4 | 4 | 5 | 5 |
| 60 | 2 | 2 | 3 | 3 |
| 100 | 1.5 | 1.5 | 2.5 | 2.5 |
| 150 | 1.25 | 1.25 | 2 | 2 |
| 180 | 1 | 1 | 1.5 | 1.5 |
| 200 | 1 | 1 | 1.25 | 1.5 |

A dash means the simulations did not reach 90% through 13 Jupiter masses. The Bb 200-day row lies beyond its nominal prograde limit. These are conditional completeness estimates, with finite grid spacing and sampling error. They do not supply posterior upper bounds.

For 1 Jupiter mass at 100 days, resampled residuals yield 121/256 correct recoveries around Ba (95% Wilson interval 41–53%) and 111/256 around Bb (37–49%). The Gaussian experiment gives 11/256 and 16/256 respectively. In the resampled trials at this period and mass, 60 Bb signals and 14 Ba signals exceeded threshold with the **wrong host**. Searches based on relative astrometry alone have a host ambiguity because reversing the sign is equivalent to shifting the phase by half a cycle.

[Full simulation counts and Wilson intervals](satellite_results/recovery.csv) · [50% and 90% sensitivity](satellite_results/limits.csv)

## Dynamical checks

[Holman & Wiegert (1999), equation 1](https://arxiv.org/pdf/astro-ph/9809315#page=6) gives a circumstellar stability scale of 0.273 au (205 days) around Ba and 0.239 au (189 days) around Bb. We use the other component's mass fraction and the fitted outer eccentricity. This empirical approximation applies to initially circular, coplanar prograde test particles. The 243-day Bb peak lies outside its nominal boundary and also has a two-host FAP above 99%.

We used [REBOUND](https://rebound.hanno-rein.de/ipython_examples/AdvWHFast/) to check three hypothetical point-mass triples over 100 binary periods (about 1,102 years). Each uses the binary-only outer elements and one dark-companion interpretation of the fitted reflex orbit at J2017.5, tested at both possible relative node orientations. The two strongest joint fits stayed bound with sampled eccentricities below 0.00007. WHFast integrations with 24 and 48 steps per inner period agreed on that behavior.

The weaker Gaia-only 54.71-day Ba scenario gives an illustrative mass of 3.32 Jupiter masses. Its two orientations reach high eccentricity. Fixed-step energy errors reached 0.0015, so we repeated both with adaptive IAS15. Peak sampled eccentricities were 0.968 and 0.892 with relative energy drift below 2 × 10⁻¹². The closer case reached an osculating pericentre of 0.0036 au. These are short numerical checks, sampled 20 times per wide binary orbit. Long-term survival, tides, finite radii, relativity, and perturbations from ε Indi A remain untested. A bound trajectory by itself contributes no evidence for a detection. [Integration results](satellite_results/dynamics.csv)

## Reproduction

Use the epsilon-indi directory of the full checkout. The first two analysis commands populate the observation cache. If those data are already present, the satellite analysis works offline.

~~~bash
python3 -m pip install -r requirements.txt
python3 download.py --out observed
python3 run_indi.py --plot
OPENBLAS_NUM_THREADS=2 python3 run_satellite.py --out replay/satellites
python3 -m unittest -v test_satellite test_indi
python3 test_demo.py
~~~

The default output directory for run_satellite.py is satellite_results. With an existing output directory, use --stage search, inject, dynamics or plot to rerun individual stages. Search must precede the later stages. The tests check the supplied result tables and, when the cache is present, the numerical fits and synthetic signal recovery. Seeds, grid sizes, versions and selection details are recorded in the two search summaries, recovery table, dynamics table and [binary provenance](results/summary.json).

[Search code](satellite.py) · [Simulation code](inject_satellite.py) · [Dynamics code](satellite_dynamics.py) · [Analysis driver](run_satellite.py)

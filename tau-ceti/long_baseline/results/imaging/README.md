# Could we directly image a 16-year planet around τ Ceti?

24 December 2026 · **[Open the feasibility calculator](https://phillippro.github.io/Gaia-DR4/tau-ceti/)** · [Offline HTML](explore.html) · [Figure](imaging.png) · [Roman coronagraph analysis](roman/README.md) · [Underlying orbital search](../rv_long/README.md)

**A cold Neptune would be extremely difficult to image today.** The fitted orbital radius is large enough to separate the planet from τ Ceti on the sky. Its reflected light would be hundreds of times fainter than the sensitivity achieved on this star by VLT/SPHERE. A future space coronagraph could have a realistic chance if it can detect planet-to-star flux ratios near 10⁻¹⁰ over a field extending to at least 1.6″. A smaller or darker planet would be more demanding.

The orbit remains unconfirmed. In a search over 5–120 years, 28.7% of simulated noise realizations reached the observed joint improvement under the preferred field calibration. Every visibility fraction below assumes a planet exists. None represents the probability of a discovery.

![Visible-light limits on τ Ceti and conditional fractions for three illustrative future observations](imaging.png)

## Try the calculator

- [Custom instrument, 2035](https://phillippro.github.io/Gaia-DR4/tau-ceti/) starts with a 10⁻¹⁰ threshold over 0.10–2.00″. Try reducing the outer angle to 1.44″.
- [Roman 575 nm wide](https://phillippro.github.io/Gaia-DR4/tau-ceti/?mode=wide575&hours=100&year=2027.5) and [Roman 825 nm wide](https://phillippro.github.io/Gaia-DR4/tau-ceti/?mode=wide825&hours=100&year=2027.5) use simulated 5σ sensitivity as a function of separation. The Neptune preset automatically changes albedo with band. Both modes have best-effort support. See the [Roman report](roman/README.md) for assumptions.
- **Copy link** saves the chosen settings in a URL. **Download CSV** exports all 65 quarterly dates from 2027 to 2043. The fractions are conditional on a planet and the assumed circular model. A real exposure also needs a suitable observing window.
- For offline use, [download the page](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/long_baseline/results/imaging/explore.html) and open the HTML file in a browser. It contains the input samples, curves and calculations. No login or external scripts are needed.

## How often could an ideal instrument see it?

Suppose a coronagraph can detect a point source with a planet-to-star flux ratio of 10⁻¹⁰ anywhere from 0.10″ to a chosen outer radius. Assume a circular orbit of 15.96 years, a random starting phase and an isotropic orbital plane. A successful visit means that the planet clears both the angular and brightness cuts. In the two-visit calculation both observations follow the same planet, with four years between them.

| Assumed planet | Field radius | One visit | At least one of two visits |
|---|---:|---:|---:|
| Neptune in V | 2.00″ | 53% | 78% |
| Neptune in V | 1.44″ | 27% | 49% |
| Neptune in V | 1.00″ | 11% | 21% |
| Neptune in red light, Sloan r′ | 2.00″ | 41% | 65% |
| 3 Earth radii, geometric albedo 0.30 | 2.00″ | 18% | 35% |
| 2 Earth radii, geometric albedo 0.30 | 2.00″ | 0% | 0% |

The contrasting possibilities illustrate why a single percentage would be misleading. The true atmospheric reflectivity, radius and viewing angle are unknown. The two-visit figures count at least one opportunity. A single image alone would still require a check for a background source. [Full table of cadences](revisits.tsv) · [Other thresholds](random_phase.tsv)

NASA describes imaging planets ten billion times fainter than their stars as a [Habitable Worlds Observatory objective](https://science.nasa.gov/blogs/roman/2026/12/22/nasas-roman-coronagraph-achieves-key-goal/). A [design study for cold planets](https://iopscience.iop.org/article/10.3847/1538-3881/adf84d) recommends a 1.44″ outer working angle. Here 1.44″ and 2.00″ are scenarios. Actual performance would depend on wavelength, throughput, effective dark region, exposure time, stellar diameter, residual starlight, exozodiacal dust and background sources. The calculation assumes full azimuthal coverage and no losses from these effects.

## What the data tell us

The [calibrated joint solution](nominal.tsv) has a period of 15.9645 years and a stellar radial-velocity semiamplitude of 0.380 m/s. Using the project stellar mass of 0.80 solar masses and a parallax of 273.884 mas gives a distance of 3.65 pc, a relative semimajor axis of 5.886 AU and a maximum separation of 1.612″. The minimum mass for that particular amplitude and period is 9.21 Earth masses. Both are noisy fitted quantities.

* The highest likelihood on the existing 5° grid occurs at inclination 160°, or 20° from face-on, with a mass of 26.9 Earth masses. That one orbit stays between 1.515″ and 1.612″. A 1.44″ field misses it at every phase. The grid optimum has little support for a precise inclination or position angle. [Illustrative offsets](grid_orbit.tsv)
* A Jupiter-mass planet with the same period and amplitude would need a tilt of just 1.66° from face-on. Even at the most favorable node and phase, its predicted Gaia proper-motion departure is at least 0.654 mas/yr, against a calibrated 0.055 mas/yr. The largest one-axis uncertainty from the field covariance is 0.071 mas/yr. This strongly disfavors a single circular Jupiter at this period. The [bound](massive_test.tsv) stays above 0.65 mas/yr even allowing an RV semiamplitude up to 1 m/s at 15.96 years.
* A Neptune analogue is a brightness scenario. The Doppler signal does not establish either size or atmospheric properties. The stellar spin and debris disk give different inclinations in [Korolik et al.](https://arxiv.org/pdf/2307.10394), so neither is imposed as the orbital plane.

## What present instruments can measure

**Visible light.** At quadrature we see an approximately half-illuminated disk at maximum projected separation. Using the [mean radius of Neptune](https://nssdc.gsfc.nasa.gov/planetary/factsheet/neptunefact.html?level=1) of 24,622 km and [measured geometric albedos](https://arxiv.org/pdf/1609.05048#page=16) of 0.442 in V and 0.307 in Sloan r′ gives planet-to-star flux ratios of 1.10 × 10⁻¹⁰ in V and 7.64 × 10⁻¹¹ in r′. The corresponding magnitude differences are 24.90 and 25.29. A three-Earth-radius planet with albedo 0.30 reaches 4.50 × 10⁻¹¹ at quadrature. [Photometric scenarios](reflected.tsv)

[Hunziker et al., Table 2 and Fig. C.4](https://arxiv.org/pdf/1911.12759#page=11) report a 5σ total-intensity limit for τ Ceti of 18.2 magnitudes at 1.5″ in R_PRIM, or 5.25 × 10⁻⁸. That is about 690 times the model r′ quadrature flux ratio. The red filter and projected separation differ slightly from the calculation. This is a scale comparison. Even the theoretical full-phase r′ ratio is only 2.4 × 10⁻¹⁰, and exact full phase would put the planet behind the star. The [Roman coronagraph wide-field specification](https://roman.ipac.caltech.edu/docs/Coronagraph_Technical_Information.pdf#page=8) extends to roughly 1.4″. Its demonstrated starlight suppression and the point-source contrast needed for this target are distinct metrics.

**Thermal infrared.** For a luminosity of [0.45 solar luminosities](https://arxiv.org/pdf/2307.10394#page=12), Bond albedo 0.29 and efficient heat redistribution, equilibrium temperature is 86 K. The [blackbody calculation](thermal.tsv) at 15.5 μm gives 0.034 μJy for the Neptune radius at 86 K, 0.70 μJy at 120 K and 3.29 μJy at 150 K. These are monochromatic examples. Intrinsic heat, opacity windows, clouds and methane can change actual band fluxes.

* At 1.5″ and beyond, the [JWST/MIRI α Centauri A search](https://arxiv.org/pdf/2508.03812#page=20) reports 5σ F1550C sensitivities of order a few millijanskys. This is a different, brighter binary target. Its performance gives an empirical scale only. A τ Ceti exposure-time calculation would need a model spectrum and reference star.
* In direct observations of τ Ceti, [VLT/NEAR](https://arxiv.org/pdf/2104.13032#page=6) reached model-dependent mass limits around 15–30 Jupiter masses for ages of 3–10 Gyr. The [ELT/METIS N2 design sensitivity](https://www.eso.org/sci/publications/messenger/archive/no.182-mar21/messenger-no182-22-26.pdf#page=4) is about 30 μJy at 5σ in an hour. At its 11.2 μm central wavelength, even the 120 K blackbody example is about 0.095 μJy. A real detection near a bright star also needs sufficient suppression of the stellar light.

## When would the planet be brightest?

The RV phase places the planet on the near side in late 2026 for most of the weighted circular orbits. We would see more of the illuminated side around **2033–2037**. Near 2031 the nominal orbit reaches its widest separation. Near 2035 the illuminated fraction is larger. The following figures use the fitted data to weight phase and period, unlike the random-phase estimates above.

| Epoch | Median separation | Neptune V, 1.44″ field | Neptune V, 2.00″ field | 3 Earth radii, 2.00″ field |
|---|---:|---:|---:|---:|
| Late 2026 | 1.23″ | 6% | 10% | 2% |
| 2031 | 1.46″ | 26% | 48% | 17% |
| 2033 | 1.41″ | 46% | 72% | 31% |
| 2035 | 1.34″ | 57% | 84% | 35% |
| 2037 | 1.35″ | 46% | 78% | 24% |
| 2039 | 1.38″ | 29% | 59% | 11% |
| 2050 | 1.38″ | 36% | 58% | 22% |

The limits remain 0.10″ and 10⁻¹⁰. The 2035 10th–90th percentile separation is 0.66–1.73″. Using a different RV reduction reduces the Neptune fraction in a 2″ field from 84% to 58%. Restricting periods to 14–18 years raises it to 95%. By 2050 the accumulated phase uncertainty is substantial. The table describes orbital geometry, independent of launch dates or target access. [Quarterly values](forecast.tsv) · [Sensitivity to assumptions](sensitivity.tsv) · [Fixed RV amplitude and phase](fixed_velocity.tsv)

**Observing priority.** Continue precision RV monitoring across the predicted velocity extremum around 2031 and seek independent astrometry that constrains the inclination and node. The orbital contribution to the nominal stellar RV falls from near zero in late 2026 to about −0.38 m/s around 2031. This excludes any fitted trend or shorter periodic terms. If the signal persists, refit with eccentric orbits and an updated noise model before planning an imaging proposal. A useful instrument study would test throughput at 1.5–1.7″ as well as closer in. For this system, a larger usable outer angle can matter as much as a smaller inner angle.

## Reproducibility and checks

The calculation uses the [aggregate RV fit coefficients](../rv_long/spectrum.tsv), [calibrated astrometry](../../results/frame_acceleration.tsv), [finite mission response](../../results/window_matrices.tsv) and [parallax](../../results/solutions.tsv). The public release includes only derived velocity fit summaries. If `work/rv_long/` contains a complete local run, its coefficients take precedence over the published summaries.

1. Reconstruct the joint maximum and verify the original Δχ² of 8.95744. The star has receding RV K cos θ at phase θ. The planet lies opposite the stellar reflex displacement. With α the star–planet–observer angle, cos α = −sin i sin θ and projected separation is (a/d) sin α. The reflected fraction is A_g (R_p/a)² [sin α + (π − α) cos α]/π. A_g denotes geometric albedo. The separate Bond albedo enters only the energy balance. The spectral phase function is an assumed Lambert law.
2. For an unknown epoch and isotropic plane, cos α is uniform on [−1, 1]. Intersect the allowed intervals for angle and contrast analytically. For repeat visits propagate 262,144 scrambled Sobol draws through 0, 2, 4 and 6 years. Single-visit fractions match the analytic values within 0.006 percentage points.
3. For the dated calculation, draw 1,048,576 scrambled Sobol points per case. Use isotropic orientations, a uniform node and phase, and log-uniform priors over 1–300 Earth masses and 12–20 years, weighted by logarithmic cell widths on the fitted period grid. The window around the peak is a modeling choice made after inspecting the search. For each draw, compare the predicted sky signal with the four calibrated proper-motion departures using their full covariance. Compute the relative RV likelihood from each frequency's gain, sinusoid coefficients and covariance under the original nuisance model. The weights are proportional to exp(Δχ²/2) for the shared orbit relative to the null.
4. The weighted effective sample size is about 82,400. An independent scramble changes the checked fractions by at most 0.08 percentage points. Model choices dominate that numerical error. We assign each illustrative radius to all orbits to isolate its effect. No mass–radius relation is fitted. The [weighted mass and inclination summaries](conditional.tsv) vary with the mass prior and RV treatment. They allow much weaker amplitudes than the maximum-likelihood fit, so 9.21 Earth masses is a minimum only at the nominal K and period.
5. For a given trial mass and upper bound on K, the RV fixes a maximum tilt from face-on. At zero tilt, the four projected stellar coefficients are a linear map H of a two-component unit vector. If G maps these coefficients into the Gaia anomaly, the smallest singular value of GH bounds the anomaly from below per unit stellar angular radius. Allowing tilt i can decrease the bound by at most the operator norm of G times (1 − |cos i|). We take the smaller bound over both senses of motion. [Computation](../../imaging_geometry.py)
6. The [numerical tests](../../test_imaging.py) check the orbital signs, phase law, units, likelihood, integration, mass bound and numerical stability. The interactive page uses 32,768 resampled orbits. Its differences from the full calculation are below 0.43 percentage points at the reference cuts tested. The [offline calculator tests](../../test_imaging_view.js) check the modes, epochs, random-phase integrals, URL settings, reset and CSV output.

Run from `tau-ceti/long_baseline` after installing [the Python requirements](../../requirements.txt). The fit summaries and the sensitivity tables are included. A full refit of the original velocities is a [separate step](../rv_long/README.md#rerun). The optional JavaScript check uses Node.js.

~~~bash
export MPLCONFIGDIR="$PWD/work/mpl"
python3 imaging.py
python3 imaging_geometry.py
python3 imaging_plot.py
python3 imaging_view.py
python3 -m unittest -v test_imaging.py test_long.py
node test_imaging_view.js work/imaging/explore.html
~~~

[Orbit and photometry code](../../imaging.py) · [Analytic bounds and repeat visits](../../imaging_geometry.py) · [Plot code](../../imaging_plot.py) · [Explorer builder](../../imaging_view.py)


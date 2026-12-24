# Can Roman image the candidate around τ Ceti?

24 December 2026 · **[Open the Roman calculator](https://phillippro.github.io/Gaia-DR4/tau-ceti/?mode=wide575&hours=100&year=2027.5)** · [Imaging forecast](../README.md) · [Joint orbit search](../../rv_long/README.md) · [Figure](roman.png) · [Results](summary.tsv)

**This candidate is a low priority for Roman under the circular Neptune model.** Even if the 15.96-year signal is real, a planet with Neptune’s radius and reflectivity is too faint in all three modeled coronagraph modes. Its best possible signal-to-noise ratio in 100 hours is about **1.38**. This already assumes a much more favorable orbital orientation and phase than the joint fit. A non-detection would tell us little about the 16-year interpretation.

The [joint search](../../rv_long/README.md) gave a search-wide noise probability of 0.287 for the field-calibrated calculation. The feature is unconfirmed. Neither the radius nor the atmosphere follows from this fit. All estimates below assume the planet exists.

![The brightest possible planet at each projected separation falls below the corresponding modeled 5σ limit in every mode. The best 100-hour signal-to-noise ratio is 1.38.](roman.png)

## The two obstacles

1. **Separation.** The [best circular fit](../nominal.tsv) gives a 5.886 AU orbit at 3.651 pc, tilted 20° from face-on. This puts the planet between 1.515″ and 1.612″ over the entire orbit, beyond even the approximate 1.4″ outer edge of the widest high-contrast region. In mid-2027 that fit predicts 1.521″ at a position angle of 35.7° east of north. [Example ephemeris](grid.tsv)
2. **Reflected light.** Inclination is poorly constrained. Some alternative orbits bring the planet inside the field and show a thin crescent. Among the weighted orbits in the nominal 825 nm field in mid-2027, the median planet-to-star flux ratio is 2.16 × 10⁻¹². Even the lowest modeled long-exposure threshold anywhere in that mode is about 300 times higher. [Field and brightness by date](field.tsv)

| Imaging mode | Nominal field | In field at 2027.5 | Best S/N in 25 h | Best S/N in 100 h | S/N as exposure increases indefinitely |
|---|---:|---:|---:|---:|---:|
| 575 nm narrow | 0.15–0.45″ | 5.4% | 1.10 | 1.16 | 1.17 |
| 575 nm wide | 0.30–1.00″ | 28.5% | 1.22 | **1.38** | 1.45 |
| 825 nm wide | 0.45–1.40″ | 62.6% | 0.17 | 0.27 | 0.39 |

The field fractions are **geometric only** and average over the weighted 12–20 year circular solutions. The signal-to-noise columns answer a different question. They fix the 15.96-year period, allow any orbital tilt and phase, and maximize the expected signal over each mode’s calibrated separation range. They assume no scheduling or visibility penalties. None reaches 5σ.

The [Roman instrument overview](https://roman-docs.ipac.caltech.edu/roman-instruments/roman-coronagraph-instrument) identifies 575 nm narrow imaging as fully supported and both wide modes as best effort. The nominal annuli are rounded from [technical specifications](https://roman.ipac.caltech.edu/docs/Coronagraph_Technical_Information.pdf#page=8) and [ground tests](https://arxiv.org/pdf/2507.23738#page=28). The nominal high-contrast region covers only part of the detector. The available noise tables overlap at 0.156–0.402″, 0.326–0.954″ and 0.468–1.368″, respectively. I used no extrapolation beyond these intervals. Using 0.425–1.448″ for the 825 nm design changes angular coverage to 69.6% and leaves the best orbit outside. The [observing modes table](https://roman-docs.ipac.caltech.edu/roman-instruments/roman-coronagraph-instrument/coronagraph-observing-modes) also mentions a 660 nm wide configuration. The field file includes this as an angular check only.

[NASA’s December 22 flight announcement](https://science.nasa.gov/blogs/roman/2026/12/22/nasas-roman-coronagraph-achieves-key-goal/) reports starlight suppression exceeding a factor of ten million. Recovering a faint point source also depends on the stability of the remaining light, planet throughput, background and post-processing. The 5σ limits here are simulations. They should be updated when suitable in-flight point-source sensitivity curves are available.

## Use the calculator

The [575 nm narrow](https://phillippro.github.io/Gaia-DR4/tau-ceti/?mode=narrow575&year=2027.5), [575 nm wide](https://phillippro.github.io/Gaia-DR4/tau-ceti/?mode=wide575&year=2027.5) and [825 nm wide](https://phillippro.github.io/Gaia-DR4/tau-ceti/?mode=wide825&year=2027.5) presets open at mid-2027 with 100 hours of target exposure. Change the exposure to 25 hours or the long-exposure limit. The Neptune preset automatically uses the band-specific geometric albedo. Set custom size and albedo to explore other assumptions.

The calculator applies the [5σ flux-ratio curves](curves.tsv) only where the model supplies both throughput and stability. At mid-2027 the fractions inside these narrower regions are approximately **4.2%, 24.4% and 57.8%**, in table order. The table above gives the fractions for the larger nominal mask regions. For a Neptune, zero sampled orbits reach 5σ within the modeled bins. The outer parts of the nominal mask have no assigned sensitivity.

The [curve calculation](../../../roman_curves.py) solves for a 5σ injection in each of 184 bins at both exposure times. It recomputes photon noise and holds dust brightness fixed at the 5.89 AU reference value. The diagram on the page compares the brightest allowed phase at 5.89 AU with each separation-dependent threshold. The time curves include the range of orbital periods and phases. For detailed observing windows and a full scenario study, see the [official Roman exposure-time calculator](https://roman.ipac.caltech.edu/page/etc).

## What would change the recommendation?

| Mode | Smallest radius for 5σ in 100 h at 5.89 AU | Separation at that optimum | Largest star–planet distance for a Neptune to reach 5σ in 100 h | Corresponding minimum eccentricity |
|---|---:|---:|---:|---:|
| 575 nm narrow | 8.05 R⊕ | 0.399″ | 2.70 AU | 0.541 |
| 575 nm wide | **7.36 R⊕** | **0.424″** | **2.93 AU** | **0.503** |
| 825 nm wide | 16.85 R⊕ | 0.609″ | No solution | — |

The radius and eccentricity columns describe **separate hypothetical planets**. The radius test keeps the circular orbit and the assumed reflectivity. The 575 nm wide optimum needs a 15.3° phase angle with a tilt of at least 74.7° from face-on, far from the best fit. A larger planet on the best-fit plane would still lie outside the field.

The close-pass test fixes Neptune’s radius at 24,622 km and allows arbitrary alignment at an instantaneous orbital distance. At 575 nm wide the favorable 100-hour snapshot has a 32° phase angle and a projected separation of 0.424″. Since periastron is a(1 − e), the 5.886 AU orbit would require e ≳ 0.50. Even infinite exposure in this model needs r ≲ 3.01 AU and e ≳ 0.49. These are necessary conditions under the assumed scattering law. There is no eccentric-orbit fit here and no evidence from this test that the planet actually passes that close. Orbital motion during observations, reference-star time, overhead and real scheduling could make detection harder. [Threshold calculations](thresholds.tsv)

## Calculation and checks

**Orbital weighting.** I reused [the imaging calculation](../../../imaging.py) with 1,048,576 scrambled Sobol samples. The priors are log-uniform in period from 12 to 20 years and in mass from 1 to 300 Earth masses, isotropic in orientation and uniform in orbital phase. The weights use the joint radial velocity and calibrated Hipparcos–Gaia likelihood, including covariance. The assumed radius is held fixed across samples to isolate geometry. A second scramble with 524,288 samples changed the field fractions by at most 0.14 percentage points at the four epochs checked. [Sampling procedure](../../../roman_geometry.py)

**Photometry.** The contrast is Aɡ (Rₚ/r)² Φ(α), with projected separation r sin(α)/d in arcseconds for r in AU and d in pc. I adopted the [mean Neptune radius](https://nssdc.gsfc.nasa.gov/planetary/factsheet/neptunefact.html?level=1), [Karkoschka’s 1995 full-disk spectrum from NASA PDS](https://pds.nasa.gov/ds-view/pds/viewProfile.jsp?dsid=ESO-J%2FS%2FN%2FU-SPECTROPHOTOMETER-4-V2.0) and a Lambert phase function. The phase law is an assumption. I averaged the measured spectrum over 10% rectangular bands weighted by photons from a 5,320 K star. The [earlier Neptune spectrum](https://atmos.nmsu.edu/planetary_datasets/neptune_infrared.html) gives albedos within 3% in both imaging bands. An actual exoplanet could differ considerably. [Band integrations](bands.tsv)

| Central wavelength | Geometric albedo | Flux ratio at quadrature | Full-phase upper bound at 5.89 AU | Upper bound across 12–20 years |
|---|---:|---:|---:|---:|
| 575 nm | 0.438 | 1.09 × 10⁻¹⁰ | 3.43 × 10⁻¹⁰ | 5.01 × 10⁻¹⁰ |
| 825 nm | 0.070 | 1.75 × 10⁻¹¹ | 5.50 × 10⁻¹¹ | 8.05 × 10⁻¹¹ |

At full phase the planet projects onto the star, so these are deliberately generous upper bounds. Even the 12-year maxima lie below each modeled mode’s best 5σ long-exposure threshold, irrespective of orbital orientation. Wavelength matters because the planet reflects much less light at 825 nm.

**Noise model.** I used [Roman CGI noise model 1.4.0](https://github.com/roman-corgi/cgi_noise) and the optimistic imaging scenarios with [τ Ceti’s V magnitude of 3.50](https://simbad.u-strasbg.fr/simbad/sim-id?Ident=HD+10700&bibdisplay=none&protocol=html), a G5 V spectral proxy, one exozodi and the model’s factor-of-two post-processing gain. The library includes reference-star subtraction noise. Exposure times refer to effective target integration. A K0 V proxy or ten exozodis leaves the conclusion unchanged. [Stellar and dust checks](star_check.tsv)

At each of 368 points on either side of the model’s lookup-table boundaries, I used the brighter allowed phase and evaluated the [analytical noise budget](https://arxiv.org/abs/2309.07505). With signal rate S, variance rate V and residual speckle rate B, S/N = S / √(V/t + B²) for exposure t in seconds. Residual starlight limits the gain from longer exposures. I checked the time convention against the library and the asymptotic floor against its throughput and contrast-stability tables. The minimum 5σ flux ratios are 1.416 × 10⁻⁹, 1.107 × 10⁻⁹ and 6.425 × 10⁻¹⁰ in table order. [Per-angle calculations](noise.tsv)

The [IPAC simulated curves](https://roman.ipac.caltech.edu/page/cgi-contrast-curves-html) and their [data files](https://github.com/roman-corgi/DI-flux-ratio-plot) use a V = 5 reference star. The 575 nm narrow and 825 nm wide long-exposure minima agree with this calculation to within 0.6% on different angular grids. The 10000 flag in those files denotes saturation. The comparison checks the models against each other and provides no independent flight validation. [Reference results](reference_curves.tsv)

**Close-pass check.** At fixed projected separation s, substitute r = s / sin(α) to obtain Aɡ (Rₚ/s)² sin²(α) Φ(α). The smaller phase-angle root at the limiting flux gives the largest possible r. I used the resulting long-exposure bound to restrict the 100-hour search, then evaluated the noise model at instantaneous r, including its dust scaling. The radius and close-pass thresholds both recover S/N = 5 to within 0.0002. [Numerical tests](../../../test_roman.py)

## Reproduce locally

The [published calculator](https://phillippro.github.io/Gaia-DR4/tau-ceti/?mode=wide575) runs offline after download. To verify the shipped tables without the instrument package, run `python3 -m unittest -v test_roman.py` in `tau-ceti/long_baseline` with the [base dependencies](../../../requirements.txt). The input-spectrum check is optional.

For a complete recalculation use Python 3.10 or 3.11 in a separate environment. The [fetcher](../../../fetch_roman.py) retrieves [pinned model code, calibration files and reference curves](inputs/github.json) plus [the source spectra](inputs/spectrum.json) into `work/imaging/roman/inputs/`. It verifies every file by SHA-256. For a populated cache, use `python3 fetch_roman.py --offline`.

~~~bash
python3 -m pip install -r requirements-roman.txt
python3 imaging.py
python3 fetch_roman.py
python3 roman_geometry.py
python3 roman_noise.py
python3 roman_curves.py
python3 roman_thresholds.py
python3 roman_plot.py
python3 imaging_view.py
python3 -m unittest -v test_roman.py test_imaging.py test_long.py
node test_imaging_view.js work/imaging/explore.html
~~~

The scripts place new outputs in `work/imaging/`. The original results in `results/imaging/` remain available for comparison. The instrument run used cgi_noise 1.4.0, Python 3.10.18, pandas 2.2.3 and NumPy 1.26.4. Node.js is optional.

[Geometry and photometry](../../../roman_geometry.py) · [Instrument calculation](../../../roman_noise.py) · [Threshold search](../../../roman_thresholds.py) · [Figure code](../../../roman_plot.py) · [Tests](../../../test_roman.py)

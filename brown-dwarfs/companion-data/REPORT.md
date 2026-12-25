# Can other observations test the Gaia exomoon candidates?

**24–25 December 2026 · Brown dwarf companions and nearby binaries**

**No new satellite is securely detected.** The most interesting new follow-up is **AL 189 B**. Infrared positions weakly support roughly two years of orbital motion. Its amplitude points to a considerably more massive object than a typical moon. For **SCR J1845−6357 B** the apparent 72-day signal depends strongly on one Gaia visit. The clean paired data show no significant period. The specific 82-day orbit on 2M1510 B and 40-day orbit on GJ 1048 B predict more motion than their spectra show. For **ε Indi Ba and Bb**, two decades of imaging tighten the [100-day upper bounds](results/fors_bounds.csv) to 1.46 and 1.63 Jupiter masses for one dark companion on a circular orbit with the adopted Gaussian errors. The previously published 171-day signal in CD−35 2722 B remains the strongest RV comparison outside the screening sample.

[Find a target and export its data](REPORT.html#targets) · [132-row table](results/targets.csv) · [Mass limits](results/mass_limits.csv) · [Methods](METHODS.md) · [Reproduce](README.md)

**Measurements for reuse.** I separated [56 companion velocity records](results/companion_rvs.csv) in km/s, [342 imaging records](results/imaging_positions.csv) in mas, [924 stellar nightly records](results/primary_rvs.csv) in m/s and [2,469 Gaia transit RVs](results/gaia_transits.csv) in km/s. The first table includes velocities, changes and component differences. The second includes two-dimensional positions, projected optical offsets and residuals against a propagated reference. Some measurements are diagnostic or overlap published observations. Filter by observable, use and instrument before fitting. Row counts include repeated and overlapping data. The [mass table](results/mass_limits.csv) groups results for nine hosts, with the nominal model, alternative assumptions and unavailable bounds flagged separately.

## Which data actually measure the hosts?

The starting Gaia DR4 screen covered **132 components in 113 systems**. The earlier joint Gaia search used both objects' along-scan observations in **124 target–reference directions across 108 systems**. It tested a perturbation on the specified component while fitting the pair. For 102 distinct pairs an additional test used 5,638 differences between near-simultaneous scans. Six objects lay outside this joint test and two lacked a usable set of visits. A reference can itself be another brown dwarf. The two directions of one pair share data.

The main inventory covers **234 unique Gaia IDs** including references and eight additional components. I checked one more member of the close stellar pair in the J0844 field separately. I used the stellar velocities to test motion of the bright star, the companion velocities to test motion of the companion and relative images to test differences. Only the two members of 2M1633−6808 have valid Gaia transit RV measurements among the 132 searched components in this extraction. Reference-star velocities are far more common. For ε Indi the immediate pair is Ba and Bb. I also fitted **ε Indi A, Ba and Bb simultaneously**. A supplies distance information and a check for common errors. Its RVs measure A itself.

| Data available | Result and scope |
|---|---|
| Gaia orbits and velocities | [Both stars and companions](results/components.csv), [transit quality](results/gaia_rv.csv), [58 checks on which object moves](results/attribution_survey.csv) |
| Spectroscopic archive | 63 of 132 targets have a spectrum pointing within 5″. [Pointing log](results/pointings.csv) and [object identification](results/coverage.csv) |
| Imaging archive | 59 have image pointings and 11 have cubes within 5″. Additional wide-field footprint searches cover the six priority systems. |
| Published velocities | [Source crossmatch](results/rv_literature.csv), [Keck time series](results/blake_times.csv) and [SDSS matches](results/sdss.csv) |
| Precision stellar velocities | [HIRES, APF and HARPS](results/stellar_series.csv), [identity checks](results/stellar_matches.csv) and [which star could move](results/stellar_screen.csv) |

**How often are there actual measurements?** In the original 132-component list, six appear in the consolidated companion velocity table, nine in the imaging table and three in both. That gives **12 components** with at least one such entry, including changes and residuals. Only a subset has a time series precise enough to test a particular orbit. Five further components come from the supplementary systems. The [target table](results/targets_plus.csv) separates these measurements from stellar velocities and archive coverage.

A pointing may be centered on a brighter companion. A spectrum may combine both objects. The archive counts overlap, depend on which services were queried and do not measure survey completeness. The tables distinguish searches, actual measurements, upper bounds and simulated sensitivity. A missing entry does not imply a constant velocity.

## AL 189 B has a longer signal worth testing

**The signal appears on B. Its scale favours an unresolved binary if the motion is orbital.** The L2 object 2MASS J05253876−7426008 lies 44″ from AL 189 A. The [discovery study, §4.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6294308/) estimated a mass of 0.070 solar masses, with a range of 0.060–0.075. I used that estimate to revisit the survey's illustrative 50 Jupiter masses. The literature velocity of 80.85 ± 0.42 km/s appears to duplicate the bright star's Gaia result. I found no secure multi-epoch B velocities. The [Gemini South spectrum](https://iopscience.iop.org/article/10.1088/0067-0049/190/1/100/pdf#page=7) is indeed of B. Its [two GMOS exposures](raw/gem_005.json) on 8 December 2004 span only about an hour, with an R400 grating and 1″ slit. They establish the spectral type and offer almost no leverage on a two-year velocity change.

### Do older images reproduce the motion?

I measured B relative to field stars on 16 nights in the Ks band from the [VISTA Magellanic Clouds survey](https://doi.eso.org/10.18727/archive/64), mostly in 2010–2012 with a late epoch in 2023. I withheld the infrared images when fitting Gaia. I then projected the predicted displacement onto the infrared positions, allowing independent offsets, proper motion and parallax. A scale of one means the full predicted signal. The table compares stacked tiles to a separate reduction of the constituent exposures, which reuse the same photons.

| Gaia prediction | VISTA reduction | Best scale | Fixed orbit χ² improvement | 7-day grouped p | 30-day grouped p |
|---|---|---:|---:|---:|---:|
| Original 749.24 d | Tiles | 0.72 | +1.91 | 0.008 | 0.047 |
| Original 749.24 d | Individual exposures | 0.34 | −1.60 | 0.147 | 0.266 |
| Both components, 730.67 d | Tiles | 0.93 | +2.60 | 0.002 | 0.031 |
| Both components, 730.67 d | Individual exposures | 0.57 | +0.48 | 0.032 | 0.109 |

The fixed template improves the tile rms per coordinate from 4.76 to 3.85 mas for the two-component solution. The small χ² gains reflect the more conservative uncertainty estimated from other field stars. The sign-flip probabilities measure agreement in phase given the observed scatter. They are sensitive to the grouping of the nights and the choice of image product. The near-infrared data alone favour a different best period and have little power to distinguish nearby aliases. This is **suggestive support**, with too little independent information to claim confirmation. Two older GMOS/NACO positions and five SkyMapper nights have much larger uncertainties. [Nightly positions](results/al_ir_nights.csv) · [Withheld-image tests](results/al_ir_holdout.csv) · [Observing conditions](results/al_ir_covariates.csv) · [Field checks](results/vista_controls.csv)

I checked the two-year signal against an additional survey. In [NEOWISE](results/wise_orbits.csv), 554 paired frames give 20 observing periods. The measured amplitude at the 723.69 d ephemeris is **0.43 ± 1.67 times** the Gaia and VISTA prediction. Both zero motion and the predicted orbit are compatible. The 730.67 d Gaia-only orbit gives 0.36 ± 1.64. Neither test confirms the signal.

![The period of AL 189 B in the two datasets, projection onto the withheld infrared positions and conditional mass estimates](figures/al189.png)

### How heavy would the perturber be?

A circular fit to **65 Gaia visits of A, 50 of B and 16 Ks nights of B** gives 723.69 days, a 6.27 mas photocentre semimajor axis and an RV semiamplitude of 3.99 km/s. The χ² improvement is 110 on B and less than one for an orbit on A. Omitting one time group at a time gives 714–733 days. The fractional improvement in the joint B fit was exceeded once in 8,191 grouped null trials searching 10–2,000 days at fixed parallax. That local result uses the selected object and a common distance. It cannot be substituted for the earlier survey's multiple-target calibration. [Solutions](results/al_circular.csv) · [Omissions](results/al_blocks.csv) · [Local noise trials](results/al_null.csv)

Assuming negligible light from a secondary, the circular orbit implies about **43 Jupiter masses** for a nominal 73 Jupiter-mass B. Profiling over eccentricity up to 0.8 pushes the unconstrained optimum to that boundary and a mass larger than B. The data do not justify taking that solution literally. Restricting the perturber to ≤13 Jupiter masses worsens the best eccentric fit by 45.5 in χ², or 14.6 after inflating B's Gaia errors and correlating nearby visits. The cutoff defines a search scale, with no claim about formation history. [Mass and eccentricity tests](results/al_kepler.csv)

Allowing the visible mass to vary over the published range and requiring a less massive, dark companion gives a conditional median period of **726 days** (central 90% interval 699–759), mass **47 Jupiter masses** (34–66) and RV semiamplitude **4.73 km/s** (3.22–7.61). Under the more conservative noise model the mass becomes 40 (22–62). These intervals assume a real orbit in this period range. An unresolved secondary can contribute light, change the inferred mass of B and shift the photocentre differently in Gaia and Ks. Instrument systematics, including seasonal effects, remain possible. [Posterior summaries](results/al_posterior.csv) · [Chain diagnostics](results/al_chains.csv)

**Would light from the proposed object make the mass small enough for a moon?** When the fainter object contributes light, the measured centroid generally has a smaller orbit than the visible primary. I reweighted the same fits with different amounts of dilution in G and Ks. For example, if the second object contributes one quarter of its mass fraction in optical light and half its mass fraction in Ks light, the median light shares are 12% and 23%. The median required mass rises to 61 Jupiter masses (47–73), or 53 (30–70) under the more conservative noise model. Attenuating only the infrared orbit by half gives 48 (34–66). These are sensitivity checks. They assume a fixed host-mass prior, a fainter secondary and no reversal of the optical centroid. The fluxes have not been measured separately. [Light contribution tests](results/al_light.csv)

After fitting the slow orbit, a second circular search with a 13 Jupiter-mass ceiling peaks near **215.06 days**. Its global p over 1–300 days is **0.705** for grouped residuals and 0.236 for Gaussian noise. The 1–60 day search also gives no significant peak. These fits do not address long-term stability in a possible tight binary. [Residual search](results/al_cap.csv)

### A practical observation

High-resolution near-infrared spectra of **B itself** could discriminate a binary from a centroid artefact. An illustrative pair of dates near 15 August 2027 and 15 August 2028 has a model-dependent median absolute RV change of **3.6–5.1 km/s**. Adding 1 February 2028 and 1 March 2029 gives 75–96% average probability of rejecting a constant at the 1% level if each epoch achieves independent 1 km/s precision. At 0.5 km/s this rises to 94–100%. These are simulations conditional on the proposed orbit. Use the same setup, check for double lines, and follow the nearby star or a standard for calibration. The predicted sky separation of the inner pair is typically only tens of mas. [Visibility at Paranal](results/al_visibility.csv) · [Date pairs](results/al_dates.csv) · [Cadence and precision](results/al_cadence.csv)

## Two systems with direct tests of the Gaia signal

The comparison below assumes the extra body is dark and the light centroid follows the visible body. For a specified projected Kepler orbit the line-of-sight speed is fixed up to reflection. I tested both signs, fitting an arbitrary velocity zero point. **Positive Δχ² means that the proposed orbit gives a worse RV fit than a constant**. The fixed signals were selected using Gaia and cannot be treated as blind discoveries. Separately, I integrated over a broad family of physical orbits to avoid ruling on a whole period range from one solution.

| Quantity | 2M1510 B | GJ 1048 B |
|---|---:|---:|
| Preferred period tested (days) | 82.267 | 40.318 |
| Eccentricity of that fit | 0 | 0.60 |
| Photocentre semimajor axis (mas) | 0.650 | 0.593 |
| Implied RV semiamplitude (km/s) | 3.01 | 3.04 |
| RV epochs in the fixed test | 3 Keck + 1 VLT | 6 Keck |
| Observed peak-to-peak span (km/s) | 0.80 | 0.70 |
| Predicted span at those dates (km/s) | 4.33 | 1.33 |
| Δχ² at the better node | +12.41 with 1 km/s VLT offset uncertainty | +14.47 |
| Joint orbit / null evidence, 1–300 d | 0.216–0.807 | 0.163–0.784 with Keck alone |

![RVs compared with the fixed Gaia orbits and the dependence of the joint evidence on the assumed noise](figures/velocity.png)

### 2M1510 B

[Three Keck/NIRSPEC velocities](https://arxiv.org/pdf/2001.07175#page=33) are specific to the outer component B. The inner eclipsing pair AaAb is 6.8″ away. Two UVES products on 15 April 2019 supply **one** further epoch. Cross-correlation with three templates, checked against AaAb, gives **−12.08 ± 1.00 km/s** for B. The uncertainty is a working error that allows for spectral extraction. The new measurement is a reanalysis of [archival spectra](https://archive.eso.org/dataset/ADP.2020-06-08T15:34:35.624). It shares some calibration information with the Keck comparison.

The nominal circular solution would require a roughly 8.9 Jupiter-mass companion. Δχ² is +8.33 from Keck alone and +15.68 with an exact common zero point. A free inclination or a different period can produce much quieter velocities. In the **selected 78–86 day interval** and with a uniform mass prior, independent Gaia errors give an orbit / null evidence ratio of 46.5 from Gaia, 6.21 after Keck and 4.87 after UVES. With correlations between nearby visits the corresponding final ratio is 0.396, or 0.333 with an additional scan-angle term. Selecting the interval after seeing the peak gives it an advantage. Across 1–300 days every tested joint ratio is below one. [Fixed fits](results/rv1510_fixed.csv) · [Broad integrations](results/wide_models.csv)

Five SOFI and two NIRC2 imaging epochs spanning 2001–2021 give B relative to AaAb a drift of (+1.49, +2.72) ± 0.78 mas/yr per coordinate, consistent with Gaia. After fitting offset and drift the expected signal-to-noise for the 82-day orbit is only 0.075. These images check the wide motion. They carry very little information about the short orbit. [Positions](results/ground_epochs.csv) · [Image sensitivity](results/ground_templates.csv)

### GJ 1048 B

[Blake et al.](https://arxiv.org/abs/1008.3874) give six velocities over 824 days. A constant fits with χ² = 6.10 for five degrees of freedom (p = 0.296). These velocities test a weak Gaia fit at its adopted eccentricity and projection. Changing phase alone at 40.318 d still costs at least 13.48 in χ². Adding 0.5 km/s in quadrature reduces the fixed-phase cost to 3.30. Allowing both period and phase to move gives a nearby joint fit at 40.60 days with an RV cost of only 1.18. The old observations test the precise ephemeris much more strongly than they test the full neighbourhood. [Phase and frequency scan](results/gj_phase.csv) [Published table](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJ/723/684) · [Projection tests](results/projected_checks.csv)

I separately tested the **primary HD 16270**. Its [18 HARPS observations](results/stellar_exposures.csv) cover nine nights. Assigning the 40.499-day *relative* Gaia orbit entirely to A would require a 2.78 km/s velocity semiamplitude. Its measured nightly rms after a linear fit is 0.026 km/s. Even allowing 0.30 km/s extra noise per night, that fixed hypothesis raises χ² by 153. This is a different orbit and a different source from the 40.318-day fit on B. [Both HARPS reductions](results/stellar_summary.csv)

The nature of this object near the stellar boundary is uncertain. I checked 50, 65 and 82 Jupiter masses for the visible object. A provisional UVES velocity of +15.73 ± 1.50 km/s on 3 November 2006 is consistent with the Keck data. The [joint fits](results/gj_models.csv) including these alternatives, inter-instrument offsets or extra RV noise span 0.103–0.784. The old CRIRES spectra do not give stable enough shifts across detectors and nods to warrant adding more precise points. [UVES and Keck](results/gj_extended.csv) · [CRIRES diagnostics](results/gj_old_calibration.csv)

As a **sensitivity simulation**, for a circular 5 Jupiter-mass companion at 30 days and a 65 Jupiter-mass host, the Keck cadence would flag variability in about 93% of trials at a 1% false-positive threshold, or 70% with 0.5 km/s extra noise. Detecting variability is easier than recovering a unique period. Neither number is a posterior exclusion probability. [Power calculations](results/gj_sensitivity.csv)

## What if the phase is unknown?

The velocity data can test other phases even where the original Gaia orbit fails. At each fixed period I fitted two velocity coefficients, allowing **every phase**. The table gives the largest projected semiamplitude K inside the joint 99% confidence region for a **circular** orbit, in km/s. The last column converts the 30-day bound to a dark companion mass in Jupiter masses for an edge-on orbit. The bounds assume the stated errors and one perturbed component.

| Series | 10 days | 30 days | 30 days with extra noise | Edge-on mass at 30 days, nominal |
|---|---:|---:|---:|---:|
| Luhman 16 A−B | 0.50 | 0.48 | 0.61 | 0.75 around A or 0.67 around B |
| GJ 1048 B | 0.91 | 1.03 | 1.15 | 2.52 |
| Königstuhl 1 B | 1.72 | 1.45 | 1.92 | 2.93 |
| 2M1510 B | 9.53 | 11.64 | 12.70 | 29.73 |

The strongest 30-day constraint comes from Luhman 16. The A−B series alone cannot identify the host. Omitting the three nights with published overlaps raises its bound to 0.84 km/s. Adding a free drift instead gives 0.59 km/s. For 2M1510 B the 82.27 d circular bound is 9.50 km/s. Its specific Gaia phase is important to the tension with the 3.01 km/s astrometric prediction. Each SIPS component has just one measured change, which always permits a suitable phase for any circular amplitude.

**Eccentricity matters.** At 30 days the bounds weaken to 2.21 km/s for Luhman 16, 3.16 for GJ 1048 B and 5.39 for Königstuhl 1 B if e = 0.6 and both orbital angles vary freely. In that case 2M1510 B gives no useful substellar bound. The [Keck timing check](results/rv_windows.csv) pairs six possible NIRSPEC visits with the rounded GJ 1048 B dates. Moving the measurements by 2.5–19 minutes to the candidate midpoints and averaging over exposures changes the 40.318 d, e = 0.6 upper bound from 2.492 to 2.491 km/s. Adding 0.25 km/s of noise instead raises it to 3.119 km/s. The 3.039 km/s Gaia prediction exceeds the first two limits and falls inside the last. The conclusion depends on the velocity errors.

![Bounds on projected orbital velocities for four systems over five period ranges and at three eccentricities](figures/bounds.png)

An edge-on mass conversion does not give an inclination-independent mass limit. Near face-on orbits produce little RV and can escape these tests. Duration, sampling and instrument offsets matter. The values at a stated period do not apply throughout the adjacent period range. [Circular limits](results/rv_phase_limits.csv) · [Variation with period](results/rv_phase_bands.csv) · [Eccentric limits](results/rv_ecc_limits.csv) · [Exposure windows](results/rv_windows.csv)

## How much do the spectra add to the sky positions?

I fitted a single physical orbit to the two Gaia series and the companion velocities for 2M1510 B, GJ 1048 B and Königstuhl 1 B. For Luhman 16 I used both Gaia time series, 12 relative HST visits and 11 CRIRES velocity differences, considering a companion on A and on B separately. The same three-dimensional orbit must account for the projected positions and the line-of-sight motion. The calculations allow both nodes and every inclination.

The entries below are **pointwise 99% upper bounds in Jupiter masses**, assuming one dark circular companion, a specified period and the adopted noise model. Each cell gives **astrometry alone → astrometry with RVs**. A dash indicates that the angular limit exceeds the reflex amplitude of an equal-mass pair under the stated mass convention.

| Host | 30 days | 100 days | 180 days |
|---|---:|---:|---:|
| 2M1510 B | 39.19 → 27.09 | 17.48 → 15.62 | 19.25 → 10.30 |
| GJ 1048 B | 27.70 → 15.93 | 11.06 → 7.21 | 6.62 → 4.87 |
| Königstuhl 1 B | — → — | — → — | — → 44.58 |
| Luhman 16 A | 0.689 → 0.548 | 0.309 → 0.342 | 0.262 → 0.285 |
| Luhman 16 B | 0.645 → 0.513 | 0.273 → 0.300 | 0.232 → 0.251 |

**The viewing angle matters.** For GJ 1048 B at 30 days, the RV-only bound of 2.52 Jupiter masses assumes an edge-on orbit. A nearly face-on orbit at 3.8° can accommodate about 15.9 Jupiter masses with a velocity semiamplitude of only 0.38 km/s. At 100 days the joint circular bound is 7.21 Jupiter masses, increasing to 7.79 with correlated Gaia errors and 12.80 at eccentricity 0.6 over 64 sampled periastron times. For 2M1510 B the 82.27-day circular bound is 16.48 Jupiter masses. Ruling against the particular Gaia waveform still leaves a range of masses and orientations allowed.

**The confidence regions differ.** The sky-only bound uses four coefficients. Including the velocity data uses a six-coefficient region before requiring a physical orbit. Its larger threshold can outweigh weak RV information. For Luhman 16 A at 28.32 days the spectra improve the bound from 1.45 to 0.80 Jupiter masses. On B at 46.17 days they improve it from 1.40 to 0.85. At 100 days the positions supply nearly all the information.

Königstuhl 1 B has about 2.5 mas rms scatter around its Gaia trend, versus a median reported uncertainty of 0.54 mas. I used separate empirical error scales for the two objects. With unscaled errors, five sensitivity tests admit no physical orbit within the nominal joint region. This is a warning about the fit. Those five cases carry no mass exclusion.

![Inclination, the effect of spectroscopy on mass limits for four hosts and sensitivity to HST calibration](figures/joint.png)

[Joint fits and uncertainty assumptions](results/joint_limits.csv) · [Eccentricity and phase](results/joint_phase_grid.csv) · [Numerical bounds with feasible orbits](results/joint_certificates.csv) · [Combined export for nine hosts](results/mass_limits.csv)

## ε Indi Ba and Bb

I remeasured Bb relative to Ba in four HST visits and two JWST visits, reducing 77 products to six independent dates. The fit also includes **57 Ba and 45 Bb Gaia visits** and [32 NACO positions](https://arxiv.org/pdf/2205.08077#page=8). The new [JWST observations](https://www.stsci.edu/jwst-program-info/program/?program=5765) give separations of 744.1 mas on 1 October 2025 (NIRSpec) and 764.4 mas on 26 October (MIRI), with adopted 12 and 15 mas coordinate uncertainties. All six measurements lie within 1.23 combined error units of predictions made without them. With Ba and Bb alone, the refitted period is 11.0208 yr with dynamical masses 67.16 and 53.11 Jupiter masses. The reduced χ² is 0.59, so noise assumptions matter. [Epochs](results/indi_epochs.csv) · [Predictions](results/indi_holdout.csv) · [Binary fit](results/indi_binary.csv)

### What does the star add?

The [Gaia archive](https://gea.esac.esa.int/archive/) supplies **83 usable along-scan visits to ε Indi A** and 27 separate transit velocities of A. I fitted all three Gaia time series together with the relative images, allowing A its own position, motion and curvature. I allowed for a difference in distance comparable to the 1,465 au projected separation. The fitted parallaxes are 274.683 ± 0.036 mas for A and 274.795 ± 0.273 mas for the Ba–Bb barycentre. The uncertainty of the latter was 0.317 mas with Ba and Bb alone. The period stays at 11.0208 yr and the masses become 67.19 and 53.14 Jupiter masses. [A measurements](results/india_transits.csv) · [Checks on A](results/india_alone.csv) · [A velocities](results/india_rv.csv) · [Distance and error assumptions](results/india_binary.csv)

![Independent imaging checks on the binary and simulated recovery of companions to each brown dwarf](figures/indi.png)

### Baseline search using the printed NACO years

The following comparison preserves the original time convention so that the effect of adding A can be isolated. The updated analysis below uses ESO observing times and additional images.

| Gaia sources, search and noise model | Strongest Ba period | Ba false-alarm probability | Strongest Bb period | Bb false-alarm probability |
|---|---:|---:|---:|---:|
| Ba/Bb, 1–300 d, grouped residuals | 1.363 d | 10.94% | 1.200 d | 97.95% |
| Ba/Bb, 1–300 d, Gaussian | 1.363 d | 99.95% | 1.200 d | 100% |
| Ba/Bb, 10–180 d, grouped residuals | 20.002 d | 10.74% | 12.890 d | 83.79% |
| Ba/Bb, 10–180 d, Gaussian | 20.002 d | 99.73% | 12.890 d | 100% |
| A/Ba/Bb, 1–300 d, grouped residuals | 1.363 d | 10.82% | 1.200 d | 97.90% |
| A/Ba/Bb, 1–300 d, Gaussian | 1.363 d | 99.90% | 1.200 d | 100% |
| A/Ba/Bb, 10–180 d, grouped residuals | 20.002 d | 9.72% | 12.890 d | 83.98% |
| A/Ba/Bb, 10–180 d, Gaussian | 20.002 d | 99.83% | 12.890 d | 100% |

[Adding the star](results/india_scan.csv) changes the inferred significance very little. Each probability uses the maximum over **both** hosts and the specified frequency range. The 20-day Ba feature had p = 10.77% before the additional images. Its strength barely changes. For the broad search even the apparent masses of the two best fits exceed 20 Jupiter masses. There is no persuasive satellite signal on either body. [Peak fits](results/indi_peaks.csv) · [Narrow search](results/indi_10_180.csv)

In the 10–180 day simulations using Ba and Bb with the imaging, the smallest tested masses with ≥90% recovery at 100 days were 1.5 Jupiter masses for each host under grouped residuals and 2 under Gaussian noise. At 20 days those masses were 5 and 6. Recovery requires a peak above the 1% global threshold, the correct host and a nearby frequency. These are grid sensitivities for circular, dark companions. Signals from much smaller moons can go undetected. [Trials with uncertainties](results/indi_10_180_added_recovery.csv)

### What changes with the actual observing dates?

I verified the 32 printed positions against [Chen et al.](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/163/288/table3) and matched their [dates and filters](https://arxiv.org/pdf/2205.08077#page=4) to 392 candidate ESO exposures. The printed epochs agree with rounded calendar years. Treating them as Julian years moves 14 observations by more than half the quoted time step, up to 0.462 day. That matters especially for searches near one day. I used barycentric midpoints and averaged each predicted short orbit over the available window. Which frames were originally retained is uncertain. Changing from midpoints to exposure-weighted, first or last times moves the Ba 20-day χ² improvement only from 10.290 to 10.297, compared with 11.303 at the printed epochs. [Timing log](results/indi_naco_log.csv) · [Alternatives](results/indi_timing_checks.csv) · [Repeated search](results/indi_timing_scan.csv)

### Five more NACO positions

I remeasured 375 science exposures and 299 calibration exposures. Fifteen calibrated control dates overlap the publication. My J-band positions differ from the published positions by a median 1.32 mas, including a median radial difference of −1.15 mas. I retained the published measurement on every overlapping date. Removing all 15 from the orbit fit and predicting them independently gives an rms difference of 1.14 mas with the adopted colour correction and 1.27 mas without it. The [calibration check](results/indi_colour_audit.csv) leaves room for systematic error.

Five additional dates met the quality and calibration criteria. The table gives Bb relative to Ba. Each nightly position combines several exposures. These are provisional measurements from archival data.

| UT date | Exposures used | Separation (mas) | Position angle east of north |
|---|---:|---:|---:|
| 2004-09-14 | 5 | 881.3 | 140.26° |
| 2005-07-09 | 10 | 933.1 | 142.85° |
| 2006-06-27 | 5 | 923.5 | 145.90° |
| 2006-11-06 | 8 | 895.6 | 147.04° |
| 2008-08-22 | 4 | 502.8 | 156.53° |

The binary model predicted these five positions before fitting them, with 0.99 mas rms and a maximum error of 1.42 mas. Adding the 20-day Ba signal to the prediction **increases** χ² by 0.54. After including the five positions the 20-day improvement in the fit decreases to 9.76. Allowing a seasonal scale and rotation error gives 8.68. [Selection and covariance](results/indi_extra.csv) · [Predictions](results/indi_new_predictions.csv) · [Scores](results/indi_new_checks.csv) · [Refits](results/indi_new_orbits.csv) · [Calibration variants](results/indi_new_variants.csv) · [Period search](results/indi_new_search.csv)

![Checks on the additional NACO positions and change in mass limits for Ba and Bb](figures/indi_update.png)

### Fifteen optical measurements with FORS2

The [published FORS2 observing log](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/163/288/table2) lists 904 frames on 84 dates. I selected 102 exposures with good seeing and enough separation to measure both components, calibrated against Gaia field stars and retained 100 on 15 nights in 2005–2007 and 2015–2016. I used only the direction perpendicular to the zenith to reduce sensitivity to colour-dependent refraction. The median one-coordinate error is 3.59 mas. Two dates coincide with published NACO nights. Removing them has negligible effect on the 100-day bounds. [Observation inventory](results/fors_log.csv) · [Profile fits](results/fors_pair.csv) · [Nightly positions and projection axes](results/fors_epochs.csv)

When all optical observations are withheld, the largest prediction error is 0.92 times its total uncertainty. The binary gives χ² = 4.42 for 15 withheld coordinates. The Ba 20-day signal reduces this by only 0.08, and the Bb 10.76-day signal increases it by 0.21. These observations provide a useful check on the binary and little discrimination between the short-period models. [Predictions](results/fors_predictions.csv) · [Prediction scores](results/fors_checks.csv) · [Sensitivity to reduction and errors](results/fors_variants.csv)

![Three optical images of Ba and Bb, withheld optical residuals and 100-day upper bounds](figures/fors.png)

### Updated three-source result

The [combined fit](results/fors_binary.csv) uses 83 Gaia visits on A, 57 on Ba, 45 on Bb, 43 two-coordinate image measurements and 15 optical projections. It gives a period of 11.0213 years and dynamical subsystem masses of 67.12 and 53.12 Jupiter masses. Reduced χ² is 0.78. The table gives the peaks and false-alarm probabilities from grouped residual signs, including both possible hosts in the trials. Each row adds observations to the same analysis. The rows are correlated.

| Images and search interval | Ba peak | Ba probability | Bb peak | Bb probability |
|---|---:|---:|---:|---:|
| 38 retimed dates, 10–180 d | 20.002 d | 24.15% | 10.757 d | 86.01% |
| Add five NACO dates, 10–180 d | 20.002 d | 31.62% | 10.757 d | 78.22% |
| Add FORS2, 10–180 d | 20.002 d | 28.91% | 10.757 d | 84.81% |
| 38 retimed dates, 1–300 d | 2.145 d | 38.99% | 5.784 d | 99.10% |
| Add five NACO dates, 1–300 d | 1.002 d | 34.96% | 1.000 d | 99.19% |
| Add FORS2, 1–300 d | 1.002 d | 48.10% | 1.000 d | 96.97% |

**Neither brown dwarf shows a significant short period.** The [final search](results/fors_search.csv) uses 4,095 noise trials per interval and noise model. All 4,095 Gaussian trials in each interval gave maxima at least as high as the observed peaks. Peaks near one day are particularly sensitive to the cadence and timing convention.

### Does a period selected from Gaia predict the independent images?

I fitted the long binary orbit twice, once with just the three Gaia series and once with just the relative images. The periods are 11.031 and 11.021 years. The image fit uses 101 coordinates and does not require the distance or a mass ratio. The images can see a relative wobble, but changing the sign of the wobble interchanges Ba and Bb. Only the absolute positions can break that ambiguity. [Binary solutions](results/indi_split_binary.csv) · [10–180 day search](results/indi_split_search.csv)

**The Gaia-only peak at 54.70 days on Ba fails a prediction test.** Its grouped false-alarm probability is 1.42%, but 70.78% in Gaussian trials. Its fitted 1.53 mas radius corresponds to about 3.31 Jupiter masses. Keeping its phase, size and direction fixed while refitting the long orbit increases the image χ² by 53.13. The images prefer 0.004 ± 0.137 times the predicted motion. Over nearby periods within one χ² unit of the local Gaia maximum, the fixed predictions cost 37–74 in image χ². [Transferred orbits](results/indi_split_transfer.csv) · [Period sensitivity](results/indi_split_local.csv)

That large cost applies to a single forecast. Allowing all four coefficients to adjust with their uncertainties, requiring both datasets to agree costs 10.52 in χ² compared with fitting separate wobbles. This is below the 99% reference value of 13.28 for four coefficients at a specified period. The period was selected from the data. This comparison cannot exclude every companion at 54.70 days. The full fit improves χ² by just 4.80 there and gives a conditional circular mass bound of 2.57 Jupiter masses. In the other direction the image-only peak is at 23.81 days (grouped probability 22.71%). Transferring that motion to Gaia worsens the fit by 10.06 on Ba and 0.86 on Bb. [Joint and separate fits](results/indi_split_agreement.csv) · [Simulation maxima](results/indi_split_null.csv)

![Independent period searches, test of the 54.70-day prediction and recovery in simulated observations](figures/indi_split.png)

### What masses can the combined data constrain?

Each entry is a **pointwise 99% upper bound in Jupiter masses** for a single dark companion at the specified period. The calculation assumes a circular orbit, the fitted total mass of the subsystem and the adopted Gaussian errors. It permits any phase and inclination. A blind search and a mass bound at a known period answer different questions.

| Period | Around Ba | Around Bb |
|---|---:|---:|
| 20 days | 5.40 | 4.85 |
| 30 days | 3.06 | 3.74 |
| 60 days | 2.04 | 2.22 |
| 100 days | 1.46 | 1.63 |
| 180 days | 1.06 | 1.07 |

Most of the gain comes from NACO. At 100 days the [Gaia-only bounds](results/indi_bounds.csv) are 3.47 and 6.82 Jupiter masses, using a common mass and distance conversion for comparison. Adding only FORS2 gives 3.31 and 5.88. With the 43 two-coordinate measurements the bounds are 1.44 and 1.60. Adding the optical projections changes both by about 0.03 Jupiter masses. Giving FORS2 half or twice its adopted errors yields 1.45–1.53 for Ba and 1.61–1.72 for Bb. [Final bounds and sensitivity tests](results/fors_bounds.csv)

At 100 days, allowing shared NACO calibration errors gives 1.45 and 1.66 Jupiter masses. Doubling all imaging errors gives 2.07 and 2.87. At eccentricity 0.6 the largest bounds over 64 sampled periastron times are 1.97 and 2.25. Allowing both hosts an arbitrary circular signal at the same period gives 3.30 and 3.10. These are separate changes to the final fit. Light from a companion can also reduce the photocentre motion. [Sensitivity tests](results/indi_final_bounds.csv) · [Individual periastron times](results/indi_final_phases.csv)

### Would the search actually find a satellite?

At 100 days and **one Jupiter mass**, the full blind search recovers the right host and period in only **11.5% on Ba and 11.6% on Bb** under the adopted Gaussian errors. With two Jupiter masses the rates reach 94.3% and 93.8%. The grouped residuals give more optimistic recovery, as expected when the measured scatter is small. The contrast is a warning against interpreting a nondetection as proof of absence.

| Period | Smallest tested mass with ≥90% recovery on Ba, grouped / Gaussian | Same on Bb, grouped / Gaussian |
|---|---:|---:|
| 10 d | 6 / 10 | 6 / 10 |
| 20 d | 4 / 6 | 5 / 6 |
| 30 d | 3 / 4 | 4 / 5 |
| 54.70 d | 2 / 3 | 3 / 3 |
| 60 d | 2 / 3 | 2 / 3 |
| 100 d | 1.25 / 2 | 1.5 / 2 |
| 180 d | 1 / 1.25 | 1 / 1.25 |

Masses are in Jupiter masses. I injected 4,096 random orbits per case and searched both hosts across 10–180 days using a 1% global threshold. Ordinary low-mass moons remain beyond reach. [Grid crossings](results/indi_final_limits.csv) · [Recovery fractions, incorrect hosts, aliases and intervals](results/indi_final_recovery.csv)

### Resolved velocities

I separated the two traces in [VLT/CRIRES commissioning spectra](https://www.eso.org/sci/activities/vltsv/criressv/seifahrt.pdf) from 8 October 2006. Two useful detector segments near 1.30 μm give Bb−Ba shifts of about −3.1 and −5.1 km/s, compared with a predicted binary speed difference of 4.04 km/s in magnitude. The shorter-wavelength results are unstable. This is a check on the binary at one epoch, with km/s-level systematics. [Line comparisons](results/jband_differential.csv) · [Template fits](results/indi_jband.csv)

## SCR J1845−6357 B

**The 149.65-day prediction fails a test with imaging alone. A different 72-day peak depends on one Gaia visit.** This nearby T dwarf offers substantial angular motion per unit satellite mass, but its Gaia record is short and the wide orbit is poorly determined.

### Extending the imaging baseline

I measured **11 more dates from 2011 to 2023** from [ESO data](https://archive.eso.org/scienceportal/home), retaining one band per date. The last [ERIS NIX visit](https://archive.eso.org/dataset/ERIS.2023-06-09T03:19:36.156) gives a separation of 2,183 ± 16 mas and a position angle of 299.67° ± 0.69°. The uncertainties include assumed plate calibration errors. With [four earlier positions](https://arxiv.org/pdf/1204.0241#page=2) the time span is 18 years. Independent reductions of early raw frames agree to a few mas. They serve as checks and receive no extra weight in the fit. [New dates](results/scr_epochs.csv) · [Early checks](results/scr_checks.csv) · [Dual-angle check](results/scr_sdi.csv) · [Positions and residuals](results/scr_positions.csv)

![Registered 2011 and 2023 images of SCR J1845−6357, relative orbit, timing sensitivity and circular search](figures/scr.png)

The joint fit uses **102 Gaia visits to A, 25 to B and 15 two-coordinate relative measurements**. The nominal wide orbit has a 62-year period. Dropping the 2023 visit or accepting additional unblended Gaia visits moves this to 86 or 90 years. The implied B mass moves from 101 to 69 or 59 Jupiter masses. Allowing B a separate position and drift also reduces the tension with a lighter pair. I use 45 Jupiter masses as a reference scale based on [earlier estimates for this T dwarf](https://arxiv.org/abs/1204.0241). The new fit does not establish a dynamical mass. [Orbit alternatives](results/scr_binary.csv) · [Wide-period profile](results/scr_profile.csv) · [Imposed masses](results/scr_mass.csv)

### What do the images exclude?

Forcing the earlier 149.6508-day, 10.61 mas eccentric displacement on B **increases χ² by 35.1 using only images**, by 22.1 using only the 11 new dates, and by 42.6 using Gaia and all dates. Even omitting the most influential imaging date leaves a penalty of 24.6. In the full fit the preferred amplitude is 0.139 ± 0.130 times the proposed value. These tests refit the wide orbit. [Fixed predictions](results/scr_templates.csv) · [Imaging alone](results/scr_visual.csv) · [Omit one date](results/scr_visual_drop.csv)

The phase over 18 years matters. Moving the period and phase within half of the original grid spacing gives a joint improvement of 4.5 at the 151.76-day boundary. The imaging part still worsens by 15.4. The apparent improvement vanishes when the most influential B transit is removed. This rejects the **specific predicted time series** under the adopted errors. Nearby periods and smaller signals remain possible. [Timing tests](results/scr_timing.csv) · [Alternate selections](results/scr_timing_tests.csv)

### Why the 72-day signal is inconclusive

The 10–300 day search tests 5,115 frequencies, with 13 eccentricity and phase combinations at each frequency. The highest allowed peak occurs at **72.14 days** with eccentricity 0.6. Its fitted 7.23 mas radius reaches the imposed 13 Jupiter mass ceiling, assuming a 45 Jupiter mass host. The predicted RV semiamplitude of B is 5.43 km/s. The Gaussian false-alarm probability is 0.15%, rising to 3.95% with grouped residuals. These probabilities apply to this target alone. A circular search at the same period gives a grouped probability of 52.55%. [Circular search](results/scr_peaks.csv) · [Eccentric search](results/scr_eccentric.csv) · [Predicted velocities](results/scr_ecc_shapes.csv)

The second accepted B transit, `60760371612357243`, is 13.50 mas from the wide-orbit prediction, or 4.92 times its adopted error. Its eight CCD readings have reduced χ² of 5.11. The matching A transit was flagged as blended and has no usable CCD reading. Removing B's visit reduces the fixed-orbit improvement from 31.72 to 9.24. Keeping only the 22 B visits with a clean simultaneous measurement of A gives 8.08, and fitting the images alone gives 3.22. The paired B−A differences alone give 4.76 or 1.95 depending on the fitted drift. These checks reuse parts of the same data. [Individual readings](results/scr_ccd.csv) · [Visit influence](results/scr_influence.csv) · [Joint checks](results/scr_validation.csv) · [Paired differences](results/scr_pair_test.csv) · [Images](results/scr_image_test.csv)

![Effect of individual Gaia visits and noise assumptions on the apparent SCR J1845−6357 B signal](figures/scr_validation.png)

I repeated the full eccentric search with 999 new trials per noise model for each selection. Each row gives the strongest period found with that selection. The two grouped columns use fixed seven-day bins or start a new group after a gap exceeding seven days.

| Gaia or model selection | Peak (days) | Gaussian | Seven-day bins | Seven-day gaps |
|---|---:|---:|---:|---:|
| Baseline, new draws | 72.14 | 0.3% | 5.1% | 4.3% |
| Account for CCD scatter | 72.14 | 8.4% | 10.2% | 7.9% |
| Include multipeak visits if unblended | 69.03 | 0.1% | 30.9% | 33.7% |
| Allow B its own drift | 35.79 | 17.4% | 6.3% | 4.9% |
| Omit the second B visit | 58.37 | 45.5% | 18.3% | 17.0% |
| Only B visits paired with A | 21.50 | 57.0% | 21.7% | 23.0% |

The changes of period and dependence on a single visit prevent a detection claim. Even with the new images, the conditional 99% circular mass bound at 100 days is 11.0 Jupiter masses, compared with 20.1 before adding the images. At 240 days it is 3.79. A one Jupiter mass companion at 100 days gives only 0.81 mas of reflex displacement. [Repeated searches](results/scr_repeat.csv) · [Null maxima](results/scr_repeat_null.csv) · [Pointwise bounds](results/scr_bounds.csv) · [Power at the true frequency](results/scr_power.csv)

### What do the spectra measure?

I checked 24 original VLT/CRIRES exposures. The 2007 H and 2013 J spectra show light near the expected B trace. The inferred velocities change substantially with nod, wavelength range and broadening, so I adopted **no RV for B**. Four usable 2012 visits in the same K setting give relative velocities of the bright star A spanning 0.29 km/s. Assigning the full 149.65-day astrometric prediction to A would imply a span of 6.95 km/s. It costs at least 26.8 in χ² even with a 1 km/s error floor. This diagnostic tests a stellar explanation. A satellite on B need not produce this motion on A. [Slit geometry](results/scr_slits.csv) · [Trace checks](results/scr_traces.csv) · [Template trials](results/scr_vel.csv) · [Four velocities](results/scr_primary.csv) · [Tests on A](results/scr_primary_tests.csv)

## G 196−3 B

A [tentative near-infrared signal](https://arxiv.org/pdf/1406.1345#page=14) suggested a 228.46 ± 14 day variation in right ascension of order 11 mas. In 85 matched Gaia visits, fitting a circular perturbation at 228.46 d gives an eastward semiamplitude of **0.40 mas**, with a conservative pointwise Gaussian 95% upper bound of **1.57 mas**. The grouped local p-value is 0.222. The largest pointwise upper bound across the stated period interval is 1.80 mas. A separate joint Gaia fit to both components agrees. This challenges a persistent signal of the reported scale in the Gaia band. A wavelength-dependent photocentre or a different orbit would change that test. [Fits and noise assumptions](results/g196_fixed.csv)

Ten [Keck/NIRC2](https://www2.keck.hawaii.edu/inst/nirc2/dewarp.html) Ks images from 14 January 2008 have a combined FWHM near 54 mas. A 228-day binary of total mass 25–50 Jupiter masses has a relative semimajor axis of only 9.7–12.2 mas here. These images cannot resolve that orbit. For wider companions, image-plane injections recover 95% of tested angles at approximately ΔKs = 2.8 mag at 0.199″ and 5.4 mag at 0.498″. No tested annulus crosses the adopted threshold. This is an empirical one-epoch contrast test, with no conversion to satellite mass. [Contrast](results/g196_ao.csv) · [Angular scale](results/g196_ao_scale.csv)

I reduced three [Keck/HIRES](https://koa.ipac.caltech.edu/koa/) exposures labelled B and three labelled A. Both May 1998 B pointings agree with the moving target to within 1.1″. In June 1999 the recorded sky positions of **both** A and B are displaced by about 26″. The offset from A to B agrees to 0.57″, supporting the identification of B. The B trace is faint on every date and the 1999 trace lies near an edge. All three A spectra pass the velocity checks. **None of the B velocities is reliable.** The separate 85.30-day Gaia solution predicts only 0.09 km/s change between the two 1998 exposures. The 1999 exposure would have extended the range to 3.39 km/s. No RV rejection is justified here. [Pointings](results/gh_pointing.csv) · [Spectral checks](results/gh_validation.csv) · [Predicted changes](results/gh_test.csv)

![Keck image, contrast recovery and Gaia response around the published 228-day period](figures/g196.png)

## Königstuhl 1 B

This [wide pair](https://www.aanda.org/articles/aa/pdf/2007/06/aa6814-06.pdf#page=1) consists of LEHPM 494 and the M9.5 object DENIS-P J0021.0−4244, 77.8″ apart. B's mass could lie on either side of the hydrogen-burning boundary. A [spectroscopic survey](https://arxiv.org/abs/astro-ph/0604259) and [subsequent discussion](https://academic.oup.com/mnras/article/402/1/575/1034525) flagged a possible change of roughly 3 km/s in B. I went back to the spectra, including the original 1998 Keck/HIRES exposure, and extended the comparison to 2010. I did not add the historical estimate as a new epoch.

- The six VLT/UVES nights range from 3.84 to 4.97 km/s. The two same-night exposures in 2010 agree to 0.03 km/s, but use a different slit configuration from earlier observations. With a 0.50 km/s minimum nightly error a constant gives χ² = 2.77 for five degrees of freedom (p = 0.735).
- The 1998 Keck velocity is 3.25 km/s. Comparing B directly against itself in the two 2001 spectra gives earlier-minus-later shifts of −1.52 and −1.75 km/s. Changing how the telluric lines set the zero point shifts both estimates by 0.35 km/s. With a 0.75 km/s Keck measurement error and a 1 km/s uncertainty in the offset between instruments the seven nights give χ² = 3.77 for six degrees of freedom (p = 0.707). This does not establish a velocity change.
- Two UVES nights on A give 3.08 and 3.01 km/s. Those spectra belong to a different star, with its own orbital velocity and spectral type. They serve as a check on A.

The Gaia solution uses 35 visits on B and 93 on A. The mass-limited 81.51 d solution is face-on and predicts **zero** velocity amplitude. The 649.57 and 1351.71 d solutions predict 2.40 and 1.95 km/s semiamplitudes. They cost 75.2 and 31.8 in RV χ² even at the better node. This tests specific phases extrapolated across many years. In a broader integration with correlated Gaia errors and a log-uniform satellite mass prior, the 1–300 d orbit/null ratio falls from 1.02 to 0.56 when including velocities. The 300–2000 d ratio falls from 3.31 to 2.16. The longer-period preference is weak, particularly after selecting from so many targets.

For an assumed 47.4 Jupiter-mass host, the estimated chances of detecting RV variability from a 1 Jupiter-mass satellite at 10 and 100 days are just **9% and 2%**. At 5 Jupiter masses they rise to **93% and 73%**. These calculations assume circular orbits, isotropic orientations and a 1% variability threshold. Raising the host mass to 75 Jupiter masses lowers the latter two numbers to 86% and 48%.

[Nightly velocities](results/koe_velocity.csv) · [Direct spectral comparisons](results/koe_differences.csv) · [UVES by component](results/uv_nights.csv) · [Orbit tests](results/koe_fixed.csv) · [Integrated fits](results/koe_joint.csv) · [Detectability](results/koe_power.csv)

## Luhman 16 A and B

The binary itself changes the velocity difference between these brown dwarfs. I subtracted the orbit from the Gaia and HST fit, checked the velocity sign against the [published measurements](https://arxiv.org/pdf/1708.02714#page=22) and allowed a free constant. The two individual time series of Gaia scans and the HST positions all enter the astrometric fit. I tested a circular perturbation on A and on B separately.

I retrieved **353 CRIRES exposures from 11 nights in 2013–2014**, made 176 sky-subtracted pairs and extracted A and B separately. At least one useful detector pair survives for 351 exposures. The three nights that overlap the published measurements give A−B differences of 2.66, 2.12 and 2.12 km/s, compared with 2.74, 1.94 and 1.85 km/s in the paper. These differences and [changes in the line profiles](https://arxiv.org/pdf/1401.8145#page=8) motivate a conservative error model. A comparison using only the eight other nights avoids those overlaps.

| Host of satellite | Astrometric peak | Predicted RV amplitude | Δχ², 11 nights | Δχ², eight additional nights | Δχ², 11 nights with extra 0.30 km/s noise |
|---|---:|---:|---:|---:|---:|
| A | 28.320 d | 0.450 km/s | +13.15 | +10.72 | +4.41 |
| B | 46.166 d | 0.398 km/s | +7.19 | +2.41 | +2.54 |

The binary with a constant residual gives χ² = 4.14 for ten degrees of freedom. The exact additional signals worsen the fit, including when I correlate each component against itself on other nights. Leaving out a single night can remove much of the penalty in the eight-night subset. Allowing a nearby period and refitting the astrometry gives RV penalties of only 4.68 at 28.40 d and 0.46 at 45.76 d at the best combined scores in these intervals.

I also integrated a single additional orbit over 10–400 days, requiring the same orientation, phase and mass in the velocities and astrometry. With a log-uniform mass prior from 0.01 to 13 Jupiter masses, the joint orbit/null ratios are **0.337 on A and 0.309 on B**. With a uniform mass prior they fall to 0.011 and 0.009. The range illustrates how strongly the result depends on how much weight is given to massive, detectable bodies.

### Can the spectra decide the 214.48-day case?

I tested the [parent study’s benchmark](https://github.com/phillippro/Gaia-DR4/tree/main/luhman-16/refit) of 0.179275 Jupiter masses at exactly 214.48 days on each component. I use the HST component labels throughout. On B the mass implies a circular velocity semiamplitude no larger than 0.067 km/s, well below the adopted nightly errors. The most favourable orientation increases the combined χ² relative to the binary alone by 5.56 on A and 12.87 on B. Averaging over random circular orientations and phases gives likelihood ratios relative to the binary of 0.00081 on A and 0.000020 on B. Adding the velocities changes the astrometry-only ratios by factors of 1.018 and 0.993. These are comparisons for an exact mass and period, conditional on the original binary linearization and fixed covariance.

The nominal 99% upper bounds are about 0.214 Jupiter masses on A and 0.179 on B. I refined the orientation search because rounding could change the interpretation. On B a physically allowed orbit at the benchmark mass lies just inside the joint region. The likelihood cost is 16.81155 relative to the unconstrained six-coefficient fit, with a cutoff of 16.81189. That numerical proximity has little physical significance. Allowing an HST frame drift gives 0.192 Jupiter masses, omitting HST gives 0.337, increasing the sky errors by 25% gives 0.213, and the eccentricity 0.6 grid gives 0.260. The nominal data favour the binary alone and a general exclusion would be premature. [Exact mass test and changes of assumptions](results/luhman_edge.csv)

[Night-level data](results/lcr_nights.csv) · [Extraction checks](results/lcr_variants.csv) · [Fixed signals](results/lcr_tests.csv) · [Nearby periods](results/lcr_scan.csv) · [Joint orbit comparison](results/lcr_evidence.csv)

### Can the short exposures reveal a much faster orbit?

There are 175 usable velocity differences from consecutive pairs of exposures. Individual nights cover up to 8.4 hours. I removed a separate mean each night and searched 0.15–10 days, averaging each trial waveform over both exposures of each pair. The best period is **18.03 hours**, with a 0.35 km/s fitted amplitude. Preserving all the correlations within each night and reversing whole nights in all 1,024 distinct sign combinations gives a search-wide p of **0.821**. When neighbouring nights share the same sign the corresponding p is 0.156. Neither result supports a detection. Fitting separate slopes or modelling [rotation at 5.28 and 6.94 hours and the 2.5 hour harmonic](https://arxiv.org/abs/2101.02253) changes the period of the highest peak.

I also tested individual proposed circular orbits by subtracting each velocity curve first. The table gives the satellite mass in **Jupiter masses** above which the residuals reject at least 95% of isotropic inclinations and uniform phases at the specified period. Each fixed waveform uses a 1% threshold and treats different nights as independent. A−B alone does not identify the moving member.

| Period | Orbit on A | Orbit on B | Orbit on B, fitting a slope each night |
|---|---:|---:|---:|
| 6 hours | 0.225 | 0.198 | 0.418 |
| 12 hours | 0.413 | 0.365 | 1.23 |
| 1 day | 1.15 | 1.01 | 8.16 |
| 2 days | 3.82 | 3.37 | Above the tested range |

**These conditional limits are especially sensitive to weather patterns on the brown dwarfs.** Grouping adjacent nights leaves only six independent blocks, so the smallest attainable p is 1/32. At the more permissive 5% threshold, the 12-hour B value rises from 0.27 with independent nights to 5.52 Jupiter masses with grouped nights. The table describes a fraction of tested orientations. It is neither a posterior upper limit nor a statement that such orbits are tidally viable.

![Luhman 16 within-night RV residuals, the circular search and conditional mass sensitivity](figures/fast.png)

[Exposure pairs](results/lcr_fast_pairs.csv) · [Blind tests](results/lcr_fast.csv) · [Limits](results/lcr_limits.csv) · [Rejected orientations](results/lcr_orientations.csv) · [Simulated sensitivity](results/lcr_fast_power.csv)

## SIPS J2045−6332

The five K-band products of this [close pair](https://arxiv.org/abs/1712.04788) each contain one extracted spectrum. The raw CRIRES+ frames retain the spatial dimension. In the August data the fitted separation is about 0.79″, agreeing with Gaia. Of 18 raw exposures over five nights, only 13 August and 17 October 2023 gave two cleanly separated traces with usable velocities. I measured both sources on those nights, using telluric lines for a separate wavelength correction on each trace.

| Source | Gaia period | Predicted absolute change | Measured change | Range over seven reductions |
|---|---:|---:|---:|---:|
| Brighter | 47.66 d | 3.41 km/s | +0.03 km/s | −0.09 to +0.07 km/s |
| Fainter | 148.91 d | 3.94 km/s | −0.13 km/s | −0.21 to −0.11 km/s |

The order-to-order scatter is 0.34 km/s for both. I evaluated uncertainty floors of 0.5, 1 and 2 km/s on the **change**, to allow for extraction, binary drift and slit effects. At 1 km/s the two fixed fits cost 11.5 and 14.5 in χ². Simulating a positive shift in the spectra with 15% added contamination recovers +2.76 and +3.47 km/s. This tests an assumed contamination fraction.

Two nights do not fix the period. Even holding the Gaia phase at its reference epoch, searching half a frequency resolution element either side allows much smaller changes of 0.58 and 0.22 km/s. Both original Gaia peaks were weak. The spectra further disfavor the **specific** fits, while allowing other orbits. [Coverage](results/sips_coverage.csv) · [Velocity checks](results/sips_test.csv) · [Injections](results/sips_injection.csv) · [Phase tests](results/sips_phase.csv)

![Königstuhl velocity variability and sensitivity, Luhman 16 residuals and both SIPS components](figures/followup.png)

## 2M0219−3925 B

This [young companion near the planet–brown dwarf boundary](https://arxiv.org/abs/1505.01747) has public CRIRES+ K-band sequences on 2, 4 and 5 November 2022 (ESO 110.23RW.001). The three standard extracted spectra have negative signal-to-noise indicators. I inspected the first raw nod pair of each sequence, six exposures in total. Two separate traces are visible. B is about 68 detector pixels from A and has just 3.5–4.4% of its peak signal. At the measured exposure times the fixed 289 and 1,139 day fits are face-on and the 581 day solution predicts only **1.93 m/s** of variation over 3.01 days.

The companion's per-pixel signal-to-noise in the test extractions is about 3–4. The median formal wavelength-zero error on a usable B detector segment is 0.44–0.54 **km/s**. Even combining the other exposures would leave a large gap in sensitivity for these three fits. No precise B velocity is adopted. The material is more suitable for checking large changes within a few days or as one epoch for future comparison. [Detection and calibration](results/j0219_nights.csv) · [Kinematic predictions](results/j0219_test.csv) · [ESO example exposure](https://archive.eso.org/dataset/CRIRE.2022-11-02T04:48:19.115)

## Which member is moving?

The [Gaia velocity extraction](results/gaia_rv.csv) returned 69 catalogue velocities and 4,197 RVS transits for 108 sources across the target and reference lists. Of those transits 2,457 have a velocity that passes the basic data checks. Among 58 tested directions with repeat velocities, 31 allow a conditional single-transit test, 22 rely on combined cross-correlation functions and five need a spectroscopic binary model. The latter two groups require special treatment. [Gaia processing details](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu6spe/sec_cu6spe_intro/ssec_cu6spe_meandataprod.html)

Of the 2,457 valid transits on 67 sources, **2,308 measure reference objects and 104 measure additional primaries**. The 45 on screened components all belong to 2M1633−6808, with 25 on A and 20 on B. Both rely on the combined method and Gaia flags 31 of these velocities as RV outliers. The 93 transit spectra below pass a separate pixel selection. The [epoch table](results/gaia_transits.csv) includes the 2,457 velocities and 12 more on J0844+1208 A2, the alternate reference. It preserves the [ESA flags and times](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html). The selected records do not constitute a precise RV series for any new satellite host.

| Target | Independent information | Implication |
|---|---|---|
| J1726−2237 | 21 Gaia velocities of the bright neighbour in ten groups. Fitting its 100.559 d astrometric waveform gives a signed amplitude of −8.10 ± 1.51 km/s after allowing for excess scatter. | The neighbour accounts for the 100 d component. Omitting the last group still gives −5.41 km/s. A blind circular search peaks at 14.67 d, so the astrometric period is important. |
| 2M1633−6808 | 45 usable B and 48 A transit spectra. The mean velocities rely on combined spectra. The separate long orbit and NIRPS pointings concern A. | For B's 31.96 d fit, even the optimistic pixel calculation gives a signal below one standard deviation. |
| J1316+5735 | 26 catalogue transit velocities for the brighter source use the combined method. B's two SDSS spectra are 5,383 days apart. | Cross-correlation gives a B velocity change of +0.35 ± 5.69 km/s. The catalogue difference of −13.87 km/s is sensitive to the template. Neither series resolves the long motion. |
| L 347−72 B | 39 velocities of A are consistent with a constant under the adopted noise model (p = 0.93). | Putting the entire tested differential orbit on A predicts 4.45 km/s and costs 272 in χ². This disfavours that assignment. B's own RV is unknown. |
| AL 189 B | A's 31 velocities are also consistent with a constant (p = 0.59). | Placing the full differential template on A predicts 4.47 km/s and costs 109 in χ². This complements the independent fit to B above. |
| J1907+3015 | The reference star [V478 Lyr](https://arxiv.org/pdf/2004.04132#page=7) shows a 2.13 d orbit in 49 velocities. | The apparent improvement from the 300 d template disappears after fitting the stellar binary. The same type of check matters for G 124−62 and HD 8291. |

[Bright neighbour fit](results/bright_joint.csv) · [Alternate periods](results/bright_aliases.csv) · [Transit spectra](results/rvs_information.csv) · [Optical checks](results/sdss_repeats.csv) · [Star assignments](results/reference_tests.csv) · [Stellar binary fits](results/control_adjusted.csv)

### Do high-precision velocities support an orbit on the bright star?

I crossmatched the programme against [Tal-Or et al.](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/MNRAS/484/L8?format=html), the [California Legacy Survey](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/ApJS/255/8?format=html) and two generations of the HARPS database from [Trifonov et al.](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/A%2BA/636/A74?format=html) and [Perdelwitz et al.](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/A%2BA/683/A125?format=html). There are 23 catalogue series associated with 13 bright systems. The 9,904 retrieved entries include alternative reductions of the same nights. I evaluated them separately.

In **seven systems**, assigning the full short-period *relative* Gaia displacement to the brighter star predicts much larger velocity changes than observed. The table uses the best node sign and the smallest χ² penalty at the fixed phase across reductions, noise and trend choices. Allowing a phase grid as well weakens the weakest of those tests, GJ 1048, to 18.2. The numbers describe individual orbital hypotheses. A smaller stellar orbit, a nearly face-on configuration, activity or an astrometric error could change the interpretation. An inconsistent stellar velocity curve alone does not establish a satellite on B.

| Faint target | Star observed | Relative period in days | Required K in km/s | Smallest fixed Δχ² |
|---|---|---:|---:|---:|
| GJ 1048 B | HD 16270 | 40.50 | 2.78 | 153 |
| J1442+6603 | G 239−25 | 45.69 | 2.73 | 1,305 |
| HD 221356 D | HD 221356 | 39.42 | 4.45 | 3,288 |
| J1332+7459 | HIP 66074 | 109.88 | 3.74 | 412 |
| J1620−0416 | GJ 618.1 A | 246.06 | 3.10 | 265 |
| J1800+1505 | HD 164507 | 271.88 | 2.15 | 428 |
| J1110−2925 | HIP 54597 | 290.78 | 2.26 | 1,263 |

For **J1442+6603**, the reference star lacks a DR4 proper motion in the main catalogue extract. A naive nearest-position match puts the HIRES series closer to the faint source. Propagating the DR3 positions and checking the name [HIP 71898](https://simbad.u-strasbg.fr/simbad/sim-id?Ident=G239-25) assigns it to A. The four NIRSPEC spectra labelled B on 13 March 2022 span minutes. A single night gives little leverage on a 46-day period. For **J0539+5253** the selected relative orbit is face-on. For **J0122+0331**, seven HARPS dates on HD 8291 give little independent leverage after its own long orbit and curvature are included. [Nightly data](results/stellar_nights.csv) · [Models and phase tests](results/stellar_tests.csv)

![Tests of the relative signal on the bright star and two Gaia references for J0844](figures/stellar.png)

### J0844+1208 has two possible reference stars

Gaia resolves the reference into [two stars 1.896″ apart](input/j0844_ucs_resolved.csv), differing by 0.43 mag in G. The L dwarf lies 55.5″ from the first star. The [observing programme](https://theses.fr/2021AIXM0026.pdf#page=194) also identified EPIC 211432321 as a close pair. On 5–9 January 2018 the HARPS velocity is displaced by about −285 m/s compared with the other 23 nights. At the same time the median Hα index changes from 0.689 to 0.929 and the line width from 7.34 to 7.93 km/s. The shifts cannot be securely assigned to either star. I exclude this series from the single-star interpretation. [Line measurements](results/j0844_harps.csv) · [Diagnostics](results/j0844_profiles.csv)

I used 62 Gaia visits to the faint source and 59 and 60 visits to the bright components. Switching references from A1 to A2 gives 52 and 54 matched visits, with **48 faint-object visits in common**. On those common visits the 85.37-day template improves scaled χ² by 7.73 and 7.56 using the same quadratic baseline. The feature is absent from A2 minus A1. This locates the source of the fitted residual more precisely, but both series contain the same noise on the faint target. Its earlier global false-alarm probability was 1.00. The face-on template predicts no RV change. [Alternate-reference tests](results/j0844_astro.csv) · [Gaia velocities of both stars](results/j0844_gaia_rv.csv)

### Additional infrared positions

I searched [VIRAC2](https://www.eso.org/sci/publications/announcements/sciann17684.html) around low-latitude targets and propagated the Gaia coordinates to the catalogue epoch. [The survey description](https://arxiv.org/abs/2501.06295) explains the time series and reference frame. A separate VISTA image search used full detector footprints, because pointing-centre searches miss wide-field coverage.

| Object | Data in Ks | Tested period | Astrometric semimajor axis | Expected signal-to-noise |
|---|---:|---:|---:|---:|
| β Cir B | 180 measurements, 58 nights | 97.36 d | 1.05 mas | 0.43 |
| J1256−6202 | 146 measurements, 61 nights | 251.52 d | 0.81 mas | 0.13 |
| J1726−2237 | 33 measurements, 27 nights | 935.90 d | 4.93 mas | 0.64 |

The J1726 row uses the slower astrometric solution after correcting for motion of the bright star. The infrared series are too noisy to decide whether any of these signals are real. Blended matches were excluded. [Matches](results/virac_matches.csv) · [Fits and alternatives](results/infrared_tests.csv) · [SkyMapper DR4](https://skymapper.anu.edu.au/data-release/dr4/)

### Do independent measurements of both objects agree?

I crossmatched five fields against [WISE and NEOWISE at IRSA](https://irsa.ipac.caltech.edu/Missions/wise.html). I used pairs in which both components were measured separately on the same frame, then combined frames from each scan pass. The table shows three representative pre-existing orbits. A scale of 1 reproduces the proposed motion on B, while 0 corresponds to no extra motion.

| System | NEOWISE pairs | Passes | Period tested | Expected signal-to-noise | Measured scale |
|---|---:|---:|---:|---:|---:|
| AL 189 B | 554 | 20 | 723.69 d | 0.60 | +0.43 ± 1.67 |
| Königstuhl 1 B | 276 | 21 | 478.89 d | 1.02 | −0.68 ± 0.98 |
| J1316+5735 | 416 | 21 | 540.22 d | 0.06 | −13.1 ± 16.5 |

None has the precision to establish a perturbation. All five detections near G 196−3 B have bright-star halo flags. GJ 1048 B has no separate match within 1.5″ of the predicted position. Neither field yielded a usable pair. Earlier WISE observations of AL 189 provide two more passes. Allowing a separate two-coordinate offset in each earlier survey configuration absorbs their information. [Selection](results/wise_quality.csv) · [Paired frames](results/wise_pairs.csv) · [Passes](results/wise_epochs.csv) · [All tests](results/wise_orbits.csv)

### Cases where a spectrum is ambiguous

The [pointing inventory](results/pointings.csv) contains 5,623 groups within 30″ of 159 Gaia sources, from 576 queries to ESO, Gemini, Keck, MAST and CFHT. The [SDSS and APOGEE crossmatch](results/sdss.csv) adds 68 entries for 32 Gaia IDs. These include repeat releases and blended entries. The checks retain the extraction date, the archive identifier and the match ambiguity where available.

- **Delorme 1 (AB)b** is much fainter than the nearby binary. I inspected the slit and the 21 CRIRES+ products. The single extracted spectra cannot be securely assigned to b. [Slit traces](results/slit_check.csv) · [Product comparisons](results/cr_series.csv)
- **GJ 1001 BC and Gl 417 BC** are close binaries. Their published velocities could trace a blend. **FU Tau B** shows weak continuum and accretion features. I used none of these as precise single-object velocities.
- Additional **Keck/NIRSPEC** spectra provided a check on extraction and wavelength stability. The resulting shifts do not justify treating these reductions as new high-precision independent epochs. [Order diagnostics](results/nirspec_orders.csv) · [Night summaries](results/nirspec_nights.csv)

## CD−35 2722 B as a comparison

This [published candidate](https://www.nature.com/articles/s41586-026-10751-w) is outside the 132-target screen. The earlier joint analysis of 23 [published velocities](https://arxiv.org/pdf/2607.05193#page=12) with both Gaia sources gave a period of 171.39 days, a semiamplitude of 339 m/s and a median edge-on mass near 0.94 Jupiter masses for a 37 Jupiter-mass brown dwarf. Gaia changes the one-orbit evidence by a factor of only 1.11. The case rests on the spectroscopy.

I re-extracted relative velocities from **23 public CRIRES+ H1567 products**. The 21 overlapping dates correlate with the published velocities at 0.977. The fitted response is only 0.74 and the prediction rms when leaving out one date and fitting a common offset is 65 m/s. Atmospheric calibration and instrumental systematics matter. Even after adding an empirical term proportional to the observatory's barycentric velocity, a fit to the published points in the 171 d region has χ² = 17.2 compared with 40.9 for the 117 d alias. [Extraction variants](results/cd_variants.csv) · [Calibration checks](results/cd_transfer.csv) · [Annual aliases](results/cd_alias_stress.csv)

Of the other two dates, the 21 October 2024 spectrum is too noisy. The [19 December 2025 spectrum](https://archive.eso.org/dataset/ADP.2026-10-05T18:21:30.621) gives **+374 ± 120 m/s** on the transferred relative scale. The model predicts +224 m/s and a published point 2.04 days later is +260 ± 86 m/s. This is consistent within the errors. The offset calibration, common spectra and close time spacing prevent counting the reduction as an independent confirmation. [Additional dates](results/cd_additional.csv)

![The previously published CD−35 2722 B velocity curve and a new reduction using overlapping observations](figures/cd35.png)
## Which observations would help most?

1. **AL 189 B** is the strongest reason to obtain new data. Near-infrared velocities of B and spatially resolved observations across the proposed two-year cycle could distinguish a close binary from a displacement of the measured centre of light. The [proposed dates](results/al_dates.csv) are conditional predictions.
2. **2M1510 B and GJ 1048 B** have the most useful long-baseline companion velocities among the initial targets. A sequence of spectra on the same instrument at several phases would close gaps left by the old measurements. The very similar phases allowed by neighbouring periods make repeated sampling important.
3. **SCR J1845−6357 B** needs resolved near-infrared spectroscopy at several phases and fresh positions tied to a calibrated field. A real 72-day orbit matching the nominal fit predicts a large velocity change on B. The suspect Gaia visit had no usable simultaneous measurement of A.
4. **Luhman 16, ε Indi Ba/Bb and SIPS J2045−6332** reward spatially resolved spectroscopy on both components. Retain the raw slit profiles, a wavelength reference for each trace and calibrated relative positions. Near face-on solutions may be accessible chiefly through sharper imaging or future astrometry.

For any proposed system, confirm the Gaia identifier of the visible object and the slit or aperture coverage before applying these constraints. A successful fit to a dark Keplerian reflex gives neither a formation history nor a secure satellite classification. A star with a brown dwarf companion can also contain an unresolved inner binary, and the same periodic structure can enter both differential and absolute astrometry.

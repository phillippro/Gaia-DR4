# Which sources are likely brown dwarfs?

[Survey](README.md) · [45 Gaia pairs](results/gaia_pairs.csv) · [132 searched components](results/searched.csv) · [Explorer](results/explorer.html) · [Methods](METHODS.md)

Gaia can distinguish two optical sources without identifying either as substellar. The best evidence for a brown dwarf comes from spectroscopy, youth or a measured mass. A late M or early L classification alone can include very low mass stars. The names below are a guide to the more informative cases in the survey. We did not assign an individual mass to an ambiguous blend.

## Pairs with a formal Gaia solution

For these systems the Gaia resolved-pair table contains the two source IDs together. Separations and retained transit counts are from this study. The following mass estimates vary in reliability. None is a satellite mass.

| Component | DR4 source ID | Separation | Visits | What is known |
|---|---|---:|---:|---|
| SCR J1845−6357 B | `6439125097428575360` | 1.46″ | 25 | [T6 spectrum and common proper motion](https://arxiv.org/abs/0706.3824). Atmospheric models give 40–50 Jupiter masses. This is a clear brown dwarf. Gaia flags its astrometry. |
| SCR 0838−5855 B | `5302788969816553472` | 0.44″ | 60 | [Gaia resolved orbit](results/dynamical_screen.csv) gives a nominal secondary mass of 0.0703 solar masses and catalogue endpoints of 0.0690 and 0.0747. It lies near the stellar boundary. Half the image fits show multiple peaks. |
| 2M1520−4422 A | `6000386835164904192` | 1.00″ | 55 | The brighter L1.5 component may be stellar. It has far better astrometric sensitivity than its companion. |
| 2M1520−4422 B | `6000386835153463680` | 1.00″ | 53 | [Resolved spectra](https://arxiv.org/pdf/astro-ph/0611697#page=13) give L1.5 and L4.5. The published kinematics suggest an older system. At ages over 1 Gyr the models give at least about 0.064 solar masses for B, and A may be stellar. |
| 2M1707−0558 B | `4364185160742355200` | 1.20″ | 26 | [Resolved M9 and L3 spectra](https://arxiv.org/pdf/astro-ph/0608143#page=10). The secondary's model range of 0.064–0.077 solar masses crosses the stellar boundary. Gaia flags its astrometry. |
| SIPS J2045−6332, brighter | `6450595924277607040` | 0.79″ | 87 | [VISTA imaging](https://arxiv.org/abs/1712.04788) and [infrared decomposition](https://arxiv.org/abs/2611.21986) support two ultracool components. Their ages and masses are uncertain. |
| SIPS J2045−6332, fainter | `6450595924275742848` | 0.79″ | 76 | Published model estimates for the fainter member range from about 0.011 solar masses at 25 Myr to 0.038–0.043 at 200–250 Myr. [Tests at both ages](results/sips.csv) |
| 2M1633−6808 B | `5809399363316630912` | 3.89″ | 139 | M8.5 with a [conditional catalogue mass](https://arxiv.org/abs/2408.07024) of about 67 Jupiter masses. It has the best sensitivity to compact orbits in our survey. Confirming its age matters. |
| G 239−25 B, also J1442+6603 | `1669449084967779584` | 2.23″ | 33 | [L0 companion](https://arxiv.org/abs/astro-ph/0409112). Another object at the transition between stars and brown dwarfs. |

A published spectral type can refer to the combined light. For example, the very close pairs near J0228+2537, J0428−2253 and J1312+3937 have separations of 0.21″–0.37″. Their [Gaia matches](results/additional_sources.csv) need component-by-component spectroscopy. A low nominal mass with Gaia's `MROnly` flag is also insufficient. See the [resolved-orbit validation study](https://arxiv.org/pdf/2612.03650).

### What the matched observations show

We fitted separate motions for the two Gaia sources, shared their parallax and allowed a further orbit on the named component. The table gives the best periods across 13 orbital shapes and all three windows. The two probability columns are **single-host** false-alarm probabilities. They include all searched periods and shapes of that host. They describe how often simulated noise alone produces as high a maximum. A weak peak can be the highest one on its grid.

| Component | Matched visits | Joint period (d) | Grouped | Gaussian |
|---|---:|---:|---:|---:|
| [SCR J1845−6357 B](results/explorer.html#source-6439125097428575360) | 22 | 149.65 | 39.56% | 23.19% |
| [SCR 0838−5855 B](results/explorer.html#source-5302788969816553472) | 60 | 79.64* | 6.41% | 81.32% |
| [2M1520−4422 A](results/explorer.html#source-6000386835164904192) | 50 | 53.32 | 4.71% | 9.28% |
| [2M1520−4422 B](results/explorer.html#source-6000386835153463680) | 50 | 30.82* | 55.29% | 54.14% |
| [2M1707−0558 B](results/explorer.html#source-4364185160742355200) | 26 | 1,689.47 | 47.60% | 54.46% |
| [SIPS J2045, brighter](results/explorer.html#source-6450595924277607040) | 76 | 47.66 | 19.89% | 8.61% |
| [SIPS J2045, fainter](results/explorer.html#source-6450595924275742848) | 76 | 148.91 | 12.08% | 42.74% |
| [2M1633−6808 B](results/explorer.html#source-5809399363316630912) | 138 | 31.96 | 4.41% | 0.03% |
| [G 239−25 B](results/explorer.html#source-1669449084967779584) | 33 | 1,209.14 | 20.45% | 46.78% |

An asterisk marks a fit at the amplitude limit. The joint fit uses every retained visit. Matched visits are the smaller set available for an independent search of the differences. The 31.96-day feature in [2M1633 B](WIDE.md#comparison-with-2m16336808-b) also appears on the brighter star. **No component crosses both 1% thresholds** in the [57-host comparison](results/joint_shapes_formal.csv), and no pair crosses both in the [39-pair differential comparison](results/relative_shapes_formal.csv).

## Separate Gaia sources without a formal pair solution

These targets and their primaries have separate DR4 identifiers and consistent astrometry under the survey cuts. A kinematic match alone does not establish that a wide pair is bound.

| Component | DR4 source ID | Separation | Visits | Evidence |
|---|---|---:|---:|---|
| 2M1510 B | `6212595980924278144` | 6.76″ | 85 | [Wide tertiary](https://arxiv.org/pdf/2001.07175#page=3) of the eclipsing brown dwarf pair. The 41.79 Jupiter mass scale comes from UCDC. [Astrometry and velocities](WIDE.md) |
| 2M1559+4403 B | `1384769478538401280` | 5.62″ | 66 | [Young lithium-bearing companion](https://arxiv.org/pdf/1505.01494#page=30) with a model estimate of 43 ± 9 Jupiter masses. |
| G 196−3 B | `824017070904063488` | 16.07″ | 91 | [Young L dwarf with lithium](https://arxiv.org/abs/astro-ph/9811413). Its [tentative infrared variation](https://arxiv.org/pdf/1406.1345#page=14) does not recur at comparable amplitude in Gaia. |
| β Cir B | `5877057330286155648` | 217.62″ | 95 | [L1 dwarf](https://arxiv.org/abs/1509.09226) with an age-based estimate of 0.056 ± 0.007 solar masses. |
| G 203−50 B | `1341903196662424320` | 6.46″ | 72 | [Blue L5](https://arxiv.org/pdf/0808.1575#page=8) with an upper model range near the stellar boundary. |
| L 347−72 B | `6659099681507716736` | 5.88″ | 52 | The L2.4 value comes from the [SPECULOOS target list](https://arxiv.org/abs/2011.02069). We treat the classification as provisional. The [449-day motion](RELATIVE.md) is too large for the nominal satellite model. |
| SDSS J1316+5735 | `1566378730380179712` | 43.03″ | 92 | The literature gives M9 or L0. The [M3 primary](https://arxiv.org/pdf/2408.07024#page=13) carries most of the [long relative motion](RELATIVE.md). |
| 2M0915+0422 A and B | `579379032258351488`, `579379032258066432` | 0.62″ | 38, 30 | [Two late L dwarfs](https://arxiv.org/pdf/1612.02824#page=79). Both are extremely faint for optical astrometry. |

## Which measurements could detect a companion?

A plausible brown dwarf and a precise Gaia target are different requirements. The following are **simulations** at the observed scan times. The first column of numbers is for a Neptune-mass object at 100 days, the second is the median input uncertainty per transit. The last two columns count correct recoveries out of 256 simulated orbits of **five Jupiter masses** at each period, with the 126-host threshold. Recovery of an object that large would still leave its origin to be established. [Measured uncertainties and assumed masses](results/searched.csv) · [Blind trials](results/expanded_recovery.csv)

| Host | Expected wobble (µas) | Typical error (µas) | 300 d | 800 d |
|---|---:|---:|---:|---:|
| SCR J1845−6357 B | 44.2 | 1,305 | 0 | too short a span |
| 2M1520−4422 A | 9.0 | 485 | 246 | 256 |
| 2M1520−4422 B | 9.0 | 1,215 | 0 | 47 |
| SIPS J2045, brighter | 7.3 | 361 | 256 | 256 |
| SIPS J2045, fainter | 7.3 | 1,154 | 0 | 89 |
| 2M1633−6808 B | 8.8 | 234 | 256 | 256 |
| 2M1510 B | 5.1 | 674 | 90 | 236 |
| 2M1559+4403 B | 4.3 | 320 | 159 | 256 |
| G 196−3 B | 12.1 | 1,627 | 12 | 240 |
| β Cir B | 5.1 | 919 | 7 | 190 |

The 2M1520 and SIPS rows use the same illustrative 50 Jupiter masses for both members, which is why the predicted amplitudes match. Noise within each pair differs substantially. In the full survey, the only 100-day recoveries at **one** Jupiter mass were 11 of 256 injections on 2M1633 B. Recoveries do not establish an occurrence rate.

## Why ε Indi and Luhman 16 are special

Consider a **dark object of one Jupiter mass at 100 days**. The median expected angular semimajor axis in this survey is 0.085 mas. The largest is 0.807 mas for the T6 dwarf SCR J1845−6357 B. This nearly matches ε Indi Bb at 0.808 mas, yet we recovered none of the 256 injected signals on SCR J1845 B. It has only 25 usable transits, a median uncertainty of 1.305 mas and a catalogue warning. [Survey injections](results/expanded_recovery.csv)

Studies of two nearby binaries use separate orbital fits and additional observations. They are outside the 132 searched components. Their simulations use different thresholds, so the recovery rates cannot be pooled.

* **ε Indi Ba and Bb.** With Gaia and VLT/NACO the strongest peaks at 1.363 and 1.200 days have two-host false-alarm probabilities of 13.38% and 98.42%. At 100 days the simulated signals for one Jupiter mass are 0.691 and 0.808 mas. The search identified both the correct host and period in 121 and 111 of 256 grouped-residual trials, respectively. [Separate study in the full project](../../epsilon-indi/SATELLITES.md)
* **Luhman 16 A and B.** Gaia and HST show no compelling 214.48-day signal. At 100 days a one-Jupiter-mass companion gives 1.95 and 2.21 mas. Refitting the binary for each injection gives 95% blind recovery at 0.45–0.52 Jupiter masses around A and 0.40–0.47 around B, depending on the noise model. [Full refit in the project](../../luhman-16/refit/README.md)

## Two reported exosatellite candidates

* **CD−35 2722 B.** Gaia has a separate source, `2885863400350524160`, with 16 selected visits. We tested the velocity-based orbit despite the sparse coverage. Its projected signal is too small for a useful confirmation here. [Published velocity study](https://arxiv.org/abs/2607.05193) · [Targeted fit](results/cd_check.csv)
* **HD 206893 B.** The [VLTI/GRAVITY study](https://arxiv.org/abs/2511.20091) reports a tentative wobble around the directly imaged companion. At the published 0.27″ separation our [UltracoolSheet cross-match](results/ucs_screen.csv) returned only the bright primary, `6843672087120107264`. That cone query requires parallax of at least 2 mas and proper motion above 5 mas/yr. We have no verified Gaia trajectory for B with those cuts. This leaves the interferometric interpretation open.

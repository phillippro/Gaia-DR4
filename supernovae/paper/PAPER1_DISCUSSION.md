# A pre-discovery Gaia transit of ASASSN-15lh and the contrasting optical declines of two Type IIn supernovae

*Discussion draft for a Letter · 26 December 2026*

## Abstract

Gaia observed the position of ASASSN-15lh at MJD 57144.888, 5.15 days before the earliest ASAS-SN V detection tabulated by Dong et al. The transit exceeds the median of 12 pre-event G measurements by 436 electrons per second. Forward modelling 117 unmasked BP and RP samples gives an observed flux density of $(1.01 \pm 0.17)\times10^{-18}$ W m$^{-2}$ nm$^{-1}$ across 500–600 nm. The excess is blue, with no finite upper temperature constraint from the optical spectrum. A joint power-law fit to Gaia and ASAS-SN favours a shallow rise, but a smooth approach to maximum shifts the inferred first light by 5.3 days at modest likelihood cost. As a second test of the archive we compare SN 2017hcc and SN 2015da. The former declines faster in both Gaia G and ground-based V. The amplitude of the accompanying colour evolution is sensitive to the contribution of the host. The most secure observables are the time and spectrum of the early excess and the ordering of the two decline rates.

## 1. Observations and timing

We re-requested DR4 epoch photometry and epoch spectra for three source IDs from the [ESA Gaia Archive](https://gea.esac.esa.int/archive/). Each of the 264 original transit IDs appeared in both products, including the 123 transits associated with ASASSN-15lh. Times refer to the Gaia barycentric TCB coordinate plus MJD 55197. We use the reported ground-based MJDs as published. Cross-survey timing comparisons are rounded to 0.01 d. The ground data include coadds, so differences between table entries should not be interpreted as exposure-level delays.

For ASASSN-15lh the association is separated from the supplied transient position by 0.375 arcsec. A host aperture that changes with scan geometry is a concern. The source-level flux-excess correlation in the supplied table is 0.861. We define the quiescent G level using only the 12 transits before MJD 57067. Their median is 57.02 electrons per second, with scaled median absolute deviation 11.75. At MJD 57108.915 the measured rate is 55.26. The next visit (transit 30470500153837139) reaches $492.97 \pm 8.70$ electrons per second from eight G measurements. Subtracting the early median yields G = 19.03 using the supplied zero point. Inclusion of late observations in the template changes the result to about 19.20. This difference illustrates the limitations of formal photon errors.

[Dong et al. (2016), Table S4](https://arxiv.org/pdf/1507.03010) gives six limits and 11 image-subtracted V detections. The last limit (V > 18.30 at MJD 57136.88918) precedes Gaia by 8.00 d. The first V detection (MJD 57150.03689) follows Gaia by 5.15 d. A source as faint as the early Gaia excess could have been below the V sensitivity threshold. Neither the 8.00 d cross-band gap nor the 35.97 d Gaia gap defines a hard lower bound on explosion time. A single early transit cannot distinguish a separate precursor flare from the main rise.

![Photometry, early spectrum and late declines](../output/paper1_results.png)

**Figure 1.** (a) G and V divided by the respective fitted peak fluxes. The curves describe a shared, normalized shape. For display, both curves peak at unity. (b) Six broad detector-response fits with observed-frame wavelength intervals and marginal statistical errors. The black curve is a separate reddened continuum fit to the same pixels. The broad outer bins have little leverage at their far edges. (c–d) Per-visit magnitudes over days 140–680. Lines span actual sampled times. The G curves retain any host flux. Ground photometry is used as published.

## 2. First light is model dependent

We jointly fit the V series and three Gaia visits. The Gaia measurements at 57203.63, 57203.70 and 57203.88 span six hours after the published optical maximum near MJD 57178.5. Treating them as independent points on a rising branch artificially sharpens a quadratic extrapolation. We combine measurements separated by less than half a day and use a distinct positive peak amplitude for each band. The fiducial fit holds the peak epoch fixed. For $x=(t-t_0)/(t_{\rm pk}-t_0)$ the normalized rise is zero before onset and $x^\alpha$ for $0<x<1$. A second model uses $x^\alpha\exp[\alpha(1-x)]$ to flatten the rise near maximum. Both use a linear decline in magnitude after maximum.

The Gaussian flux likelihood includes an assumed 5% fractional scatter term, the pre-event G dispersion and one common G offset with Gaussian scale 4.25 electrons per second. For each V upper limit $L$ we include $\Phi[(L-F_{\rm model})/(L/k)]$, with $k=3$ and a repeat at 5. These are assumed thresholds. We retain negative difference fluxes. We profile over the amplitudes, decline and nuisance parameters. The reported one-parameter intervals use changes in deviance of 1 and 3.84, conditional on the model and sampled grid. A sharp onset near an observation can violate regular asymptotic assumptions.

| Rise prescription | Best $t_0$ (MJD) | Approximate 68% profile | Best $\alpha$ | Deviance |
| --- | ---: | ---: | ---: | ---: |
| Power law | 57144.48 | 57143.77–57144.79 | 0.51 | 8.57 |
| Turnover | 57139.17 | 57128.00–57143.13 | 2.03 | 10.55 |
| Pure quadratic | 57130.17 | 57128–57132 | 2 fixed | 26.06 |
| Omit the early positive G visit | 57135.03 | 57108.5–57144.67 | 0.80 | Different sample |

The nominal power-law index has a 68% profile of 0.37–0.67. Moving maximum by ±5 d shifts the fitted index to 0.38–0.62. The curved rise permits 1.00–5.16. The restricted quadratic is disfavoured within the sharp-peak family, yet an index near two fits the turnover model. An apparent sub-day statistical uncertainty on first light does not survive this change of shape. In particular, the earlier four-point estimate MJD 57107.21 should be retired.

## 3. A blue epoch spectrum with limited temperature information

We used the Gaia data model, the ESA/Gaia/DPAC/CU5 DR4 PhotPipe HDF5 library and [GaiaXPy 3.0.0 epoch operators](https://gaia-dpci.github.io/GaiaXPy-website/tutorials/current/epoch-spectra-tutorial.html). For each band and transit the prediction is $A_{ij}D_{jk}c_k$. We exclude flagged sample indices and invalid uncertainties. The early spectrum retains 59 BP and 58 RP samples. A joint pre-event host fit uses 11 paired transits after rejecting one gross count outlier (RP sample sum above 7200 electrons per second). We truncate the weighted host design at 0.06 times its largest singular value. The error covariance includes reported pixel noise, a delete-one-transit host jackknife and a coherent per-arm residual term estimated from the pre-event spectra.

The [GaiaXPy simulator](https://gaia-dpci.github.io/GaiaXPy-website/tutorials/current/simulator-tutorial.html) maps physical spectral templates into coefficients. We undo its additive catalogue correction before linear superposition. An explicit estimate of the change in this correction with total brightness shifts the inferred 550 nm continuum by 0.2%. Fits of six constant spectral bins give $2.15\pm0.28$, $1.01\pm0.17$ and $0.56\pm0.13$ in units of $10^{-18}$ W m$^{-2}$ nm$^{-1}$ across 420–500, 500–600 and 600–700 nm. The values are fitted to the raw samples, and their covariance is supplied. The earlier sums of interpolated samples change with masking, sampling and template selection. They should not be used as calibrated spectrophotometry.

For a blackbody at $z=0.2326$ we apply foreground $E(B-V)=0.03$, $R_V=3.1$ with the [Cardelli, Clayton & Mathis law](https://doi.org/10.1086/167900) and assume zero host extinction. The fitted foreground-corrected flux density at observed 550 nm is $1.109^{+0.095}_{-0.095}\times10^{-18}$ W m$^{-2}$ nm$^{-1}$. The formal profile reaches $\Delta\chi^2=3.84$ at 22,930 K on the cool side and stays below that threshold up to the $10^6$ K grid edge. Treat this as a conditional lower edge of a 95% profile set. A finite upper error cannot be inferred. The lower edge falls to 19,360 K when the coherent background scatter doubles, and 14,490 K with independent BP and RP normalizations.

![Profile likelihoods, host checks and colour sensitivity](../output/paper1_checks.png)

**Figure 2.** (a) Each time profile is measured relative to its own minimum. (b) Optical temperature profiles. Dotted lines in both panels mark 1 and 3.84. (c) Improvement in fit from adding a positive continuum to held-out host visits and to the early epoch. (d) Colour medians and quartiles for three subtractions. The sample changes with the two-arm signal-to-noise cut.

A host singular-value cutoff of 0.15 gives a seemingly precise low temperature but yields large spurious continuum fits in the pre-event data. At 0.06 the largest held-out gain in $\chi^2$ is 12.49 compared with 152.01 for the early visit. These 11 tests cannot calibrate a rare-event false-alarm probability. In 4000 Gaussian injections through the same forward operator, 57% of the 60,000 K trials have no upper endpoint at $\Delta\chi^2=1$. Those trials test the assumed noise model. They omit unknown spectral features, calibration systematics and selection effects.

**External check.** At MJD 57203.63 the XP-only fit gives 43,400 K (formal 68% range 38,600–49,500 K), considerably hotter than the roughly 19,100 K in Dong et al. Table S3 at 57203.6. That literature entry uses only two observations. The chosen XP transit lacks usable catalogue BP/RP epoch photometry. The next transit has all BP samples masked, and the third has extremely high sample sums. The MJD 57108.91 control also shows a large negative RP residual. These issues require a check of scan-dependent host contamination, epoch flags, and simultaneous UV and optical fits before interpreting a cooling trajectory or a bolometric radius. We do not assign a physical temperature to the early maximum-likelihood grid point.

## 4. A separate comparison of late-time Type IIn emission

We use MJD 58028 and 57031 as reference epochs for SN 2017hcc and SN 2015da, respectively. Neither source has a pre-event Gaia baseline. For SN 2015da, the older template included nine transits inside its fitted interval. We instead compare slopes on a common observer-frame window with separate intercepts and slopes for each passband. We add per-band magnitude scatter until reduced chi-square reaches unity where necessary. The reported errors describe the linear summaries and exclude template uncertainty. Ground data come from [Moran et al. (2023), Table A.1](https://www.aanda.org/articles/aa/pdf/2023/01/aa44565-22.pdf) and [Tartaglia et al. (2020), Tables A.1 and A.2](https://doi.org/10.26093/cds/vizier.36350039).

| Object | G slope | Ground V slope | G visits | V visits |
| --- | ---: | ---: | ---: | ---: |
| SN 2017hcc | 1.007 ± 0.061 | 0.870 ± 0.029 | 10 | 46 |
| SN 2015da | 0.526 ± 0.009 | 0.516 ± 0.008 | 14 | 28 |

Slopes are in mag per 100 d on days 140–680. Sampling differs. For example, SN 2017hcc first contributes a G visit at day 247. The late light curve flattens, so a constant slope is descriptive. On days 240–575 the G slopes are 1.246 and 0.558. Subtracting the full median at phases above 750 d for SN 2017hcc and 1500 d for SN 2015da steepens the wider-window G slopes to 1.288 and 0.588. The ordering persists.

With signal-to-noise greater than three in each arm, median BP−RP changes from 0.56 to 0.90 in SN 2017hcc and from 1.47 to 1.31 in SN 2015da between days 0–110 and 450–680 without subtraction. With full late-median subtraction the SN 2015da shift is only 0.06 mag, and only four late colours remain for SN 2017hcc. Dust, changing line emission and circumstellar interaction remain possible explanations. Broad-band colour alone does not separate them.

## 5. Scope of a Letter

The early transit and flux-density constraints provide a focused Letter. The Type IIn comparison can stand separately if space is limited. A submission should retain the template and passband tests, report the post-peak discrepancy, and withhold claims of a distinct flare, precise explosion date, measured cooling or unique dust signature pending independent validation.

**Data credit.** This work uses ESA Gaia data processed by DPAC and the Gaia DR4 Photpipe calibration file from ESA/Gaia/DPAC/CU5. See the [Gaia acknowledgements](https://www.cosmos.esa.int/web/gaia-users/credits) and the [input provenance record](../data/ground/sources.json). The numerical results and reproducible commands are in the [project guide](../README.md).

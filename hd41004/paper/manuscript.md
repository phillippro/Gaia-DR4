<!-- page 01 | Research article -->

# Blending and orbital signals in Gaia DR4 astrometry of HD 41004 A

> A 91-day scan signal, two proposed planetary periods and a test on 21 close pairs

### Abstract

**Context**  The proposed radial-velocity periods of HD 41004 Ab are 821 and 963 days. Gaia observes the host star A only 0.27 arcsec from B. Their projected separation changes with each scan.

**Aims**  We ask whether the light of B can make the astrometry favour the wrong orbit and when image fitting improves predictions for other close pairs.

**Methods**  We combine velocities from 149 CORALIE spectra with 371 Gaia DR4 detector windows in 42 transits. We withhold 27 observing groups in turn and simulate the observed scans with and without planetary motion. We use ten southern pairs to explore the role of multiple peaks and eleven northern pairs to test a fixed correction rule.

**Results**  The released positions yield a circular periodogram peak at 90.54 days. Two models of the blend alone peak at 90.95 and 90.74 days. Image correction reduces the fitted component at Gaia’s 90.59-day diagnostic peak from 0.959 to 0.115 mas RMS. Without a blend term, the astrometric marginal likelihood conditional on velocities favours 963 days by 31 to 1. Fitting a circular component at 90.59 days in both models gives 1.03 to 1 for 821 days. With an 821-day orbit injected into synthetic blends, one centroid model favours 963 days by over ten to one in 769 of 1,024 trials. Fitting the projected separation reduces this to one trial. The corrected orbital fits to the data differ by only 0.023 mas RMS. Among seven northern systems with both single and multiple peaks, correcting only single-peak visits improves on the released positions for six.

**Conclusions**  The blend can mimic a strong period preference. These observations leave the period of Ab unresolved. Peak flags help identify visits at risk of overcorrection.

### 1   Introduction

Zucker et al. [1] report 963 ± 38 days for HD 41004 Ab. Huang et al. [2] find 821 ± 27 days in an interacting model. Secular dynamics may also constrain the system [3]. Gaia DR4 [4, 5] offers an independent astrometric test, with a complication. At the reference epoch the stellar companion B lies only 0.27 arcsec from A. Its velocity varies by several km/s in just over a day because of its own companion Bb.

The changing scan direction couples the projected separation of the stars to time. This can create spurious periodicities [6]. Gaia already tests the [third scan harmonic](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html) in binary processing. Recent work addresses scene reconstruction [7], close pairs in images [8], planet orbits [9], resolved binaries [10] and period searches that account for scan angle [11]. Sampling alone can give a wrong period [12]. To isolate the effect of the neighbour we hold the scans and noise fixed and change the image model.

Figure 3 shows the Gaia fits and residuals. We use the dominant periodogram peak of A to check the predicted distortion at the observed scan angles. We then ask whether that distortion can favour one of two specific radial-velocity orbits, even if we inject the other one. Finally, we test when an additional image correction helps outside this system.

<!-- page 02 | Observations -->

## 2   Observations and sample definition

### One velocity sample for both periods

The two CORALIE tables of Zucker et al. [1] in the NASA Exoplanet Archive contain 149 entries each. We matched all 149 dates exactly and retained one velocity per star per exposure. The series spans 1,107 days from JD 2451902.77432 to 2453009.77443. It contains 97 integer-JD bins and three gaps longer than 200 days. The first datum precedes a 320-day gap.

Huang et al. [2, Sect. 3.5] report 233 velocities. Their Figure 6a is consistent with 148 component velocities and 85 earlier blended measurements from the same spectra. The first exposure falls outside the plot. The figure alone cannot establish the inputs or weights used in the fit. Appendix C traces the published reductions and tests the effect of replacing one reduction with another. We use the published periods as hypotheses and fit both to the same 149 component measurements.

### Gaia and ground-based astrometry

Gaia DR4 source 4794830231453653888 has a source-environment position. Its [non-single-star flag](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_flags.html) is zero. We fit the released epoch data ourselves. B (4794830231453653891) is flagged for unreliable astrometry and G photometry. The G magnitudes imply a B/A flux ratio of 0.0547, a check with uncertain calibration. We use the catalogue track of B relative to A as a starting point. The offsets at J2017.5 are +104.382 mas east and −252.513 mas north. We propagate them linearly at +3.575 and +12.179 mas/yr. We test alternative tracks in Section 7. The adopted catalogue track uses Gaia data across the mission. The validation tests the orbit fit conditional on this track.

| Data product | Sample used | Role |
|---|---|---|
| CORALIE A and B | 149 matched dates | Orbital phase, drift and contamination |
| Gaia images and positions | 371 CCDs in 42 transits | Image correction and prediction |
| Nearby control stars | 16 training, 8 reserved | Image profiles and validation |
| Gaia RVS | 37 valid velocities | Separate check of a blended tracer |
| SOAR speckle measures | 11 epochs, 2008–2024 | Alternative geometry and common orbit |
| Comparison systems | 2 stars with known orbits | Check the astrometric test |
| Other close pairs | 10 southern and 11 northern | Test where correction helps |

*Table 1. Observational inputs. Each detector window is one CCD observation. The control stars, known orbits and close pairs serve different purposes.*

Matching exact source and transit identifiers gives 86 pairs from 87 image records and 86 astrometric records. Of the 86 matches, 84 have class 0 windows. We require finite timing and parallax factors, a well-centred image and valid sampling. This leaves 655 windows in 74 transits. Gaia’s Astrometric Global Iterative Solution (AGIS) used 371 along-scan (AL) positions. All 42 retained transits carry the blend flag, meaning another source was matched to the same peak. None has the multiple-peak flag. They span 1,852 days.

We use Gaia barycentric dates in TCB and the published CORALIE JDs. For the multi-year signal we neglect sub-day differences in time conventions. The short-period signal of B is fitted to the original CORALIE time system.

### What changes outside the AGIS sample?

The other 32 transits supply 283 windows. One additional unused CCD lies in an accepted transit. All 32 have the blend flag unset and 22 have multiple peaks. A reference fit to the accepted transits predicts these 32 positions with RMS 3.65 mas before correction and 1.18 mas afterwards. This tests extrapolation to other scan geometries. The same transits help check the flux ratio in Section 3. We exclude them from orbital inference.

<!-- page 03 | Image modelling -->

## 3   Measuring the position of A

We model the normalized flux of each window with one star and with two. The second model adds a translated copy of the profile at a fixed flux ratio q = B/A. Both fits adjust the primary location in two coordinates, two width factors, flux scale and background. For each CCD we add the change in fitted along-scan position to the published Gaia measurement. A transit position is the median of those corrected CCD measurements.

$$ y_j=\mathrm{median}_{k\in j}\,[u_k+w_k(\hat{x}_{2,k}-\hat{x}_{1,k})] $$

Here u is the released AL coordinate in mas, w is the AL sample scale and the two fitted positions are in samples. The differential correction retains the Gaia reference frame. The empirical two-star positions alone give a much larger withheld error of 1.259 mas.

![Fig. 1. One AF4 observation near the 85th percentile of absolute projected separation. The circle marks B. Values are percentages of the window flux. Both residual panels use the same linear scale. The observed flux uses a power stretch. Across-scan (AC) and AL samples have different angular sizes.](figures/window.png)

### Calibration away from the target

We ranked nearby, apparently isolated stars by proximity to A in G magnitude and colour. Every third star in the ranked list was reserved before measuring the new image fit. Separate profiles for AF1 and AF2–9 use 10,037 training windows. We align the profiles in AL with the control stars’ Gaia centroids and estimate the AC centre from the intensity peak.

On 4,697 reserved AF2–9 windows the median absolute difference from Gaia falls from 1.387 mas for the analytic profile to 1.189 mas for the empirical profile. The median normalized squared residual falls from 0.001358 to 0.000451. These are checks against Gaia’s centroid convention. They cannot establish the absolute accuracy of an individual CCD.

### How bright is the companion?

In 251 AF2–9 windows from 32 separate target transits, the projected separation exceeds 180 mas in absolute value. The median of the transit flux-ratio estimates is 0.05625, matching the pilot value used here. Resampling the 23 time groups gives a central 95% interval of 0.050–0.070 for this median. These transits differ in scan geometry from the orbit sample.

At the adopted ratio, adding B improves the unweighted squared residual in 318 of 371 windows. Its median falls from 0.000669 to 0.000419. Reversing the AC displacement instead gives 0.000830.

<!-- page 04 | Velocity inference -->

## 4   A period preference that depends on drift

We fit A with one Keplerian reflex velocity, a constant and a linear drift. Positive velocity is receding. The argument of periastron refers to the star. The period P is fixed in turn or has a log-uniform distribution from 500 to 1,600 days. We use a log-uniform semi-amplitude K from 5 to 500 m/s, uniform eccentricity up to 0.95, and uniform phase and argument of periastron. The common Gaussian scatter has a log-flat prior. We use flat priors for linear nuisance coefficients and compare periods only within the same model.

![Fig. 2. The best velocity curves at the two fixed periods almost coincide, even across the unsampled periastron region. The right panel compares marginal likelihoods with identical nuisance priors at each drift width. Positive values favour 963 days. The free-drift limit was evaluated separately.](figures/velocity.png)

| Period | Eccentricity | K (m/s) | Drift (m/s per yr) | RMS (m/s) |
|---|---|---|---|---|
| 821 d | 0.721 | 97.19 | −10.11 | 9.696 |
| 963 d | 0.740 | 98.63 | +0.04 | 9.687 |

*Table 2. Profile fits to the same 149 A measurements. The fitted periastron epochs, JD 2452420.8 and 2452424.8, both lie in the 242-day gap. The table reports local optima.*

### The leverage of the long-term velocity model

With a free drift the difference in log marginal likelihood, 963 minus 821 days, is −0.16. Fixing the drift at zero gives +16.61. Gaussian priors centred on zero with widths of 5 and 10 m/s per year give +1.83 and +0.37. A free period gives a median near 955 days with a central 68% interval of about 776–1,282 days. It admits a much wider family of solutions than the two point hypotheses.

After fitting B’s 1.3283-day signal, its estimated drift is +131 ± 72 m/s per year under a local Gaussian approximation. For assumed system masses of 0.70 and 0.40 solar masses, this corresponds to −75 ± 41 m/s per year on A. This estimate lacks the precision to separate the two slopes in Table 2.

The simultaneous B velocity is also a possible tracer of spectral contamination. A coefficient learnt from the first 103 pairs increases the RMS of eight later same-night differences from 10.87 to 12.37 m/s. We leave A unchanged. Fitting a B term to the entire series gives a log marginal difference of −0.15.

<!-- page 05 | Gaia DR4 fit -->

## 5   Fitting the Gaia DR4 transits

Gaia samples a different direction on the sky at each transit. We project each trial orbit onto those directions. The reference fit has ten terms for position, proper motion, parallax, colour, two sky accelerations and the sine and cosine of three times the scan angle. The full fits add the stellar reflex motion implied by the radial velocities (RVs), averaging over the allowed orbits and refitting the ten terms for each draw.

![Fig. 3. HD 41004 A in 42 Gaia DR4 transits. Panel (a) shows the 821-day fit. The 963-day fit falls within the same symbols. Nearby transits overlap. In (b) we subtract the same reference fit from the data and both models. Bars span the 16th to 84th percentiles of the projected orbit contribution. Panels (c) and (d) show observed minus calculated positions and their RMS. In (d) each group is withheld in turn. The bars about zero show one model predictive standard deviation, including noise. Small horizontal offsets separate the models.](figures/gaia_fit.png)

The two posterior mean fits differ by just 0.023 mas RMS. Their largest difference is 0.069 mas. The corrected positions scatter by 0.214 mas about the reference fit and by 0.200 and 0.205 mas about the two orbital fits. Most of the apparent agreement in panel (a) comes from annual parallax and proper motion.

<!-- page 06 | Prediction -->

## 5.1   Predicting withheld observations

We form 27 groups by placing a boundary at every gap longer than four days. We omit each group, fit the remaining transits and predict the omitted positions. Each transit has equal weight in the RMS. The withheld images determine the positions being tested. No CCD in that group enters the fit used to predict them. The relative track and calibration are fixed throughout.

Two tests answer different questions. The flexible fit fixes eccentricity at 0.74 and selects one of 180 phases on the training data alone. Four linear Thiele–Innes coefficients set the projected ellipse. The velocity-conditioned fit instead draws period, eccentricity, phase, stellar argument and amplitude from the CORALIE model. An isotropic inclination and a uniform node turn each draw into a sky trajectory. Its scale uses a fixed parallax of 25.17 mas. The fitted annual parallax remains free.

![Fig. 4. Left, withheld group RMS before and after image correction. Points below the equality line improve. The right panel shows the overall withheld error on corrected positions. Free fits optimize the ellipse on training scans. RV fits integrate the velocity predictions over orbit orientation.](figures/prediction.png)

### Prediction improves most at the image stage

The empirical correction lowers withheld error from 0.686 to 0.292 mas and improves 22 groups. Giving groups equal weight instead gives 0.694 and 0.312 mas. The analytic differential correction gives 0.622 mas with equal transit weights. The image profile matters even with the same Gaia reference.

At 821 and 963 days the flexible models lower the in-sample RMS from 0.214 to 0.183 and 0.189 mas. Their withheld RMS rises to 0.370 and 0.357 mas. Allowing the velocities to constrain the orbit produces a smaller change in the opposite direction.

| Velocity prediction | Withheld RMS (mas) | Sum of log score gains | Groups improved by score |
|---|---|---|---|
| 821 d | 0.280 | +1.075 | 18 of 27 |
| 963 d | 0.291 | +0.088 | 13 of 27 |
| Free P | 0.292 | −0.262 | 12 of 27 |

*Table 3. All gains compare to the same astrometric reference with no added planetary displacement. The velocity model already contains a companion. Overlapping training sets preclude interpreting the score sum as independent evidence for a planet.*

<!-- page 07 | Blending and acceleration -->

## 5.2   How much can projected separation explain?

A simpler correction needs the relative motion of A and B and the scan directions. Let d be their signed separation projected onto the scan. For a linear relative track, the term proportional to d is indistinguishable from position and proper motion. We replaced the two third-harmonic terms by the third and fifth powers of d. The ten coefficients are fitted afresh in each training set. This retrospective comparison uses the same catalogue track as the image fits.

![Fig. 5. In (a) the correction is the measured position after image fitting minus the released position. The acceleration in (b) is twice the fitted sky quadratic coefficient projected toward B at J2017.5. Bars give one standard error clustered by observing group. Scan only and Separation use released centroids. Images and Both apply the pixel correction with scan harmonics and separation terms, respectively. Panel (c) compares errors on the same omitted groups.](figures/scan_bias.png)

The separation model reduces the withheld RMS from 0.686 to 0.380 mas. The image correction gives 0.292 mas with the original scan terms and 0.294 mas with the separation terms. The extra improvement over separation alone is uneven. Image fitting wins in 13 of 27 groups. Removing one group and repeating the entire validation changes its RMS advantage from 0.088 mas to between 0.021 and 0.155 mas.

Withholding a year at a time gives 0.414 mas with separation alone and 0.299 mas with the primary image fit. Excluding training groups within ten degrees of each test scan, modulo 180 degrees, gives 0.439 and 0.327 mas. At fifteen degrees the sparse coverage hurts both models, giving 1.83 and 1.54 mas.

### Sensitivity of the apparent acceleration

The original scan model on released positions yields −0.884 ± 0.280 mas per year squared toward B. The fitted acceleration points away from B. Separation alone gives −0.079 ± 0.099 and the image fit gives −0.038 ± 0.102. All three estimates use the same transits. A fitted quadratic over five years can contain orbital curvature and calibration error. We use its change as a diagnostic.

<!-- page 08 | Catalogue comparison -->

## 5.3   Why is there a peak near 91 days?

The Gaia DR4 [spurious signal table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_spurious_signal.html) gives a circular periodogram peak at 90.59 days for A. The combined amplitude of the third and fifth scan harmonics is 1.87 mas. Gaia used 56 observations with its own weights. We test the same frequency on the 42 matched transits with equal weights. These samples overlap. Gaia reports a diagnostic frequency here, with no orbital solution for A.

![Fig. 6. Circular motion after removing position, proper motion and parallax. Panel (a) covers the frequency grid. Panel (b) enlarges the shaded range and adds an analytic centroid of a synthetic pair with no planet. The dotted line marks the catalogue period. Panel (c) shows each fitted contribution at that period on the measured scan directions. Offsets in transit number separate the series.](figures/circular.png)

We fit four free coefficients multiplying the sine and cosine of phase projected onto each sky axis. The RMS in Fig. 6 measures the change in the fitted AL positions when adding these terms. We scan 4,000 frequencies from 0.000020 to 0.099995 cycles per day in steps of 0.000025. The velocity constraints play no role here.

The highest peak for the released positions is at 90.54 days. Simulated pairs with no displacement of A beyond the five reference terms give 90.95 and 90.74 days for analytic and empirical centroids (Appendix D). At the catalogue period the fitted component falls from 0.959 to 0.115 mas RMS after image correction. The two synthetic components differ from the released one by 0.124 and 0.100 mas RMS. The maximum stays near 91 days in 26 of 27 group deletions and moves to 1,835 days without group 7. The corrected series peaks at 15.02 days. We assign neither peak to a companion.

The 90.59-day signal is close to four cycles per year. In an exploratory check, 14 of 21 comparison pairs in Sections 6.2–6.3 have catalogue peaks within 0.00054 cycles per day of the HD 41004 peak, one cycle over 1,852 days. This selected sample gives no survey occurrence rate.

<!-- page 09 | Simulated blends -->

## 6   Can the blend alone select 963 days?

Removing the sine and cosine of three times the scan angle leaves eight terms in the reference model. For the released positions, the log marginal ratios for 821 and 963 days are +0.87 and +4.32. Their difference of −3.44 implies a conditional marginal likelihood ratio of about 31 to 1 for 963 days. The withheld RMS also appears to improve, from 0.945 mas without an orbit to 0.799 for 963 days and 0.958 for 821 days. Including the third harmonic leaves 2 to 1. Replacing the harmonic by the separation terms changes the sign and gives only 1.23 to 1 for 821 days.

![Fig. 7. Left, the period comparison on the measured positions. Negative values favour 963 days. The dashed line marks a factor of ten in its favour. Each comparison uses identical nuisance terms at both periods. Right, a separate experiment omitting the planetary displacement. We add the same 1,024 Gaussian noise series to three models of centroid bias. Analytic and Empirical use one-star centroids of a synthetic pair. Corrected adds the empirical two-star minus one-star shift to the analytic centroid.](figures/blend_null.png)

As a separate check, we add the four circular terms at 90.59 days to both eight-term models. We refit them for every orbit draw. The log contrast for 821 minus 963 days becomes +0.030, equivalent to 1.03 to 1. The frequency came from overlapping data, so this comparison tests sensitivity to a shared signal.

### A planet-free image experiment

We generate A alone and A with B at each observed window geometry, using the eight reserved stars to model the images. A follows only proper motion and parallax. B follows the adopted relative track. The change in the one-star centroid gives an artificial displacement. We add noise to these shifts and ask which RV orbit the astrometry would prefer. The RV data still set the candidate waveforms. This is a test of the scanning geometry and centroid model.

Without a blend term the analytic centroid favours 963 days over 821 by a factor above ten in 863 of 1,024 trials. In all 863 it also beats the zero-displacement model by that factor. Noise alone crosses the period threshold four times. The empirical centroid crosses it 1,012 times. Adding the scan terms gives 42 and 304 crossings for the two centroids. With separation terms the counts fall to one and zero.

The simulated bias also predicts the direction of the apparent acceleration in Fig. 5. Its contribution with the third harmonic is −0.843 mas per year squared for analytic centroids and −0.746 for empirical centroids. The observed change, released minus corrected, is −0.846. Agreement on this one projection cannot establish the full time dependence of the bias.

<!-- page 10 | Period errors -->

## 6.1   When the injected planet has the other period

A test without a planetary displacement isolates the blend, but the velocities already show motion. We therefore generate 1,024 orbits at each candidate period. We move A relative to B, simulate the bias and response of the centroids, and ask whether the preferred period follows the injected one. Appendix D describes the image and noise approximations.

![Fig. 8. Fraction of trials choosing the correct or wrong period. Dark segments show a marginal likelihood ratio above ten, with the larger error rates labelled. The dashed mark is 50%. Isolated uses the true projected displacement plus noise. The other three cases use the simulated centroids in Fig. 7. Each bar includes all 1,024 trials. The two sides correspond to different true periods.](figures/blend_signal.png)

With an 821-day input and no blend term, 963 days wins by more than ten to one in 769 analytic and 976 empirical trials. The isolated case gives three such errors. The analytic count falls to 46 with scan harmonics and to one with projected separation. For the 963-day input the uncorrected blend usually reinforces the true period.

With equal numbers at each period the analytic centroid and separation terms give 62.3% correct choices. The corrected centroid with scan harmonics gives 57.7%. A lower prediction error for positions need not imply better period discrimination.

### Why the apparent amplitude changes

At 963 days the model without a blend term assigns 86% of the posterior probability to orbits within 20 degrees of face-on. Its median angular semimajor axis on the released data is 0.832 mas. Excluding those orientations and renormalizing the prior reduces the factor of 31 to 6.0. With the original isotropic prior, the same model on corrected positions gives 0.178 mas. The data reduction changes the inferred amplitude.

<!-- page 11 | External pairs -->

## 6.2   Does the correction transfer to other pairs?

We selected ten southern pairs by catalogue properties before fitting their images. We held the image profiles fixed and converted the catalogue G contrast to a flux ratio for each pair. The same procedure on HD 41004 gives 0.295 mas, close to the 0.292 mas obtained with the target-specific ratio. The primary comparison uses identical scan terms on the released and corrected centroids.

![Fig. 9. External comparison in the catalogue order defined in Appendix E. HD 41004 is shown for reference using its G contrast. Left, prediction errors on a logarithmic scale with each four-day group omitted in turn. Right, the change in fitted acceleration along the direction of the secondary. Crosses show predictions from synthetic blends with analytic one-star centroids. All pairs use their own scan angles, times and catalogue motion.](figures/pair_transfer.png)

### Which results transfer?

These pairs span separations of 241–475 mas and contrasts of 2.06–3.69 mag. Only four of ten show lower withheld RMS after image correction. The median corrected-to-released RMS ratio is 2.29. Only three improve on the separation model. Pair 09 changes from 0.102 to 2.296 mas. All 44 transits have multiple peaks.

The synthetic blends predict the sign of the acceleration change for eight pairs. They miss both sign and magnitude for pairs 01 and 09. Their median absolute error is 0.153 mas per year squared, compared with 0.197 for a prediction of zero. The empirical centroid has a median absolute error of 0.123.

Six pairs have resolved SOAR measurements [15, 16]. Four bracket J2017.5. Substituting linear tracks fitted to those observations preserves the direction of the change in all four. For example, the error for S08 still rises from 0.332 to 1.505 mas. For S09, the catalogue track and the single SOAR position in 2018 differ by only 1.24 mas.

We measure how well the positions follow a smooth local model. A correction can absorb real curvature. Without independent primary orbits we cannot infer the accuracy of dynamical masses.

<!-- page 12 | Multiple peaks -->

## 6.3   Should we use the Gaia peak flags?

Gaia can fit more than one source during [image parameter determination](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3pre/sec_cu3pre_cal/ssec_cu3pre_cal_dipd.html). A shift computed relative to a one-star centroid can overcorrect a measurement that already accounts for a neighbour. A [multiple-peak flag](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) records a different property from a match of two sources to one peak. The flags can coexist. We tried retaining the released position wherever the multiple-peak flag was set.

![Fig. 10. Ratio of withheld prediction errors for each primary relative to its released positions. Values left of the line improve. Each label gives the pair number and the fraction of transits with multiple peaks. A circle inside a square marks equal or nearly equal results. We chose the flag rule after inspecting southern pairs and then applied it unchanged in the north.](figures/peak_test.png)

### A check on new stars

We applied this rule unchanged to 11 northern pairs (Appendix E). Correcting every visit made the RMS worse for all three stars with multiple peaks throughout, by factors of 2.41–12.51. For the one star without multiple peaks the correction reduced the RMS from 0.547 to 0.287 mas.

For all seven stars with a mixture of peak types, the flag rule beat unconditional correction. It improved on the released positions in six, with a median ratio of 0.589 across the seven. All six gains survived deletion of any one group. For pair N03 the RMS rose from 0.260 to 0.331 mas, despite a lower median absolute error.

The largest failure occurs for S01 in the southern sample. Only one of 36 transits has multiple peaks. Keeping the released value for that one transit raises the RMS from 0.911 to 2.325 mas. The flag alone cannot determine which centroid model was used. Appendix E tests alternative choices of visits.

<!-- page 13 | Robustness -->

## 7   Does the period ranking survive calibration?

For a fixed reduction let the score contrast be the summed log predictive density at 821 days minus that at 963 days. A positive value favours the shorter period. This contrast is +0.99 in the primary analysis. The full-data difference in astrometric log marginal likelihood is only +0.42. Even combined with the CORALIE difference of +0.16, the corresponding conditional odds with equal prior weights are about 1.8 to 1.

![Fig. 11. Shading marks the central 95% range of the resampled flux-ratio median. Bars span the results from omitting each calibrator in turn. The right panel uses flexible fits. Trial 1 is 798.2, 1,191 and 821 days for the three stars, respectively. Trial 2 is 936.3, 1,015.4 and 963 days. The first two stars use released centroids. HD 41004 uses the empirical correction.](figures/sensitivity.png)

### What changes the answer?

Changing q from 0.050 to 0.070 moves the score contrast from +1.56 to −0.33. The reference RMS stays near 0.30 mas at both ends. Two flux-ratio transits are within four days of an orbit transit. Excluding both gives q = 0.06125 and a contrast of +0.60. Resampling the 21 remaining groups reverses the ranking in 1,868 of 10,000 draws. This fraction describes calibration sensitivity.

Rebuilding each profile after omitting one of 16 training stars gives reference errors of 0.281–0.317 mas at the adopted ratio. At q = 0.070, ten reductions favour 963 days and six favour 821 days.

Replacing the catalogue track by a line fitted to the SOAR positions from 2013 to 2022 gives +0.55. Omitting the first CCD gives +0.06. Assuming a correlation of 0.5 within time groups gives +0.38. Allowing each period to range over a band of ±40 days gives +0.40. These alternatives test sensitivity. The bands are descriptive and do not reuse published errors as independent priors.

### Can the same procedure recover a stronger orbit?

We selected HD 137510 and HD 136118 from earlier orbital work [13, 14]. We used the historical periods and eccentricities of 0.402 and 0.35, then shifted each period by the ratio of the HD 41004 trials or its reciprocal. Withheld RMS falls from 0.455 to 0.042 mas and from 0.300 to 0.072 mas at the historical periods. Both beat their shifted alternatives.

We repeated the comparison on 32 subsets per star with the target’s group sizes. The historical orbit won all 64 comparisons. Only two of eight reserved low-RUWE controls improved at either target trial period, both by less than 6%. The controls were selected for quiet astrometry. This experiment checks the predictive test on stronger signals and cannot measure a survey false-alarm rate.

<!-- page 14 | Injection experiments -->

## 8   Preserving a signal and identifying its period

We compare each of the 371 measured CCD windows to a perturbed version of itself. We add the difference between shifted and unshifted profiles for one component and normalize the window again. Templates derived from the eight reserved stars generate the shifts. The 16-star calibration recovers them. The original background, noise, window placement and selection remain fixed.

We cannot rerun Gaia’s centroid algorithm. To approximate the change in its anchor, we use the displacement measured by an analytic one-star fit. We then apply the empirical two-star correction and recompute the transit median. Let s be the projected input waveform after removing the ten nuisance terms and r the projected change in the recovered series. The gain along the known waveform is their inner product divided by the input power.

$$ g=\frac{s^\mathsf{T}r}{s^\mathsf{T}s} $$

![Fig. 12. Left, direct pixel perturbations moving A or B separately. Right, the fraction choosing the correct period in equal mixtures of two simulated periods. The ideal case passes the sky displacement unchanged. The proxy includes the measured local image response. The dashed line marks chance performance.](figures/response.png)

### A large gain can accompany a weak prediction

The median gain is 0.968 across 48 A displacements, with a 5th–95th percentile range of 0.949–0.984. Assuming an exactly geometric anchor gives 0.984. Moving B instead gives a median response of 0.031 in A over 24 equal-displacement trials. The B trials measure leakage and make no assumption that B follows Ab’s orbit.

In larger simulations, only 46% and 44% of the raw waveform norm remain after fitting nuisance terms at 821 and 963 days. These fractions depend on the orbital origin. The more useful residual RMS values are 0.057 and 0.060 mas, compared with a fitted per-transit noise scale of 0.245 mas.

We simulate 2,048 series at each period per noise model. We condition on the observed CORALIE velocities, integrate over the unknown orbit and choose the period with larger Gaia marginal likelihood. With the proxy response this is correct in 2,603 of 4,096 Gaussian trials and 2,720 of 4,096 grouped trials. Perfect displacement transfer gives 64.2% and 66.9%. The largest loss of information therefore occurs after a recognizable signal has reached the position series.

<!-- page 15 | Physical checks -->

## 9   Linking the two stars with one binary orbit

### A common source of acceleration

The primary calculation fits a local velocity slope and an independent sky acceleration. We test that approximation with a relative A–B Keplerian, an inner stellar reflex orbit for Ab and a short-period velocity orbit for Bb. The two subsystems have assumed masses of 0.70 and 0.40 solar masses. The mass ratio fixes their opposite velocities and displacements about the binary barycentre. We fit a separate velocity zero point for each component.

The model fits the 149 paired velocities, the corrected AL series and 11 relative positions from the consolidated HRCam archive [15, 16]. We replace the two quadratic sky terms by the predicted orbit and keep the other eight nuisance terms. Relative positions include the reflex displacement of A. We omit the apparent displacement due to Bb and hold the image calibration fixed.

The objective uses scales of 10 and 600 m/s for A and B and 0.25 mas in AL. For each SOAR pair we impose a 2 mas minimum error per direction and use a bivariate Student distribution with four degrees of freedom. We retain the discrepant 2014 point. The archive gives 290.9 mas that year. Detector charge-transfer problems affected two nearby runs [15]. The discrepancy alone cannot identify its origin.

| Trial restrictions | Score at 821 d | Score at 963 d | Difference |
|---|---|---|---|
| Depth ≤ 120 au, e ≤ 0.95 | 324.67 | 331.91 | 7.24 |
| Depth ≤ 300 au, e ≤ 0.95 | 324.67 | 328.48 | 3.81 |
| Depth ≤ 300 au, e ≤ 0.80 | 324.98 | 328.48 | 3.50 |
| Depth ≤ 300 au, e ≤ 0.98 | 324.39 | 328.48 | 4.09 |

*Table 4. Local minima of the same weighted objective. Lower is better. Depth denotes the absolute line-of-sight separation at J2017.5. The expanded search also relaxes the projected velocity bounds. The last row raises the K ceiling from 500 to 800 m/s. These are profile differences with fixed scales.*

### What the restricted minimum hides

At 963 days the 120 au solution reaches both the depth limit and the 600 au binary semimajor-axis limit. The expanded fit moves to a depth of about 266 au, still near the axis limit. At 821 days the fitted K increases from 130 to 523 m/s as the eccentricity ceiling is relaxed, with a change of only 0.59 in the objective. Multiple starts find distinct local solutions.

The common orbit makes the drift physically interpretable. Its sensitivity to the search region precludes using the smaller score to infer the true mass, mutual inclination or long-term stability. A full fit would propagate calibration errors through the pixels and use orbital priors justified independently of the desired period.

<!-- page 16 | Sky projections -->

## 9.1   What the joint fits look like on the sky

A scan constrains a line of possible positions on the tangent plane. For each local solution we subtract the fitted wide orbit of A and the eight linear terms from the corrected observations. The resulting scalar is the component of motion along that scan, plus noise and any remaining modelling error. Plotting the distance to its line preserves that information.

![Fig. 13. Conditional fits to Gaia DR4, CORALIE and SOAR. The upper panels show A’s reflex path about the A–Ab barycentre (cross), with east to the left. Dots mark the model at the Gaia times. Each short grey bar lies on the line allowed by one AL measurement. Its length is arbitrary. The joining segment gives the AL residual at true scale. Bars and dots refer to the solid orbit. The dashed orbit relaxes the line-of-sight limit on A–B and almost coincides with the solid one at 821 days. Below, the same scalar observations are compared with each solid model. The diagonal denotes equality.](figures/gaia_joint.png)

The solid curves correspond to the two restricted minima in Table 4. At 963 days the fitted angular semimajor axis of A falls from 0.344 to 0.181 mas when we expand the search. The Gaia residual RMS barely changes, from 0.201 to 0.203 mas. These curves illustrate the ambiguity of the joint fit. The prediction test in Section 5 averages over the orbital uncertainty under a different model for the long-term motion.

<!-- page 17 | Follow-up and conclusions -->

## 10   Which observations could decide the period?

### Additional velocities

The 37 valid Gaia Radial Velocity Spectrometer (RVS) velocities [17] have a median reported uncertainty of 229 m/s. As a diagnostic, we treat the blended measurement as a tracer of A, with its own offset and slope. At the quoted errors, the log marginal ratios against zero added motion are −0.93 and −0.88 for the two periods. A sensitivity check with a second scan harmonic on the 35 visits with known scan angle also fails to separate them. We exclude these velocities from the primary orbit calculation.

We instead forecast a new series of component-resolved velocities. We draw periods from 781–861 and 923–1,003 days in the free-period CORALIE posterior with equal class frequencies. We remove a new instrument offset and linear drift. Each simulated observation is a measurement of A made independently of the historical spectroscopic calibration.

![Fig. 14. Forecasts for new measurements of A. Each point averages two experiments in which the training and test orbit samples exchange roles. The default assumes independent 10 m/s noise. Other trials change one assumption at a time. Random phase discards the old ephemeris and keeps the new series coherent.](figures/observations.png)

Six measurements through March 2029 give 67.6% correct classifications. At the same precision, six annual measurements through 2032 give 83.5% and six staggered measurements give 83.1%. Twelve visits through 2032 give 95.0%, falling to 90.8% at 20 m/s. These are conditional forecasts for two intervals. They do not account for all periods in the historical posterior or every source of stellar and instrumental noise.

For a six-visit programme we favour retaining the longer baseline. A practical test would obtain simultaneous velocities of both stars, retain the spectra and line-profile diagnostics, and update the phase predictions after each season. An early repeat at a different Bb phase could separate spectral cross-talk from a longer trend. A well-calibrated new separation would also test the wide-orbit extrapolation.

### Conclusions

A synthetic blend at the observed Gaia angles can strongly favour the 963-day orbit even with no input displacement. The projected separation suppresses this effect. The released series and two simulated blends also share a prominent 91-day peak. The two corrected fits differ by 0.023 mas RMS. These data do not warrant a revised orbit or mass.

For HD 41004, modelling the projected separation explains much of the gain in prediction. The full image correction lowers the RMS further but wins only 13 of 27 groups against that simpler model. Restricting the correction to visits without multiple peaks improves on the released positions for six of seven mixed pairs in a separate field sample. A better prediction of positions still requires validation against independent orbits before inferring masses.

<!-- page 18 | Methods appendix -->

## Appendix A   Numerical methods and checks

### A.1   Image model and selection

For AF1 the sample grid is 18 by 6. The later AF windows have 18 by 12 samples. Row 4 lacks AF9, which the target CSV represents with empty padding on 11 transits. The AL scale must lie between 57 and 61 mas per sample. The window sum must exceed 10,000. We require a predicted centre between samples 4 and 13 and a peak within 1.5 samples. The calibrated profiles use smoothed subpixel bins sampled six times per native sample, cubic interpolation and six weighted least-squares updates per window.

Controls lie within five degrees, with G from 7.85 to 8.95 and BP minus RP from 0.81 to 1.38. We select low-RUWE, non-variable sources with clean image flags and inspect the neighbourhood of the 26 highest-ranked eligible stars. Two have additional sources brighter than G = 17 within 10.08 arcsec. We exclude 77 short class-0 records from one training star on rows where their declared geometry requires nine CCDs. One target transit has image gate codes 100 and 103. The central gate numbers are 4 and 7, with flags for multiple gates and a configuration difference. Omitting it gives a score contrast of +0.96.

### A.2   Conditional prediction

For stellar velocity semi-amplitude K, eccentricity e, inclination i and parallax ϖ, the angular semimajor axis is computed with P in seconds, K in m/s and the astronomical unit in metres.

$$ \alpha=\frac{\varpi K P\sqrt{1-e^2}}{2\pi\,\mathrm{au}\,\sin i} $$

The projected sky orbit is sampled along each scan. The node is measured east of north at the receding crossing. For n transits let X denote the nuisance design and C the covariance shape, equal to the identity in the main analysis. The residual precision is

$$ R=C^{-1}-C^{-1}X(X^\mathsf{T}C^{-1}X)^{-1}X^\mathsf{T}C^{-1}. $$

For an AL displacement s and data y, integrating the linear terms with flat priors and a common noise scale with a log-flat prior gives the likelihood ratio

$$ L(s)=\left[\frac{(y-s)^\mathsf{T}R(y-s)}{y^\mathsf{T}Ry}\right]^{-(n-\mathrm{rank}(X))/2}. $$

The marginal ratio averages L over the RV posterior and orientations. A group’s log score gain is the full log marginal ratio minus that for its training set. We check Schur complement deletion against explicit refits. In Fig. 3 each training draw predicts a Student distribution with n minus rank of X degrees of freedom. We combine the conditional variances and the variance of their means using only training weights. For the full fit, panel (b) shows the posterior of R times s with identity covariance.

### A.3   Numerical precision

Independent scrambled Sobol integrations use 131,072 points per fixed period and 524,288 for the free period. Linear RV coefficients are drawn from their conditional Student proposal with the inverse-square K weight appropriate to the log-uniform amplitude prior. The primary AL calculation uses 65,536 orientations including opposite nodes per integration. Calibrator deletions and the resampled ratios in Section 7 use 32,768 orientations. We keep the image profile fixed when resampling the ratios. The two primary score contrasts differ by 0.053. The minimum effective sample size in the primary fixed-period folds exceeds 8,800 per integration.

<!-- page 19 | Validation appendix -->

## Appendix B   What the simulations measure

### B.1   Conditional image response

For each window we approximate the local AL response using paired displacements of ±0.4 mas on each detector axis. We retain the window-level derivatives and recompute each transit median after applying them. We compare that approximation with full image refits for draws of orbital phase and orientation. The median difference in projected RMS for the 48 primary trials is 0.00086 mas. Its 95th percentile is 0.00579 mas.

The direct experiment uses 24 primary trajectories per period. For 12 of these per period, we move the fainter image alone by the same angular displacement. The proxy anchor can respond even to B’s motion. Assuming a perfect geometric anchor changes the median B response from 0.031 to 0.008. Neither value calibrates the Gaia centroid pipeline.

### B.2   Choosing between two periods

In the larger experiment one velocity integration supplies the simulated signals and the other supplies the search templates. The Gaussian trials add independent errors. The grouped trials take residuals of the reference model, adjust them for group leverage and multiply all residuals within each group by the same random sign. These residuals can contain real orbital structure. Simulated signals are added to new noise draws without adding the original measured series again.

| Simulated case | Correct at 821 d | Correct at 963 d | Mean accuracy |
|---|---|---|---|
| Ideal, Gaussian | 1,359 / 2,048 | 1,272 / 2,048 | 64.2% |
| Proxy, Gaussian | 1,350 / 2,048 | 1,253 / 2,048 | 63.5% |
| Ideal, grouped | 1,355 / 2,048 | 1,387 / 2,048 | 66.9% |
| Proxy, grouped | 1,349 / 2,048 | 1,371 / 2,048 | 66.4% |

*Table 5. The decision rule compares the Gaia marginal likelihoods at two fixed periods. The velocity observations inform the orbit distribution within each class. The classification omits the relative RV odds of the two periods.*

Two template sets of 8,192 projected orbits each disagree on the winning period in 1.7–2.6% of the four proxy experiments. The pooled effective size falls below 50 for at least one hypothesis in 226 Gaussian and 213 grouped proxy trials. Repeating the same trials with 65,536 freshly oriented templates per period gives 63.8% and 66.4% accuracy. Individual choices change in about 2% of trials. Effective sizes below 50 persist in 140 and 136 cases. This limits interpretation of large likelihood ratios. The trials estimate performance on these selected scans. They do not measure blind detection completeness.

### B.3   Forecast design

Each observing plan uses coarse La Silla visibility windows with target altitude above 45 degrees and solar altitude below −18 degrees for at least two hours. We compare equal mixtures of Gaussian predictions after projecting out a new polynomial velocity trend. Each class contributes 1,024 trials per split. The dates are illustrative and exclude weather, instrument scheduling and correlated stellar noise.

<!-- page 20 | Spectroscopy appendix -->

## Appendix C   How many independent spectra?

### C.1   Following an exposure across catalogues

Santos et al. [18] published 86 blended CORALIE velocities. The two archive entries under A and B contain the same measurements. Zucker et al. [19, Sect. 3] analysed those 86 spectra and 17 more using two-dimensional cross-correlation (TODCOR). All 103 pairs of dates, velocities and errors match the first 103 pairs in the 2004 tables [1] exactly. The 46 further pairs bring the total to 149 spectra.

The archive labels the Santos times BJD and the Zucker times JD. In chronological order, 51 pairs agree to one second. Every Santos time has one match within 421 seconds and the next candidate is at least 8,494 seconds away. The original papers establish the shared exposures. We use these differences only to check the row mapping.

![Fig. 15. Left, two reported velocities for each of the 85 shared spectra after the long initial gap. Lines connect values from the same exposure. Right, the difference between reductions versus B’s velocity for all 86 exposures. The line is an unweighted fit. Both axes use values extracted from the same spectra.](figures/lineage.png)

The difference tracks B with slope 7.50 m/s per km/s. In turn we withhold each of 49 integer-JD nights and predict the differences. The RMS falls from 35.0 m/s for an offset alone to 10.9 m/s when we add B’s simultaneous velocity. Shared extraction errors may contribute to the correlation.

### C.2   The plotted count and a replacement test

We located the axis ticks of Figure 6a of [2] in the [arXiv version](https://arxiv.org/pdf/2503.17090v1#page=10) and projected the public dates and velocities into its top panel. All 148 Zucker and 85 Santos coordinates within the time limits fall on red markers. Discs of radius 16 pixels around the Zucker coordinates cover 66.3% of the red data pixels. The two series together cover 99.99%. All 233 centres also fall on red markers in the [journal version](https://iopscience.iop.org/article/10.3847/1538-4357/adc444/pdf#page=9). Overlapping markers prevent a unique inversion.

For those 148 exposures the log marginal difference in Section 4, 963 minus 821 days, is −0.12. Replacing the first 85 A values with the blended measurements and allowing their own offset gives −0.31. Adding a linear term in B for those 85 measurements gives −0.41. The corresponding Gaia predictive contrasts favouring 821 days are +0.97, +0.79 and +0.90. We retain one primary measurement per spectrum, the Zucker times, a free drift and a single scatter in each case. These checks cannot reproduce an interacting orbital fit.

<!-- page 21 | Additional methods -->

## Appendix D   How the blend affects the fitted orbit

### D.1   A correction using catalogue positions

Let h be the scan direction and t the time from J2017.5 in years. We project the linearly propagated east and north offsets of B onto the scan direction. Dividing by 200 mas improves numerical conditioning. The separation model adds two coefficients to the eight common terms.

$$ d(t) = (E_0 + v_E t)\sin h + (N_0 + v_N t)\cos h, \qquad x=d/(200\,\mathrm{mas}) $$

$$ b_{\rm sep} = c_3 x^3 + c_5 x^5 $$

For a stationary pair the odd powers give first, third and fifth scan harmonics with phases set by the position angle. A moving pair changes both the phase and amplitude over time. We chose this comparison after inspecting the primary results. For released positions the withheld RMS is 0.750 mas with the cubic alone, 0.388 with a seventh power added to the fifth-order model and 0.388 with the linear speckle track. Holding the direction and separation fixed at J2017.5 gives 0.537. Adding third and fifth harmonics to the eight terms gives 0.959 mas. Including the seventh gives 0.470. The coefficient uncertainties in Fig. 5 use the sum of outer products of group scores with the finite-sample CR1 correction.

### D.2   Forward calculation and scoring

At the actual CCD sample scales and scan angles we put A at its predicted AL location and centre it across scan. For each window we evaluate a profile from the eight reserved stars, clip negative interpolated flux to zero, add B at q = 0.05625 and normalize the total. We subtract the fitted one-star location in the corresponding isolated image. Median shifts within each transit give the simulated bias. Gaia’s original image processing and observation selection are outside this simulation.

We add Gaussian noise with a standard deviation of 0.245 mas or apply the group sign changes in Appendix B. Each trial compares the log marginal ratios of Appendix A at both fixed periods, with zero true displacement in the simulated positions. For z equal to one minus the absolute cosine of inclination, we mix uniform and squared uniform draws equally and weight each by the reciprocal proposal density. This increases sampling near face-on configurations while preserving isotropic orientations. The two RV integrations each contribute 16,384 draws and their opposite nodes.

For the analytic centroid without a blend term, changing the input ratio to 0.050 and 0.070 gives 829 and 885 crossings of the tenfold threshold. Using the observed cross-scan peak gives 827, and the linear speckle track gives 826. With group sign changes at the original settings the count is 836. The two integrations disagree about crossing the threshold in 24 of the 1,024 primary Gaussian trials. These results are conditional on the noise and centroid model.

### D.3   Adding a displacement to A

In Fig. 8 we move A with B held on the linear track. The isolated reference image stays fixed. We estimate the response of each CCD to shifts of ±0.4 mas in each coordinate and apply the local linear response before taking transit medians. Across 12 direct displacements per period spanning the range of simulated angular semimajor axes, the largest RMS discrepancy between approximate and direct responses is 0.034 mas. It occurs at an angular semimajor axis of 2.28 mas. The median RMS discrepancy for each centroid is below 0.0001 mas.

We simulate from one RV integration and fit with the other, using 16,384 orientations and opposite nodes. Splitting the sample gives counts of 773 and 767 for the 769 errors in Section 6.1. We add the same Gaussian noise to each reduction and to both periods. A one-star centroid bias is present even at zero displacement. The image perturbations in Section 8 instead measure the change from an observed baseline, leaving its noise in place.

<!-- page 22 | External sample -->

## Appendix E   Identifying cases of overcorrection

### E.1   Selection before measuring the images

We searched five circles of radius 11 degrees centred at (90, −48), (60, −48), (120, −48), (90, −28) and (90, −68) in right ascension and declination. We required a five-parameter source-environment solution, G of 7.85–8.95 and BP minus RP of 0.65–1.55. Of 52 distinct primaries, we excluded HD 41004, two with other than one neighbour within 2.16 arcsec, 26 outside 150–500 mas and 13 outside a contrast of 1.7–4.2 mag.

We rank by distance from HD 41004 in G, colour, separation and contrast using scales of 0.5 mag, 0.45 mag, 150 mas and 1 mag. We retain at most 12 per hemisphere. We require at least 28 usable transits in at least 18 groups and a full-rank design for each training set. For the SOAR check we match within 5 arcsec at J2000, average the relative vectors by epoch and fit each axis with equal epoch weights. The flux ratio stays fixed.

The northern sample repeats these cuts at the antipodes of the five field centres. We found 41 unique primaries. Two failed the neighbour count, 20 the separation cut and eight the contrast cut. All 11 remaining stars met the sampling requirements, as did all ten in the south. All comparison systems are distinct from the calibration stars and HD 41004.

### E.2   The prediction made before examining the northern fields

We expected the extra shift to increase the error for stars with multiple peaks at every visit. For stars with both types of transit, we expected the rule based on the flag to improve on always correcting the positions. We recorded this after the first six southern results and before querying the northern fields. The plan was internal.

| Fields | Multiple peaks | Stars | All / Gaia | Flag / Gaia | Flag / All |
|---|---|---|---|---|---|
| South | All strata | 10 | 2.287 | 0.837 | 0.325 |
| South | Never | 1 | 0.710 | 0.710 | 1.000 |
| South | Some visits | 6 | 1.052 | 0.688 | 0.603 |
| South | Every visit | 3 | 18.005 | 1.000 | 0.056 |
| North | All strata | 11 | 2.414 | 0.679 | 0.414 |
| North | Never | 1 | 0.523 | 0.523 | 1.000 |
| North | Some visits | 7 | 1.847 | 0.589 | 0.424 |
| North | Every visit | 3 | 2.664 | 1.000 | 0.375 |

*Table 6. Each row counts stars, with no weighting by number of transits. The columns give the median per-star ratios of the withheld RMS when correcting all visits or only visits without multiple peaks, each relative to the released positions. The last column directly compares the two reductions. The target is excluded.*

A star with no multiple peaks receives the same correction with either prescription. A star with multiple peaks at every transit retains the released positions under the flag rule. These equalities follow by construction. Every ratio uses the same third-harmonic reference fit and the same groups within a star. The flags, per-visit errors, quality cuts and source identifiers are in the accompanying tables.

<!-- page 23 | Matched comparisons -->

## E.3   Does it matter which visits we correct?

In each mixed pair, k of n visits have no multiple peaks. We asked whether any choice of k would yield the same benefit. We first selected the k visits with the smallest absolute separation along scan. We then tried random choices, either matching k alone or matching the counts of corrected visits in each of four bins of projected separation. These comparisons followed inspection of the northern results.

| Pair | k / n | Gaia | All | Flag | Closest | Matched | Deletion range |
|---|---|---|---|---|---|---|---|
| S01 | 35 / 36 | 0.811 | 0.911 | 2.325 | 0.896 | 1.277 | 1.03–4.80 |
| S02 | 14 / 41 | 0.839 | 0.466 | 0.184 | 0.633 | 0.855 | 0.18–0.38 |
| S03 | 23 / 62 | 0.843 | 0.391 | 0.359 | 0.742 | 0.950 | 0.39–0.47 |
| S06 | 14 / 82 | 1.467 | 1.440 | 1.168 | 1.284 | 1.498 | 0.77–0.84 |
| S08 | 2 / 75 | 0.332 | 1.629 | 0.192 | 0.599 | 0.430 | 0.56–0.99 |
| S10 | 1 / 61 | 0.321 | 1.109 | 0.282 | 0.282 | 0.449 | 0.85–1.00 |
| N02 | 12 / 58 | 0.502 | 0.579 | 0.296 | 0.534 | 0.531 | 0.50–0.64 |
| N03 | 37 / 67 | 0.260 | 0.480 | 0.331 | 0.354 | 0.423 | 0.60–1.42 |
| N05 | 3 / 54 | 0.222 | 0.243 | 0.151 | 0.243 | 0.273 | 0.49–0.82 |
| N08 | 3 / 85 | 0.247 | 0.881 | 0.131 | 0.452 | 0.443 | 0.44–0.93 |
| N09 | 31 / 90 | 0.317 | 0.235 | 0.100 | 0.193 | 0.297 | 0.25–0.34 |
| N10 | 2 / 88 | 0.266 | 1.218 | 0.196 | 0.985 | 0.366 | 0.72–0.93 |
| N11 | 11 / 75 | 0.364 | 1.764 | 0.163 | 0.907 | 0.619 | 0.41–0.56 |

*Table 7. Withheld RMS in mas for mixed pairs. Gaia uses released positions. All corrects every visit. Flag corrects only visits without multiple peaks. Closest uses the k smallest absolute projected separations. Matched gives the median for choices matched in four bins. The last column is the range of the dimensionless Flag / Gaia ratio after deleting one group and refitting every prediction. Pair numbers follow Fig. 10.*

We divide the ordered absolute separations into four nearly equal groups. We enumerate the permitted choices if there are at most 4,096. Otherwise we draw 4,096 assignments uniformly, with replacement between assignments. Each keeps the same number of corrections in each bin. The flags and measurement quality can be correlated even within a bin, so the comparison does not supply a randomization probability.

The flag rule beats both the closest visits and the median of matched choices for every mixed northern star. Its median error ratio to these two alternatives is 0.518 and 0.535, respectively. All six improvements over released positions survive deleting any one group and refitting. N03 improves on the release only when group 28 is deleted. We retain that group and the resulting failure.

For the six exploratory southern pairs the rule beats the closest visits in four, ties once and loses once. The southern exception S01 also fares worse than typical matched choices. Only one star in each hemisphere has no multiple peaks throughout, as for HD 41004. The seven mixed northern pairs provide little information about the frequency of success in that regime.

<!-- page 24 | Data and literature -->

## Data, code and references

### Availability and attribution

The analysis uses public Gaia DR4 observations, including epoch images, epoch astrometry and single-lined epoch RVS parameters, retrieved on 24 December 2026. The [Gaia archive data model](https://gea.esac.esa.int/archive/documentation/GDR4/) defines the arrays and timing. The primary and secondary CORALIE series come from the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/HD%2041004%20B). The HRCam compilation provides the relative positions of WDS 05598−4814 (HDS 814, HIP 28393) and the external comparisons.

The accompanying analysis includes the queries, source identifiers, file checksums, selection rules, transit table, fitting scripts, simulation seeds and figure code. It extends the [HD 41004 project](https://github.com/phillippro/Gaia-DR4/tree/main/hd41004). The pilot informed the model choices. Grouped validation is retrospective. The spectroscopy comparison uses six archive tables. We omit the source article rasters from the accompanying files. The new tables and code are local research materials pending archival release.

### Acknowledgements

We credit ESA/Gaia/DPAC for observations and processing. National institutions, particularly the participants in the Gaia Multilateral Agreement, fund DPAC. We acknowledge the NASA Exoplanet Archive, operated by Caltech for NASA under the Exoplanet Exploration Program, and the observers and teams who produced the CORALIE and SOAR data.

### Drafting and analysis tools

OpenAI Codex (GPT-6) assisted with source searches, retrieval, analysis design, programming, numerical checks, plotting code and drafting. The figures are computer plots of the cited measurements and model calculations. This working version awaits independent scientific review and author approval.

### References

[1] [Zucker, S., et al. 2004, A&A, 426, 695. The HD 41004 planetary system.](https://doi.org/10.1051/0004-6361:20040384)

[2] [Huang, X., et al. 2025, ApJ, 984, 82. CHES III, Table 2 and Sect. 3.5.](https://doi.org/10.3847/1538-4357/adc444)

[3] [Qin, Z., Liu, S.-F., Ma, B., & Feng, F. 2025, ApJL, 988, L37. Secular dynamics of HD 41004.](https://doi.org/10.3847/2041-8213/adea69)

[4] [Gaia Collaboration 2016, A&A, 595, A1. The Gaia mission.](https://doi.org/10.1051/0004-6361/201629272)

[5] [Gaia Collaboration 2026, arXiv:2612.06191. Gaia DR4 content and properties.](https://arxiv.org/abs/2612.06191)

[6] [Holl, B., et al. 2023, A&A, 674, A25. Gaia scan-angle signals and spurious periods.](https://doi.org/10.1051/0004-6361/202245353)

[7] [Shahaf, S., et al. 2026, arXiv:2611.21510. Dynamical scene reconstruction.](https://arxiv.org/abs/2611.21510)

[8] [Marquart, T. 2026, arXiv:2612.32202. Close pairs in Gaia DR4 epoch images.](https://arxiv.org/abs/2612.32202)

[9] [Sahlmann, J., et al. 2026, arXiv:2612.02820. Gaia DR4 astrometric orbit determination.](https://arxiv.org/abs/2612.02820)

[10] [Dsilva, K., et al. 2026, arXiv:2612.05719. Gaia DR4 astrometry of resolved pairs.](https://arxiv.org/abs/2612.05719)

[11] [Binnenfeld, A., et al. 2026, arXiv:2611.08282. Mitigating scan-induced systematics.](https://arxiv.org/abs/2611.08282)

[12] [Ramirez Delgado, V., et al. 2026, arXiv:2612.27324. Aliases in Gaia DR4 astrometry.](https://arxiv.org/abs/2612.27324)

[13] [Endl, M., et al. 2004, ApJ, 611, 1121. A companion to HD 137510.](https://doi.org/10.1086/422310)

[14] [Martioli, E., et al. 2010, ApJ, 708, 625. Astrometry and velocities of HD 136118.](https://doi.org/10.1088/0004-637X/708/1/625)

[15] [Tokovinin, A., et al. 2026, AJ, 172, 8. Speckle interferometry at SOAR in 2024 and 2025.](https://doi.org/10.3847/1538-3881/ae6cf5)

[16] [Tokovinin, A. 2026. SOAR HRCam compilation, alldata.tar.gz, datdouble.txt.](https://www.ctio.noirlab.edu/~atokovin/speckle/)

[17] [Blomme, R., et al. 2026, arXiv:2612.04042. Gaia epoch spectra and radial velocities.](https://arxiv.org/abs/2612.04042)

[18] [Santos, N. C., et al. 2002, A&A, 392, 215. Blended velocities of HD 41004.](https://doi.org/10.1051/0004-6361:20020876)

[19] [Zucker, S., et al. 2003, A&A, 404, 775. Multi-order TODCOR analysis of HD 41004.](https://doi.org/10.1051/0004-6361:20030499)

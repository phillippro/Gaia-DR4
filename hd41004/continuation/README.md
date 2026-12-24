# HD 41004 · A shared binary orbit and a 963-day recovery test

23 December 2026 · [Project index](../README.md) · [Fit summary](results/fit.json) · [Simulation summary](results/forecast.tsv)

**Update of 24 December 2026.** The companion directory `../paper/` now contains the Gaia DR4 detector data analysis, a cross-match of the CORALIE reductions and a draft article. The results below describe the 23 December inputs and simulations.

[Follow-up analysis](FOLLOWUP.md) covers the archival checks, Hipparcos and Gaia EDR3 motion, image simulations, dynamical tests and an observing plan. The original nine-epoch results below are preserved for comparison.

**The available observations leave the 963-day amplitude and phase ambiguous.** Two fits put periastron 136 days apart, both inside the same gap in the primary velocities. Their weighted χ² values differ by only 1.30. The synthetic images preserve most of the primary's motion under the assumed calibration. The data still do not justify a new companion mass or exclusion.

![Two fixed-period velocity curves diverge in a gap, two relative separations have large residuals, and simulated leakage increases with B/A.](results/comparison.png)

## Observational fits

[The shared orbit model](binary.py) fits A and B velocities and nine measurements of B relative to A. The satellite images and epoch astrometry used in the [archived pilot](../HD41004-Gaia-DR4/README.md) were unavailable for this run. There is no measured Gaia along-scan likelihood here.

| Local solution | A period (d) | A eccentricity | A semi-amplitude (m/s) | A RMS (m/s) | A phase at J2017.5 | Weighted χ² |
|---|---:|---:|---:|---:|---:|---:|
| Fixed, high eccentricity | 963 | 0.946 | 500.0 | 9.97 | 0.570 | 343.43 |
| Fixed, moderate eccentricity | 963 | 0.450 | 64.8 | 10.27 | 0.712 | 344.73 |
| Free period | 1448.9 | 0.950 | 471.9 | 9.74 | 0.713 | 292.17 |

- The gap extends from JD 2452379.562 to 2452621.792. The fixed fits predict periastron near JD 2452572.80 and 2452436.53. The high-eccentricity fit reaches the 500 m/s search ceiling. Both fixed fits reach the 600 au outer semimajor-axis ceiling. Their implied RV zero-point differences exceed 3 km/s in magnitude. These boundary solutions illustrate degeneracy.
- The two fixed fits overpredict separation at 1991.25 by 4.9–5.3 quoted standard deviations and at 2014.77 by 5.9–6.0. All nine rows remain in the fit. The [residual table](results/relative_residuals.tsv) reports model minus measurement for the lowest-score fixed and free fits. Check original observing dates, scale calibration and uncertainties for these epochs before revising or excluding them.
- The free-period fit reaches its eccentricity ceiling. Its outer pericentre of 2.23 au is smaller than the inner relative apocentre of 4.34 au. This radial overlap calls the hierarchical approximation into question. It does not prove geometric intersection or dynamical instability. About 44.5 of the 51.3 improvement in χ² comes from the relative positions. Do not infer a revised period from that minimum.
- B's fitted short period is 1.32820 d with an RV semi-amplitude near 6.19 km/s. B residual RMS is about 539 m/s. Its independent position on the sky is unavailable at the scan epochs.

### Sensitivity to assumptions

Each row changes one assumption. Values are the best converged local fits found for that row. Compare the two periods within a row only. Changing weights changes the objective.

| Change | Fixed A semi-amplitude (m/s) | Fixed phase | Free period (d) | Fixed / free χ² |
|---|---:|---:|---:|---:|
| Cap A eccentricity at 0.80 | 64.8 | 0.712 | 1449.7 | 344.73 / 294.90 |
| Add 1.5 mas in quadrature to both relative coordinates | 71.5 | 0.711 | 1460.4 | 271.73 / 242.68 |
| Use 0.85 solar masses for the A system | 64.3 | 0.715 | 1448.3 | 341.68 / 291.37 |
| Penalize the A–B zero-point difference with a 500 m/s Gaussian scale | 500.0 | 0.569 | 1443.0 | 344.93 / 294.64 |

The [fixed](results/fixed.tsv), [free](results/free.tsv) and [sensitivity](results/sensitivity.tsv) tables retain repeated minima and failed starts. Convergence was reached in 16/16 fixed, 11/14 free and 42/49 sensitivity attempts, including a retry. The free fit with the extra error floor converged in only 2/7 attempts. These are multi-start least-squares diagnostics. No prior weights or posterior probabilities attach to the branches.

### Model and conventions

The outer orbit propagates a bound Cartesian B−A state at J2017.5 by Kepler's equation. The same relative velocity supplies opposite, mass-weighted stellar RVs. A stellar reflex Keplerian for Ab enters both A velocities and B−A positions with the appropriate sign. A second reflex Keplerian for Bb enters B velocities. The model omits Bb's sky displacement, secular interactions and light-time corrections. It fixes the two subsystem masses at 0.70 and 0.40 solar masses and the scale parallax at 25.17 mas for the main runs. These choices follow the pilot and the approximate system parameters discussed by [Qin et al.](https://arxiv.org/abs/2507.10653).

Positive RV is receding. Position angles and nodes run east from north. Phase is mean anomaly in cycles since periastron. Stored mean anomalies are in radians at JD 2452500 for A and JD 2452250 for B. The stellar arguments of periastron and node angles are in radians modulo 2π. A’s search covers 500–1600 d, eccentricity 0.001–0.95, 5–500 m/s and |cos i| ≤ 0.985. The outer line-of-sight coordinate is bounded by ±120 au. All search bounds are in Joint.fit.

Each component has its own profiled velocity offset. There is no independent RV trend. The recorded drift is a straight-line summary of the fitted outer contribution at A epochs. The constant 10 and 600 m/s weights are working scales. The archive supplies no verified per-epoch TODCOR errors here. The fit treats components and epochs as independent despite shared spectra. It uses separate separation and wrapped position-angle residuals divided by their tabulated errors. Under the extra floor, the angular error contribution is 1.5 mas divided by the measured separation in mas.

## Forecast from synthetic images

The [forecast](forecast.py) injects a 0.20 mas stellar semimajor axis into A or B separately. The table uses matched analytic point-spread functions (PSFs). Gain is the signed apparent signal in the fitted A centroid divided by the injected amplitude at known phase. The A phase error comes from a separate positive-amplitude fit with phase free. Phase errors describe noiseless paired images only.

| B/A light ratio | Median A gain | Median B leakage into A | Largest A phase error (d) | Median null 95% endpoint, independent / grouped (mas) |
|---|---:|---:|---:|---:|
| 0.035 | 98.58% | 1.42% | 0.28 | 0.142 / 0.164 |
| 0.05625 | 97.37% | 2.63% | 0.44 | 0.144 / 0.166 |
| 0.075 | 96.21% | 3.78% | 0.55 | 0.145 / 0.168 |

At B/A = 0.05625 the median recovered amplitude from A is 0.195 mas. Moving only B produces about 0.0053 mas in A at the injected phase. With the wider generating PSF the median gain changes to 97.40%. [All 144 trials](results/injections.tsv) cover 12 mean anomalies, two injected components, three flux ratios and two PSFs. The [forecast manifest](results/forecast.json) records the geometry and cadence.

1. Use the first converged 963-day solution in score order with A eccentricity below 0.8 and disjoint radial ranges for the outer geometry. This selects the moderate branch for illustration. Inject the pilot template independently at 963 d, eccentricity 0.74, stellar ω = 97°, cos i = 0.4 and node = 1.1 rad. Phase runs from 0 through 11/12 at JD 2452500. A B injection tests contamination at the same period.
2. Predict one 18 × 12 window per visit, with sample scales 58.9 and 176.8 mas. Use the [analytic image model](../HD41004_Image_Fit/twoD.py) with fixed core widths of 0.67 and 0.76 samples, or generate with 0.69 and 0.78 and recover at nominal widths. Refit both sources with shared translation, total scale and background for each baseline and perturbed image. Hold the predicted separation and light ratio fixed during the fit. There is no empirical PSF, photon realization or Gaia detection and window selection in this simulation.
3. Difference the paired fitted A centroids. Refit the outer orbit to first order using all six state derivatives, weighted RV and relative-position constraints, two sky offsets, two proper motions, parallax and third scan harmonics. Inner elements stay fixed in this projection. Perturbations can extend beyond the reference solution's search bounds. This local response approximation does not propagate the full outer-orbit uncertainty. Search 720 phases and refine the best phase continuously.
4. For a unit template s and paired response y, let Q be the along-scan block of the joint residual projector. Gain is (sᵀQy)/(0.20 sᵀQs). For a blank signal at known phase, the median one-sided 95% upper endpoint for A is 1.645 √(wᵀCw) / (gain × wᵀs), with w = Qs. C assumes 0.27 mas per visit, either independent or correlated at 0.5 within each of 50 groups separated by gaps over four days. Only the along-scan noise varies. The endpoint assumes local linearity of the response and fixed orbit shape, orientation and noise. It is a sensitivity forecast. There is no measured Gaia upper bound or blind-search completeness estimate.

## Inputs and reproduction

| Local input | Selection and units |
|---|---|
| HD41004_COR04.dat | All 149 A rows in m/s. Local attribution to [Zucker et al. 2004, Table 2](https://doi.org/10.26093/cds/vizier.34260695). |
| bkp/HD41004AB_COR04.dat | Earlier 103 A/B pairs in km/s, identified by the local plotting notes with [Zucker et al. 2003](https://vizier.cds.unistra.fr/cgi-bin/VizieR?-source=34040775). Convert to m/s. All 103 A epochs and velocities duplicate the larger table exactly. Keep only B here. |
| HD41004_SOAR.rel2 | All nine relative epochs, separation and error in mas, PA and error in degrees. Heterogeneous local compilation including a 1991 epoch. Original row-level provenance needs verification. |
| HD41004_gost.csv | Of 163 predicted visits use 75 before J2019.5. Barycentric JD in TCB, scan angles in radians and dimensionless along-scan parallax factors. No claim of a match to the pilot's accepted transits. |

The velocities span December 2000 to January 2004, all in CORALIE98 according to the [ESO instrument history](https://www.eso.org/sci/publications/announcements/sciann17815.html). CORALIE07 and CORALIE14 contribute zero rows. The loader stops on later epochs. It excludes other reductions of the blended spectra. Use the local BJD labels as stored, without assuming a verified time-scale conversion from published JD. The local tables were not checked against fresh archive downloads. SHA-256 hashes are in the [fit manifest](results/fit.json) and forecast manifest. Raw inputs remain outside the repository.

Run from this directory. The default input location is the sibling workspace at `../../../../dwarfs/data/combined/HD41004`. Set `HD41004_DATA` to a different snapshot root if needed. Python 3.9.7, NumPy 1.26.4, SciPy 1.13.1 and Matplotlib 3.4.3 were used. The [runner](run.sh) writes a separate directory and runs the tests. To inspect the saved outputs and run the physics tests without the input folder, use the unittest command alone. The local-input test will skip.

```sh
PYTHON=/opt/anaconda3/bin/python3 sh run.sh work/reproduction
python3 -m unittest -v test_continuation
diff -qr results work/reproduction
```

On 23 December the fresh run passed all nine tests and reproduced all nine result files byte for byte, including the comparison figure. This verifies repeatability in the recorded environment. The two anomalous separations and the calibration of the simulated response remain open scientific questions.

The [archival checks](FOLLOWUP.md) identify a different 1991 uncertainty and a persistent discrepancy in 2014. The next Gaia step is to ingest the target's epoch images, astrometry and independent PSF controls for Gaia source `4794830231453653888` using the [original input notes](../HD41004_Empirical_PSF/README.txt). Compare both 963-day branches against actual scan residuals and repeat the component injections with real windows before attempting any mass inference. Gaia acknowledgements and archive references are in the [pilot documentation](../HD41004-Gaia-DR4/README.md).

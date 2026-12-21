HD 41004 A • Gaia DR4 image test • 18 December 2026
ESA/Gaia/DPAC data. Source 4794830231453653888.
https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+4794830231453653888&RETRIEVAL_TYPE=EPOCH_IMAGE&LINKING_PARAMETER=SOURCE_ID&FORMAT=csv
https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID=4794830231453653888&RELEASE=Gaia%20DR4&FORMAT=csv
catalog.csv comes from ESA TAP gaiadr4.gaia_source cone (89.95687,-48.23969), radius 0.004 degrees.
https://arxiv.org/abs/2507.10653
https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_image.html

Run in this directory using Python 3, NumPy, SciPy and Matplotlib.
export OPENBLAS_NUM_THREADS=1
python run.py > summary.txt
python twoD.py > stats2D.txt
python sensitivity.py > flux.txt
python figure.py

Primary test
87 image rows, 86 transit IDs in common. Only class 0, finite complete AF windows, with epoch times, a central predicted primary, valid scale, total >10,000 electrons and peak near the primary are used (analysis.py). SM excluded. The primary matched comparison uses only used_by_agis_al CCDs. One class 1 transit drops out of the original 43. 371 windows across 42 transits remain. Two pairs are nearly simultaneous. All observations within 4 days are held out together for prediction. Transit medians receive equal weight. This differs slightly from the earlier 43-transit pilot.

twoD.py fits normalized 18 x 6 or 18 x 12 windows. Pixel-integrated separable Gaussian mixtures approximate the Gaia PSF. Both sources share the same shape. Primary centroid, two widths, amplitude and background vary by CCD. The relative vector in mas is (104.382 + 3.575 t, -252.513 + 12.179 t), t in years from 2017.5, from the environment positions and motions. This assumes common parallax and linear relative motion. The secondary solution is unreliable. B/A = 0.054 is a fixed approximate G-band ratio. See flux.txt for sensitivity. No orbital phase or 963-day information enters the image model. Fit uses iterative approximate count weighting. Reported image loss is unweighted sum of squared residuals per normalized window. The AC-flipped test reverses the AC offset. results.npz contains AF2–9 examples and fits, CCD losses, period scan P and residuals R0/R1 in mas. Plotted example is transit 102403706131080548, AF2. The residual pattern near the core illustrates PSF mismatch.

stats2D.txt rows in order match matched2D.csv after colour
Gaia published centroids, one-star image centroids, two-star image centroids, Gaia plus two-star minus one-star centroid per CCD, and AC-flipped two-star image centroids. The differential correction assumes cancellation of common calibration errors. It does not reproduce the ESA image processing. sample_pos_al geometry uses nominal mid-window AC and approximate AC scale. No official colour, gate, field, time or CCD-specific PSF calibration. Primary and secondary are constrained, not independently measured. No mass inference is justified.

Output columns
rms0, rms1 = in-sample RMS without and with the orbit (mas)
cv0, cv1 = pooled held-out RMS when leaving out each of 27 time groups, refitting phase and all linear parameters on training data only. Image assumptions are held fixed.
bestP = minimum RMS period on the 400 to 1600 day grid (5 day step)
fraction = proportion of grid trials matching or beating the separate 963-day fit. This is not a false alarm probability.
Baseline includes position, proper motion, parallax, colour, constant sky acceleration and third scan-angle harmonics. Four Thiele-Innes coefficients are free at e=0.74, searching 180 phases. No RV constraints. See orbit.py. The best grid period can lie at the boundary. The fixed period is evaluated separately. The fitted scale is the largest singular value of the Thiele-Innes matrix.
flux.txt rows use B/A = 0.035, 0.045, 0.054, 0.065 and 0.075. First block includes harmonics, second omits them. Alpha refers to first block. sensitivity.csv contains grid RMS.
summary.txt gives auxiliary collapsed AL fits in matched.csv column order, then without harmonics, then all 74 usable transits including rejected samples for diagnostics only.

Conclusion
2D median window loss falls from 0.001765 to 0.001245. The differential correction yields a local 965-day minimum but at 963 days worsens held-out error from 0.622 to 0.710 mas. The inferred unconstrained 1.67 mas scale is unstable. Treat this as inconclusive. A better test needs a calibrated PSF from matched control stars, a binary trajectory, RV constraints and image-level injections.

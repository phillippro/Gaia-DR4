# Pixel tests and negative controls

Exploratory design written before computing Fourier phases or fitting the detector regressions. The existing eight cases have been used for geometric and clipping-code checks. The field sample and its central trend are known.

## Samples and scales

The image subsample consists of the 24 smallest values of a fixed hash of source identifier within each of six field bins below G = 6. The boundaries are 2.81, 3.31, 3.81, 4 and 5. There are 64 controls with at least 20% Gate 4 among the 92 usable field stars at 6 ≤ G < 9. Eight published cases are additional examples. Use all available accepted Gate 4 arrays with the correct shape and IDs. Keep AF1 separate when exposure and binning matter. Inspect clipping levels on actual images before choosing any threshold.

## A signed quantity from pixels alone

Treat the 18 along-scan samples as a profile after summing over across-scan columns. For k = 1,2 evaluate F_k = ∑ p_j exp(2πikj/18). Define D = (18/4π) arg(F_2 F_1*²), the difference in pixels between two phase centers modulo 9. This cancels an additive flat background, flux rescaling and an ideal translation. Reflection reverses its sign. A wide symmetric profile with a sign flip in the second harmonic can give a spurious half-cycle. Report the modulus and test a restricted sample. Truncation at the window edge, the pixel grid and inclined images are real limitations. D does not use the published centroid. Its scale is not an estimate of the Gaia zero point.

## Matched and perturbed images

Compare actual D and the response to a numerical cap on pixel signals in otherwise unsaturated Gate 4 windows. Quantify both the shift of the first harmonic center and the change in D on the same images. The artificial cap is a sensitivity check only. The DPAC pipeline fits masked two-dimensional profiles, not a clipped moment. Inspect the expectation with detector fixed, compare both fields, and check whether an independent map of detector characteristics or its brightness response predicts the real astrometric error. Keep symmetric width, core area and color as possible confounders. Check sensitivity to alternative measures, to backgrounds used when artificially scaling the data, and to stellar contamination. If the direction or shape does not agree, retain that result. Only a full model of the instrument and its reduction can attribute the absolute mean.

## Reading the tests

Use separate units for positions (microarcseconds), phase differences (pixels), and synthetic perturbations (pixels). Report comparisons on stars or detector pairs rather than treating all the individual pixels as independent. Split predictions by star. Check for an unresolved two-component signal using the released peak flags, with no presumption that one detected peak is a genuinely single star. The symmetric reflected-image control must reverse signed shifts and preserve even diagnostics. Vary the signal within the same observations to separate luminosity from sky motion in the sensitivity experiment.

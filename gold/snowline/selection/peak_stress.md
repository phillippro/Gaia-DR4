# A sensitivity check on nominal peak strength

This follow-up was specified after inspecting the original fixed-margin tests, the number of stars in each nearby group and the simulated high-to-low period ratios. The nearby log-flat twofold model overpredicted the observed period shift. There are at least three reasons that a narrow reference model could fail even if some planets favour the snow line.

1. The width in log radius can differ from 0.075 dex.
2. Eccentricity influences astrometric selection. It need not be uniform across mass or mass ratio.
3. Luminous stellar companions can pass the dark-companion cut and dilute the period trend.

We check these possibilities on **the same detections and injections**. They provide alternative interpretations of the earlier experiments. We attach no new discovery criterion to choosing among them.

## Model and designs

Use the [conditional period analysis](protocol.md#checks-on-what-is-held-fixed) for the original 461 hosts and its [nearby counterpart](volume_protocol.md) for the 448 detections among 339,385 eligible sources. Both fix the three stellar counts and nine fitted-period counts in each of two strata. For the original candidates these strata divide each stellar group by sensitivity. For the counted sample they divide by measured distance at 100 pc. The simulations use three disjoint groups of orbital draws in order for training, calibration and testing. Host stars and measured transits recur across groups.

In each case make a separate analysis of synthetic noise and measured residuals. Weight the selected true 2–50 Jupiter-mass injections by one of the following eccentricity laws at fixed log-flat mass.

- Uniform up to 0.9, as in the main test.
- The two-component distribution matching mean eccentricity by mass in [Gilbert et al.](https://arxiv.org/pdf/2612.37650) Table 3.
- The same construction matching mean eccentricity by mass ratio in Table 4.

The two mixtures are described in [gilbert.md](gilbert.md). These sensitivity laws use the published means, with no access to the complete posterior. Apply the weights before imposing a period law. Leave the near-twin orbits unchanged. Estimate the selected period probabilities for each component separately with a half effective count per bin.

For the original stars, use zero, 10%, 30% or 50% twins **among detections** in every mass and sensitivity cell, as in the joint test. For the counted population let 0, 0.1% or 0.5% **of eligible stars** have a near-twin with the adopted period, mass ratio and flux laws. In each simulation fold, multiply this fraction by the model number of selected twins if all stars had one. Divide by the observed number selected in that stellar and distance cell. This gives the assumed detected share for the conditional test, which already fixes that count. The conversion assumes the remaining detections can be supplied by the dark component. Check that every share is between zero and one. These are scenarios, without a prior on contamination. No inference about the frequency of twins follows. The two definitions of twin fraction have different denominators.

Use all the twin scenarios with uniform eccentricities. Repeat the two Gilbert prescriptions with zero contamination and with 30% of the original detections or 0.5% of eligible nearby stars. Use the same fixed mixture prescription for all competing models within a comparison.

## Statistics

1. Predict the high-to-low ratio of the smoothed log-period modes, using all injections in each design. Repeat draws of detected catalogues at the six measured group counts on a log-flat background. Give the central 95% range and the count at or below the observed ratio. This check uses the entire period histogram and the same fast mode approximation for the data and simulations.
2. With both margins fixed, refit the full 4,036-template library for each alternative mixture. Compare the best likelihood with the best template forced to have radius 2.7 times stellar mass in au and a specified peak height and width. Profile the four smooth backgrounds. Also check the no-peak family. Use the same likelihood on each simulated survey, calibrate separately at each point under all four backgrounds, and save the largest false rejection rate across independent validation draws. Report the largest validation tail across backgrounds with a one-count correction. A cutoff crossing can be unreliable if this calibration transfers poorly. The fixed-margin and mode tests use different information and can disagree.

Test twofold and fivefold enhancements at widths 0.045, 0.075 and 0.12 dex in log radius. Each setting uses 2,048 independent mock catalogues per role and input background, with shared random numbers for corresponding changes in the assumed mixture. Reference models with zero contamination and uniform eccentricity must reproduce the original likelihood losses and mode predictions before interpretation. The test presumes the specified contamination and eccentricity models are known. An unknown mass-dependent mixture, uncertain external screening, errors on the selected population and finite sampling of the selection function remain limitations.

# Connecting the Gilbert et al. electronic tables to the mass test

We recovered the three machine-readable tables from the [arXiv source package](https://arxiv.org/src/2612.37650) for [Gilbert, Howard, Handley & Giacalone (2026)](https://arxiv.org/pdf/2612.37650). The corresponding paper tables are 3, 4 and 8. The [earlier eccentricity analysis](../eccentricity/README.md) could use only the ten printed Table 8 examples. This update checks all ten and uses the full electronic list of classifications and the published conditional summaries. Individual joint orbit samples from that study are not in the source archive.

## Design and provenance

This is a follow-up analysis. Before specifying it we knew the main catalogue trends, counts by type, the number of matching OpenOrbit IDs, the ranges of the conditional means and the limited high-mass coverage of the classified systems. We had also seen preliminary injection results. We use these checks to assess sensitivity and do not claim an independent validation of a population model.

The input directory contains numerical fields used here and a manifest of the three original members. To reconstruct them, download the source archive to a fresh directory, then use the optional command in [the reproduction guide](REPRODUCE.md). The script reads three named data files directly after verifying each member digest. Gaia identifiers remain integers. The article, figures and source code are not part of this delivery.

## Matched systems

Gilbert et al. assigned classes using the fraction of joint mass and eccentricity samples in specified boxes. Preserve their G and S labels exactly. They identify 126 giant and 126 super-giant candidates, a selected fraction of 1,800 GOLD systems. A single posterior mode is insufficient to reproduce these labels. We do not assign any new ones.

Match the identifiers to the 1,800-row working list, the full OpenOrbit release, the 461- and 448-host lists and the Gaia DR4 public planet candidate table. Use the GOLD period and working-list host mass with the published companion-mass median for the primary class comparison. These measurements come from different analyses of overlapping astrometry. Do not require OpenOrbit membership or fit agreement to enter the class comparison. Also report the matched subset using OpenOrbit periods with and without its warnings, holding host and companion masses fixed for a paired diagnostic. A catalogue entry can concern a different orbit in the same system.

On hosts of 0.6–1.4 solar masses with published median secondary mass in [5,20) Jupiter masses, compute the number within ±0.075 dex of the nominal line. Shuffle periods within a published class and 100 pc distance division. This preserves the class-specific period distribution. Compare the observed count with the exact conditional expectation over all allowed period donors and the 95% range in 10,000 shuffles. Give the low- and middle-mass modes and their ratio with host bootstrap intervals when both groups contain at least eight systems. With only one G and four S systems in the upper stellar-mass bin, leave that comparison unestimated.

## Reweighting the unchanged injection library

Test how recovery responds to the median of the published mean eccentricity in a mass bin (Table 3), or in a mass-ratio bin (Table 4). Here q = m / (1047.35 M) with m in Jupiter masses and M in solar masses. Look up the bin at the **true** simulated mass or mass ratio. For the measured-orbit integration use each trial orbital draw. Every simulated dark mass from 2 to 50 Jupiter masses and every mass ratio in the present stellar range lies within the supplied tables. Do not apply the curves to stellar twins.

A mean cannot determine the full density. Use two specified distributions over 0 ≤ e < 0.9 with the same mean. The first is the maximum entropy density proportional to exp(k e/0.9), with k chosen numerically so that

    mean(e) / 0.9 = 1 / (1 − exp(−k)) − 1 / k.

The second mixes a truncated Rayleigh distribution with scale 0.20 and a truncated Gaussian with centre 0.53 and dispersion 0.12. Choose its mixture fraction by linear interpolation of their truncated means. These two shapes are sensitivity choices motivated by the modes in the paper. The published means are imposed on a truncated range and neither shape reconstructs Gilbert’s joint posterior. For an additional envelope, replace every mean at once with the lower or upper end of its central 75% interval in the exponential model. This is a stress test. It does not account for correlations between table entries.

For each model reweight each true dark orbit by 0.9 times the chosen density relative to the uniform baseline. Keep the host list, extracted transits, controls, periods, masses, orientations, fitting decisions and masks unchanged. Compare the weighted probability of selection with a period error at most 5% for true companions in [5,20) Jupiter masses, separately in each host group and radial band. For predictions conditioned on the detected sample sizes, also allow true masses from 2 to 50 Jupiter masses to enter the measured cut.

For the integral comparison apply the same weights to the two physical orbit integrations and the corresponding detection efficiencies. Use the [epoch model](volume_protocol.md#details-of-the-epoch-integration) with ten fixed alternatives. These are four smooth backgrounds, plus a twofold or fivefold enhancement on a log-flat background with width 0.075 dex at 1,400 days, 2.7 au, or the nominal moving snow line. Compare on the two sky halves in both directions. Fit the rates and near-twin share in the training half only. Include the paired empty response for the nearby comparison. Leave the principal analysis and its calibration untouched. Differences here measure the sensitivity of model rankings. They are neither additional independent data nor calibrated significances.

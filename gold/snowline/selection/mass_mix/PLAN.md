# Can a common period peak hide a second concentration?

We chose this exploratory extension after seeing the nearly constant peak locations, the low power for twofold enhancements and the sky tests of single-peak models. Both sky halves have already informed the scientific question. They test how well fits transfer between regions.

## Primary comparison

Use the [nearby study](../volume_protocol.md) and its final physical orbit integrals. Keep 339,385 eligible stars including 448 detections in the same 12 host mass, distance and sky cells. Reuse the selection response on 1,536 schedules with synthetic and resampled noise. Keep the true ranges 100–8,000 days, 2–50 Jupiter masses and eccentricity below 0.9. Apply the fitted 5 to below 20 Jupiter-mass cut in the observation process.

Allow each stellar group its own nonnegative fractions of all eligible stars with dark companions drawn from each component. Use four shapes.

* A smooth period distribution with the earlier log-flat, rising, falling or broad turnover trends.
* A fixed-period peak at 1,400 days.
* A fixed-radius peak at 2.7 au.
* A moving peak at 2.7 times stellar mass in solar units, in au.

Normalize each density at the given host mass. Use Gaussian peaks of width 0.075 dex in log radius, or 0.1125 dex in log period. Centre the fixed-period peak exactly in period. Use Kepler’s law with companion mass for the radius prescriptions. Profile over the standard and joint mass and eccentricity laws. Fit one common near-twin rate. The remainder of each stellar group has no signal. Require nonnegative probabilities summing to one for every mass group.

Compare the smooth plus fixed-period model against the **same model with an added nominal snow-line component**. Let both amplitudes differ across stellar mass. Fit each sky half with its own choice of background, nuisance law and fractions. Freeze these choices, predict the other half and sum the two log score differences. Show both directions, the three stellar mass groups and the contributions from the number selected and the individual orbits given selection. Positive differences favour the added component. A training improvement is expected for nested models.

## Diagnostics

1. Give the fixed-radius component the same freedom as the moving one. Also fit a smooth distribution alone, and each radius model alone with a smooth background.
2. Change the widths together to 0.045 or 0.120 dex, vary the twin law and use the two [Gilbert-based mixtures](../gilbert.md) in both selection and physical orbit weights. Check independent orbit integrations.
3. Resample response stars within each cell. Separately resample the observed detections and non-detections together within each cell. Pair resamples across models and refit. These tests measure stability with the same survey, selection library and model assumptions.
4. Audit the [single-peak sensitivity tests](../peak_stress.md) separately. Use validation tails from all 840 fixed-margin settings. Report the largest tail over specified nuisance cases and simultaneous upper limits on simulation error for this finite grid.

The model assigns at most one simulated companion per host. Component fractions depend on uncertain stellar properties, luminous binaries, selection and the orbit likelihoods. Even successful predictions would require additional modelling to locate a disk temperature transition at formation.

## Exploratory check of sensitivity to sky boundaries

After completing the comparison and resampling above, we asked whether relying on a single division of the sky or a prescribed common period could influence the answer. The existing split, catalogues and measurements have been inspected. The following choices specify this additional check before fitting the new spatial partitions.

1. Use all 462 unordered partitions of 12 base sky regions into two sets of six. Each partition predicts both ways. Reassign all 339,385 census members, 448 detections and 1,536 schedules by the source's own region, retaining the two distance bands and three stellar-mass bins. For each noise method, compare the smooth plus 1,400-day model to the same model with a freely weighted linear component, at the primary width and with the primary set of nuisance laws. Freeze the trained parameters before scoring the complementary sky area.
2. The original schedule sample had equal allocation to unequal cells. Average schedule responses using each schedule's original number of represented stars, normalizing within each new cell. Repeat with weights adjusted to recover each measured count in the 12 regions crossed with mass and distance. Check exact reconstruction of the earlier split with the original design weights. Check for empty or sparse cells.
3. Hold each region out by itself and train on the other 11. Sum the 12 predictions and show the individual contributions. Also repeat those fits and the original two-direction split with the common peak period free to take any of the eight positions in the earlier search in `selection/model.py`. Choose the position independently for each model on the training stars alone. Keep the extra component on the nominal snow line. Use the same two types of response weighting.
4. Report differences in natural log score with and without the extra component. Retain contributions from counts, individual orbits and the three mass groups. For the 462 partitions report the median, central 95% span, extremes and fraction strictly positive. All partitions reuse the same sources, so the distribution describes sensitivity to region boundaries. It supplies neither independent experiments nor a p-value. The comparison with a free common period still uses model families informed by the earlier sample.

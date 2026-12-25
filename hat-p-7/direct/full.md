# Relativistic-force check

Planned after the baseline 2 Myr assessment and before running any full-force comparisons. The main force matches the archived calculation and the central-source treatment in [Yang, Su & Winn](https://doi.org/10.3847/1538-4357/add5f7). Some c masses in this sensitivity sample are large in comparison to A. The [REBOUNDx method description](https://reboundx.readthedocs.io/en/latest/effects.html) recommends gr_full with multiple massive bodies. Test all-body first post-Newtonian terms on the same pairs with the same stellar and planetary lags and initial spins. Use epsilon 10⁻⁸, the baseline loss rules and the same accepted-step monitoring. Check the two-body relativistic advance separately with comparable masses.

Target the 1 Myr age initially, then 2 Myr as resources permit. All 96 pairs are eligible. The purpose is sensitivity to the force law. Keep results separate from the primary estimate. Compare the B-induced crossing rate, order of events, loss, first hot Jupiter and occupancy bounds. Any new captures remain within this all-body model. Do not use the central-source split continuation for them.

## Subsequent persistence check

After all five first entries had 10 kyr of IAS15 follow-up, the selected [retrograde entry](retro.md) already had a separate continuation in progress. Give all four remaining entries (13, 110, 111 and 147) the same comparison where local capacity permits. Use the saved anchors, the validated all-mass force, the same two step sizes and the same hierarchy and near-disruption guards. The local binary uses a fixed body count with an explicit input check. Keep a classification open at any age without the required overlap and agreement. Record every entry, including any later physical loss, in a [period and obliquity comparison](results/survivors.tsv). The period and angle are descriptive and do not define which initial states to follow.

The 32-step extension of branch 13 was assigned to the cluster to accommodate its much earlier starting time. The other seven prograde extensions use local capacity. The computation sites and step sizes are recorded separately.

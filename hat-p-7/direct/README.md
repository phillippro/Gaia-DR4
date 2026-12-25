# Does the wide companion help form HAT-P-7 b?

[Research note](output/pdf/HAT-P-7-direct.pdf) · [Pairs at 2 Myr](results/pairs_2myr.tsv) · [Counts by age](results/census.tsv) · [Paired figure](results/paired.png) · [Direct results](results/contrasts.tsv) · [Post-entry follow-up](results/agreement_contrasts.tsv) · [Data dictionary](DATA.md) · [Reproduction guide](REPRODUCE.md)

**Adding the wide star B increased the loss of planets from 32 to 58 out of 96. At 2 Myr, two hot Jupiters remained without B and one with B.** In this exploratory sample, B often drives the intermediate companion c inward and b to extreme eccentricity. The calculations give no convincing evidence that adding B leaves more hot Jupiters. They cannot identify the history of the observed HAT-P-7 system.

## Why excitation and survival give different answers

Each member of a pair starts with the same host A, a circular planet b at 3 au and the same orbit for c. The second member adds the distant star B. We changed only the presence of B within each pair. All 96 pairs start at time zero in IAS15 with relativistic precession and coupled spin tides. We included every initial state from the [earlier KPF screening experiment](../recheck/README.md), including those that required a switch at the first step.

| Baseline endpoint by 2 Myr | Paired configurations | Without B | With B | Two-sided draw p |
|---|---:|---:|---:|---:|
| Pericentre of c crosses below 10 au from outside | 52 | 0 | 28 | 0.0156 |
| Crossing above, then b exceeds eccentricity 0.9 while bound | 52 | 0 | 24 | 0.0313 |
| Crossing above, extreme eccentricity and subsequent loss | 52 | 0 | 24 | 0.0313 |
| b exceeds eccentricity 0.9, any initial c orbit | 96 | 31 | 57 | 0.0098 |
| b reaches an osculating pericentre below 0.03 au, any initial c orbit | 96 | 25 | 42 | 0.0469 |
| b first enters a hot-Jupiter orbit | 96 | 2 | 2 | 1.0000 |
| b is retrograde at first hot-Jupiter entry | 96 | 0 | 0 | 1.0000 |
| b disrupted or escaped, including follow-up | 96 | 32 | 58 | 0.0098 |
| b occupies a hot-Jupiter orbit at 2 Myr, including follow-up | 96 | 2 | 1 | 1.0000 |

**Primary result.** The change with B in hot-Jupiter occupancy was −1.04 percentage points (95% draw bootstrap interval −4.17 to +2.08). In 28 pairs b was lost only with B. In two it was lost only without B. This gives an increase of 27.08 percentage points (95% interval +10.42 to +44.79). The last two rows use the [validated follow-up](results/agreement_contrasts.tsv). The [direct measurements](results/contrasts.tsv) alone leave four cases open.

All 28 crossings came from seven orbital draws. Four phases in one draw share the same underlying orbits. In all 24 extreme cases in the first subgroup, c crossed before b exceeded even 0.4 eccentricity. The shortest lead was 6,883 years. After b exceeded 0.9 the median time to loss was 5,303 years. Seventeen planets crossed a disruption boundary and seven escaped. Eighteen had an osculating pericentre below 0.03 au but only sixteen reached a sampled separation that small. An orbit can change before the next closest approach. See [event order](results/order.tsv), [ordered comparisons](results/ordered_contrasts.tsv) and [physical approaches](results/approach_contrasts.tsv).

**What happened to each planet’s counterpart?** For each of the three surviving hot Jupiters, the host disrupted b in the opposite branch. The [paired records](results/pairs_2myr.tsv) keep the direct stopping point next to each final classification. The table below counts all 96 baseline pairs, including 30 in which b was lost in both branches.

| Without B at 2 Myr | With B, other active orbit | With B, hot Jupiter | With B, lost |
|---|---:|---:|---:|
| Other active orbit | 36 | 0 | 26 |
| Hot Jupiter | 0 | 0 | 2 |
| Lost | 1 | 1 | 30 |

![Outcomes by initial draw, phase and wide companion](results/paired.png)

### Where the extra losses occurred

The [cumulative loss curves](results/loss-history.png) show how strongly the contrast depends on c's **initial** pericentre. With c outside 10 au, B added 24 losses among 52 pairs by 2 Myr. With c starting closer, the loss counts were high on both sides. Already by 100,000 years, 26 of 44 planets were lost without B and 28 with B. By 2 Myr the direct loss difference for these closer configurations was bounded by −2.27 to +6.82 percentage points. The independent sample also showed much greater excess loss when c started outside 10 au. Every curve uses the original denominator and keeps [unresolved outcomes](results/loss_history.tsv) visible.

**A wide orbit can return.** [Branch 99](results/wide_exits.tsv) appeared unbound to A at a separation of 100.07 au. At that point b was just 3.36 au from c. It returned and crossed A's disruption boundary 8,084 years later. In the all-mass calculation, branch 121 was outward-moving at 74,773 au from the stellar barycentre at 2 Myr, with negative energy relative to the stars together. Neither meets the terminal escape criterion. The [independent check](results/endpoint_checks.tsv) uses each final position and velocity, including the motion of the stars.

### At a fixed age

A hot Jupiter must remain bound to A with semimajor axis below 0.1 au and eccentricity below 0.1. The [primary protocol](protocol.md) specifies occupancy at 2 Myr. A prior entry into that region and a temporary tilt above 90° answer different questions. A physical loss rules out later occupancy. Incomplete observations stay unknown.

All four [baseline first entries](results/captures.tsv) were prograde and came from different draws that began with c's pericentre already inside 10 au. The two entries without B had periods of 5.309 and 1.993 days. The two with B had periods of 1.429 and 1.613 days. This criterion includes a wider range of orbits than a match to the measured period and tilt of HAT-P-7 b.

The [earlier 1 Myr calculation](earlier.md) reported three first entries on each side. Recovering its 192 outcome labels from the published figure shows that all 15 extra early stops with B came from the 56 pairs with c initially outside 10 au. Six of the 15 were 100 au exits. In the new sample, there were two first entries without B and one with B by 1 Myr. Its second B-present entry occurred at 1.024 Myr. By 2 Myr the first-entry difference was zero, with a 95% bootstrap interval of −4.17 to +4.17 percentage points. The two calculations used different orbital samples and numerical protocols. Their difference cannot isolate the effect of KPF.

**Comparison with HAT-P-7 b.** Of the 18 first entries across the five ensembles, 17 had periods shorter than the observed 2.204735417 days. All 18 periods were shorter again 10,000 years later. Looking across [1,779 saved hot-Jupiter states](results/sampled_matches.tsv) in these direct follow-ups, the closest period was 2.015 days for branch 73 at tighter tolerance. It was 8.6% short and the simultaneous tilt was only 11.2°. Only branch 125 in the all-mass calculation reached the [83°–111° observational interval](diagnostics.md) while in a hot-Jupiter orbit. Its closest period in that interval was 1.393 days, 36.8% short. The observations along each trajectory are correlated. Closer matches between outputs cannot be excluded.

* **Direct IAS15.** After a first entry the direct integrations target another 10,000 years of follow-up. At 2 Myr, four of 192 states require further coverage. IAS15 recorded 16 disruptions and 16 escapes without B, and 34 disruptions and 23 escapes with B. The change with B in the hot-Jupiter fraction is bounded by −2.08 to +2.08 percentage points. The corresponding change in loss is +23.958 to +28.125 points. These are worst-case bounds for missing outcomes, separate from any sampling uncertainty.
* **Additional follow-up.** [Each numerical extension](compact.md) starts from a full Cartesian state with both spins, overlaps the direct integration, tests two time steps and returns to IAS15 near a close approach. A guard alone gives no outcome. [Combined counts](results/agreement_contrasts.tsv) retain direct measurements and use a further classification only when both validated resolutions agree. The [candidate table](results/survivors.tsv) gives periods, angles and loss times at each reporting age.
* **The same count can hide turnover.** With B, the single baseline hot Jupiter at 1 Myr was branch 97. It crossed A's disruption boundary near 1.489 Myr. The single hot Jupiter at 2 Myr was branch 107, which had entered at 1.024 Myr. Its two integrations reached disruption at 3,035,163 and 3,035,159 years. Neither was present at 5 or 10 Myr.
* **Only one baseline hot Jupiter lasted to 10 Myr.** Without B, branch 158 crossed the disruption boundary after 7,108,801 and 7,108,793 years in the two integrations. Branch 20 survived with a 5.227-day period and 20.1° tilt. At 10 Myr the loss counts were 36 without B and 61 with B. The remaining hot Jupiter differed from HAT-P-7 b in both period and tilt.
* **Agreement at a fixed age can coexist with uncertain timing.** In replication branch 159 both solutions first left the hot-Jupiter criterion after the compact restart at about 1.02 Myr during a close approach by c. One reached disruption at 1.021 Myr. The other returned to a compact orbit before reaching disruption at 1.113 Myr. The [two histories](results/continuation_history.tsv) agree on loss by 2 Myr despite a 91,869-year difference in loss time. A [return to IAS15](results/returns.tsv) can resolve a close encounter without recovering a unique earlier trajectory.

### How the conclusion changes across experiments

The comparison below uses [fixed-age classifications](results/agreement_contrasts.tsv) for all 96 pairs in each calculation. Every cell lists the count without B first and with B second. All 36 comparisons of the two follow-up step sizes with IAS15 passed the [overlap checks](results/overlap.tsv). The largest tilt difference was 0.0076° when rounded up.

| Calculation | First hot-Jupiter entry by 2 Myr | Hot Jupiter at 2 Myr | Planet lost by 2 Myr |
|---|---:|---:|---:|
| Baseline | 2 / 2 | 2 / 1 | 32 / 58 |
| Tighter IAS15 tolerance | 2 / 4 | 2 / 4 | 33 / 54 |
| Weaker planetary tide | 0 / 0 | 0 / 0 | 35 / 60 |
| All-mass relativistic force | 1 / 4 | 1 / 1 | 36 / 55 |
| Independent resample | 0 / 3 | 0 / 1 | 39 / 69 |

In each calculation, adding B increased losses by 19 to 30 planets. The change in the number of surviving hot Jupiters ranged from one fewer to two more. In the all-mass calculation three of the four entries with B ended in disruption, leaving just one. All 12 hot-Jupiter outcomes at 2 Myr were prograde. The [period and tilt figure](results/period-tilt.png) compares the same two observables at entry and at 2 Myr. The calculations share input orbits and model assumptions. Combining their rows into a single occurrence rate would count some systems repeatedly.

### Can the one retrograde orbit last?

The only retrograde first entry in the five ensembles occurred in the all-mass 1PN calculation. Its period was already 36.8% shorter than observed. To isolate survival, we restarted from the [same positions, velocities and spins](results/anchors/full_125_check.txt) at 686,430 years, 546 years after entry. We reduced only the stellar time lag. Each cell below reports the result with 32 steps per orbit. The independent 16-step solution gives the same classification.

| Stellar time lag after the restart | At 1 Myr | At 2 Myr |
|---|---|---|
| Original, 1.0742 s | 1.2204 d, 106.43° | Disrupted at 1.3641 Myr |
| One tenth, 0.10742 s | 1.3602 d, 107.87° | 1.3176 d, 107.45° |

**A weaker tide can preserve this particular orbit.** The two final [periods](results/host_states.tsv) differed by 0.74 seconds and the tilts by 0.000052°. Both predictions were 40.2% short of the observed period. The [period histories](results/stellar-tide.png) show how the two tides diverge from the same starting state. All eight [checks against IAS15](results/host_check.tsv) passed. In the first 104,116 years of the [decay comparison](results/host_decay.tsv), the measured decrease in the eighth power of semimajor axis agreed with the circular stellar-tide calculation to within 0.26%.

**Formation remains uncertain.** When the weaker stellar tide was active from the initial 3 au orbit, the same selected pair produced no hot Jupiter at either precision. The planet was disrupted or escaped in the two runs with B. The [survival test](host.md) and the [fresh starts](from_start.md) answer different questions. Neither adds an independent draw or changes the main result.

### Tests of the proposed pathway

* **Which orbit changed first?** In the [independent sample](replication.md) with B, 30 of the 52 initially exterior cases had an inward crossing by c followed by b exceeding eccentricity 0.9. In four of those 30, b had already exceeded 0.4 before c crossed. Requiring c to move first even by this earlier measure leaves 26 cases. All three first entries in this sample followed that stricter sequence. In the baseline the same check retained all 24 cases, from six draws. [Fates by event order](results/cascade.tsv)
* The [same 28 branches](results/setting_patterns.tsv) with B crossed 10 au in all four calculations that used the same initial conditions. In 20 of them b subsequently exceeded eccentricity 0.9 in all four. Only eight reached a pericentre below 0.03 au every time. The later stages of the pathway depend more strongly on the numerical and physical choices.
* **Precision changes the timing of b's excitation.** In 23 B-present branches the baseline and tighter integrations both recorded an inward crossing followed by eccentricity above 0.9. The median absolute difference in the two recorded crossing times for c was 0.19 years. For the subsequent rise past 0.9 it was 30,420 years. Across the 20 branches that repeated both events in all four calculations, the median ranges were 1.82 years and 56,766 years. These are descriptive spreads among branches with both events observed. The code records accepted steps.
* [Large tilts](results/tilts.tsv) also arise far from the host. By 2 Myr, b had tilted past 90° in 13 of the 52 B-present branches initially outside 10 au. Nine of those planets were lost. The other four were prograde again near 3 au. By 10 Myr, 25 had tilted past 90° at some point. Six planets in draws 72 and 73 were retrograde near 3 au at 10 Myr. In those six runs c never crossed inside 10 au. None of the 52 exterior pairs produced a baseline hot Jupiter on either side through 10 Myr.
* [Without c](no_c.md), b never exceeded eccentricity 0.000275 in any of the 52 B-present configurations selected by the original orbit of c starting outside 10 au. Its tilt relative to the stellar spin stayed below 1.2°. The direct perturbation from this wide orbit alone appears too weak over 2 Myr.
* [Replacing A and b by one mass](control.md) left c free to respond to B without feedback from b. By 2 Myr, c crossed below 10 au in [40 of 52 runs with B and none without](results/control_contrasts.tsv) (10 of 13 draws, paired p = 0.00195). [All 28 baseline crossings](results/control_agreement.tsv) also occurred in this control. The extra 12 crossings came from draws 57, 58 and 72. Draw 73 joined those three by 5 Myr. Although B can force c inward on its own, removing b can change which systems cross and when.
* [Tightening IAS15 precision](sensitivity.md) from 10⁻⁸ to 10⁻¹⁰ kept the inward-crossing result but changed individual captures. None of the four baseline first entries recurred at the tighter tolerance, which produced six others. Reducing the planetary lag by a factor of 100 gave no entries.
* **Disruption matters even for modest changes in radius.** Increasing the host's stopping radius by 10% removes all four baseline entries and all three replication entries. Only branch 147, with B, still enters in the tighter and all-mass calculations. Those two runs share one initial state. In the baseline the same planet was disrupted at 0.975 Myr. At 2.70 planet radii times the cube root of the star-to-planet mass ratio, every first entry in all five samples disappears. This [one-sided check](results/disruption_sensitivity.tsv) uses the smallest sampled separation before entry and assumes unchanged forces up to the larger boundary.
* [Including all masses in the 1PN force](full.md) produced a single retrograde first entry, branch 125. Its initial period on entry was 1.393 days and its true obliquity was 108°. The nearest sampled approach cleared the adopted disruption threshold by 2.17%. Both continuations were still retrograde at 1 Myr (106.4°). Both returned to IAS15 at 1,361,260 years and crossed A’s disruption boundary at 1,364,126 and 1,364,124 years. [Four tighter reruns](results/draw65.tsv) from time zero produced one prograde entry, two disruptions and an escape. The loss after entry agrees to 2.2 years for the saved orbit, while the formation of that orbit is sensitive to numerical precision.
* **Changing the stellar tide from the beginning.** For the [same selected pair](results/start_comparison.tsv), a second build reproduced the original-lag retrograde entry at tolerance 10⁻⁸ and the disruption at 10⁻¹⁰. Decreasing A’s lag tenfold from time zero led to disruption at 630,431 years and escape at 685,505 years, respectively. All four local runs without B reached 2 Myr without a hot Jupiter. These [eight checks](from_start.md) revisit one unusually sensitive pair. The [conditional test](host.md) instead starts from the captured orbit and asks how long it can survive.
* [A separate sample](replication.md) used one phase for each of 96 new draws. At 2 Myr, c had crossed inward in 33 of 52 initially exterior configurations with B and two without it. In both B-free crossings b had already exceeded eccentricity 0.4. Three first hot-Jupiter entries occurred with B and zero without B. All three were prograde. The exact paired p value was 0.25.
* **How rare could a retrograde entry be?** Zero retrograde first entries with B in 96 independent draws gives a [one-sided 95% upper confidence limit](results/incidence.tsv) of 3.07% for a new single-phase draw under the replication model. The baseline had only 24 independent draws. For at least one retrograde entry among four phases of a new draw, zero in 24 gives an upper limit of 11.73%. These limits refer to different sampling designs. Neither measures the chance that the real planet formed this way.
* **Initial stability.** Of the 56 baseline pairs passing the [initial circumprimary stability diagnostic](diagnostics.md), 24 lost b with B and none without it. In the 50 qualifying replication pairs, 28 lost b with B and none without. The two qualifying replication entries were both lost. Neither sample retained a hot Jupiter in this subset at 2 Myr. In the tighter calculation, two qualified and survived with B. This [additional comparison](results/stability_agreement.tsv) uses an empirical test-particle fit. It cannot guarantee stability or exclude migration in a four-body system.

## What the sample represents

The [imaging replay](../recheck/output/pdf/HAT-P-7_recheck.pdf) reproduced the pilot tables. Five of six held-out controls had a larger peak than the target in the same masking search window. This replay provides no secure detection. The original non-KPF posterior weighted by the masking data and the original batch initial states were unavailable. The new states come from a [Keck Planet Finder sensitivity analysis](../HAT-P-7c_KPF/START.md) with assumed velocity errors. The 24 initial draws and the 96 independent resamples use distinct source rows in this realization. They share the same exploratory observational model.

A, b, c and B start with the geometry and physical parameters in the [input records](inputs/). B has 0.15 solar masses, a semimajor axis of 730 au and eccentricity 0.7. Its inclination is uniform in angle from 40° to 140°. The initial spin periods of A and b are 7 days and 10 hours. The stellar and planetary lags are fixed using the original 3 au mean motion. The [orbital decay check](decay.md) tests the implementation of that assumed stellar tide. The true tidal response, disruption physics and primordial geometry remain uncertain.

Each of the five ensembles has 192 branches. Four use the same 24 draws and four phases per draw, and the replication has 96 fresh draws. The exact sign tests reverse a whole draw at a time. Bootstrap intervals use 50,000 resamples of whole draws. These are conditional simulation comparisons. Secondary tests are exploratory, with no multiplicity adjustment. Neither time-step repeats nor additional force choices increase the number of independent observations. Follow-up for up to 10 Myr cannot establish survival to the stellar age.

See [the run guide](REPRODUCE.md) for the source versions, executable commands, prior checksums and [allocation history](slurm/jobs.tsv). All 1,396 π tasks completed successfully in 297.773 core-hours, within the 300 core-hour allowance. The [audit](results/audit.json) can be rerun locally from the compact evidence.

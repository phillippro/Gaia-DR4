# How often could brown-dwarf companions host massive satellites?

**Publication assessment and exploratory population analysis · 30 December 2026**

[Interactive results](index.html) · [Selected systems and exclusions](input/sample.csv) · [Likelihood results](results/population.csv) · [Injection results](results/matched_limits.csv) · [Methods and verification](METHODS.md)

## What can be claimed now?

The data constrain some populations of massive, faint satellites under specified assumptions. **The occurrence of ordinary moons, including the frequency of analogues of the published HD 206893 B candidate, remains poorly constrained.** The 89 systems are a heterogeneous collection. They include objects chosen for previous signals, systems with uncertain membership, and very different data sets. They cannot be treated as 89 independent, complete trials.

Of the 89, 59 have comparable Gaia injection experiments on both components. The reference calculation uses 22 with a stellar primary, a nominal companion subsystem mass of 15–75 Jupiter masses and the earlier reference-quality classifications. These are candidates. Nineteen have an adopted 50 or 60 Jupiter mass scale. These values are useful for testing sensitivity and do not establish that the objects are substellar. No target was removed because its periodogram was quiet or active in this calculation. Some quality decisions predate the calculation and reflect checks of the same observations.

Let **f** be the fraction of comparable systems with one dark satellite in the specified range under an at-most-one model. Define **q** as the satellite mass divided by the *total* mass of the B subsystem. At 50 Jupiter masses, q = 0.05–0.10 corresponds to 2.5–5 Jupiter masses. These are very massive satellites. Their formation pathway is unknown.

## What the positions say

The following Bayesian upper bounds use the 1,739 observed Gaia transits of B in the 22 systems. Each row specifies its own assumed satellite population. Periods and nonzero-width mass intervals are log-uniform, orientations are isotropic and eccentricities are uniform from 0 to 0.8. A uniform prior on f by itself has a 95th percentile of 95%. A large upper bound close to 95% carries little information.

| Satellite population | Period, days | 95% upper bound on f |
|---|---:|---:|
| 0.4 Jupiter masses | 277.59 fixed | 94% |
| One Jupiter mass | 100–300 | 93% |
| q = 0.03 | 100–300 | 88% |
| q = 0.03–0.10 | 100–300 | 62% |
| **q = 0.05–0.10** | **100–300** | **50%** |
| q = 0.08–0.10 | 100–300 | 40% |
| q = 0.10 exactly | 100–300 | 38% |
| q = 0.001–0.10 | 10–300 | 94% |

**A direct test at the HD 206893 B candidate scale gives almost no information.** Placing a 0.4 Jupiter mass body at 277.59 days around each of the 22 targets gives a [94.1% endpoint](results/benchmark.csv), compared with 95% before the observations. Restricting the injected population in the likelihood to circular orbits gives 93.9%. With random eccentricities the likelihood of universal occurrence is 72% of the likelihood of zero occurrence. This experiment fixes satellite mass and period. It does not transfer the proposed mass ratio or include HD 206893 B among the 22.

These calculations test one population at a time. Do not add the fractions or interpret a fixed q as a lower mass threshold. At q = 0.05–0.10, the likelihood peaks at zero occurrence. The upper endpoint is not an estimate that half the systems contain satellites.

For the same 5–10% range, substituting the earlier two-component models for 11 targets and keeping only the B fit for the other 11 gives **59%**. The extra planet on A is marginalized. Changing its prior probability from zero to one shifts that result by less than one percentage point. One numerical warning affects this check. The alternative models share data. They cannot be multiplied as independent experiments.

**The subset matters.** Omitting G 210−26 B, 2MASS J0719−5051 B and LHS 5166 B weakens the reference 50% bound to 78%. These three were identified by their large injection sensitivity. They are retained in the main fit. The mass scale tests give about 47–57% and changes to the noise treatment give 39–55%. The latter range describes variation across models. Some sensitivity runs and the two most massive reference rows have numerical integration warnings. The four replicate upper bounds for the 5–10% reference case span 48.6–51.4%, with no target warnings. See [individual likelihood ratios](results/target_evidence.csv), [mass and correlation checks](results/robust.csv), [numerical repeats](results/integration.csv) and [omission tests](results/omit.csv).

**Satellite light can dilute the signal.** For q = 0.05–0.10, making the satellite contribute a fraction q/2 of the total Gaia-band flux halves the photocentre displacement and weakens the 50% bound to 84%. This is a sensitivity test. No specific flux ratio was measured.

**The prior and sample definition also matter.** In the same 5–10% range, a Beta(1,4) prior favoring low occurrence gives a 32% endpoint, compared with 50% for the uniform prior. The Beta(1,4) prior alone has a 53% endpoint. If hosts were only half as likely as non-hosts to be selected, the 95% upper bound on the parent fraction would move to 59% under a simplified [inclusion model](results/selection.csv). If hosts were twice as likely to be included, it would be 40%. These calculations hold the prior on the parent fraction uniform. They show why the selection function must be measured.

## What a detection count can establish

We searched the 10–300 day grid on B, fitting a separate parallax and motion. No target in the 22 crossed the pre-existing detection threshold. In a new injection experiment, 4,096 samples per target give 90,112 simulations per specified population. The simulated detection criterion requires a peak above threshold at any trial period. Recovering the correct period is a stronger requirement.

| Population at 100–300 days | Expected flags if f = 1 | Probability of no flags if f = 1 | Count-only 95% upper bound allowing for simulation error |
|---|---:|---:|---:|
| 0.4 Jupiter masses at 277.59 days | 0.23 | 79.3% | Unconstrained |
| One Jupiter mass | 0.28 | 75.6% | Unconstrained |
| q = 0.03 | 0.42 | 64.6% | Unconstrained |
| q = 0.03–0.10 | 1.63 | 13.6% | Unconstrained |
| q = 0.05–0.10 | 2.30 | 3.9% | Unconstrained |
| q = 0.08–0.10 | 3.36 | 0.31% | 76% |
| q = 0.10 exactly | 4.06 | 0.05% | 65% |

For the [fixed 0.4 Jupiter mass benchmark](results/benchmark_limits.csv), the chance of zero flags is 79.3% if all 22 host one versus 79.9% if none do. This is why the non-detection hardly constrains the frequency of such objects.

At q = 0.05–0.10 the count-only calculation using the simulated efficiencies as exact gives a 95% upper bound of 95.2%. The conservative allowance for finite simulations removes even that weak bound. At fixed q = 0.10 the nominal result is 59.6%. This independently reproduces the earlier 59.9% injection result. The count and likelihood approaches deliberately use different amounts of information. The likelihood uses every measured displacement, including values that never trigger a flag. The count test depends on the chosen threshold and fixed error model. Neither includes an observational selection function for all brown dwarfs in the Galaxy.

In the [earlier injections](results/flag_limits.csv) at fixed q = 0.10, the first 11 selected systems provide 3.58 expected flags if f = 1. The 11 systems from the wide sample add only 0.45. Expanding the sample from 22 to 41 on the basis of nominal mass alone brings the nominal count upper limit from 60% to 53%. Several of the added targets have unresolved membership, astrometric or identification problems. This is a diagnostic for the cost of the quality cuts.

## How much would a new observing program help?

[An independent forecast](results/forecast.csv) uses imaging targets and 16 simultaneous visits over three seasons. Each visit measures A on an absolute frame and B relative to A. Summing the positions isolates the motion of B. These simulated visits do not enter the observed limits above. At 0.4 Jupiter masses and 277.59 days, 13 of 14 systems have enough orbits passing the original dynamical cuts. HD 4747 has none.

| Assumed precision per coordinate in each measurement | Chance of at least one correct period if f = 10% | Projected count-only 95% upper limit if no target is flagged |
|---|---:|---:|
| 50 µas | 2% | Unconstrained |
| 30 µas | 12% | 95% |
| 20 µas | 28% | 53% |
| 10 µas | 63% | 24% |

These idealized calculations hold simulated efficiencies fixed and retain the threshold controlling the false-alarm probability across the original 14 targets. Correct recovery requires a significant peak within 10% of the injected period. A flag alone requires a significant peak at any period. The forecasts assume independent errors and target-specific eligibility. The precision is a design assumption, not a demonstrated capability.

To reach a [10% upper limit from zero detections](results/survey_size.csv) with 95% confidence, a representative survey would need **59 independent systems at 50% detection efficiency each**, or 36 at 80% efficiency. Even perfect sensitivity requires 29. These are idealized targets for planning. Further measurements of individual systems can test particular candidates much sooner.

## Publication decision

**Prepare a regular Astronomy & Astrophysics paper now** on distinguishing the two possible hosts using absolute astrometry, relative imaging and resolved velocities. The key result is that preferring B over a forced stellar orbit can coexist with little evidence that either new orbit is needed. For HD 206893 B, [Kral et al.](https://arxiv.org/abs/2511.20091) reported a tentative signal near 0.76 yr and 0.4 Jupiter masses. The [conditional circular 99% upper endpoint](input/hd206893.csv) in the parent analysis is 1.46 Jupiter masses at 277.59 days. The 0.80 Jupiter mass endpoint at 600 days does not exclude the published candidate. The 600-day endpoint rises to 1.27 with a shared 0.1 mas nightly error and selected eccentric examples remain viable. The different methods and periods deserve a side-by-side comparison in the paper.

Use the present population experiment as a sensitivity section or appendix. An expanded homogeneous survey could suit [The Astronomical Journal](https://journals.aas.org/scope-statements/). A transit search like [Limbach et al.](https://arxiv.org/abs/2405.08116) addresses other hosts, sizes and much shorter periods. Its measurements cannot be pooled here without a population and selection model spanning both experiments.

Before making a population claim, define an independently selected parent catalogue, check membership and unresolved multiplicity, marginalize ages, masses and satellite flux, and propagate the probability of entering the sample through source matching and quality cuts. Repeat injections through source selection and noise refitting. Check whether the high-leverage objects would have been retained had they shown larger displacements. These steps can begin with archival data. Independent epochs and spectroscopy would have the greatest value for a discovery claim or a much tighter bound on lower masses. [ESA confirms that Gaia DR4 is public](https://www.esa.int/articles/about-us/directorates/science/gaia/gaia-unveils-two-billion-star-map-of-our-galaxy-and-beyond).

The pilot uses the earlier SJTU survey calculations. The population analysis and new signal injections ran locally. The results are available here for review. No manuscript has been submitted.

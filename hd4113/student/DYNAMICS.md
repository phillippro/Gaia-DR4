# Can the brown dwarf drive Kozai–Lidov cycles?

Start with [Table 2 and Figure 3](HD4113_Letter.pdf) and the [notebook](guide/Investigate.ipynb). Current observations constrain the orbital state. We then use gravity to test histories compatible with that state. A planet undergoing repeated cycles may have remained eccentric throughout the integration.

## Three questions with different denominators

Each row below starts with **19,200 joint posterior draws** at JD 2460627.661 TDB, every twentieth retained state from each of 24 chains. All fits use the same 459 public RVs, 97 calibrated Hipparcos scans, 679 Gaia CCDs and two GRAVITY positions. Compare fits separately because they reuse the same measurements.

| SPHERE treatment | Libration over 1 Myr | Early stop | Ever below 0.1 | Both low and librating |
| --- | ---: | ---: | ---: | ---: |
| H · four remeasured H2 positions | 13,372 | 2,607 | 360 | 85 |
| L · two literature positions | 9,565 | 3,223 | 663 | 157 |
| W · withheld | 13,760 | 2,585 | 384 | 74 |
| S · artificial change to the 2016 angle in H | 12,113 | 2,934 | 570 | 126 |

- **Does the angle librate?** In H, 13,372/19,200 = 69.6%. In L, 9,565/19,200 = 49.8%. A stopped trajectory cannot demonstrate full-window libration.
- **Does b reach low eccentricity?** Across all classes, 360/19,200 = 1.9% in H and 663/19,200 = 3.5% in L reach eccentricity below 0.1 before integration ends. Shorter paths are censored at the close-passage boundary.
- **Among librators, how often does that happen?** 85/13,372 = 0.64% in H and 157/9,565 = 1.64% in L. Neither conditional rate estimates how often b formed on a circular orbit.

## What the tilt tells us

The classical window assumes a nearly circular test particle at quadrupole order. Applied to the current tilt, it contains 17,497 of 19,200 states in H and 15,802 in L. The simulated libration counts are smaller in both fits. The [inclination bins](results/tilt_bins.tsv) list disjoint dynamics classes, low-eccentricity events and the geometric comparison in 5° bins, left edge included. We include 180° in the last bin. Each window count uses the individual tilt, without rounding to the bin center.

The [plot](guide/tilt.png) shows counts above each set of rates. Bins containing fewer than 50 states are hidden in the rate panels only. The highlighted interval was chosen for illustration after examining the sample. Change the interval and the fit in the notebook. The rates refer to the present mutual inclination, which can change over a Kozai–Lidov cycle.

## What we integrate

We preserve each joint state, including both sky nodes and the correlations with mass. The sky position angle of C, inclination of C, mutual tilt and periapse angle of b are four different quantities. Take the inner vector from A to b, and the outer vector from the A+b center of mass to C. Add 180° to the stellar periapse argument for the relative inner orbit. Let **h** and **H** be the corresponding unit angular momentum vectors. The ascending node of b in C's instantaneous plane points along **n** = **H** × **h**. With inner eccentricity vector **e**, the angle used here is

```text
g_b = atan2(e · (h × n), e · n)
I_bC = arccos(h · H)
```

The [model](paper/kl_method.tex) uses the finite-mass, double-averaged Jacobi Hamiltonian through fourth order in the ratio of the semimajor axes, including first post-Newtonian precession of b. We evolve both angular momenta backward. The characteristic quadrupole time in H is 47.5 kyr. The median of the mean spacings between eccentricity maxima on complete paths with two or more peaks is 81 kyr. These times measure different things.

1. Stop on reaching an inner pericenter of 0.03 au. This marks the limit chosen for the force model. It cannot predict disruption. The baseline omits tides, rotational distortion and the wide star B.
2. On complete paths sample the relative angle every 200 yr. Flag a path as unresolved if any sampled eccentricity is at most 0.003, the sine of the mutual tilt is at most 0.01 or a wrapped angle step is at least 30° in modulus.
3. Require the argument to stay in one open half-circle around +90° or −90° with at least six center crossings. Count a span of 360° or more in the unwrapped angle as circulation. The remaining paths are unclassified. The finite-window label makes no claim of permanent resonance.
4. Track eccentricity extrema and threshold crossings on the solver steps separately from the angle grid. [Counts and quantiles](results/kozai.json) include the chain-based Monte Carlo errors. They measure simulation precision within each fit. The uncertainty in the force model and calibration needs separate tests.

## Checks and limits

- [Matched controls](results/kozai_sensitivity.json) use 50 draws per chain with seed 4113. Changing from 200 yr spacing and tolerance 2 × 10⁻¹¹ to 100 yr and 2 × 10⁻¹² changes no libration labels. Compare `q02`, `reference` and `q05` to test the stopping distance. Extending the same orbits to 10 Myr increases the low-eccentricity count from 21 to 38 in H and 52 to 84 in L. Only extrema and stops are followed in the longer test.
- [Node rotation](results/kozai_node.json) replaces the sky node of b with one uniform angle per draw, holding the remaining fitted orbital elements fixed and recalculating the mutual inclination. Libration falls to 4,578/19,200 in H and 3,888/19,200 in L. Early stops increase to 8,078 and 7,731, respectively. The rotated configurations preserve the RV geometry but may be incompatible with the astrometry. The contrast is a sensitivity test. It cannot give model odds.
- [Direct examples](results/examples.json) use the first qualifying state in chain order for each fit. We require agreement at 200 and 400 yr spacing and an eccentricity below 0.1 in the first 200 kyr of lookback. The selected indices are 375 of 19,200 in H and 167 of 19,200 in L, counting from zero. There were 68 and 135 candidates. REBOUND 4.6.0 with IAS15, tolerance 10⁻¹⁰, resolves the orbits and includes the inner 1PN correction. At matched times the maximum absolute eccentricity differences are 0.004 and 0.074. Check [H](results/example_H.tsv) and [L](results/example_L.tsv) before generalizing. The full [H](results/libration_H.tsv) and [L](results/libration_L.tsv) secular plotting tracks use 1 kyr spacing. TSV angles are in degrees and times are positive years before the reference epoch.
- Read [Tamuz et al.](https://arxiv.org/abs/0710.5028), [Cheetham et al., Section 4](https://arxiv.org/pdf/1712.05217#page=9), [Naoz](https://arxiv.org/abs/1601.07175) and [Liu et al. on the wider system](https://arxiv.org/abs/2606.17344). A formation claim would require explicit starting conditions, a physical age and selection model, additional forces and forward predictions.

## Reproduce the results

Run `python3 -S analysis/kl_tables.py` from the folder containing this file. It checks the stored data and the two generated manuscript fragments using only the standard library. The [notebook](guide/Investigate.ipynb) plots the saved histories. Neither operation needs a new orbit fit.

For new integrations use a working copy. In the repository, first follow the public fit instructions in [the overview](README.md), install `../calibration/dynamics/requirements.txt` and run `sh ../calibration/dynamics/build.sh` here. The calculations read the four local joint samples. Use a C compiler, C++17 compiler and a Python environment compatible with REBOUND 4.6.0.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
python3 analysis/kozai.py --quick
python3 analysis/kozai.py --workers 4
python3 analysis/kozai_sensitivity.py --workers 4
python3 analysis/kozai_node.py --workers 4
python3 analysis/kozai_examples.py --workers 2
python3 analysis/kl_tables.py --write
python3 analysis/kl_tables.py
python3 analysis/build.py
python3 guide/make_guide.py
sh paper/build.sh
```

The quick test takes one state per chain without replacing results. Full runs write `results/` and cache intermediate statistics in `work/kozai/`. Move the cache aside before changing the integration or inputs. Run all dependent steps together. Never reuse the published rates after changing orbital samples. Check the prose, dates, abstract and captions against the regenerated values. The numerical outputs cannot update the interpretation automatically.

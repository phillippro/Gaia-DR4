# Population calculation and verification

[Interpretation](README.md) · [Explore the results](index.html)

## Sample and estimand

The parent study is the [joint exomoon survey](https://github.com/phillippro/Gaia-DR4/tree/main/brown-dwarfs/evidence-survey). All files here refer to the 30 December 2026 analysis. Gaia identifiers must be stored as strings. The [source inventory](input/provenance.csv) includes byte sizes and SHA-256 digests in the full parent tree.

The [sample file](input/sample.csv) has one row per system with a comparable two-track injection experiment. The 59 rows are from the 14 paired, 11 extension and 34 wide systems. In this subset all 118 Gaia source IDs are distinct. Earlier heterogeneous systems, including previously discussed HD 206893 and CD−35 2722, are outside this population calculation. The mixed58 check drops the pre-existing blend control w30. The mass41 check also requires nominal primary mass ≥0.08 solar masses and B subsystem mass 15–75 Jupiter masses. The 22-system check applies the earlier reference classifications for the paired and extension samples and the standard classification for the wide sample. The latter removes documented cross-match, reliability and environment warnings. These are post-survey choices. The classifications are not probabilities of substellar membership.

The fraction f describes a Bernoulli mixture of zero or one additional faint satellite per subsystem drawn independently from a population with the same conditional probability in each target. It is not a multiplicity rate. Each hypothesis conditions on there being no other unmodeled satellite signals. The ratio q is m_sat / (m_B + m_sat). The mass scale M_B includes the dark body. The mass ratio relative to B alone would be q/(1−q). Satellite light can reduce the observable photocentre motion. The measurement model does not assume all companions of this mass ratio form like regular moons.

## Likelihood from the measured positions

[The reduced B data](input/positions.csv) use the standard transit mode, the scaled per-transit errors, and the 22 systems' original masks. All 1,739 transit IDs are unique within each system. Times t are days using the parent time origin. A fitted linear trend absorbs the time origin. Each source has its own astrometric solution. With z=t/365.25 and along-scan coefficients u,v, take the eight nuisance columns

`X = (u, v, zu, zv, colour, z²u, z²v, pf)`.

Here pf is the parallax factor. The wide orbit is locally quadratic. B has a free parallax term in X. The conversion of a physical perturbation to angle uses the fixed primary parallax scale in the reference table. A stellar reflex signal has no direct term in these B data. Common instrumental errors and imperfect cross-matches could still affect B.

The [likelihood implementation](positions.py) uses an orthonormal basis U for the part of the data orthogonal to X. Diagonalize Uᵀ diag(s²) U to obtain eigenvalues λ and eigenvectors V, and put R=UV. The measured vector and orbit template in this basis are r=Rᵀy and h=Rᵀs_orbit. With fixed error floor δ=0.20 mas and independent additive jitter j, each coordinate has variance λ + δ² + j². This is the Gaussian likelihood for the projected contrasts. The same nuisance space applies to both models. The unknown jitter is integrated using a half-Cauchy prior of scale 1 mas truncated at 20 mas, with quadrature in asinh(j/0.05 mas). Use 48 nodes, or 96 for G 210−26 with 220 transits. The model with a satellite and the model without one both integrate over j.

For each system, sample the period uniformly in its logarithm, eccentricity uniformly in [0,0.8], cosine of inclination uniformly in [−1,1], and the angular elements and initial mean anomaly uniformly over a complete turn. Use the two opposite sky nodes as an exact pair. The reflex semimajor axis in mas is

`α = π_mas q [(M_B/1047.35) (P/365.25)²]^(1/3)`,

where M_B is in Jupiter masses and P in days. Draw q uniformly in its logarithm within a given band. For fixed q or fixed 1 Jupiter mass, no q integration is required. The baseline uses four independently scrambled Sobol sequences of 2,048 draws per target. The higher resolution calculation replaces those sequences by their 8,192-point extensions on G 210−26, J0719, J1743 and LHS 5166. The estimates are combined on the likelihood scale. [Per-target evidence](results/target_evidence.csv) flags a concentration of more than 5% of weight in one draw, an effective count below 100, or a maximum-to-minimum replicate ratio above 1.5. These are diagnostic rules. No target is discarded by them. The range of [replicated population endpoints](results/integration.csv) describes numerical scatter, not measurement uncertainty.

Given single-target likelihood ratios K_i = Z_i(satellite)/Z_i(empty), the likelihood divided by that of the empty population is

`L(f)/L(0) = ∏ᵢ [(1−f) + f K_i]`.

The default prior on f is uniform. For comparison, `ends` is Beta(0.5,0.5) and `low` is Beta(1,4). [The mixture calculation](population.py) convolves the coefficients (1,K_i) to expand this product in powers of f and 1−f, then integrates a positive mixture of beta densities. In the absence of information every K_i equals one and the prior is recovered. An uninformative target contributes a factor of one. Counting each target with disfavored signals as a certain non-host would overstate the information. No completeness multiplier is applied to the likelihood.

## Alternative inputs

* [Two-component comparison](input/double_track.csv) replaces the B-only likelihood on the first 11 systems with prior-matched joint calculations. Use the base case for each key, with the known stellar ephemeris included for V478 Lyr and J1743. Only 100–300 day cells at the same nominal masses and q ranges enter. The 11 later systems retain their separate B-only likelihoods. Per star let a=Z_A/Z_0, b=Z_B/Z_0 and c=Z_AB/Z_A. The ratio for an assumed prior probability p of an extra stellar companion is `[(1−p)b+p a c]/[(1−p)+p a]`. The short-orbit prior on A in this earlier group is defined by mass fraction and can extend into the stellar regime. The prior for B is unchanged. The 5–10% joint sensitivity check has a convergence flag on J0719. Treat it as an alternative analysis. The broad reference comparison in the parent survey uses the target-specific nuisance and stellar priors.
* [Noise checks](results/population.csv) allow four third- and fifth-harmonic scan-angle terms, an independent floor of 0.45 mas, or a jitter scale of 0.3 mas. These runs use 1,024 draws per scramble. [Grouped checks](robust.py) add a random displacement with 0.3 or 0.6 mas per coordinate shared by adjacent scans separated by at most 0.5 days, linked within a group. The covariance within the group is σ²(uᵢuⱼ+vᵢvⱼ). The model comparison can move in either direction because the additional noise also changes how well the null model fits. The [mass trials](results/robust.csv) move the 19 adopted 50 or 60 Jupiter mass scales together to 30 or 75, keeping the other three fixed, without redefining membership.
* The omit table drops one system at a time or the three with the largest nominal detection powers for q = 0.10. It measures concentration of information. These alternative likelihoods refer to the same observations. Multiplying overlapping likelihoods would double-count data.

## Benchmarks, light and inclusion

[The benchmark experiment](benchmark.py) substitutes a dark 0.4 Jupiter mass satellite at 277.59 days for every target, close to the nominal mass and period of the tentative HD 206893 B signal. The 22 targets retain their own mass and parallax scales. The mass fraction is therefore 0.4 / M_B and varies across targets. The main benchmark marginalizes over eccentricity just like the reference. A second calculation imposes zero eccentricity. Both have isotropic orientations. The experiment does not condition on the orbit or data of HD 206893. Its [individual-system constraints](input/hd206893.csv) are included for context only. The columns `achieved` and `upper` in this last file bracket the conditional circular 99% boundary in Jupiter masses in the parent continuous search. The adopted case is `replacement`.

For an unresolved pair the photocentre semimajor axis is proportional to |q−ℓ|, where ℓ is the satellite's fraction of the total light in the observing band. A [sensitivity check](results/benchmark.csv) for q = 0.05–0.10 assumes ℓ = q/2 and the same total mass. This is an illustrative choice. If ℓ = q, astrometry of the unresolved pair would give no information on f through this wobble.

[The selection experiment](selection.py) explores the fraction F before selection. Suppose the ratio of inclusion probabilities for a host and a non-host is r. Assume the distribution of measurements at fixed status and target is unchanged by selection. Then the mixture fraction in the observed sample is `f = rF / (1 − F + rF)`. Use that value in L(f) and integrate over a uniform prior on F. Changing r also changes the induced prior on f. These are [hypothetical sensitivities](results/selection.csv). The actual r is unknown. Selection that depends directly on a residual, multiplicity or data quality could violate the assumed within-class independence and would need a generative model of data and selection.

## Blind search with injection and recovery

The archived B statistic is the largest improvement over a frequency grid covering 10–300 days. Each frequency adds four sine and cosine terms projected along the scan. Use the original solo cut, the maximum of the four 99th percentiles from earlier noise trials (Gaussian, visit signs, three-day signs and Gaussian with a signal on A). Hold the fitted jitter, parallax scale and observing cadence fixed. Normalized projections of A into the B-only search were below 10⁻⁶. The new independent search uses only B’s actual measurements. The archived shared-parallax and scan-angle checks are tabulated separately. Their assumed distributions of extra motion on A differ between the first 25 and later 34 pairs. Neither affects the solo statistic. The empirical sign perturbations are diagnostic and not an alternative population model.

[The new injections](inject.py) use 4,096 independent randomized Kepler orbits and Gaussian noise vectors per star. The 100–300 day signals are tested on the full search grid. Powers for different masses reuse the same random draws. The 90,112 trials in one population are clustered by target and do not represent 90,112 observed systems. The results table reports the sum of the per-target probabilities of crossing threshold. This sum includes a chance noise crossing even for an injected weak signal. The no-satellite test gives 912 crossings out of 90,112.

For a fixed set of probabilities d_i of crossing the threshold when hosting a satellite, the probability of no reports is bounded above by `∏ᵢ (1−f d_i)`. The upper bound conservatively sets the probability of a false report in an empty system to zero. With no observed reports, solve for a product of 0.05, leaving the cell unconstrained if the product at f=1 exceeds 0.05. [The new limits](results/matched_limits.csv) also allow for simulation error. Use lower one-sided Clopper–Pearson bounds for each d_i with error 0.005/22 per star, then solve for a product of 0.045. The union bound allocates at most 0.05 total error in this idealized experiment for one specified satellite distribution. It does not correct source selection, estimated noise, covariance misspecification, or multiplicity across exploratory hypotheses. The likelihood and threshold analyses answer different questions. Do not combine their endpoints.

## A separate forecast for the imaging targets

[The retained parent simulations](input/forecast.csv) describe the original three-season plan with 16 simultaneous measurements of absolute A and relative B−A, with equal, independent errors per coordinate in the two channels. Their sum cancels the stellar reflex term. The projection in the parent analysis also removes a quadratic, parallax, and directions with a large training-set uncertainty in the wide motion. Kepler orbits with the same isotropic, uniform-eccentricity distribution were tested at the fixed benchmark. Eligibility requires mass fraction at most 1/11 and apocentre within 0.4 times the Hill radius at wide pericentre. This approximate screen is specific to the imaging targets. Use the aggregate over the parent stellar models and validation trials, retaining only systems with ≥500 eligible draws in each contributing subset. No trial of HD 4747 passed the screen. No target in this forecast is added to the 22 observed systems.

In [forecast.py](forecast.py), let dᵢ be the probability of a significant peak at any period, and cᵢ the probability it is significant and within 10% of the actual period. The `passes14` and `right14` rates come from a threshold for each target with a nominal 1% family false-alarm budget across 14 systems. For independent systems, `1 − ∏(1 − f cᵢ)` gives the chance of at least one correctly recovered period. It does not describe confirmation. Use dᵢ for the prospective no-flag calculation. This idealized projection treats test thresholds and simulated efficiencies as fixed. The other rows use the less stringent per-target 1% threshold. Both assume the stated observing precision can be attained. For [an equal-efficiency design](results/survey_size.csv), solve `(1 − f d)ᴺ ≤ 0.05` for the smallest integer N, assuming no other sources of false flags. This is an idealized frequentist calculation separate from the Bayesian likelihood analysis.

## Repeat the checks

Use Python 3 with NumPy and SciPy. The starting reduced measurements and earlier simulation products are in `input`. The original run used Python 3.9.0, NumPy 1.24.4 and SciPy 1.8.0. Small changes in the randomized Sobol sequences or linear algebra are possible with other versions. No credentials, network calls or Slurm jobs are required. To verify the delivered results run `python3 verify.py` from this directory. Generating new output can change checksums, so use a scratch copy for the full replay.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 counts.py
python3 positions.py
python3 positions.py --models floor45,harmonics,jitter03 --rep 4 --power 10 --output calibration.csv
python3 positions.py --keys g210,j0719,j1743,lhs --rep 4 --power 13 --output refined.csv
python3 population.py
python3 robust.py
python3 inject.py --n 4096
python3 benchmark.py
python3 selection.py
python3 forecast.py
python3 explore.py
node check.js  # optional functional check of the offline HTML
```

The independent verification reconstructs the grid peaks from B alone. It checks projected Kepler curves against scalar root solutions and a different coordinate transformation, compares marginal likelihoods against weighted QR at 112 integration nodes, integrates the population likelihood directly, and checks simulation counts, conservative simulation bounds, the benchmark orbits and the inclusion model. Open `index.html` directly for the interactive version. It contains the precomputed numbers and needs no internet connection. In the full survey checkout `python3 build_inputs.py` regenerates the pilot inputs and `python3 verify.py --parent` additionally compares the original survey source hashes. The parent studies used SJTU π 2.0. The small population calculations and independent checks here ran locally.

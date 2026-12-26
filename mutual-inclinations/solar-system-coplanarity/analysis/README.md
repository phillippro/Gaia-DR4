# Do giant-planet pairs require a separate cold population?

[中文研究报告](REPORT_CN.md) · [Original audit](../) · [Model comparisons](results/models.csv) · [Host contributions](results/held_out.csv) · [Transit sample](results/multiplicity.csv)

**The 44 selected hosts do not require a distinct cold population for prediction.** In the baseline fit, a two-Rayleigh model with a specified narrow component gains 3.12 units of held-out log score against one Rayleigh, yet loses 0.93 against a half-normal. The choice of comparison distribution matters. A half-normal places finite density at zero and accommodates closely aligned pairs with one width.

![Posterior fractions within 1.25 degrees and leave-one-host-out prediction under five hypothetical detection efficiencies](results/comparison.png)

## What the comparison measures

Each row uses the same 44 hosts, one source per host in K → H → L order, Gaussian likelihood tails, linear-uniform width priors and angle-independent selection. The first column gives the posterior median and central 95% interval of the fraction below 1.25°. Scores and log evidence are differences from the half-normal, in natural log units. Higher scores favor the row model.

| Population | Fraction within 1.25° | Δ log evidence | Δ held-out score ± paired SE |
|---|---:|---:|---:|
| Half-normal | 5.92% [4.13, 8.37] | 0 | 0 |
| Fisher | 0.75% [0.43, 1.29] | −4.44 | −4.00 ± 2.53 |
| Rayleigh | 0.74% [0.42, 1.28] | −4.49 | −4.06 ± 2.56 |
| Two Rayleighs, free widths | 1.99% [0.62, 27.44] | −2.37 | −2.51 ± 1.01 |
| Two Rayleighs, cold + warm | 13.02% [3.81, 39.52] | −1.12 | −0.93 ± 1.43 |

Both mixtures score below the half-normal in all 14 constant-selection specifications. These fits reuse most of the same hosts. They are correlated sensitivity checks. Several score differences are small compared with their paired uncertainty. A cold subgroup remains possible. In particular, the 13.02% estimate depends on building a narrow component into the model.

**Detection bias can change the ranking.** If aligned pairs are assumed to be four times harder to detect than widely tilted pairs, the cold + warm difference becomes +0.83 ± 2.49. If four times easier, it is −1.02 ± 0.92. The [selection grid](results/selection.csv) is hypothetical. It cannot calibrate the surveys' completeness.

## Run and verify

Use the repository checkout so that the [parent data and code](../../) are available. From this directory, with Python 3.9+ in a clean environment, run

```sh
python -m pip install -r requirements.txt
python analyze.py
python -m unittest -v
python plot.py
```

The calculations need no network access. The reference run used Python 3.9.0, NumPy 1.24.4, SciPy 1.8.0, pandas 2.3.3 and Matplotlib 3.5.1. Floating-point rounding and rendering can vary. The five [input checksums](inputs.sha256) refer to [revision 8ab8d91](https://github.com/phillippro/Gaia-DR4/tree/8ab8d91234bcf1c95276b47747b9fedfa771ba18/mutual-inclinations). If an input changes, use the matching revision in a separate checkout or review and revalidate the new inputs before revising the manifest. For an older local checkout with no parent solar_population.py, the same five verified inputs can be placed in analysis/.parent/.

The tests include numerical node integration, independent leave-one-out refits, label symmetry, detection normalization, a resolved synthetic two-component population, the original 14 Solar System angles and regressions against the [archived subset](../model_sensitivity_summary.csv). A finer baseline run can be generated separately.

```sh
python analyze.py --baseline-only --widths 280 --nodes 52 --out ../work/fine
```

Doubling both integration resolutions changed the baseline Δ held-out scores against the half-normal by less than 0.00014, and threshold medians by at most 0.30 percentage points. Interval endpoints are less stable, with changes up to 0.73 percentage points in the threshold tables. The 56 matching rows in the original 1.25° table agree to rounding precision on the default grid.

## Methods and output guide

### Outer pairs · L1

- [giant_pairs.csv](../../giant_pairs.csv) has 91 summaries. Retaining b–c and the host-level estimate for GJ 876 gives 87 host-study rows. Assign one row per host using source priority KHL, HLK or LKH. A host match does not guarantee identical planet labels. We use the parent project's [quantile reconstruction](../../solar_population.py), including its source-specific interim priors. No new orbit fits or posterior samples enter this analysis.
- [models.csv](results/models.csv) has seven designs under each of two likelihood tails, Gaussian and Student t with four degrees of freedom. Designs vary source priority, width prior, removal of GJ 876, exclusion of four resonance candidates, or removal of reconstructed CDFs with maximum error above 0.03. See [source definitions](../../README.md) for the samples. The Gaussian population is a half-normal in angle, independent of the likelihood-tail choice.
- Widths run from 0.1° to 60° on 140 logarithmic cells. Linear-uniform priors use cell lengths and log-uniform priors use equal masses. The unrestricted mixture sorts two independent widths with the correct permutation weights. The exploratory Cold model uses independent 0.1°–2° and 5°–60° Rayleigh scales with 70 cells each. These chosen bounds define the hypothesis. Each mixture has a uniform mixing fraction integrated with 26 Gauss–Legendre nodes. The cold025, cold50 and cold975 fields describe the assigned mixture weight, distinct from the fraction below a given angle.
- [thresholds.csv](results/thresholds.csv) provides fractions on a 0–1 scale at 1.25°, 2°, 5°, 10° and 15°. F025, F50 and F975 are posterior quantiles of the model CDF. Fmean averages the CDF over the posterior. The evidence is for a continuous distribution and stays the same across thresholds.
- [held_out.csv](results/held_out.csv) gives each host's log predictive score difference. On the chosen grid the score is log Z(all) − log Z(without host). An unknown likelihood normalization cancels between fitted families for the same host. Sum paired differences d across n hosts and estimate SE as sqrt(n × sample variance of d). This is a descriptive spread estimate for small heterogeneous samples. Compare scores only within the same data and assumptions. The suffix of each dlnZ, dLOO or se field identifies its reference model.
- For prior cell mass q and posterior mass p, kl_nats is Σ p log(p/q), and grid_ess is 1/Σ p². This effective count depends on resolution and dimensionality. It measures concentration on the numerical grid. It cannot be interpreted as an independent host count.
- The selection experiment sets S(θ) = [1 + (r − 1) exp(−0.5 (θ/5°)²)] / max(1,r). At fixed sample size and conditional independence of detection and the measurement given θ, each host contributes ∫ L(θ) S(θ) p(θ) dθ / ∫ S(θ) p(θ) dθ. Mix component numerators and denominators separately before taking their ratio. Report the implied pre-selection CDF under each assumed curve. Real detection and estimation may share noise and depend on orbital periods, eccentricities, masses, distance and the observing window.

### Solar geometry and inner–outer alignment · L2 and L3

[geometry.csv](results/geometry.csv) reconstructs the J2000 poles from [mean elements](../../solar_elements.csv), weighting by GM × √[a(1−e²)]. The inner four and outer four angular-momentum vectors differ by **0.940°**. The Earth–Moon barycentre (EMB) and Jupiter differ by **1.304°**. These are distinct benchmarks. Only the latter has the same two-orbit geometry as the transit comparison.

[projected.csv](results/projected.csv) fits the [28 DR4-based summaries](../../constraints.csv) using the parent [node-integrated Fisher likelihood](../../population.py). The M terms use folded inclination offsets with reported errors. D terms use rounded minimum angles and an assumed 5° uncertainty. The inner offset is fixed to the tabulated value, including zero when unavailable. The baseline prior is log-uniform over the parent width grid restricted to 0.5°–60°, with κ = 1/σ² for σ in radians. Widths are model scales, distinct from individual tilts.

[multiplicity.csv](results/multiplicity.csv) compares independent widths for 22 single-transit and six multi-transit hosts with one shared width. The strict split gains **3.56 ± 1.80** held-out log units. Median widths are **17.13°** and **1.84°**, respectively. The six-host result is prior sensitive. A linear-uniform prior changes the multi-transit width to **3.95°** and the median fraction within the EMB–Jupiter angle from **22.2% to 5.3%**. Other checks vary the D errors, retain only M, or use the broader compact-system definition. Transit selection and host properties can confound this unadjusted comparison.

**Scope.** The two samples share no exact host names. The available measurements do not identify a joint distribution of inner flatness, outer flatness and the offset of their mean planes. A joint analysis needs linked architectures, orbit-posterior draws with documented interim priors and a calibrated selection model. Multiplying these marginal results would give an unsupported estimate of Solar System rarity.

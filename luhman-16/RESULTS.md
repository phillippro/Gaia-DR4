# Luhman 16 AB and the 214.48-day signal

**23 December 2026 · Observational pilot with conditional simulations**

> **2 January 2027 update.** Use the [joint two-filter survey](two_filter/periods/README.md) for the 10–400 day mass limits and the [dedicated test](two_filter/README.md) for the 214.48-day benchmark. These analyses refit the binary, separate HST frames and noise after every injection. The [single-filter study](refit/README.md) covers 16 periods. The pilot below records the earlier fixed-weight experiment.

Gaia DR4 and HST show **no compelling signal at 214.48 days** on either component. The largest peak over 10–400 days occurs at 28.30 days. It falls below both simulated 1% global thresholds. The sensitivity tests leave room for a companion of 0.1793 Jupiter masses at 214.48 days.

[Fit parameters and provenance](results/summary.json) · [Reproduction](#reproduction) · [Student guide](README.md)

![Gaia residuals, HST position checks, the two-host scan and recovery fractions](results/diagnostics.png)

## Which source is A?

We use the orientation of **B relative to A** in [Bedin et al. (2017), Tables 1 and 7](https://academic.oup.com/mnras/article/470/1/1140/3896221). The source labels in [Gaia Collaboration (2026), Fig. 7](https://arxiv.org/pdf/2612.03619#page=12) run in the opposite order. Compare results by full source ID.

| Working label | Gaia DR4 source ID | Finite AF CCDs | AGIS-used CCDs | Visits | Multipeak visits |
|---|---|---:|---:|---:|---:|
| A | `5353626573566855040` | 819 | 701 | 80 | 24 |
| B | `5353626573563200384` | 782 | 659 | 75 | 25 |

The Gaia-only orbit predicts the closer of the two possible orientations for **all 36 HST exposures**. The root mean square of the two-dimensional position error before fitting any HST offsets is **2.00 mas** for this assignment and **1,167.24 mas** with the labels reversed. The exposures span 12 visits. A separate [Gaia Archive](https://gea.esac.esa.int/archive/) check gives the same primary ID as our working A, with a catalog mass ratio of 0.83337. We did not use the catalog orbit as a prior.

~~~sql
SELECT source_id,source_id_secondary,mass_ratio,period,parallax
FROM gaiadr4.resolved_pair_orbit
WHERE source_id IN (5353626573566855040,5353626573563200384)
~~~

## What caused the large residual scatter?

The 1,360 accepted CCDs give 155 component visits, with 70 simultaneous A/B pairs and 15 singletons. The original downloader's 83 pairs precede the AGIS cut. We keep all visits with at least four usable AGIS CCDs and fit each component on its own scan directions. No retained visit has the blended flag.

For source `5353626573563200384`, one visit at J2015.8844 with neither a multipeak nor a blended flag, transit `41607013688940420`, contributes **92.7%** of the unweighted sum of squared CCD residuals. The median residual of its nine CCDs is −133.3 mas. This is a coherent visit displacement. Its cause remains unknown. The multipeak cut alone misses it.

| Gaia-only residual diagnostic in mas | A | B |
|---|---:|---:|
| RMS of all selected CCDs | 2.29 | 16.32 |
| RMS excluding each source's largest visit | 2.09 | 4.44 |
| RMS on visits with inlier probability ≥ 0.5 | 2.09 | 3.15 |
| Number of visits below 0.5 | 1 | 7 |

All three RMS values for a given source use the same robust binary fit. The sample changes between rows. A separate isolated excursion remains visible on AF3 of B transit `117335038884595274`. The fit uses a median per component visit to reduce the influence of isolated CCD excursions.

## Binary orbit and period tests

| Fit | Binary period (yr) | Eccentricity | M_B/M_A | Parallax (mas) | A mass (M_Jup) | B mass (M_Jup) |
|---|---:|---:|---:|---:|---:|---:|
| Gaia | 24.89 | 0.315 | 0.8274 | 501.45 | 35.08 | 29.02 |
| Gaia + HST F814W | 26.28 | 0.340 | 0.8279 | 501.42 | 34.99 | 28.97 |

These are local best fits. The measured arc covers about one fifth of the orbit. Omitting one integer Julian year at a time gives joint periods of 26.06–26.90 years, mass ratios of 0.8248–0.8323 and parallaxes of 501.31–501.57 mas. These ranges describe sensitivity to sampling. They carry no posterior coverage guarantee.

For each fixed-period test we refit the orbit and jitter, adding four coefficients for the projected circular motion of one host. Each cell below gives **2Δln L at 214.48 days** relative to the binary on the same sample. Compare each value to zero within its row. We also scan exactly 214.00 days for comparison with the original demonstration.

| Sample and fit | Host A | Host B |
|---|---:|---:|
| Gaia, Gaussian | 4.11 | 3.84 |
| Gaia, Gaussian after 4σ or 5σ cuts | 1.72 | 0.46 |
| Gaia, mixture | 1.82 | 0.42 |
| Gaia, mixture excluding multipeak and blended visits | 2.32 | 1.58 |
| Gaia + HST F814W, mixture | 2.80 | 1.52 |
| Same, with two additional HST drift terms | 3.28 | 1.97 |
| Gaia + HST F606W, mixture | 1.30 | 1.34 |

Both clipping cuts retain 79 A visits and 68 B visits. Omitting one year at a time leaves the joint improvements in the ranges 1.64–3.89 and 0.92–2.01 for A and B. The HST-only check fits the short arc with independent cubic or quartic trends in east and north. At 214.48 days the corresponding reductions in χ² are 2.08 and 3.04 for F814W, and 1.81 and 1.52 for F606W. Relative positions alone cannot distinguish the hosts.

### Blind search and simulations

The search projects out the binary's local derivatives at the null fit, including the HST frame offsets in the joint run. The score is the decrease in weighted sum of squares from a four-column projected sinusoid. This statistic differs from the nonlinear likelihood improvements above. We use a frequency step ≤ 1/(5T), where T is the data span in days. Only 10–400 days and both hosts enter each maximum. An extension to 600 days and the annual sidebands are diagnostics.

| Search | Largest peak | Score | 99th percentile, visit / Gaussian | Global tail, visit / Gaussian |
|---|---:|---:|---:|---:|
| Gaia | 28.29 d, A | 14.72 | 29.30 / 28.06 | 91.1% / 72.7% |
| Joint | 28.30 d, A | 14.45 | 17.87 / 27.72 | 10.4% / 65.7% |

Each calibration uses 10,000 null draws. The visit experiment multiplies leverage-adjusted residuals by random signs, using one sign for simultaneous A and B and one for the two HST coordinates in a visit. The other experiment draws independent Gaussian residuals at the fitted effective precisions. The global tail is (1 + number of simulated maxima at least as high as observed)/(1 + number of draws). Both calibrations condition on the fitted weights and linearized orbit. The difference between them cautions against interpreting a single tail fraction as an absolute false-alarm probability. The search variants are separate diagnostics.

We injected circular reflex motion before the weighted projection, drawing uniform phase and node and isotropic orientations. The grid covers 100, 214.48 and 300 days, both hosts and 0.054, 0.179275, 0.30, 0.50 and 1.0 Jupiter masses. There are 300 trials per cell. Success requires the correct host, a peak above the corresponding 99th percentile and a frequency error below 1/(2T).

| Conditional recovery at 214.48 d and 0.179275 Jupiter masses | A | B |
|---|---:|---:|
| Gaia, visit resampling | 6/300 | 7/300 |
| Gaia, independent Gaussian | 7/300 | 10/300 |
| Joint, visit resampling | 219/300 | 248/300 |
| Joint, independent Gaussian | 133/300 | 183/300 |

The predicted joint reflex semimajor axes are 0.578 and 0.655 mas. Recovery changes substantially with the noise law. **The fixed-weight pilot cannot establish a companion mass limit.** The [follow-up](refit/METHODS.md) injects before CCD aggregation and refits the orbit, outlier probabilities and covariance in every simulation. Later HST epochs and an independent frame calibration remain future work.

## Methods and scope

- Gaia inputs come from [ESA DataLink](https://gea.esac.esa.int/data-server/data) through [the repository downloader](../archive.py). We add the supplied barycentric time correction once, rotate each local scan vector into the tangent plane of A and account for each source's reference point. Visit medians retain the median formal error without a square-root reduction.
- The HST reader checks the [INAF preprint](https://www.media.inaf.it/wp-content/uploads/2017/06/preprint_MEDIA-INAF.pdf) checksum and extracts Table 7. The 36 rows match the published values. For each visit we average the two F814W positions and retain the RMS quoted uncertainty per axis. The F606W exposure is a separate control. We use the tabulated Julian years as given. The 2017 series covers fewer epochs than [Bedin et al. (2024)](https://arxiv.org/abs/2403.08865).
- The orbit uses one barycentre, linear proper motion, parallax, first-order perspective terms at 22.2 km/s and one visual Keplerian orbit. For R = B−A and q = M_B/M_A the displacements are −qR/(1+q) and R/(1+q). The search bounds are 12–60 years, 0.001–0.85 in eccentricity, J2015.5–2020.5 in periastron epoch and 0.3–3 in q. The HST relative positions have two free frame offsets. Full space motion, differential light time, reference-star covariance and three-body dynamics remain outside this model.
- The normalized likelihood combines a 95% narrow Gaussian with a 5% broader Gaussian. Each group has fitted jitter. The broad term adds 30 mas for Gaia and 3 mas for HST in quadrature. HST coordinates share the same outlier probability. The fitted Gaia likelihood treats the component visits independently. The paired resampling preserves simultaneous residual patterns. Clipping begins with mixture residuals divided by the quadrature sum of formal error and fitted jitter, then iterates Gaussian fits up to five times.

## Published tables

| Quantity | Gaia | Gaia + HST |
|---|---|---|
| Period scores and Gaia sampling windows | [Gaia scan](results/gaia_periods.csv) | [Joint scan](results/joint_periods.csv) |
| Recovery with visit resampling | [Gaia trials by cell](results/gaia_recovery.csv) | [Joint trials by cell](results/joint_recovery.csv) |
| Recovery with independent Gaussian noise | [Gaia trials by cell](results/gaia_gaussian_recovery.csv) | [Joint trials by cell](results/joint_gaussian_recovery.csv) |
| Year omission | — | [Seven refits](results/seasons.csv) |

In the scans, `blind` marks the frequencies used to select the peak. In the recovery tables, `wrong_host` counts above-threshold detections on the other component. `alias` counts detections on the injected component outside the frequency tolerance. The interval columns give 95% Wilson limits on the simulated recovery fraction.

## Reproduction

Run from `luhman-16/` with the parent `archive.py` present. The first run needs the public archives. For a cached replay append `--offline` to **both** data commands. Use a separate output directory for experiments.

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
python run_joint.py --data observed --out joint_fit --seed 21448 --nulls 10000 --trials 300
python plot_joint.py --input joint_fit --out joint_fit/diagnostics.png
python test_demo.py
python -m unittest -v test_joint
python verify_results.py --run joint_fit
~~~

Run `python verify_results.py` without downloading observations to check the published tables against the summary. With `--run joint_fit` the checker also compares the replayed tables and recounts the simulated detections and null maxima.

The original demo and eight joint-fit checks passed. Offline runs with SciPy 1.8.0 and 1.13.1 gave the same reported peaks, recovery counts and diagnostic image. The saved reference run uses 1.13.1.

The [reference summary](results/summary.json) records input and code hashes, archive requests, versions, settings and fit results. The archive integration test requires the local Gaia tables and HST PDF. The remaining tests run on synthetic data.

| Local output under `joint_fit/` | Contents |
|---|---|
| `ccd_audit.csv`, `alignment.csv` | CCD flags, residuals and masks, HST predictions with both signs |
| `*_visits.csv`, `seasons.csv` | Membership, inlier probabilities, weights and year omissions |
| `*_periods.csv` | Host scores and Gaia sampling windows |
| `*_null.csv`, `*_injections.csv` | Simulated maxima and trial geometry |
| `*_recovery.csv` | Fractions, Wilson intervals, wrong hosts and aliases |
| `summary.json`, `diagnostics.png` | Fit details and rendered diagnostics |

In the simulation filenames `_gaussian` denotes the independent Gaussian noise experiment, using the same robust-fit weights. In the JSON fit list `gaia_gaussian` denotes the separate Gaussian fit to the real data. The raw observations, intermediate tables and simulation draws stay local.

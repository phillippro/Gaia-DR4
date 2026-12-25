# Data and conventions for the HD 4113 Letter

[Student overview](README.md) · [Full observing inventory](../calibration/inference/README.md) · [Model and priors](paper/model.tex) · [Bibliography](paper/references.bib)

[Dynamics and direct checks](DYNAMICS.md) describe the 1 Myr experiments and the separate 200 kyr examples. The integration time is a lookback from the common fitted epoch.

## Observations and reductions

The [public runner](../calibration/coralie/published.py) uses the same absolute astrometry and velocity series in all four fits. It downloads missing archive inputs with `--fetch`. The source tables and local posterior samples stay under `hd4113/calibration/work/`.

| Data | Selection and calibration |
| --- | --- |
| [Gaia DR4](../calibration/inference/epoch.py) | Source `5000774703569900800`. Use 679 along-scan CCDs flagged `used_by_agis_al` across 77 transits. The catalog acceleration solution reports 552 good observations. Their individual identities remain uncertain. Fit independent CCD noise and a shared offset variance within each transit. |
| [Hipparcos-2](../calibration/posterior/GRAVITY.md) | HIP 3391, 97 scans in 30 satellite orbits from the ESA 2014 Java-tool reduction. Restore the catalog projection and subtract the scan projection of the Hipparcos minus DR4 frame correction once. The global calibration uses 49,478 control stars outside a 22° region. The 1,874 controls in the region are withheld. The projected correction has an rms of 0.791 mas. Marginalize over five residual frame terms. |
| [Radial velocities](../calibration/coralie/dataset.py) | 442 [CORALIE DR1](https://doi.org/10.18727/archive/106) velocities after quality cuts, split into 119, 93 and 230 per era. Add 17 public [HIRES](https://doi.org/10.3847/1538-3881/aa66ca) velocities from DACE, split into four and 13 at JD 2453237. Fit a zero point and excess scatter for each group. |
| [GRAVITY](../calibration/posterior/gravity.py) | Two 2024 positions from [Roberts et al., Table 4](https://arxiv.org/abs/2612.00740). Retain the formal coordinate correlations and add 0.10 mas per axis independently per epoch and 0.10 mas per axis shared across both nights. Their 4.865-day displacement is an in-sample diagnostic. |
| [SPHERE](../calibration/inference/setup_fit.py) | H uses four IRDIS H2 epochs. L uses the published pair from [Cheetham et al., Table 3](https://doi.org/10.1051/0004-6361/201630136) with quoted radial and angular errors. W withholds every SPHERE position. S rotates the first H vector to 41.3° at fixed separation, date and covariance. The 2017 K1 and J3 positions enter none of these fits. |

For Hipparcos the fitted offsets at J1991.25 are approximately −0.125 and +1.097 mas in east and north, +0.026 and −0.238 mas/yr in the respective proper motions, and +0.152 mas in parallax. The runner checks the sign against every original scan. Calibration uncertainty remains in the joint solution.

## Reading the imaging data

- [H2 inputs](data/h2.json) give unshifted C minus A offsets in mas, the mean recovery bias in mas, the sample covariance of injection errors in mas², the plate scale in mas/pixel, and selection diagnostics. [The measurement table](data/sphere.tsv) has rounded offsets, marginal errors, field rotation and recovery counts. Use the JSON to build the likelihood.
- For each epoch, start with the recovery covariance plus the outer product of the mean bias. Add 1.5 mas per coordinate for processing and 1.6 mas for centering in 2018 or 3 mas otherwise, in quadrature. A 0.11° pupil error and 0.020 mas/pixel plate error are common to all H2 epochs. North errors of 0.052°, 0.063° and 0.051° are shared within 2016, 2018 and 2019, respectively. The common modes create correlations between epochs. The [independent covariance check](analysis/checks.py) reconstructs these terms.
- The [matched filter](../calibration/sphere/matched.py) measures positions in registered images. In 2016 and 2019 the north corrections come from ESO products `ADP.2026-02-23T12:53:10.533` and `ADP.2026-02-23T12:53:10.426`. The [classical ADI check](../calibration/sphere/classical.py) uses a [47 Tuc field](../calibration/sphere/blind_plate.py) and the same target exposures. Its [full, odd and even centroids](data/classical.json) serve as checks only. The notebook tests the transformation from offsets to angles.
- The [22-record IFS inventory](guide/ifs_2016.tsv) identifies a separate channel for the next investigation. It contains ESO archive metadata and links. For a detector-level analysis retrieve the relevant exposures and calibrations from [ESO](https://archive.eso.org/), preserve the raw headers and record the calibration choices. The [research plan](guide/Research_plan.md) lists the needed checks.

## Quantities, units and time

Offsets are east and north, in that order. Position angle increases from north through east. The planet's argument of pericenter describes the stellar reflex. The [projection code](analysis/projection.py) subtracts the motion of A around the inner barycenter from the outer Jacobi vector. For the outer orbit, `i_C < 90°` implies increasing position angle. The mutual inclination needs both nodes as well as both inclinations. The `retrograde` field counts samples in which the two orbital angular momenta make an angle greater than 90°. It says nothing about the stellar spin.

- `P_b` is in days, `P_C` in Julian years, `Tp_b` and `Tp_C` in JD, semimajor axes and state positions in au, state velocities in au/yr, and RV amplitudes, offsets and jitters in m/s. The star's mass is in solar masses. Companion masses use Jupiter masses. Inclinations, nodes, orbital angles and `mutual` are in degrees. The state variable `PA` is in **radians**. Forecast `pa_deg` is in degrees.
- Parallax, positional offsets and `J_Hip` are in mas. Proper motions are in mas/yr. `J_Gaia` and `J_CCD` are in microarcseconds. The color prior width is 0.000085 inverse nm.
- The SPHERE dates follow the reduction's mean MJD UTC plus 2400000.5 or the literature epoch. The [forecast tool](analysis/forecast.py) accepts JD TDB. The planning example uses 2027 August 15, 07:50 UTC. Its predicted intervals describe latent positions before a measurement error is added.

## Results and reproducibility

| File | Contents |
| --- | --- |
| [runs.json](results/runs.json) | Reference run names, seeds, input counts, relative positions by label and SHA-256 of the observation rows followed by the imaging covariance in native floating-point storage |
| [posteriors.tsv](results/posteriors.tsv) | 52 full-chain summaries per fit, with 2.5, 16, 50, 84 and 97.5 percentiles, split rank R-hat, bulk and tail effective sample sizes |
| [predictions.tsv](results/predictions.tsv) | Four sky quantities per fit at nine dates, including checks and the 2027 forecast |
| [values.json](results/values.json) | Event fractions, prediction residuals, covariance checks, sensitivity to GRAVITY floors and conditional forecast performance |

Each reference run used 24 chains with 3,000 burn-in steps and 16,000 retained steps per chain. Every twentieth retained draw supplies the 19,200 joint states per fit used for sky predictions. The [sampler](../calibration/coralie/sampling.py) restores linear parameters, including parallax. The [likelihood](../calibration/posterior/likelihood.cpp) integrates over those parameters for sampling. Avoid comparing absolute log densities across different observation sets.

The reference files came from Python 3.9 with NumPy 1.24.4, SciPy 1.8.0, Matplotlib 3.5.1, Astropy 6.0.1 and a C++17 compiler. Different numerical environments can change the input bytes and Monte Carlo paths. Inspect selections, convergence and intervals before interpreting differences. Preserve the reference files when experimenting and record the exact configuration and hashes of each new run.

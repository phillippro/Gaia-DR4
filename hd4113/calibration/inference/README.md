# HD 4113 joint orbit inference

[Project](../../README.md) · [Gaia profiles](../README.md) · [Hipparcos model](../posterior/README.md) · [Frame tie](../posterior/GRAVITY.md) · [Dynamical experiments](../dynamics/README.md)

Run the commands below from `hd4113/calibration`. Start with the published positions to exercise the full Hipparcos, Gaia, velocity and relative astrometry likelihood. More extensive fits use new reductions or separately supplied instrument files. Each fit has its own name and input manifest.

## Public archive comparison

Install Python, curl with parallel transfers and a C++17 compiler. Use a virtual environment. The public comparison needs the posterior dependencies only.

```sh
python3 -m pip install -r posterior/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
sh inference/build.sh
python3 coralie/published.py --fetch
python3 coralie/published.py --sample --workers 4
```

[The driver](../coralie/published.py) downloads missing products only when `--fetch` is present. The initial download is about 400 MiB, including the ESA Hipparcos Java-tool archive. Reserve additional space for the sampler and run in a fresh checkout. Keep the observation cache and all chains in the ignored `work/` directory. For an offline data and numerical check, omit both flags. Run with standard Python settings so that assertions remain enabled.

| Source | Input to the likelihood | Verification |
|---|---|---|
| [Gaia DR4](../README.md#observed-gaia-data) | 679 CCD measurements in 77 transits | File digest, exact source ID, AGIS selection and design rows. The count differs from the 552 reported for the acceleration solution. |
| [ESA Hipparcos-2](https://www.cosmos.esa.int/web/hipparcos/hipparcos-2) | 97 scans in 30 satellite orbits for HIP 3391 | Refit the five catalog terms, check the original record digest and compare every projected correction with the raw abscissa. |
| [CORALIE Legacy DR1](https://doi.org/10.18727/archive/106) | 119, 93 and 230 RVs in the three instrument eras | Match the 446 ESO products by both target name and sky position. Check primary header checksums, time scale, units, pipeline and quality. |
| [Public HIRES velocities](https://arxiv.org/abs/1702.03571) | 4 pre-upgrade and 13 post-upgrade velocities | Select public, current, quality-passing DACE products and verify the reference. |
| [SPHERE, Table 3](https://doi.org/10.1051/0004-6361/201630136) and [GRAVITY, Table 4](https://arxiv.org/abs/2612.00740) | Two SPHERE and two GRAVITY east/north positions | [Transform the image uncertainties](setup_fit.py) to the tangent plane. Include GRAVITY calibration terms of 0.10 mas per coordinate shared across epochs and 0.10 mas per coordinate per epoch. |

The global frame fit excludes HIP 3391. It trains on 49,478 stars and holds back 1,874 in the 22° target cone. At J1991.25 the fitted Hipparcos minus DR4 terms, in east, north, east motion, north motion and parallax order, are −0.125 mas, +1.097 mas, +0.026 mas/yr, −0.238 mas/yr and +0.152 mas. The scan projections are subtracted once, with an rms correction of 0.79 mas. Five Gaussian residual frame terms correlate the corrected scans. The driver also compares the compiled likelihood to a dense calculation with direct orbit integration.

The run named `published` selects `--source public_esa --case joint_old`. The two arguments control the velocity and Hipparcos inputs and the imaging selection, respectively. Using the source argument alone selects the separate H2 reductions. The early imaging choice affects the inferred direction of motion. Treat `published` as a comparison with specific literature measurements.

The sampler saves 24 chains of 16,000 states after burn-in, including conditional draws of all linear parameters. For an existing run the same command verifies the configuration and resumes where possible. Use one process per output directory. Each process can launch up to four workers. To inspect the result, run

```sh
python3 - <<'PY'
import json
from pathlib import Path
import numpy as np
folder = Path("work/inference/samples/published")
report = json.loads((folder / "summary.json").read_text())
print(report["input"]["labels"], report["input"]["n_rv"])
with np.load(folder / "full_posterior.npz") as draws:
    for name in ("m_b", "m_C", "i_C", "mutual"):
        x = draws[name]
        assert x.shape == (24, 16000)
        print(name, np.quantile(x, [0.16, 0.5, 0.84]), report["diagnostics"][name]["rhat"])
PY
```

Masses are in Jupiter masses and inclinations in degrees. Check the full diagnostics before interpreting any intervals. The driver flags any split rank R-hat of at least 1.01 or bulk or tail effective sample size at or below 400. It also checks each retained array against the compact export and recomputes all five percentiles for each reported field. Convergence within this model cannot resolve calibration or selection uncertainties.

The [public comparison record](../results/published_check.json) lists input digests, instrument counts, frame terms and convergence diagnostics from a run with 384,000 retained states. Across 52 fields the maximum split rank R-hat was 1.00107. The minimum bulk and tail effective sample sizes exceeded 25,700 and 19,600. Different floating-point environments can change the sampled paths. Compare the data selection and convergence diagnostics before comparing fitted intervals.

## Imaging comparisons in the student Letter

[Read the draft](../../student/HD4113_Letter.pdf) or [start with the notebook and data notes](../../student/README.md). The public driver also supports four SPHERE treatments. The default command above still selects L. With the same dependencies and cache, run

```sh
python3 coralie/published.py --imaging all
python3 coralie/published.py --sample --imaging all --workers 4
```

| Flag | Run directory | SPHERE treatment |
| --- | --- | --- |
| `--imaging H` | `public_esa` | Four H2 positions from the [reduced measurements](../../student/data/h2.json) |
| `--imaging L` | `published` | Two published positions |
| `--imaging W` | `blind_esa` | Withhold all SPHERE positions |
| `--imaging S` | `swap_esa` | Artificially replace the first H position angle with 41.3° while retaining its radius and the original covariance |

Each comparison keeps both GRAVITY epochs. A finished H run from the original local reduction can be checked against the same input matrix. For a [noise sensitivity test](../../student/guide/Research_plan.md), add `--transit-uas 30` or `--transit-uas 60` to `--imaging H`. Each variant uses its own output directory.

## Optional analyses

The sections below describe research variants. They need additional observations, intermediate fits or both. Keep observations, supplementary series, chains and private working documents outside version control. The [student directory](../../student/README.md) contains the selected public summaries and manuscript sources.

- **Synthetic and regression checks.** After building the libraries below, `sh inference/checks.sh --unit` runs three test suites. The four Gaia data tests require `work/epoch.xml`. The complete `sh inference/checks.sh` also needs legacy and extended chains and the additional data described below.
- **Additional reductions.** Run imaging and velocity checks only with the corresponding files and instrument configuration. A missing instrument requires a model with that instrument omitted.

## Environment

Use a Python environment with NumPy, SciPy, Astropy, Matplotlib, scikit-learn and the pinned REBOUND release. A C++17 compiler is required. On macOS the build uses the active SDK. The full test suite includes the direct dynamics tests and uses a C compiler as well.

```sh
python3 -m pip install -r inference/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export MPLBACKEND=Agg
sh posterior/build.sh
sh dynamics/build.sh
sh inference/build.sh
```

The final command builds `work/inference/likelihood.so` from the C++ source shared with the earlier fit. The old and new interfaces have separate entry points. The joint sampler generates substantial intermediate files. Avoid concurrent runs with the same fit name. Keep the completed directories intact. A completed run has `complete` containing the SHA-256 digest of `summary.json`. An existing name with a different model, data matrix, or run configuration is rejected. Choose a new name for a modified run.

## Data and calibration

1. **Gaia.** The fixed-template workflow caches the [epoch VOTable](https://gea.esac.esa.int/data-server/data?ID=5000774703569900800&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA) as `work/epoch.xml`. [epoch.py](epoch.py) uses individual astrometric-field measurements, scan directions, parallax and color factors, and TCB barycentric corrections. The orbital clock is TDB. The extra source-solution check requires the DR4 source and acceleration CSVs and the ESA [source-update package](https://doi.org/10.5281/zenodo.20924676) in `work/inference/gaia-supdate-main/src`. No catalog acceleration or proper-motion anomaly from these scans is added as an independent datum.
2. **Hipparcos.** [prepare.py](../posterior/prepare.py) records the catalog and local query. [global_frame.py](../posterior/global_frame.py) contains the all-sky query and the robust spatial fit. Treat identifiers as integers. Rebuild the frame with `python3 posterior/global_frame.py`. The output `n` counts training objects after holding out the target cone. The pipeline first reconstructs the Hipparcos abscissae in a tangent plane. It subtracts the five-component Hipparcos minus DR4 correction projected on each scan, retaining a Gaussian residual frame uncertainty. The frame is evaluated at J1991.25. The target is absent from both training and validation. The separate control set for CCD noise is defined before the astrometric-difference cuts.
3. **Hipparcos versions.** The primary comparison uses `HD4113_hip2.abs` in the authorized data directory. To create the independent public version, save the [ESA archive](https://www.cosmos.esa.int/web/hipparcos/hipparcos-2) at `work/hip2/hip2_java.zip`. Run `python3 inference/hip_check.py --archive` to extract HIP 3391. Only the original abscissa residuals and catalog values enter a reconstruction. The 1997 FAST and NDAC check uses the separate ESA response at `work/hip2/hip1.html`. It is excluded from all fits to the new reduction.
4. **Velocities.** [sources.py](../coralie/sources.py) records the ESO and DACE requests. `python3 coralie/sources.py` prepares the public archive cache. `python3 coralie/timing.py` tests the clock against an independent barycentric calculation. The new series replaces the old CORALIE reduction. It includes only passed exposures, with separate 1998, 2007 and 2014 eras. The public fits add two HIRES groups. For the extended analysis set `HD4113_DATA` to the authorized directory containing the three private files `HD4113_MIKE.vels`, `HD4113_KECK.vels`, `HD4113_PFS.vels` and the Hipparcos file. The optional historical regression and RV provenance checks also require the legacy files. The project does not supply those files. To compare a separate original PFS file during the optional provenance audit, set `HD4113_PFS_ORIGINAL` to its path.
5. **Imaging.** [sphere/sources.py](../sphere/sources.py) and [archive.py](../sphere/archive.py) give the public observation and calibration inventory. The stages are extraction, registration on satellite spots, template validation, science and injected-source fits, and independent orientation checks on 47 Tuc. [matched.py](../sphere/matched.py) writes the per-night reductions in `work/sphere/science`. Use `--inject` for the error estimates. [setup_fit.py](setup_fit.py) builds the east/north covariance, including shared pupil, north, scale and interferometric errors. The baseline uses the four H2 nights and the two published [GRAVITY positions](https://arxiv.org/abs/2612.00740). [interferometry/archive.py](../interferometry/archive.py) inspects ESO products separately. No uncalibrated visibility, additional acquisition file, provisional K1 or J3 position enters this baseline.
6. **Control-star CCD errors.** Generate `work/inference/gates/requests.json` with `python3 inference/gate_stars.py`. Each entry pairs a target path with an ESA DataLink URL. Save each response in that directory, then run `python3 inference/gate_calibrate.py --refresh` and `python3 inference/field_transits.py`. The all-sky frame fit uses catalog data. The field noise check instead uses within-transit contrasts in the individual observation files.

## Production recipes for additional data selections

Each call trains pilots, fits fixed mixture proposals and starts four groups of six production chains. The explicit `--proposal` option reuses a proposal for a compatible fit. Each target density is evaluated anew. Pilot draws and burn-in are excluded. Default burn-in is 3000 steps per chain. Full fits restore the linear coordinates at every retained state. Other tests report all nonlinear draws and restore the linear coordinates every 20th step.

```sh
python3 coralie/sampling.py extended --full --keep 24000 --chunks 6
python3 coralie/sampling.py public --source public --full --keep 20000 --chunks 6
python3 coralie/sampling.py public_esa --source public_esa --full --keep 16000
python3 coralie/sampling.py extended_nightly --source nightly --proposal extended --keep 16000
python3 coralie/sampling.py extended_gp --case joint_gp --full --keep 18000 --chunks 6
python3 coralie/sampling.py extended_rvt6 --case joint_rvt6 --keep 16000 --chunks 6
for model in nohip nosp nogravity old gate4 gaia0 fixed60 fixed60_gaia0
do
  python3 coralie/sampling.py "extended_$model" --case "joint_$model" --keep 16000
done
python3 coralie/sampling.py extended_gate4_gaia0 --case joint_gate4_gaia0 --keep 18000
python3 coralie/field_check.py --refit physical
python3 coralie/field_check.py --refit control
```

`public` changes only the RV inventory. `public_esa` also replaces the abscissa distribution. `extended` is the reference fit. `extended_old` changes only the early imaging input. `extended_gaia0` removes the signal of b from the Gaia displacement only. Use that fit solely for the specified model comparison.

Under `work/inference/samples/<fit>/`, `production0.npz` through `production3.npz` contain the sampler traces, including burn-in. `full_posterior.npz` has arrays in chain by retained-step order where the full option was used. `joint_draws.npz` holds a flattened every-twentieth subsample and `param_draws.npz` the corresponding nonlinear states. The stored log density is marginalized over the linear nuisance parameters. In the Student RV model the instrument offsets are explicit. Inspect `inputs.json` for the actual column order, reference epoch, subtracted RV constants and covariance instead of inferring them from a previous fit.

## Sensitivity tests

The screen is exploratory. Use the checked tables from [robustness.py](robustness.py) for inference. It rejects importance weights with effective size below 400, a maximum weight of 2.5% or more, or at least 22% of the mass in one chain. It requires split rank R-hat below 1.01 and bulk and tail ESS above 400 for the separate fits. Some runs named without the suffix `_own` used a proposal trained on the original observations. For three masks and the broader GRAVITY errors, the fixed proposal mixed poorly. Use the target-specific pilots below. A `complete` file alone certifies writing the file and does not certify convergence.

```sh
python3 coralie/stress.py --suite screen --stride 20
python3 coralie/stress.py --suite subsets --stride 80 --size 48
python3 coralie/stress.py --suite periodout --stride 80
python3 coralie/recheck.py --stride 8 --workers 2
python3 coralie/leave.py periodout_22 --keep 12000
python3 coralie/leave.py thin_91107 thin_91115 thin_91126 --own --keep 16000
python3 coralie/leave.py gravity_wide --own --keep 18000
python3 coralie/period_pair.py
python3 coralie/rv_checks.py
python3 coralie/passages.py
python3 coralie/errors.py --case extended
python3 coralie/errors.py --case extended_gaia0
python3 inference/gate_compare.py extended_gate4
python3 inference/gate_compare.py extended_gate4_gaia0
for fit in extended extended_gate4 extended_fixed60 extended_field
do
  python3 coralie/bridge.py --case "$fit" --alt "${fit}_gaia0"
done
python3 coralie/evidence.py
python3 inference/control_transfer.py
python3 inference/rare_gates.py
```

The bridge ratios compare matched data, priors and measures on the velocity offsets. Arbitrary flat-prior normalizations must cancel. These are tests of the **Gaia component** of the stellar reflex already predicted by the RV orbit. Do not use a ratio for models with different velocity inventories. The shifts and amplitudes for the rare gates in [rare_gates.py](rare_gates.py) are sensitivity parameters. Their likelihood conditions the common transit error on gate 4, then integrates each bias analytically and each additional scale numerically. The full GP and Student RV fits use distinct chains. Poorly overlapping RV and fixed field weights in intermediate files are excluded from the final table.

## Predictions and reports

Run from the same directory, using the local caches. The two long integrations condition on different initial states. The wider-star experiment uses six assumed placements and the matching run without that perturbation. Read the [dynamics guide](../dynamics/README.md) for the selection assumptions and stop conditions.

```sh
mkdir -p work/paper/tables work/paper/observing
python3 inference/calibration_audit.py
python3 inference/derived.py extended public public_esa extended_gp extended_rvt6
python3 inference/clock_table.py
python3 inference/predictions.py extended public public_esa extended_nohip extended_nosp extended_nogravity extended_old extended_gate4 extended_gp extended_rvt6
python3 inference/residuals.py extended public
python3 inference/hip_check.py --case extended_nohip
python3 inference/rvs.py
python3 inference/visibility.py
python3 inference/baseline_check.py --case extended --n 240
python3 inference/evolution.py --case extended --n 16800 --workers 3
python3 inference/stellar_perturber.py --n 2400 --workers 2
python3 inference/plan.py --case extended --full
python3 inference/design_checks.py --case extended
python3 inference/calendar_plan.py sky
python3 inference/calendar_plan.py rv --n 1600
python3 inference/rv_coverage.py extended extended_gp
python3 inference/position_margin.py
python3 inference/forecast_checks.py
```

`clock_table.py` uses every nonlinear draw, including auxiliary cases with thinned linear reconstructions. Site time is calculated by undoing the barycentric light-time correction before reporting UTC. Recheck observability, current Earth orientation, exposure timing and telescope constraints before scheduling. None of these forecasts modifies the fitted data.

After completing the extended fits, regenerate local summaries and verify every retained draw in the four full analyses. These steps expect the additional imaging measurements and the supporting sensitivity analyses.

```sh
python3 inference/illustrate.py
python3 inference/manuscript.py
python3 inference/robustness.py
python3 inference/paper_figures.py --base extended
python3 inference/gaia_figure.py
python3 inference/dynamics_figure.py
python3 inference/verify_draws.py
```

[public_replay.py](public_replay.py) assembles the separate public-input engine from the same numerical routines. It uses the remeasured SPHERE H2 inputs, which differ from the published positions in the example above. An optional repeat from `work/paper/public_fit/` with `python3 run.py sample --workers 4 --output ../../inference/public_replay` is checked from the calibration directory with `python3 inference/validate_replay.py`. This last test checks exact reproducibility with the same seed, build and platform. Other numerical environments can differ in floating-point evaluations and subsequent Markov transitions. Compare converged intervals and diagnostics on those systems. Rebuilding the public input archive requires the observational caches and the local remeasured SPHERE table.


## Separate check of the 2016 angle

With the 2016 IRDIS target and lamp crops, inventory, raw 47 Tuc field exposure and Gaia DR4 field extract from the imaging step, run

```sh
python3 sphere/classical.py
python3 sphere/angle_figure.py --output work/paper/angle_check.png
```

[blind_plate.py](../sphere/blind_plate.py) uses both parities to identify 47 Tuc stars without a supplied orientation. [classical.py](../sphere/classical.py) fits the stellar center from the satellite-spot intersections, subtracts a median PSF, derotates on the empirical plate and searches the whole annulus. It measures the brightest peak on all integrations and on odd and even sequences separately. Its orbit-independent checks use the same exposure sequence as the primary H2 measurement. Keep them out of the joint likelihood.

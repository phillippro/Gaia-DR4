# Reproduce the two-host injection study

[Results](README.md) · [Model and statistics](METHODS.md) · [Input provenance](../results/summary.json)

Use the `luhman-16` directory of the complete repository. The downloader needs the parent `archive.py`. No credentials, downloaded observations, compiled libraries or private cluster paths are included in this directory.

## Check the published results

The table check uses the Python standard library. It verifies the run counts, paired host and period grid, empirical calibration, angular scales, detection accounting, mass-limit crossings, numerical audits and confirmation trials.

~~~bash
cd luhman-16/refit
python3 verify.py
python3 explore.py
~~~

Open `work/mass-limits.html` in a browser for the offline comparison. Use `python3 plot.py` to regenerate the two figures after installing the parent Python requirements. Plot files can differ across font and rendering versions. For a separate rendering, copy the results to a new directory under `work/` and use `python3 plot.py --results work/copy` there. The published file checksums refer to the original renderings.

## Inputs and build

From `luhman-16/`, use Python 3.11 or 3.12 with NumPy, SciPy, pandas, Matplotlib and PyMuPDF as specified by the parent requirements. The fits require a C++17 compiler and Make. The default build supports Linux and macOS. On Windows, use a Linux environment. The simulations require only NumPy and the compiled fitter after preparing the data.

~~~bash
python3 -m pip install -r requirements.txt
python3 download.py --out observed
python3 -c "from pathlib import Path; from observations import hst_table; hst_table(Path('observed'), False)"
cd refit
make
make check
python3 prepare.py
python3 prepare.py --band none --out work/gaia.npz
python3 prepare.py --clean --out work/clean.npz
python3 prepare.py --drift --out work/drift.npz
python3 prepare.py --band F606W --out work/f606.npz
python3 prepare.py --independent --out work/independent.npz
~~~

For offline preparation, add `--offline` to the download command and use `True` in the HST cache check. The download and HST commands can both be skipped with the five verified inputs already in `observed/`. Seven synthetic tests run without observations. Archive-dependent checks require the Gaia CSVs and the HST PDF. The input preparation calls the original Python binary fit only for initialisation. The compiled solver then re-estimates the binary and noise.

## Short numerical check

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 campaign.py --out work/example --laws cluster --periods 214.48 \
  --null 100 --holdout 50 --target 50 --coarse --keep 4 --workers 2
python3 reduce.py --variants example --audit --out work/example-report --bootstrap 100
~~~

This exercises the fit and table generation with a small grid. The two host curves appear in `work/example-report/control_limits.tsv`. Fifty trials per mass are insufficient to publish a precise 95% crossing.

## Full analysis

The commands below create the full results under `work/replay/`. Set `N` to the CPUs available to the job. The reference run used separate CPU jobs. This is a substantial computation with millions of simulated data sets. Keep room for the uncompressed and compressed per-draw states. Use a new output directory if inputs, code, or settings change. An identical interrupted campaign resumes from completed batches. The scripts stop on missing fits, non-convergence or manifest inconsistencies.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
N=4
python3 campaign.py --out work/primary --workers "$N"
bash controls.sh "$N"
python3 campaign.py --data work/gaia.npz --out work/gaia \
  --periods 100 214.48 300 365.25 --null 10000 --holdout 2500 \
  --target 1500 --regular 600 --coarse --workers "$N"
python3 reduce.py --all --audit --out work/replay --workers "$N"
python3 reduce.py --variants gaia --audit --out work/replay/gaia --workers "$N"
python3 orientation.py --results work/replay
python3 confirm.py --results work/replay --workers "$N"
python3 expected.py --results work/replay
python3 audit.py --out work/replay
python3 reference.py --out work/replay/reference.tsv
python3 crosscheck.py --out work/replay/crosscheck.tsv
python3 verify.py --results work/replay
python3 plot.py --results work/replay
python3 explore.py --results work/replay --out work/replay.html
~~~

The included Slurm files are examples for the Siyuan CPU partition. Review current site settings before use. The joint library must be built on the compute architecture before using it. Run `run.slurm --out work/primary` via Slurm, then `controls.slurm` and `gaia.slurm` with the prepared inputs available. The Gaia-only comparison can also use a separate directory. Reductions must follow the completed campaigns. Keep builds for different architectures separate. No job submission is required for the local commands above.

## Contents and audits

| Product | Meaning |
|---|---|
| `work/*.npz` | Time, scan and noise information, raw within-visit offsets, initial values and observed solution for each sample. |
| `work/<study>/full/` | All accepted null, blind-winner and fixed-test states per simulation, likelihood gains of the shortlisted signals and differences between the two starting points. |
| `work/<study>/parts/` | Per-batch compact statistics. No raw observations are transferred into the public results. |
| `work/<study>/records/` | Merged trial statistics and a manifest with mass arrays, configuration, file digests, seed and environment. |
| `work/confirm/` | The independent 214.48-day crossing checks and their input settings. |
| `results/summary.json` | Observed fits, settings, optimiser counts and empirical 2.5%, 50% and 97.5% quantiles of the null refits. |
| `results/calibration.tsv` | Null distributions summarised by cutoffs, tail counts, held-out error rates and shortlist tests. |
| `results/recovery.tsv` | Raw counts by injected host, period and mass. `detected` equals `recovered + wrong_host + alias`. `above_observed` and `above_constrained` use the blind maximum regardless of assignment. |
| `results/limits.tsv` | Interpolated masses in Jupiter masses, 95% Monte Carlo interval endpoints and bracket flags. [Definitions](METHODS.md#search-and-decision-rules). |
| `results/nuisance.tsv` | Selected null and injection groups with 16th, median and 84th percentiles of the refitted period, parallax and noise terms. Suffixes 0 and 1 indicate the null and winning alternative. |
| `results/control_*.tsv` | Corresponding entries for the target-period checks. Eccentric injections and injections on the actual residuals reuse the primary calibration. The observed-residual check applies two thresholds to one ensemble. |
| `results/gaia/` | The Gaia-only reference tables and summary. |
| `results/inclination.tsv` | 214.48-day recovery by bins of absolute cosine of inclination. |
| `results/confirmation.tsv` | Independent probabilities at the interpolated masses and the 0.179275 Jupiter-mass benchmark. |
| `results/expected_limits.tsv` | Distribution of the upper limit under the held-out no-planet draws for each of 64 primary curves. |
| `results/coverage.tsv` | Coverage of the true mass and reconstructed upper-limit distributions on the independent injections. |
| `results/checksums.tsv` | SHA-256 digests of the published tables, summaries and figures, relative to the results directory. |
| `results/crosscheck.tsv` | Scores at the joint, Gaia-only and alternative-filter maxima and at 214.48 days under sample changes and year omissions. |
| `results/observed_scan.tsv`, `search_check.tsv` | Full 960-frequency profiles on both hosts and the comparison between shortlists, every interpolated peak and the unrefined grid. |
| `results/restart_check.tsv`, `reference.tsv` | Third-start tests and independent dense-covariance fits with SciPy. |

The state vector reserves 21 positions for the mean model, four for variances, then log likelihood, iterations and solver status. The first four mean parameters are period in years, eccentricity, epoch of periastron relative to J2017.5 and mass ratio. The next five give tangent-plane position, proper motion and parallax, followed by four coefficients of the projected B minus A orbit. Optional HST offsets and drift come next. The four planet coefficients, when present, follow the active binary parameters in east cosine, east sine, north cosine and north sine order. Extra slots are zero. Variances are A, B, HST and common Gaia in square mas. The calibration runs also refit 16 proposals per host to audit the primary eight. Their saved winning state refers to the expanded search, while the detection statistic uses the first eight.

The [initial joint engine](https://github.com/phillippro/Gaia-DR4/tree/fcd310d953e330414005bbbedf14a6729c3c27d6/luhman-16/refit) generated the primary and control simulations. The [Gaia-only extension](https://github.com/phillippro/Gaia-DR4/tree/9f31d9f0b2ee85d8008cbcf474b1aa0ccc686944/luhman-16/refit) generated the Gaia comparison and contains the reduction code for both runs. Both engines use the same joint arithmetic. In a replay of 52 joint null and injection cases the extension gave identical winning hosts, likelihoods and candidate gains. The hashes in each summary identify the exact run sources. The current version supports fresh runs of all experiments. The manifest check will reject an attempt to resume simulations using an engine with different source hashes.

The generator uses seed `1620261223`, deterministic batches of 50 and distinct streams for calibration, injections, hold-out checks and independent confirmation. Geometry can be regenerated with `simulate.geometry`. For the primary injections, the same index refers to the same orbital angles across host and mass. The bootstrap seed is `161695`. Monte Carlo results can vary slightly across compilers and numerical libraries. The per-run digests protect resume operations against accidentally pooling incompatible results.

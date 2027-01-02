# Reproducing the two-filter period survey

[Results](README.md) · [Methods](METHODS.md) · [Analysis choices](PLAN.md)

## Check the distributed results

From `luhman-16/two_filter/periods`, these commands need Python 3.9 or later and only the standard library.

~~~bash
python3 verify.py --checksums
python3 explore.py
~~~

The first command checks the tested periods, mass conversion, trial counts, crossings, confidence calculations, audit records, comparison with the parent studies and SHA-256 digests. It reads the adjacent published results for 214.48 days and for F814W. The second creates `work/period-limits.html` for offline use. Open it in a browser. The files in `results/` contain aggregate results only. Verifying these files cannot independently reproduce the underlying astrometric fits.

## Generate inputs

Use a Linux compute allocation for fitting. The campaign uses many CPU hours and tens of thousands of private checkpoints. Use a shared work directory with ample temporary space and keep `work/` out of version control. The supplied Slurm examples require shared files and Linux fork semantics. Adapt the partition names, interpreter, time limits and memory to the local site. Each worker is single threaded and the pool size follows `SLURM_CPUS_PER_TASK`. The example commands show stage order. **Wait for successful completion at each dependency before starting its consumers.**

1. Follow the [parent input and compilation instructions](../REPRODUCE.md) through `make check` in `two_filter/`. The verified inputs are `refit/work/joint.npz`, `refit/work/f606.npz` and `refit/work/clean.npz`. The shared two-filter library is `two_filter/joint.so`. The three input digests and solver versions are in [summary.json](results/summary.json). Prepared archive hashes can depend on the platform. Compare the [original observation provenance](../../results/summary.json), fitted values, counts and calibration statistics as well.
2. From `two_filter/`, either keep the completed matching parent no-planet batches or generate them with the following command. The 214.48-day planet injections are unnecessary for the new fit.

~~~bash
mkdir -p work
sbatch -c 48 analysis.slurm run.py --variants joint independent drift rho50 clean combined --stages null holdout
~~~

3. From `two_filter/periods/` create the work directory on the shared filesystem, build the exact-period extension, then run the tests. The production build uses GCC 8.5, Python 3.10, NumPy 2.2.6 and SciPy 1.15.3. The portable Makefile omits the production processor flags.

~~~bash
mkdir -p work
sbatch build.slurm
# After compilation
sbatch -p seriallow analysis.slurm -m unittest -v test_periods test_injections test_statistics test_envelope
~~~

## Refit the mass grid

All commands below run from `two_filter/periods/`. Enter the shell variables again in a new session.

~~~bash
models="joint independent drift rho50 clean combined"
controls="independent drift rho50 clean combined"
sbatch -c 56 analysis.slurm calibrate.py --variants $models
sbatch -c 40 analysis.slurm inject_range.py --grids landmarks
sbatch -c 96 --mem-per-cpu=1152M analysis.slurm inject_range.py --grids dense --shard 0 2
sbatch -c 56 analysis.slurm inject_range.py --grids dense --shard 1 2
sbatch -c 48 analysis.slurm inject_range.py --variants $controls --grids landmarks
sbatch -c 48 analysis.slurm inject_range.py --variants joint combined --grids landmarks --layer eccentric
~~~

The two dense commands split sorted non-landmark periods by alternating indices. `--shard i k` takes slice `i::k` after splitting off the landmarks. This affects job distribution only. Run the jobs sequentially if required by scheduler limits. On smaller allocations use additional shards or shorter sets of 200-draw blocks with `--begin` and `--end`. Each output batch is atomically installed. A retry verifies and reuses complete batches. A changed run specification requires a new work directory.

After calibration, make the references. After all required injections and their references, estimate the curves. Each of the following commands consumes the preceding stage.

~~~bash
sbatch -p seriallow -c 4 analysis.slurm references.py
sbatch -c 12 analysis.slurm collect_range.py
sbatch -c 48 analysis.slurm challenge.py --variants $models --layers circular eccentric
sbatch -c 12 analysis.slurm assess.py
~~~

The challenge uses fresh injections at the inferred mass values. Its default is the primary circular model, so include both flags to cover all variants. The four stages can also run on completed subsets using `--variants`, `--layers`, `--grids` or `--shard` where supported. The midpoint study needs both endpoints of every period interval from the completed primary estimates. Run the following separately, waiting for the injections before their assessment.

~~~bash
sbatch -c 48 analysis.slurm challenge.py --midpoint
sbatch -c 8 analysis.slurm assess.py --midpoint
~~~

## Additional numerical checks

These checks are separate from the limit training and validation samples. The matrix fit must finish before the cross-start check. The search-depth and restart checks use independent outputs.

~~~bash
sbatch -p seriallow -c 3 analysis.slurm crosscheck.py --tests matrix
sbatch -p seriallow -c 3 analysis.slurm stationary.py
sbatch -p seriallow -c 3 analysis.slurm crosscheck.py --tests depth
sbatch -p seriallow -c 4 analysis.slurm restart.py
~~~

The independent optimizer may test invalid eccentricities on rejected line-search steps. The cross-start check records any warnings, verifies physical final solutions and compares the two likelihood implementations at identical parameters. The paired restart study calibrates two searches on identical no-planet simulations and compares their decisions on identical planet trials.

## Build the public tables

After all fits, numerical checks, calibrations and assessments have completed, gather the aggregate rows on the cluster.

~~~bash
sbatch -p seriallow --mem-per-cpu=4G analysis.slurm publish.py
~~~

After gathering the tables, run the extra validation selected from those results. This audit uses 10,000 new draws at each of 40 cells. It does not change any fitted thresholds.

~~~bash
sbatch -c 40 analysis.slurm spotcheck.py
# After the repeats finish, preserve their configuration and source digests.
cp work/repeat/manifest.json work/publish/spotcheck.json
~~~

## Extend the model checks to all periods

After primary mass estimation and the control fits, run the independent all-model study. Each task descends the prescribed mass list for one period and host. Completed levels are checkpointed. Use `--shard i k` on the first command to split the sorted 1,008 periods across jobs if needed. Wait for all parts to finish before the second command.

~~~bash
sbatch -c 96 --mem-per-cpu=1152M analysis.slurm envelope.py
sbatch -p seriallow --mem-per-cpu=4G analysis.slurm envelope.py --publish
~~~

The chance of a false passing decision due to simulation error is bounded separately from the nominal 95% limits. See the [ordered test](METHODS.md#blind-limits-across-all-eight-model-choices) and [accounting](results/envelope.json) for the full assumptions. The portable verification checks every stopped sequence, including counts at earlier looks.

## Build the reader tables and plots

Only `work/publish/` is needed for final presentation. Preserve the two parent studies' released tables alongside this study for comparisons. Keep replicated outputs separate from `results/`. These final commands use a single process. Plotting requires Matplotlib and NumPy.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 summarize.py --results work/publish
python3 verify.py --results work/publish
python3 plot.py --results work/publish
python3 explore.py --results work/publish
~~~

Source and input hashes, random-stream stages, simulation counts, bootstrap counts and fit accounting are recorded in [summary.json](results/summary.json). The training and validation stages have distinct seeds. Each full injection evaluates one null, two exact-period signal models and 16 blind proposals, each from two starts. Recalibrating the exact-period alternatives requires separate fits. The older null fits themselves are reused. Supplemental optimizer audits are reported separately.

## Reading the tables

| File | Contents |
|---|---|
| [grid.tsv](results/grid.tsv) | Two rows per period. `min` and `max` span the primary noise laws. `guard_mj` requires both laws and both exclusion tests. `robust_blind_mj` requires the blind test in all eight model scenarios under both laws. |
| [envelope.tsv](results/envelope.tsv) | Per-host and per-period all-model mass, next unsuccessful test, refit activity and benchmark status. Only `pass` is an all-model blind exclusion. |
| [envelope_counts.tsv.gz](results/envelope_counts.tsv.gz) | One row for each model and law actually checked in descending mass order. `k300`, `k700` and `k1500` are cumulative weak counts. Later entries stay blank after stopping. |
| [envelope.json](results/envelope.json) | Independent trial count and random stages, reference cutoffs, scenario order, source digests and exact simulation error budget. |
| [bands.tsv](results/bands.tsv) | Best and worst of the larger law-specific limits in each band. The left endpoint belongs to the band, the right endpoint belongs to the following band except at 400 days. |
| [limits.tsv](results/limits.tsv) | One row per variant, eccentricity, period, host and law. Masses in Jupiter masses, relative axis in AU, scale in mas per Jupiter mass. `lo` and `hi` are paired bootstrap endpoints. `below` and `above` count censored bootstrap draws. |
| [curves.tsv.gz](results/curves.tsv.gz) | Compressed tab-separated integer counts at every mass. `over` uses the nominal exclusion reference. `guard_weak` counts weak scores at the elevated reference. `blind_detect` is the sum of `wrong_host`, `alias` and `recovered`. |
| [calibration.tsv](results/calibration.tsv) | Observed scores, null calibration and independent false alarms. `id=-1` denotes the full two-host maximum. Other IDs run from 0 through 1007 in ascending period. |
| [validation.tsv](results/validation.tsv) | Successful trials at estimated masses and weak trials at the common conservative mass. Each tested mass uses `n` trials. |
| [validation_summary.tsv](results/validation_summary.tsv) | Achieved power and benchmark coverage in the primary study. Means weight each tested period equally. The 2.5 and 97.5 percentiles describe variation across periods using the nearest order statistics. |
| [midpoints.tsv](results/midpoints.tsv) | Same blind checks at frequency midpoints. `id` and `period_d` identify the left endpoint. `mid_d` is the actual injected period. |
| [benchmark.tsv](results/benchmark.tsv) | Direct tests of the same 0.179275 Jupiter masses at every period, with one-sided Monte Carlo upper bounds and separately inverted coverage. |
| [expected.tsv](results/expected.tsv) | Quantiles and censoring of limits for held-out no-planet simulations. |
| [spotcheck.tsv](results/spotcheck.tsv) and [spotcheck.json](results/spotcheck.json) | Selected high miss rates in the initial validation, independent 10,000-trial repeats, case definitions and source digests. These supplemental injections are separate from the main count in the summary. |
| [sensitivity.tsv](results/sensitivity.tsv) | Minima, maxima and least constraining models at the landmarks for circular and eccentric injections. |
| [orientation.tsv](results/orientation.tsv) | Validation counts by absolute inclination cosine, in bins of width 0.25. |
| [nuisance.tsv](results/nuisance.tsv) | Mean parameters at the benchmark for landmark trials, binary-only and injected-host alternatives. The noise columns are standard deviations in mas. |
| [audit.tsv](results/audit.tsv) and [null_fits.tsv](results/null_fits.tsv) | Refitted-model counts, iteration extremes and changes between hypotheses. |
| [matrix.tsv](results/matrix.tsv) and [stationary.tsv](results/stationary.tsv) | Independent fit comparisons, same-parameter likelihood checks, local convergence and outlier-weight changes. |
| [depth.tsv](results/depth.tsv) | All screened local maxima compared with the eight highest per host. |
| [restart.tsv](results/restart.tsv) and [restart_calibration.tsv](results/restart_calibration.tsv) | Paired decisions using additional initial parameters and matching recalibrations. |
| [reference_214.tsv](results/reference_214.tsv) and [comparison_f814w.tsv](results/comparison_f814w.tsv) | Matched comparisons with the dedicated 214.48-day study and the previous single-filter analysis. |

A blank bracketed-table value indicates a missing crossing or an inapplicable statistic. See the corresponding status and censoring counts. A blank cannot be interpreted as zero mass.

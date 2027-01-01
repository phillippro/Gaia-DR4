# Reproduce the two-filter analysis

[Results](README.md) · [Methods](METHODS.md) · [Earlier input preparation](../refit/REPRODUCE.md)

## Check the published results

From `luhman-16/two_filter/` the following check uses only the Python standard library. It reads the derived tables, fitting sources and prior input record. No downloaded observations are needed.

~~~bash
python3 verify.py --checksums
~~~

The verifier recomputes the sample and fit counts, reflex amplitudes, calibrated tails, exact binomial upper bounds, mass-grid crossings and independent coverage fractions. It checks the search, forced-mass, frame and geometry diagnostics. The additional flag verifies the distributed tables and figure files byte for byte. A plot regenerated with another font or library version can differ in its checksum. The tables cannot reproduce the likelihood fits without the underlying measurements.

The [summary](results/summary.json) records the fitting source hashes, prepared-input hashes, configurations, masses, sample sizes and random streams. See the [source data record](../results/summary.json). The public files exclude observations, per-draw fitted states, compiled binaries and private paths.

## Inputs and build

Use a complete checkout with `archive.py` one directory above `luhman-16`. The three prepared arrays are the same ones used in the previous experiment. If they are already available, verify their hashes and skip the input generation. To regenerate them from the archives, start in `luhman-16/` in a suitable compute environment.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -m pip install -r requirements.txt
python3 download.py --out observed
python3 -c "from pathlib import Path; from observations import hst_table; hst_table(Path('observed'),False)"
cd refit
make
python3 prepare.py --out work/joint.npz
python3 prepare.py --band F606W --out work/f606.npz
python3 prepare.py --clean --out work/clean.npz
cd ../two_filter
mkdir -p work
make
make check
~~~

For cached inputs the download stage accepts `--offline` and the HST check accepts `True`. The fitted start in a prepared archive can depend on the computer and compiler. Compare the [original file digests](../results/summary.json), row counts, measured fits and numerical diagnostics when archive byte hashes differ. The offline check of this release expects the original three prepared-file hashes.

The fitting and simulation environment used Linux x86-64, GCC 8.5, Python 3.10, NumPy 2.2.6 and SciPy 1.15.3. The solver uses C++17. The build used `-O3 -std=c++17 -Wall -Wextra -fPIC -march=x86-64 -mavx2 -mfma`. The default Makefile omits the processor-specific flags. The independent checks and plotting scripts require SciPy and Matplotlib respectively. The published plots were drawn with Matplotlib 3.5.1.

## Run the study on Slurm

We ran the full study in Linux compute allocations. Set the local partition, Python interpreter, memory and time in [analysis.slurm](analysis.slurm) for the chosen system. It keeps numerical libraries single-threaded. The worker pool reads `SLURM_CPUS_PER_TASK` and uses Linux fork semantics. Submit from `luhman-16/two_filter` with `work/` already present and the compiled library and three archives accessible to workers.

For a short numerical check run the five model tests and independent SciPy fits. The first stage requires the inputs.

~~~bash
sbatch analysis.slurm -m unittest -v test_joint_filters
sbatch analysis.slurm dense_check.py
~~~

For the main calculation, run the following stages, respecting local job and core limits. The first two commands write disjoint batches for the same models. They may run sequentially. The third uses separate directories.

~~~bash
models="joint drift rho50 combined clean independent"
sbatch -c 48 analysis.slurm run.py --variants $models --stages null holdout benchmark eccentric
sbatch -c 48 analysis.slurm run.py --variants $models --stages grid
sbatch -c 48 analysis.slurm run.py --variants visits
~~~

One can also run `run.py --variants joint drift rho50 combined clean independent visits` in a single allocation with an appropriate time limit. Each batch is atomically written to `work/production/<variant>` and checked on restart. Repeating a command reuses valid outputs. A changed input, fit, source or configuration requires a fresh output directory. Use matching `--out` in `run.py` and `--root` in the reduction and orientation checks.

After the input batches have completed successfully, run the reduction and checks. These commands produce distinct files in `work/publish/`. The independent `dense_check.py` job above contributes `reference.tsv`.

~~~bash
sbatch -c 4 analysis.slurm reduce_joint.py
sbatch -c 2 analysis.slurm search_check.py
sbatch -c 4 analysis.slurm physical_check.py
sbatch -c 48 analysis.slurm direct_test.py
sbatch -c 20 analysis.slurm profile_curve.py
sbatch -c 3 analysis.slurm filter_check.py
~~~

Wait for all output files before checking or rendering them. Keep the release in `results/` separate from regenerated files.

~~~bash
python3 robustness.py --results work/publish
python3 verify.py --results work/publish
python3 plot.py --results work/publish
~~~

## Trial accounting

The table gives counts **per noise law**. For injections each count is also **per host**. A trial profiles the null, two exact-period alternatives and 16 blind proposals, all with two starts. The six full-data calibrations and their held-out nulls profile 32 blind proposals for comparison. Eight per host define the test throughout.

| Models | Calibration | Held out | Benchmark | Eccentric | Masses × draws per mass |
|---|---:|---:|---:|---:|---:|
| Primary | 20,000 | 5,000 | 20,000 | 10,000 | 42 × 4,000 |
| Drift plus 50% correlation | 8,000 | 2,000 | 10,000 | 10,000 | 30 × 1,600 |
| Other four alternatives, each | 8,000 | 2,000 | 10,000 | — | 30 × 1,600 |
| Twelve omitted visits, each | 3,000 | 1,000 | 4,000 | — | — |

This yields **2,184,000 injected** and **246,000 no-planet** data sets with **48,570,000 model fits** before counting restarts. Additional calculations comprise 360,000 exact-period orientation and noise checks, 216,000 fixed-mass likelihood-ratio trials and 30,000 no-planet tests of equal filter parameters. Diagnostic fits on individual examples are separate.

Random streams use seed `1620270101` with stage, batch index and stream number. Stages 0, 1, 2, 3 and 4 are calibration, grid, held-out nulls, circular benchmark and eccentric benchmark. Stages 29, 30 and 32 are companion-compatible stress tests, fixed-mass likelihood ratios and filter checks. The supplementary tests use a different period-search workload, so their counts are reported separately from the main experiment. Numerical and random-generator versions can affect the last digits of individual fits and Monte Carlo crossings.

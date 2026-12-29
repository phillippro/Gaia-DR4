# Reproduce the SN 2015da comparison

[Results](README.md) · [Methods and assumptions](METHODS.md) · [Letter v2](../iin_review_v2/)

Run commands from `supernovae/paper/iin_engines`. The distributed tables are enough to inspect the results and rebuild the note. The full posterior populations remain on the compute system. Every production seed, sample size, array index and job identifier appears in [runs.csv](output/runs.csv). The repository includes the code to regenerate those populations. The [Slurm accounting record](output/slurm.csv) lists all 67 successful tasks, including tests and export, totaling 9.43 allocated CPU hours.

## Check the existing results

Use standard Python 3.9 or later. No cluster access or package installation is needed.

```sh
python3 -B verify.py
```

The checker validates the file manifest, input arrays, run plan, evidence summaries, temperature schedules, posterior quantile order, training/test indices and held-out errors. It independently recomputes all seven log-likelihood contributions from the best sampled model fluxes, including the NEOWISE whitening matrices. If the sibling Letter directory is present, it checks the hashes in `provenance.csv` too.

## Rebuild from the tables

For the figures, PDF and input reconstruction, use Python 3.12 with the packages recorded in the [Letter environment](../iin_review_v2/requirements.txt). Install in a separate environment if needed.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r ../iin_review_v2/requirements.txt
python -B prepare.py
python -B diagnostics.py
python -B equivalent_wind.py
python -B figures.py
python -B note.py
python -B verify.py --tables
```

`prepare.py` reads the sibling Letter inputs, writes new files only under `tmp/regenerated/` and compares them numerically to this release. The C++ fits read the supplied `inputs.dat`. The figure and PDF commands replace the corresponding generated outputs. Formatting, math libraries and font versions can change binary hashes. Use `verify.py` without options on a clean release and `--tables` for regenerated outputs.

## Test one model on a workstation

The sampler uses C++17 and the standard library. The following is a small smoke test. The 256-particle example is insufficient for reported evidence.

```sh
mkdir -p tmp
c++ -O3 -std=c++17 tests.cpp -o tmp/tests
./tmp/tests
python3 -B make_controls.py
c++ -O3 -std=c++17 control_checks.cpp -o tmp/control_checks
./tmp/control_checks
c++ -O3 -std=c++17 controls/smc.cpp -o tmp/fit
./tmp/fit 3 6 256 7 781231 tmp/example
cat tmp/example.summary
```

Arguments are model number, mode, number of particles, Metropolis sweeps per temperature, seed and output prefix. A full run writes `.draws`, `.trace`, `.summary`, `.pars` and `.pred`. Each Slurm wrapper writes a `.done` record only on successful return. For example, use the row `run_6_3_0` in [runs.csv](output/runs.csv) to replay the first evolving-efficiency fit. C++ random-distribution implementations and floating-point order vary by platform. Use GCC 12.3.0 with libstdc++ to match the original environment as closely as possible.

## Repeat the full Slurm study

Use a clean copy. The scripts skip completed prefixes, so a change of physics or priors needs a fresh run directory. The supplied scripts target the SJTU π CPU partition. Check the [partition limits](https://docs.hpc.sjtu.edu.cn/job/partition.html), [Slurm examples](https://docs.hpc.sjtu.edu.cn/job/jobsample1.html), live account limits and compiler module before submitting. On other systems adapt the partition and compiler lines first. Use compute nodes for compilation, fitting and aggregation.

```bash
mkdir -p results logs
python3 -B make_controls.py
python3 -B extra.py
check=$(sbatch --parsable test.slurm)
pilot=$(sbatch --parsable --dependency=afterok:$check pilot.slurm)
sampler=$(sbatch --parsable --dependency=afterok:$pilot check_smc.slurm)
main=$(sbatch --parsable --dependency=afterok:$pilot production.slurm)
controls=$(sbatch --parsable --dependency=afterok:$pilot controls.slurm)
extra=$(sbatch --parsable --dependency=afterok:$pilot extra.slurm)
block=$(sbatch --parsable --dependency=afterok:$pilot holdout.slurm)
sbatch --parsable --dependency=afterok:$sampler:$main:$controls:$extra:$block collect.slurm
```

The example assumes enough submit slots for all arrays. If space is limited, submit each array after its predecessor succeeds, then run the export. Every array task uses one CPU. The original control array ran as indices 0–1 and 2–34. The split changes job IDs only. Generated `controls/` and `extra/` use the checked baseline sources. The controls replay the original two-zone pilot byte for byte and test exact limiting cases. The sampler and block tests include the frozen C++ runner with its entry point renamed. Some compilers warn about the implicit return from that unused function.

The export uses Python 3.7.4 on π and saves `fit_tables.tgz`. Extract or copy the tables to the analysis directory, then run `diagnostics.py`, `equivalent_wind.py`, `figures.py`, `note.py` and `verify.py --tables` in order. The sampler's toy test is a Gaussian kernel on eight unit-cube coordinates with thirteen additional nuisance coordinates. It tests the evidence implementation on a known integral. It cannot establish mixing for the astrophysical posteriors.

## Run map

| Script | Models or modes | Fits |
| --- | --- | ---: |
| `production.slurm` | M1–M5 in modes 0–4, three seeds each | 75 |
| `controls.slurm` | Modes 5–12 for applicable models, three seeds each | 42 |
| `controls.slurm` | Larger repeats for all five baseline models plus M4c and M3e | 21 |
| `extra.slurm` | Modes 13–18 for the two interaction controls | 18 |
| `holdout.slurm` | Block deletion for all seven main families | 21 |
| **Total** | Excludes pilots, unit tests and toy integrals | **177** |

The [run catalog](catalog.py) distinguishes `run_MODE_MODEL_REP` from `hold_MODE_MODEL_REP`. Replicates 0–2 use the standard budget. Replicates 3–5 use the larger budget. Cases 0, 1, 2, 3 and 4 correspond to the reference, optical only, 34.8 Mpc, wider model errors and 53.2 Mpc. Modes 5 and 6 are touching zones and evolving efficiency. Mode 7 imposes full deposition on M1, M2 or M5. Mode 8 restricts late hot temperatures for the five original families. Mode pairs 9/10, 11/12, 13/14, 15/16 and 17/18 apply touching zones and evolving efficiency to wider errors, cooler late temperatures, optical only, 34.8 Mpc and 53.2 Mpc respectively.

## Reading the outputs

| File under `output/` | Contents |
| --- | --- |
| [comparison.csv](output/comparison.csv) | Median and range of natural log evidence by family and case. The last column is the signed difference from the largest median in that case. |
| [runs.csv](output/runs.csv) | One row per run. Band columns are log-likelihood terms for the highest-likelihood final particle. `grid16/50/84` are changes in log likelihood on the finer mesh. |
| [parameters.csv](output/parameters.csv) | Per-run marginal quantiles and the best sampled joint vector. `Ek51`, `Emax51` and `Erad3600_51` are kinetic energy, an input-energy upper bound and the integral of the diffusion luminosity to day 3600, all in units of 10⁵¹ erg. `peak43`, `L245` and `L610` are pre-reprocessing powers in 10⁴³ erg s⁻¹. `R1_16` and `R2_16` are the first zone end and second zone start in 10¹⁶ cm. Ignore derived fields for absent components, including `tspin` outside M2. |
| [derived.csv](output/derived.csv) | Quantiles computed from matched particles before summarization. `bulk518` is in km s⁻¹. `gap16` is a radial gap in 10¹⁶ cm, `loading2_loading1` is the ratio of swept mass per radial distance and `width10_90` is the time in days between 10% and 90% of the assumed efficiency change. |
| [predictions.csv.gz](output/predictions.csv.gz) | Fitted flux quantiles and prediction of the best sampled vector. Index `i` is the zero-based data-row number in [measurements.csv](measurements.csv). All exported indices refer to this full file. |
| [trace.csv.gz](output/trace.csv.gz) | Inverse temperature, importance-weight effective sample size before resampling, cumulative log evidence, acceptance and best log likelihood at each step. |
| [heldout.csv](output/heldout.csv), [forecast.csv](output/forecast.csv), [holdout_by_model.csv](output/holdout_by_model.csv) | Omitted flux predictions, per-run errors and ratios, then summaries across seeds. |
| [sensitivity.csv](output/sensitivity.csv), [infrared_rise.csv](output/infrared_rise.csv) | Evidence contrasts and M3e parameters across cases, then the W1 and W2 visit-ratio checks for every fit containing infrared data. |
| [equivalent_wind.csv](output/equivalent_wind.csv), [equivalence_check.csv](output/equivalence_check.csv) | Constructed mass profile and the radius-integration test described in [Methods](METHODS.md). |
| [sampler_check.csv](output/sampler_check.csv) | Six independent estimates of a known integral. |

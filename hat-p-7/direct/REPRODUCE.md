# Reproduce the paired calculation

Start in `hat-p-7/direct/`. The tables use the archived, exploratory KPF sensitivity sample. All state vectors needed for the dynamics are included. Neither the observational likelihood nor any large posterior file needs to be reconstructed to audit these results.

## Rebuild and compare the tables

Use a fresh virtual environment. The recorded Python 3.9 x86-64 environment and pinned dependencies are in [requirements.txt](requirements.txt). The table calculation itself requires only NumPy and pandas. Use normal Python with assertions enabled. The rebuild works in a fresh output directory and leaves the archived results intact.

```bash
python3 -m venv work/venv
source work/venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m unittest -v
python rebuild.py --out work/reproduced
python slurm/account.py
```

The rebuild reads the compact evidence in [results](results/) and the original branch table in [recheck](../recheck/results/branches.tsv). It reconstructs all analysis tables and checks them against the saved outputs with explicit numerical tolerances. [audit.py](audit.py) independently reconstructs the Cartesian states from Kepler's equation, compares trace markers with recorded first events and checks age labels, absorbing states, paired estimates, sign probabilities, admissible ranges for incomplete data, handoffs and final Slurm usage. Every input to the audit is archived. No job is submitted.

The [paired table test](test_pair_states.py) independently checks the reported 2 Myr bootstrap intervals for loss and hot-Jupiter occupancy. It counts the possible sums of resampled whole draws with integer weights. This gives exact percentiles of the empirical bootstrap distribution without using the random seed. In these samples, each reported endpoint from 50,000 resamples agrees with the exact percentile. For the weaker planetary tide, no draw had a hot Jupiter on either side, so the table leaves the occupancy interval blank. Uncertainty in the physical model remains.

## Optional check against the local imaging pilot

With the [recheck dependencies](../recheck/requirements.txt) installed, run `python check_pilot.py ../recheck/output/HAT-P-7_replay_local.zip` or supply a directory holding the 16 files listed in [imaging.json](../recheck/results/imaging.json). This separate local archive contains the reduced imaging data and exploratory KPF posterior. It is excluded from the portable dynamics package. The [check](check_pilot.py) reads only the named inputs after verifying each digest. It reruns the imaging analyses and recovers the two sets of starting orbits from the 30,000-row resample. All 34 target and reference fits matched and all 384 initial states were identical at file precision. There were 120 distinct c orbits across both samples.

## Read the earlier study separately

Run `python historical.py --verify-figure` to check [the earlier labels](inputs/earlier_1myr.tsv) against the original report. The portable package includes the report, its figure code and the [extraction method](earlier.md). PyMuPDF is needed only for operations involving PDFs. The archived labels support a separate paired comparison at 1 Myr. They supply no orbits or restarts for the new calculations.

## Recreate the starting configurations

```bash
python prepare.py --out work/recreated
python replicate.py --out work/recreated
cmp inputs/states.txt work/recreated/states.txt
cmp inputs/rep_states.txt work/recreated/rep_states.txt
```

The first command uses the [96 earlier configurations](../recheck/results/initial.tsv) and the repository's original [start routine](../hat-p-7-cascade/batch/screen.py). The second uses [the replication rows](inputs/rep_ic.tsv). Exact byte reproduction depends on the recorded REBOUND and Python stack. A fresh resample instead takes the pilot `KPF_posterior.csv` as a positional argument to `replicate.py`. Its SHA-256 must match [initial.json](inputs/initial.json). See [the sampling notes](replication.md). The two Monte Carlo designs use different draw IDs. Do not join their rows by branch number alone.

## Check the numerical implementations

The native code uses the C sources of [REBOUND](https://rebound.readthedocs.io/) 4.6.0 and [REBOUNDx](https://reboundx.readthedocs.io/en/stable/effects.html) 4.6.2. Keep the licensing and attribution files inside both source distributions. A C99 compiler, Bash, tar, ar, a C math library and a SHA-256 utility are required. The source archives are included under `work/vendor/` in the portable package. Running `sources.py` from a source-only checkout retrieves only absent archives from PyPI and verifies the bytes against [sources.sha256](sources.sha256).

```bash
python sources.py
python check_native.py
```

The test compiles in a temporary directory, checks the two-body precession rates with central and all-mass gravity, energy and angular momentum in a conservative tidal fixture, and damping in a dissipative one. It checks accelerations and spin derivatives against the pinned libraries for both initial and compact states. It verifies forced mid-run restart continuity for both 1PN choices, repeats two split resolutions from saved anchors, and compares the return to IAS15 for a primary, replication and all-mass case. REBOUND warns when deserializing function pointers. The driver reattaches the forces, spin evolution and heartbeat. REBOUNDx also prints its version 4.5 tidal-potential change notice. The separate `ias_warnings` counter records iterations exhausted by IAS15.

## Rerun a pair or the ensemble

The following short check uses the two members of the selected pair. It runs locally and produces a fresh result directory. For independent experiments use different directories. The native driver can resume a wall-time checkpoint in its original directory with a later target. Do not run multiple writers for the same branch.

```bash
python sources.py
bash build.sh direct rep control no_c anchor rep_anchor compact handoff bridge rep_bridge endpoints
python build_allmass.py
mkdir -p runs
mkdir runs/example
for j in 124 125
do
    ./work/direct "$j" runs/example 10000 0 10000 1e-8 10000 1
done
python slurm/collect.py example --out work/short
```

The driver arguments are `j directory end_year additional_wall_seconds follow_years epsilon Qp gr`. A zero wall allowance disables the internal timeout. A positive follow length stops at the first accepted step at least that long after first attainment, unless the requested age or a physical stop comes earlier. The `post_capture` checkpoint can be resumed with a longer follow length. A zero follow length asks for the specified age regardless of entry. Preserve the same executable, machine ABI and settings for a binary restart. Intermediate checkpoints retain a rolling pair of simulation images and an atomically replaced state record. Age boundaries also produce tabular snapshots.

| Group | Executable | IAS15 epsilon | Initial planetary Q parameter | GR flag | Target age in years |
|---|---|---:|---:|---:|---:|
| main | work/direct | 1e-8 | 10000 | 0 | 2000000, then 5000000 and 10000000 for intact systems |
| tight | work/direct | 1e-10 | 10000 | 0 | 2000000 |
| weak | work/direct | 1e-8 | 1000000 | 0 | 2000000 |
| full | work/direct | 1e-8 | 10000 | 1 | 2000000 |
| rep | work/rep | 1e-8 | 10000 | 0 | 2000000 |

For a full group use branch indices 0 through 191 and `runs/GROUP`. The groups share inputs except for `rep`. Each pair has an even ID without B and the following odd ID with B. The extra [draw 65 checks](retro.md) belong to a selected sensitivity analysis. Use the `full` settings with only epsilon changed for those runs. A full rerun is computationally expensive. Different compilers, restart histories or small numerical changes can alter individual chaotic trajectories. Recompute distributions and report disagreements.

### Controls

```bash
python run_control.py --workers 5 --out work/point_mass.tsv
./work/no_c 124 2000000 > work/no_c_124.tsv
./work/no_c 125 2000000 > work/no_c_125.tsv
```

The first command runs all 192 collapsed A+b controls to 10 Myr or the first c pericentre below 3 au. The other two commands illustrate removal of c for one eligible pair. Use all 104 branches starting above 10 au for this control. Each `no_c` file contains its own header. Keep it only once when concatenating in branch order.

### Post-capture follow-up

Each [anchor](results/anchors/) is a full-precision Cartesian state, spin pair and integration metadata. Use the anchors from this experiment only with the corresponding archived model. To generate comparable states during a fresh run, export after first attainment once the planet is inside the criterion, before the 10 kyr crossover check. The archived anchors determine the exact start times of the supplemental calculations. The following is a short independent continuation from the archived retrograde state.

```bash
mkdir -p work/continuation
for n in 16 32
do
    ./work/allmass/compact results/anchors/full_125_check.txt "work/continuation/full_125_check_$n" 686600 "$n" 0
done
```

For central GR use `work/compact`. The executable takes the anchor, an output prefix, the end year, the resolution and the wall budget. An interrupted run resumes from the same prefix. On a guard use the last accepted state with the matching `handoff` and `bridge` programs, then the original IAS15 driver with the correct GR, epsilon and dissipation. [segment.sh](slurm/segment.sh) records the exact selection by group and the conditions for resuming the split method. A guard alone determines no physical outcome. Disagreement or a missing comparison leaves the affected supplemental endpoint unresolved.

### Local all-mass check

The original all-mass sample has five first entries. Both extensions of the selected retrograde trajectory stayed on the cluster. The four prograde cases use the same equations and step sizes. The longer 32-step calculation for branch 13 also uses the cluster. The seven other prograde calculations are local. This supplement checks the prograde entries without conditioning on their proximity to the observed period or inclination. It leaves every IAS15 endpoint unchanged.

Build the executables in the previous section first. The commands below compile and check specialized loops for three and four bodies, then run short time-limited calculations. Set the wall allowance to the available time in seconds. The limit covers the entire invocation. An explicit pair such as `13/16` means branch 13 at resolution 16. Omitting the pair list runs the seven local calculations. Use a fresh directory for each collection.

```bash
python fixed_bodies.py
python local_follow.py --workers 1 --budget 30 13/16
python local_follow.py --export work/local_example
```

Running the integration command again resumes the same builds from their last checkpoints. The default target is 2 Myr. The driver queues every run to 1 Myr before extending any of them, so an earlier comparison is available if the time limit intervenes. Use `--target 1000000` to stop there. Do not recompile or export during a run. [fixed_bodies.py](fixed_bodies.py) replaces the body count by a checked constant in the force and step loops. It tests both binaries against the original all-mass executable by requiring identical recorded values apart from runtime in 24-year integrations at both resolutions for every local anchor. The guard and return to IAS15 still use the original executables. The collector stores these runs under a separate file prefix. A duplicate group, branch and resolution across the two sites fails the audit.

For this experiment the local integrations were divided into three disjoint invocations with up to five workers in total. These were started in separate shells. Wall budgets include any time spent waiting for an available worker within that invocation.

```bash
python -u local_follow.py --workers 1 --budget 67200 111/32
python -u local_follow.py --workers 2 --budget 66900 13/16 147/32
python -u local_follow.py --workers 2 --budget 66720 110/32 111/16 147/16 110/16
```

After all runs have ended, use `python local_follow.py --export work/local_complete` with an unused destination. The exact stopping times and cumulative CPU seconds are in the continuation and handoff records. A wall-time limit depends on other work on the machine. Use a new invocation with the same executable to continue an incomplete local run. If the split calculation already passed 1 Myr, the driver continues towards 2 Myr from the latest split or IAS15 checkpoint. A guard is a handoff and does not by itself close a run.

### Changing only the stellar lag after capture

The [conditional experiment](host.md) reuses one saved orbit from the all-mass run. It has its own binaries, restart identifier and output files. Start from the complete build above and a fresh work directory. The fixed-body check builds the four-body source used in the next step. The stellar lag changes in two independent ways. The split program computes it with the new initial quality parameter, while the reference program changes the original REBOUNDx parameter after attachment. Both verify the numerical lags of A and b. The two spins continue to evolve.

```bash
python fixed_bodies.py
python host_build.py
anchor=results/anchors/full_125_check.txt
./work/host/compact "$anchor" work/host/weak32 2000000 32 0
./work/host/compact "$anchor" work/host/weak16 2000000 16 0
./work/host/ias "$anchor" > work/host/reference.tsv
python host.py --export work/conditional
```

The instructions above run both resolutions locally. The reference run covers the overlap only. The split runs can take many hours. The final argument zero disables the internal time limit. To check new outputs separately, copy the `anchors` directory and the original `survivors.tsv`, `continued_outcomes.tsv` and `continuation_history.tsv` from `results` into `work/conditional`, then run `python host.py --folder work/conditional`. The [checksums](host.sha256) identify the protocol, input, source and original local binaries. Rebuilt binary hashes are platform specific.

In the recorded experiment, local CPU availability fell during the longer comparison. The local runs stopped at checkpoints of 848,380 yr for 16 steps and 801,320 yr for 32 steps. The [two π runs](slurm/paired_host.sh) each started again from the identical 686,430 yr anchor using the [same generated sources](results/conditional_sources.sha256) and a different compiler. Their [16-step](results/conditional16.sha256) and [32-step](results/conditional32.sha256) binaries have the same digest. Resolution is a runtime argument. No binary state was transferred.

For a cross-platform comparison, keep the original local records in `work/host/weak16.tsv` and `work/host/weak32.tsv`. Put the complete π outputs in `work/host/pi/` under the same names before export. The local IAS15 run is the independent reference. Both π runs reached 2 Myr and supplied the fixed-age results. The [text digests](results/host_raw.sha256) refer to the uncompressed evidence. The exporter never joins one site's trajectory to the other.

The local checkpoint copies in `work/host/recovery/` were continued when the shared cluster connection closed. These use the original binary at 16 steps. At 32 steps the run resumed with the original binary, then switched at 844,500 years to the same C sources compiled by Apple Clang for Skylake with a larger loop unrolling limit. Floating-point contraction remained off. The switch concerned only the local 32-step continuation of the weaker stellar tide. It left the five ensembles and the fresh integrations from 3 au unchanged.

After retrieval and checksum verification of the complete π results, the local runs ended at checkpoints of 941,240 and 870,380 years, respectively. The [407 simultaneous records](results/host_build_check.tsv) have matching physical states at the saved precision. There are 221 common epochs at 16 steps and 186 at 32. The running angular-momentum maximum differs at 123 epochs because the two sites wrote additional checkpoints at different simulated times. Each maximum equals the cumulative maximum of its own recorded series. All eight [comparisons with IAS15](results/host_check.tsv) passed.

The [compiler comparison](results/kernel_check.json) tests both resolutions from the Cartesian input and from the original paused states. The fifth comparison starts from the precise 32-step checkpoint used at the change of build. Both builds agreed on all non-timing columns and every checkpoint byte except CPU seconds and the output offset. The checks cover 14,346,881 matched numerical steps. The [test driver](local_kernel.py) checks the C layout directly. On a compatible x86-64 machine with Apple Clang, run `python local_kernel.py` after the original local host build for an independent check with fresh checkpoints. The optional `--paused` uses the original stopping points if available. The command `python local_kernel.py --check-restart work/host/recovery/weak32` checks copies of an existing paused output prefix. Reproduce the original build with a compatible compiler before attempting a binary restart.

### Varying the stellar lag from the start

The [matched comparison](from_start.md) keeps the selected B-free and B-present branches and tests two stellar lags at two IAS15 accuracy levels. This rerun uses local resources only. Run the following from the same full native build. The `--build` step requires a fresh `work/initial_lag` directory tree. The two source copies use different checkpoint identifiers. Each saved executable is checked before integration.

```bash
python from_start.py --build
python from_start.py --integrate 2
python from_start.py --export work/start_records
cp results/full_snapshots.tsv.gz results/retro10_snapshots.tsv.gz work/start_records/
python from_start.py --folder work/start_records
```

Use `--integrate 1` for serial execution. The eight local cases share the same platform, compiler and source archive. For this experiment the four 10⁻¹⁰ cases ran in sequence, calling `start` for the original lag and then the weaker lag, in branch order 125, 124. The four 10⁻⁸ cases ran concurrently after the other local integrations finished. Each case writes to its own directory. The original two π pairs enter the comparison table as existing reference measurements. Any post-entry time limit affects the date of the last snapshot and leaves the earlier first-event measurements intact.

**Readback correction after integration.** The [original script](validation/from_start.original.py) compared a 12-significant-digit lag in the snapshot with the full-precision mean-motion prediction at relative tolerance 10⁻¹³. Correctly rounded output differed by 1.18 × 10⁻¹². The [analysis now checks](from_start.py) the exact printed precision of both lags using the same `%.12g` format as [direct.c](direct.c). The [manifest](from_start.sha256) retains the original hashes of the plan and script, with the latter moved under `validation/`, and adds the corrected reader. Only this check changed. All saved data, thresholds, force parameters and stopping rules remain as run. A [regression test](test_from_start.py) alters the last digit of both lags while preserving their ratio and requires rejection.

**Period calculation.** The comparison of the two stellar prescriptions exposed a related rounding effect. Inferring the initial mean motion from the printed stellar lag shifted two periods by about 1.2 parts in a trillion. The [analysis](mechanism.py) now reads the full initial mean motion from the relevant state file. It gives periods independent of the choice or output precision of the stellar lag. The [separate audit](audit.py) checks them from the simulated masses and gravitational constant. The change affected no event, classification or period rounded for the report.

### Recorded cluster work

The public records use sequential submission labels from `run001` through `run136` in place of scheduler IDs. The build log omits the compute hostname. Task indices, settings, exit states, times and allocation totals are unchanged. These labels only join the archived tables. Do not use them to query a live scheduler.

The cluster campaign used single-core Slurm allocations on SJTU π 2.0, GCC 12.3.0 and Python 3.11.7 for lightweight collection. [jobs.tsv](slurm/jobs.tsv) gives the array indices, time limits and driver settings. [arguments.tsv](slurm/arguments.tsv) gives the corresponding commands and concurrency limits. These are historical records. The scripts depend on site modules, the staged source distribution and prior checkpoints. The computational sources were validated by SHA-256 before running. [sacct.psv](results/sacct.psv) gives the actual task states, allocation times and exit codes, with timestamps in the cluster's local time. The budget is the sum of allocated cores times elapsed seconds for **all** campaign tasks, including builds, checks and collection. The separate local point-mass runs, local continuation checks and analysis have no π allocations.

**Final accounting.** All 1,396 single-core tasks in 136 job submissions completed with exit code `0:0`. The [audit](audit.py) checks the full task list, durations, start and end times, CPU counts and wall limits. Final usage was **1,071,982 core-seconds (297.772778 core-hours)** of the approved 300 core-hours. This includes the two stellar-tide comparisons, `run130_125` and `run136_125`, which used 23,756 and 12,168 core-seconds. No unconfirmed tasks or reservations remain. This measures allocated time. No monetary charge was inferred.

The compact [collector](slurm/collect.py) takes one snapshot per branch, age and event. [products.py](slurm/products.py) retains all event rows, trace totals and selected histories, plus a time series of the supplemental states. The raw step-level integrations and machine-specific binary checkpoints are unnecessary for the table audit and are excluded from the portable package. The saved event times come from accepted steps. The selected histories are sparse and must not be used to infer continuous residence or to reconstruct a missed pericentre.

### Independent check of the last physical state

The [inertial-state reader](endpoints.c) reads the most recent committed checkpoint from every specified IAS15 directory, including the two saved spins. Run it on the original build platform after stopping all writers. For the example pair above, use `./work/endpoints example | gzip -n > work/short/endpoints.tsv.gz`. REBOUND warns that a binary read requires callbacks to be reset before continuing. This reader never advances an orbit. It checks the stored time, step count and number of bodies before exporting the values.

The [independent reconstruction](endpoints.py) uses these coordinates to recover the osculating two-body and Jacobi orbits, spin angles and physical terminal conditions. It computes the relative kinetic energy with the b versus stellar-system reduced mass and sums the gravitational potential against each star. A terminal escape must also pass the distance and outward-motion rules. The check is separate from the earlier first-event flags. It tests the endpoint classification and cannot exclude an unrecorded passage between accepted steps. The final calculation checks the three primary stopping distances and any surface impact. The original large files stay on their compute host.

## Figures and portable package

Run `python report.py` to rebuild the research note, paired comparison, cumulative loss curves, period versus tilt figure and stellar-tide comparison from the reference tables. The narrative interprets this experiment and includes checks specific to the saved sample. Run `python release.py --verify --native` to package the code and evidence, verify a fresh extraction, rerun the tests and reconstruct the tables, initial states and figures. This last command checks exact bytes for the state vectors, report and all four figures on the recorded software stack. The numerical table checks use floating-point tolerances. The package includes the earlier pilot's compact evidence and the original source distributions with their licenses.

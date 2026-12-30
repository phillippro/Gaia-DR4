# Gaia DR4 K2A0 third-orbit survey

[Survey results](RESULTS.md) · [Methods](METHODS.md) · [All systems](output/all_systems.csv) · [Additional flags](output/additional_signals.csv) · [Offline explorer](output/explorer.html)

We searched all 1,102 archived systems. The 47 strong signals are candidates for additional tests. The [48-target archive search](validation/ground/REPORT.md) includes the original 41-day target. The [six-target study](validation/ground/deep/REPORT.md) repeats period selection inside the training folds. Use that study for the latest assessment of the six stars. The screening forecasts here start from the nominated period.

For context, see the [audit of the earlier circular search](legacy/Survey.md) and the [separate StKM 1-1369 field calibration](../field-test/RESULTS.md). The field study tests a narrow 2+2 configuration and the survey tests a broader kinematic search.

## Offline checks

From `k2a0-k3/` run `python3 verify_followup.py` to check the frozen release. Install [the follow-up requirements](../requirements-followup.txt) and use `python3 verify_followup.py --replay` to rebuild and test the products in a temporary directory. Keep the original file bytes and read source identifiers as decimal strings.

To rebuild only the survey outputs, run the following from a working copy of `survey/`. These commands write the merged tables, explorer and report in place. The audit checks both cluster bundles against the original input and numerical source hashes.

```sh
python3 src/summarize.py
python3 src/explorer.py
python3 src/report.py
python3 src/audit.py
node logs/explorer-check.js
```

Node.js is optional. Open `output/explorer.html` locally in a browser. Choose **Archive checks** to see the 48 targets, including StKM 1-1369, or **Six follow-ups** to compare the original and reselected periods. The tables and filters work offline.

## Data and provenance

- The [original survey table](../K2A0_1102.csv) has Git blob ID `f2583966b0f8a908f50a4002f326b3d1e1775bde`. Its row order determines which half contains each source.
- The [ESA Gaia archive](https://gea.esac.esa.int/archive/) supplied multiple-orbit elements, sky position, G, BP−RP, additional NSS orbital solutions and mass catalogue entries. The [input directory](input/) contains the frozen tables and ADQL. The primary and supplementary periods and parallaxes agree with the archived sample. Mass entries can come from different physical models.
- [Gaia@AIP](https://gaia.aip.de/) supplied the [epoch astrometry](https://gaia.aip.de/metadata/gaiadr4/epoch_astrometry/), [single-lined velocities](https://gaia.aip.de/metadata/gaiadr4/rvs_epoch_parameters_single/) and [double-lined velocities](https://gaia.aip.de/metadata/gaiadr4/rvs_epoch_parameters_double/). Single-lined velocities came from the asynchronous TAP query and Parquet export. The result bundles contain job IDs, hashes, environment versions and fits. The full raw VOTables, Parquet deliveries and intermediate caches are external. The [π](logs/hpc_slurm.psv) and [Siyuan-1](logs/sy_slurm.psv) job records also include unsuccessful and superseded attempts. Cancellation entries omit the local numeric user ID.
- [Control coefficients](input/controls.csv) use 300 independent stars from 301 archived controls. The 97 candidate series were excluded. `python3 src/prepare.py` rebuilds the sample while retaining the supplied coefficients. Rebuilding those coefficients requires the separate original `Gaia_AL_Controls.zip` and PyArrow. Pass the archive path to `src/prepare.py` as its only argument.
- For Gaia DR4 1310908754150989824, the [ESA comparison](output/crosscheck.json) matches all 116 astrometric and 64 RV transit IDs. Maximum absolute differences are below 8 × 10⁻⁹ mas and 2 × 10⁻⁶ km/s respectively.

## Fresh data and cluster fits

Use two separate Linux working directories with fresh `raw/`, `work/` and `output/` folders. Copy `src/` and `input/` unchanged into each. The original environments used Python 3.11.7 and [these package versions](requirements-cluster.txt). Use an existing compute allocation with one process per allocated CPU. The [launcher](src/run.sh) sets numerical libraries to one thread and reads `SLURM_CPUS_PER_TASK`, defaulting to one worker. It does not submit jobs. The multiprocessing drivers assume Linux fork semantics.

Each half contains 551 sources, split into a 28-source pilot and a further 523. Set `SIDE=0` for even **zero-based row positions** (originally π) and `SIDE=1` for odd positions (Siyuan-1). Run this sequence once per half from its own survey directory. Public archive availability and live data can change.

```sh
export SIDE=0   # use 1 in the other working directory
bash src/run.sh src/fetch.py al
bash src/run.sh src/velocity_fetch.py
bash src/run.sh src/driver.py al pilot survey
for stage in joint dynamics deep; do
    bash src/run.sh src/driver.py "$stage" pilot survey
done
bash src/run.sh src/stress.py
bash src/run.sh src/collect.py
bash src/run.sh src/retry.py
bash src/run.sh src/finalpass.py
bash src/run.sh src/longperiod.py
bash src/run.sh src/double.py
```

Check the two `*.counts.csv` tables against the assigned sample and investigate any `.error` checkpoints before merging. For side 1, also run `src/benchmark.py`, `src/targettest.py` and `src/rv_consistency.py` through the same launcher. For the independent comparison, provide [target.csv](../field-test/results/target.csv) and [rv_meta.csv](../nbody/alias/rv_meta.csv) under `input/` if running outside the repository tree.

Merge the per-side `results`, `retry` and `final` JSON gzip files, `long` and `double` CSV tables and the three side-1 comparison JSON files into `output/` in a separate copy of this survey. Run the offline survey commands above. Keep the four `input/nss_*.csv` files and the validation tree for the catalogue comparison and explorer. A new search may change which targets qualify. Regenerate the follow-up selections before applying the frozen validation results to any changed sample.

This work uses ESA Gaia data processed by DPAC, the Gaia Archive and Gaia@AIP. Consult the [Gaia data credits](https://www.cosmos.esa.int/web/gaia-users), archive release notes and errata before scientific use.

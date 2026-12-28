# Reproducing the snow-line study

Use the [project overview](README.md) to choose a sample. The catalogue analysis, selection analysis, RV feasibility study and joint population analysis have different inputs and denominators.

## Checks available in Git

Run from `gold/snowline/` with Python 3.9 or newer. The following commands run offline without third-party packages.

```sh
python3 -B release_data.py
python3 -B check_summary.py
python3 -B postdoc/tools/verify.py
python3 -B review_20261228/check_release.py
python3 -B joint_20261228/check_release.py
```

* [release_data.py](release_data.py) verifies the postdoc ZIP and compares its contents with the checkout. It also checks seven SHA-256 manifests. A compact checkout verifies 408 study files and reports 153 absent numerical inputs. This is the expected result for the Git version.
* [check_summary.py](check_summary.py) recomputes the peak positions, expected counts and catalogue overlap, checks the held-out comparisons and verifies the conditional eccentricity contrasts against the published tables.
* [verify.py](postdoc/tools/verify.py) checks the reduced RV study, tables, worklists and synthetic experiment design. The [standalone ZIP](Snowline_postdoc_2026-12-24.zip) contains everything required for this step. After extracting it, change to `Snowline_postdoc/` and run `python3 -B tools/verify.py`.
* The two December 28 checks verify the [sensitivity study](review_20261228/) and [joint analysis](joint_20261228/), respectively. The commands below repeat the numerical calculations.

For the **original 461-host catalogue analysis**, follow the [original instructions](README.md#reproduce-the-catalogue-diagnostics). Its [separate ZIP](Snowline_OpenOrbit_repro.zip) includes the original tables and uses Python 3.12.

## Joint population analysis

The [28 December joint study](joint_20261228/) supplies the derived integration points, disk tracks, power inputs and published tables. Its [integrity check](joint_20261228/check_release.py) uses the standard library. The numerical replay requires NumPy and SciPy. From `gold/snowline/` run the following after installing [the analysis requirements](joint_20261228/requirements.txt).

```sh
python3 -B joint_20261228/run.py
python3 -B joint_20261228/run.py --all --out joint-recomputed
```

The first command refits the six principal comparisons and repeats 22 power simulations. The second includes all 50 survey and joint fit rows and writes to a new directory. Either command can be run alone. With [rendering dependencies](joint_20261228/requirements-render.txt), `python3 -B joint_20261228/render.py joint-rendered` rebuilds the figures and PDF in a new directory.

No additional numerical archive is needed for these steps. The joint replay begins after orbit fitting and injection recovery. The original time series, astrometric scans and per-star chains are excluded from Git. See [public data and verification](joint_20261228/PROVENANCE.md) for the scope of the replay and [the table index](joint_20261228/RESULTS.md) for the observation-level checks.

## 28 December 2026 sensitivity analysis

[check_release.py](review_20261228/check_release.py) verifies the December 28 manifest, the overlap with the RV worklists, and the four Zhang comparisons against the original pilot code. The [Chinese research note](review_20261228/Snowline_review_CN.pdf) identifies earlier, unreconstructed project estimates separately.

To regenerate all 26 tables, use Python 3.9 with the versions in [requirements.txt](review_20261228/requirements.txt). Run `python3 -B review_20261228/run.py` from `gold/snowline/`. The calculation uses a temporary output directory and compares the tables with the reference values. To retain the outputs, add `--out` followed by a new directory. The [method notes](review_20261228/METHODS_CN.md) explain how to rebuild the compressed trial records. This replay is independent of the optional large archive.

## Full selection and orbit calculations

The original `Snowline_selection_2026-12-24.zip` (883 MiB) is a separate project archive. It is not included in this Git checkout or the postdoc ZIP. Obtain it from the project team for a full offline replay. Its SHA-256 digest is `6c3476815882e1d4a2c60bbfb2649b281da3d9f768b40a16bd1ee490b1178b60`.

From `gold/snowline/`, replace the path below with the location of that archive. Allow about 1 GiB of additional space for the restored files, plus space for any new outputs.

```sh
python3 -B release_data.py --restore /path/to/Snowline_selection_2026-12-24.zip --require-full
python3 -B release_data.py --require-full
```

The utility checks the archive digest before restoring missing inputs. It copies only the files listed in the [selection](selection/inputs/SHA256SUMS), [wide-orbit](outer_orbits/inputs/SHA256SUMS) and [inventory](outer_orbits/inventory/inputs/SHA256SUMS) manifests with a `.npz` or `.parquet` suffix. It checks each digest before installing the file and never replaces an existing file. A complete tree verifies 561 study files. An unexpected digest stops the check. Preserve any local edits and retry from a clean copy.

After restoration, use the [offline dependencies](selection/requirements.txt) and work in the directory indicated by each guide. The `--quick` options on the science replay scripts still require the frozen inputs.

| Scope | Guide |
|---|---|
| Survey controls, detected periods and injection–recovery | [Selection experiment](selection/REPRODUCE.md) |
| Common period peak plus a mass-dependent component | [Mixture analysis](selection/mass_mix/README.md) |
| RV, Hipparcos and Gaia case studies | [Orbit calculations](outer_orbits/REPRODUCE.md) |
| Additional wide companions and observing forecasts | [Inventory methods](outer_orbits/inventory/inventory_methods.md) |

Rebuilding inputs from public archives is a separate operation. The guides identify upstream releases, cuts, native dependencies and reference measurements. A fresh query may return different rows. Keep Gaia source identifiers as integers or strings throughout.

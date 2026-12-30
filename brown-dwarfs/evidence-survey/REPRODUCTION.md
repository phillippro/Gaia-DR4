# Reproducing the joint companion analysis

[Start here](README.md) · [Findings](REPORT.md) · [Methods](METHODS.md) · [Observations](SOURCES.md)

Download the `brown-dwarfs` directory with its subdirectories intact. The Git checkout contains the expanded survey, the population pilot and the proposal drafts. The checks also use files in `companion-data`, `target-selection` and `host-test-gaia`. Open [REPORT.html](REPORT.html) and [the population explorer](population/index.html) locally with JavaScript enabled. The figures do not need a server.

To download only this part of Gaia-DR4, start in a new working directory and use Git with sparse checkout support.

```sh
git clone --depth 1 --filter=blob:none --sparse https://github.com/phillippro/Gaia-DR4.git
cd Gaia-DR4
git sparse-checkout set brown-dwarfs
cd brown-dwarfs/evidence-survey
```

## Verify the saved result

Run from `evidence-survey` with Python 3 and assertions enabled. The offline survey check uses only the standard library and writes no scientific results. It has been tested with Python 3.9. The cluster environment for the full fits is described below. The file `../MANIFEST.sha256` covers the joint survey and its supporting files, including the separate checksums for the pilot, observing plans and HD 206893 analysis. It does not cover every earlier project in `brown-dwarfs`.

```sh
python3 operations/verify.py
```

This checks unique sources, survey totals, the exact rebuilding of the reference index, raw Gaia response digests, reduced transit IDs and CCD counts, numerical benchmarks, forecast controls, frequency partitions, simulated tail counts, orbital constraints, projection matrices, local references and Slurm accounting. The [link inventory](provenance/reading.csv) records sources by section. External links are included for provenance. The offline test checks the local files.

To repeat the original-input audit in the full research workspace use `python3 operations/verify.py --local`. It additionally reads 38 parent-project files and 75 Sloan records representing 72 distinct original downloads. These raw-file checks require the larger local trees. Their paths, sizes and digests are in [the source inventory](SOURCES.md). Omit this switch for the Git checkout.

## Check the related analyses

The [HD 206893 fit](../host-test-gaia/METHODS.md) and [population pilot](population/METHODS.md) use NumPy and SciPy. See the [proposal environment](observing-proposals/requirements.txt) for the additional packages needed to inspect the observing forecasts and PDFs. Use a scratch copy for these commands because the HD 206893 check rewrites its model table.

```sh
(cd ../host-test-gaia && python3 verify.py)
(cd population && python3 verify.py --parent)
(cd observing-proposals && python3 design/verify.py && python3 design/audit_pdf.py)
node population/check.js
```

The last command tests the interactive population explorer and needs Node.js. The pilot checks 143 parent files, and the proposals draw on 14 survey files. To rebuild the inputs in the scratch copy, run `python3 cold/select_list.py`, then `(cd population && python3 build_inputs.py)` and `(cd observing-proposals && python3 design/extract.py)`. Rerun the checks above and `python3 operations/verify.py` to compare the files with the saved results.

The [target catalogue](../target-selection/additional_targets.csv) retains the repository's clarification about the catalogue type of J1927−4833 (L 347−72 B). Only the free-text note differed from the original survey copy. The selection code ignores that field. Rebuilding the selection and coverage tables gave byte-identical results.

## Independent numerical checks

Set the linear algebra libraries to one thread, as on the cluster. The following local calculations use NumPy and SciPy. The compiled check also requires a C++17 compiler. They read the supplied reduced measurements and saved reference orbits. They do not submit jobs. The temporary directory used by the compiler check is isolated from the project build.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 operations/recheck.py /tmp/bd-compiled-recheck.csv
python3 scripts/sky_cap.py
python3 scripts/circle_host.py
python3 operations/host_replay.py
python3 scripts/continuous_host.py 14
python3 scripts/example_forecast.py
python3 scripts/example_costs.py
python3 scripts/contrast_predictions.py
```

* [Compiled comparison](operations/recheck.py) builds the standard and extended likelihoods in a temporary directory. Compare with the [15 checks](validation/recheck.csv), allowing for timing differences. The dense calculation independently checks predictions, log determinants and log likelihoods.
* [Constrained search tests](scripts/sky_cap.py) use SVD clipping as a separate check of the circular mass constraint. [Physical orbit tests](scripts/circle_host.py) check the compressed statistic against independent orthogonal projections.
* [Measurement replay](operations/host_replay.py) reads the 21 `linear_N.npz` files in [tables/hostlimits](tables/hostlimits/). The files contain the residual, covariance, nuisance matrix, retained rows, timing, scan direction, image assignment and orbital scales. Independent least squares recomputes 574 measured improvements and 1,021 physical examples. The eccentric solver uses a separate scalar root calculation. The reduced snapshots condition on the historical noise solution and outer orbit. They are sufficient for these local linear tests.
* [Continuous-period calculation](scripts/continuous_host.py) with argument 14 repeats the 600-day B trial on HD 206893 from the revised imaging solution. Replace 14 with the `job` field of [the physical summary](results/host_continuous.csv) to repeat another of the 53 cases. The calculation covers gaps in the assumed circular stellar frequency. The returned mass is pointwise at the specified satellite period. Its numerical bracket does not include uncertainty in the fitted covariance or the choice of model.
* [Future velocities and positions](scripts/example_forecast.py) compares existing dynamical predictions at proposed dates. The schedule dates are hypothetical. The fit summaries distinguish real observations, physical examples and forecasts.

The [component scores](scripts/example_costs.py) and [two position tests](scripts/contrast_predictions.py) use saved measurement predictions. To re-integrate all 50 sets of Cartesian initial conditions, install REBOUND 4 with NumPy and SciPy. These checks use no nested-sampling bank or compiled project likelihood. REBOUND 4.4.10 was used on the cluster and 4.6.0 for this independent propagation.

```sh
python3 operations/direct_replay.py
python3 operations/old_dates.py
python3 scripts/example_span_table.py
python3 scripts/alias_summary.py --contrast
python3 scripts/followup.py
```

The first command verifies the [observed snapshot](tables/hostlimits/direct_data.npz), [spectral predictions](tables/hostlimits/held_spectra.csv) and [212-window predictions](tables/hostlimits/held_predictions.csv). The second checks twelve additional dates and four shared ones. The third audits the longer integrations at both tolerances, using their recorded event and time data. It does not repeat 100,000 years of integration. The fourth checks 42 control sets and 672 paired searches with B minus c. The last command verifies the [14-target comparison](results/followup.csv) against the survey, peak and timing tables.

### Verify the proposed velocities of HD 206893 B

```sh
python3 scripts/rv_program.py
python3 scripts/rv_orientation.py
python3 scripts/rv_bias.py
python3 operations/rv_replay.py
```

The first three commands use NumPy and SciPy. [The schedule calculation](scripts/rv_program.py) checks the 315 alternatives, the four specific examples, all thresholds and the alternative dates. [The orientation calculation](scripts/rv_orientation.py) repeats the independent phase and viewing-angle average. [The calibration check](scripts/rv_bias.py) independently computes the nominal thresholds and solves for the 90% precision requirement at eight bounds on the remaining bias in D. [The dynamical replay](operations/rv_replay.py) additionally needs REBOUND 4. It reconstructs the first eight orbits in each of eight sets and checks the velocities at eleven times.

The eight Slurm tasks of [rv_control.py](scripts/rv_control.py) produced `rv_run_0.npz` through `rv_run_7.npz` in [tables/hostlimits](tables/hostlimits/). Each reduced file contains 2,048 sampled indices, predicted velocities from direct and Kepler propagation, the first eight input states, and the tighter-tolerance checks. Repeating every propagation from the original parameter vectors requires the full posterior banks. See [the plan](RV_PLAN.md) and Methods 129–131 for the conditional interpretation.

Use a separate scratch copy for regenerating files. Changing any archived file changes the digest recorded in the manifest. The default modes of [host_summary.py](scripts/host_summary.py), [examples_table.py](scripts/examples_table.py), [alias_summary.py](scripts/alias_summary.py) and [blind_table.py](scripts/blind_table.py) compare saved tables with underlying results. Their `--write` modes regenerate the derived CSVs. [survey_index.py](scripts/survey_index.py) writes the three overview tables from the reference selection. The final code, inputs and tables define this version. Tests against an earlier reduction are recorded separately.

## Regenerate the reports

The Markdown and HTML renderers read CSV files with standard Python. Node.js exercises the embedded JavaScript without a network connection. The print renderer uses ReportLab, the system Arial and Georgia typefaces on macOS, or Liberation Sans and Serif at the documented Linux system path in [the renderer](render/print_report.py). On macOS `BD_FONT_DIR` can specify the directory containing the four font files. Different typefaces can affect line breaks. The renderer checks horizontal and vertical limits. PyMuPDF, imported as `fitz`, checks the pages, bookmarks, hyperlinks, text bounds and overlaps. Generating previews is optional and requires a destination directory.

```sh
python3 render/text_report.py
python3 render/dashboard.py
node render/check_js.js
python3 render/print_report.py
python3 render/check_print.py
python3 operations/links.py
```

The interacting CD−35 2722 examples also read [the individual two-satellite fits](spectral/profiles/mutual/fits/compared.csv). This table is needed to rebuild the narrative and the corresponding PDF panel. Keep the full extracted tree together.

[The dashboard tests](render/check_js.js) exercise all source rows, timing choices, mass and period controls, and display-suppression rules. They check numerical bindings and SVG content in a minimal document interface. They do not emulate a browser’s layout. The [print checks](render/check_print.py) accept a directory as an optional argument and render a page image and compact review sheets. The preview files are outside the distribution.

## Rerun the scientific fits in the full project

This calculation used SJTU π 2.0 under Slurm. The head-node tasks were file preparation, submission, status and accounting. The evaluated orbits, simulations, calibration arrays and numerical integrations were run in scheduled allocations. Local work included data retrieval and verification, independent checks, data aggregation, design and rendering. There were no Siyuan-1 submissions for this survey.

1. Use [the measured-file map](SOURCES.md), [selection code](scripts/survey_index.py) and [methods](METHODS.md) for the target, revision and baseline. Related reductions share exposures. Restoring a raw survey, direct image response, an old posterior bank or an instrument reduction generally requires its original products and context in the parent project or the retained cluster directory. For the ε Indi comparison the [input report](operations/epsilon_overlap.py) uses an existing pinned Git object.
2. In an allocated environment set up the core packages recorded in [the package list](logs/requirements.txt) and [module list](logs/modules.txt). The core used GCC 12.3.0 and Python 3.11.7. Additional calculations require other packages, including REBOUND 4.4.10 for the direct trajectories and Astropy for the calendar. [Environment bootstrap](operations/bootstrap.sh) and [job environment](operations/common.sh) give historical site settings. The package list describes the initial environment. It is not a universal lock file for the instrument pipelines.
3. Use the relevant likelihood build and its matching inputs. [Standard build](operations/build.sh), [likelihood source](lib/orbit.cpp) and [model wrapper](scripts/joint.py) show the units, ordering and conditional build flags. The ordinary data likelihood and the covariance-aware image alternatives have separate binary names. Run the numerical checks before generating new fits. A source ID or transit ID must never pass through a floating-point number.
4. Find the named stage in the [job ledger](operations/ledger.csv). Look up dependencies, task indices and retries in the [accounting record](operations/accounting.psv) and [rerun checks](operations/retry_checks.csv). The ledger includes superseded attempts. Do not replay the whole ledger. Scheduler IDs are historical. Use new dependencies, check current allocation and module limits, and write new runs to an isolated directory. Detailed methods specify which fits, calibration draws and observation variants contribute.
5. For the measured orbit experiments, [fit the known system](scripts/identifiable.py), [save the linear controls](scripts/host_snapshot.py) and [refit the variants](scripts/host_refit.py). The [period probes](scripts/measured_limits.py), [continuum of stellar periods](scripts/continuous_host.py), [constrained scans](scripts/capped_scan.py), [eccentricity grid](scripts/orbit_shape.py), [interacting examples](scripts/orbit_example.py) and [separate spectral tests](scripts/example_spectra.py) have different task maps. Preserve the parameter files and the mapping for each experiment. Regenerate summaries only after all expected elements and their controls have been checked.
6. In the full run directory, `python3 operations/account.py --final` checks the saved Slurm history and reconstructs [the summary](operations/summary.csv). An array submission and an individual element are distinct units. Successful core-hours use allocated cores multiplied by wall time. CPU use and billing can differ. Superseded, cancelled, failed and memory-limited attempts remain visible. An accounted-for attempt can be replaced by a diagnosed physical rejection when the model cannot generate a trajectory over the data span.

Run `python3 operations/package.py --out /tmp/BD-exomoon.zip` to build an offline copy from an unchanged checkout. The [archive builder](operations/package.py) checks each ZIP member, builds a SHA-256 manifest for the extracted tree and writes the archive digest beside the ZIP. Compression library versions can affect the ZIP digest. The Git checkout and portable archive omit large raw archives, full per-sample nested and importance-sampling banks, compiled shared libraries, virtual environments, caches and transient scheduler logs. Reconstructing every spectrum and Monte Carlo run from scratch requires upstream products. The saved tables and conditional experiments remain inspectable independently.


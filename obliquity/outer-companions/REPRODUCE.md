# Reproduce the Gaia DR4 obliquity study

[Overview](README.md) · [Catalogue queries](provenance.json) · [Epoch methods](epoch_study/METHODS.md) · [Orbit methods](mutual_inclinations/METHODS.md) · [Dynamical assumptions](mutual_inclinations/dynamics/METHODS.md)

## Verify the archived run offline

Use the complete `obliquity/outer-companions` directory. Its Python environment is separate from the [teaching exercise](../README.md). The original run used CPython 3.9.0, NumPy 1.24.4, SciPy 1.8.0 and Matplotlib 3.5.1. The commands below assume a POSIX shell, `shasum` and Python 3.9. Set up the environment once with access to the dependencies.

```sh
cd obliquity/outer-companions
python3.9 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
sh check.sh
```

Once the dependencies are installed, the checks use local files only. Keep Python assertions enabled. Node.js is optional for the example controls. A C99 compiler is needed to refit or summarize the orbits. The saved results can be checked without compiling code.

- The wrapper checks the [235 archived outputs](outputs.sha256) before and after the tests. Each stage also checks its own inputs. The catalogue replay rewrites its CSV and JSON outputs and verifies byte equality.
- The epoch checks verify the decompressed 24,133-visit table, repeat all 303 motion scores, and test synthetic orbits. One visit was clipped before fitting. There are 262 hosts in the primary comparison.
- The inclination checks verify the host and planet identities, correlation summaries, 96 sets of fitted orbit draws, and linked files. The [nine-pair result](mutual_inclinations/results/rank_tests.csv) uses the subsample with a median outer mass below 13 Jupiter masses. Its projected angle and minimum mutual inclination differ from the modeled three-dimensional angles.
- The dynamics checks reaggregate injection counts, compare analytic and numerical calculations, and verify the conditional limits and transit-duration forecasts. No RV time series is included. The published joint solutions use RV information. The Gaia epoch fits do not use outer RV measurements or those joint orbits as priors.

## What is included

The snapshot is dated 28 December 2026. [Selection metadata](selection.json) records original file hashes, original row counts and included row counts. Each `original-inputs.sha256` is a historical record of the source run. Use the accompanying `inputs.sha256` to verify the files distributed here. Import all Gaia identifiers as decimal **strings** to preserve every digit.

| Stage | Inputs retained | Scope |
| --- | --- | --- |
| [Catalogue](inputs.sha256) | NASA rows for the 303 host names, Gaia rows for their exact DR4 IDs, preferred TEPCat measurements and the supplementary true angles used here | The compact files replay the matched sample. A fresh search for omitted or newly observed hosts requires the [original queries](provenance.json). |
| [Epoch search](epoch_study/inputs.sha256) | Gaia target rows and [compressed visit averages](epoch_study/results/transits.csv.gz) | The full CCD VOTable, server job records and transfer receipts are excluded. See [optional raw reduction](epoch_study/METHODS.md#reproduction) for the original files and checks. |
| [Orbital geometry](mutual_inclinations/inputs.sha256) | Target transit rows, extracted numerical measurements and saved orbit draws | Each of the three NASA transit or stellar tables contains 374 planet records for the 303 hosts and seven comparison hosts lacking angles. Published paper pages and graphics are excluded. |
| [Dynamics](mutual_inclinations/dynamics/inputs.sha256) | Stellar properties, additional planets, Gaia neighbors, input orbits and injection tables | The calculations condition on the specified masses, periods, geometry and selection. The predicted flag counts are simulations. |

The [joint orbit values](inputs/joint_orbits.csv) come from [Espinoza-Retamal et al., Table B2](https://arxiv.org/html/2612.06423v1#A2.T2). The [21 labels](inputs/dai_labels.csv) and [eight overlapping measurements](mutual_inclinations/raw/dai_measurements.csv) are numerical readings from [Dai, Wang & Li](https://arxiv.org/html/2612.10883v1). Their plotted values have finite reading precision. Restoring the original HTML and SVG inputs at the paths in the provenance files enables the source extraction code. The two literature samples share data.

## Repeat calculations

Run these commands separately from this directory in a working copy of the archived files. Recomputing overwrites results. Random seeds are fixed, but numerical libraries, CPU architectures, gzip headers and figure renderers can affect file hashes. Keep an untouched copy for comparison. Each downstream stage checks its archived upstream inputs before it starts.

| Command | Work performed |
| --- | --- |
| `python3 verify.py` | Replay the pilot catalogue tables. Use `python3 compare.py` to redraw its figure. |
| `sh epoch_study/run.sh` | Recompute the search, calibrations, injections and association from reduced visits. |
| `sh mutual_inclinations/run.sh --summarize` | Summarize saved draws, repeat the spin inference and regenerate figures. |
| `sh mutual_inclinations/run.sh` | Repeat the geometry and orbit workflow, reusing matching saved draws. Set `REFIT=1` to replace all draws. |
| `sh mutual_inclinations/dynamics/run.sh` | Recompute the simulations, conditional limits and forecasts. |

Credit ESA/Gaia/DPAC, AIP, the NASA Exoplanet Archive, TEPCat, SOCat and the original orbit and stellar obliquity authors. Query details and source links appear in the [catalogue](provenance.json), [epoch](epoch_study/provenance.json), [inclination](mutual_inclinations/provenance.json) and [dynamics](mutual_inclinations/dynamics/sources.json) records.

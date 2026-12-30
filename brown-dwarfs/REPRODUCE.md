# Reproducing the brown dwarf searches

[Scientific summary](README.md) · [Three-source results](epsilon-indi-checks/README.md) · [Measurements](companion-data/README.md)

These analyses have separate entry points. Run each program in its own directory. Several historical stages share module names. The compact Git checkout contains fitted products and the inputs for the ε Indi astrometric replay. Full reconstructions of the wider survey from original archive responses require additional files.

## Joint survey, occurrence pilot and observing proposals

Follow the [joint survey guide](evidence-survey/REPRODUCTION.md) for the 89-system analysis and the [HD 206893 check](host-test-gaia/METHODS.md) for the separate Gaia fit. The [population pilot](evidence-survey/population/METHODS.md) and [proposal forecasts](evidence-survey/observing-proposals/README.md) have their own tests. Run these on an unchanged checkout before regenerating any tables.

## Quick checks for the earlier surveys

Start from the repository root. With Python 3.9, use an isolated environment for the measurement analysis. The original numerical versions appear in [environment.json](companion-data/environment.json). The first install needs access to the packages. The checks themselves run offline.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r brown-dwarfs/companion-data/requirements.txt
python3 -m pip install -r brown-dwarfs/moons/requirements.txt
(cd brown-dwarfs/moons && python3 verify.py)
(cd brown-dwarfs/moons && python3 -m unittest test_moons test_pair_search test_pair_size)
(cd brown-dwarfs/companion-data && python3 verify.py --hash)
(cd brown-dwarfs/epsilon-indi-checks && python3 render.py)
```

The survey check reconciles the selected sources, fits, statistics and archived provenance. The original survey validation also checked the bytes of 208 archive responses. A Git-only run leaves that last check off. The follow-up check covers the RV and astrometric measurements, orbit projections, limits, time windows, instrument splits, simulations, links, source records and file hashes. The final command checks the numbers in both tables against the CSV files and renders a local report.

With Node.js installed, check the offline explorers too.

```sh
(cd brown-dwarfs/moons && node test_explorer.js)
(cd brown-dwarfs/companion-data && node test_report.cjs)
```

## Fit ε Indi from the measurements

To regenerate the image positions, three Gaia time series in the joint model, period searches and sensitivity tests, follow [the offline astrometric replay](companion-data/README.md). It starts from selected Gaia observations of Ba and Bb, Gaia data for A, published NACO positions and extracted image windows. It creates a separate working directory and compares the new outputs with the committed data. The [earlier binary analysis](../epsilon-indi/README.md) describes the original Gaia selection and provides its own download and test commands.

To repeat the data omissions, independent NACO orbit fit and blind signal recovery, see [the simulation instructions](epsilon-indi-checks/REPRODUCE.md). The seven summary tables and plot can be regenerated directly with the Git inputs. Use a disposable copy for regeneration.

## Full survey and external data

- [Survey data and commands](moons/TABLES.md) explain how to download Gaia observations and reproduce the complete survey. The original public responses and intermediate search caches stay outside Git.
- The [follow-up inventory](companion-data/archive.csv) and [request records](companion-data/queries.jsonl) document the original archive inputs. Retrieval is opt-in and responses can change. The Git checkout omits large spectroscopic and detector caches for systems other than ε Indi. See [the replay boundary](companion-data/README.md) for the distinction between checking the results and repeating every reduction.
- [Source acknowledgements for the survey](moons/METHODS.md#credits) and [measurement provenance](companion-data/METHODS.md) identify the catalogues, observatories and publications behind the derived products.

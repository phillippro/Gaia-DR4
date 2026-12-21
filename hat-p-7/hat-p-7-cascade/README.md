# HAT-P-7 | Testing the eccentricity cascade

Can the distant stellar companion HAT-P-7 B increase the probability of high-eccentricity migration of planet b through its effect on intermediate companion c?

[English research report, pp. 13–16](postdoc/HAT-P-7_Postdoc_EN.pdf) · [192 outcomes](batch/outcomes.csv) · [Paired tests](batch/tests.csv) · [Initial conditions](batch/ic.csv)

## What the simulations show

We used 24 orbital draws, four sets of mean anomalies per draw and two matched branches per realization. Both branches start with b on a circular 3 au orbit. The four-body branch adds a 0.15 solar-mass star at 730 au with eccentricity 0.7. The horizon is 1 Myr.

| Endpoint | Without B | With B | Two-sided system-level P |
|---|---:|---:|---:|
| First bound orbit with a < 0.1 au and e < 0.1 | 3/96 | 3/96 | 1.0 |
| Pericentre of c below 10 au, initially above 10 au | 0/56 | 24/56 | 0.03125 |
| Eccentricity of b above 0.4, initial pericentre of c ≥ 8 au | 4/60 | 21/60 | 0.125 |

![Outcome by system, phase and wide companion](batch/fates.png)

The rate difference for first attainment was 0 percentage points (95% system bootstrap interval −6.25 to +6.25). Each phase block stays together in the two-sided sign-flip test. The last two rows use matched pre-switch windows and are exploratory. All 24 inward crossings came from six systems. The experiment supports early perturbations of c but does not establish enhanced migration or long-term survival. All six candidates were prograde at first attainment. Only three of five selected switched candidates reproduced under uninterrupted IAS15 integration.

## Quick reproduction

Use Linux and Python 3.12. Start at the repository root. The table audit requires no fresh integrations.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install rebound==4.6.0
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
cd batch
python audit_tables.py
python figures.py
```

## Recompute the integrations

Run in a disposable clone from the batch directory. The scripts overwrite output tables. The main integrations use up to nine processes. Chaotic outcomes can change across builds. Compare distributions and inspect early termination before interpreting differences.

```bash
python draw.py
python screen.py main .125
python tidal.py main .125
python half.py
python fixed.py
python windows.py
python analyse.py
python verify.py
python figures.py
```

See [batch notes](batch/README.txt) for the separate direct checks, output fields and units. The WHFast screen uses Newtonian gravity. IAS15 includes REBOUNDx GR and spin-coupled tides. The event stops the run. Wide exits can return. The chosen wide orbit and tidal parameters are assumptions.

## Scope and provenance

- [cascade](cascade/) contains the earlier pilot and the resampled draws. The new batch uses rows 50–73 of draws.csv. Sky angles do not reconstruct primordial geometry.
- [joint](joint/) gives observational context and summary tables. The original telescope observations, the full weighted posterior and intermediate time histories are excluded. The supplied draws suffice for this experiment. Optional fresh posterior sampling and the historical postdoc/audit.py require external inputs.
- [postdoc](postdoc/) contains the report and source. Historical archive instructions in the PDF refer to the full research package. In this compact release, run python english.py from postdoc with the included figures and tables to rebuild the reference report. Its narrative includes fixed results and must be checked after any new simulation. WeasyPrint needs Pango and suitable fonts.

Research context: [Yang, Su & Winn (2025)](https://doi.org/10.3847/1538-4357/add5f7), [REBOUND](https://rebound.readthedocs.io/) and [REBOUNDx](https://reboundx.readthedocs.io/). This exploratory simulation study is conditional on the archived orbital model.

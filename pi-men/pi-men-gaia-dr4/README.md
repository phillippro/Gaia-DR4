# π Mensae b with Gaia DR4

How strongly do the individual Gaia scans favour an orbital inclination near 62°? This pilot fits a common stellar reflex orbit to Gaia DR4, Hipparcos-1 and published UCLES, HARPS, CORALIE and ESPRESSO radial velocities for HD 39091.

[Eight-page student guide](Pi_Men_Gaia_DR4_Student_Guide.pdf) · [Fit summary](reference/Pi_Men_Joint_Fit.pdf) · [Data sources and acknowledgements](DATA.md) · [Sensitivity tests](reference/tests.csv)

![Along-scan measurements, RV curve and inclination sensitivity](reference/fit.png)

The baseline least-squares inclination is **61.85° ± 0.72°**. The error describes local curvature under the adopted noise model. Removing each six-month block in turn gives 61.13°–62.57°. The mass estimate of 11.22 Jupiter masses assumes a 1.087 solar mass host. The Bayesian analysis and dynamical simulations in the guide are proposed follow-up work.

## Reproduce the pilot

Use Python 3.12. Run these commands from the repository root on Linux or macOS. The five archived input files are included, so the analysis runs offline after dependency installation.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
python verify.py
python run.py > results
python checks.py > checks.txt
python plot.py
python verify.py --results
```

- **fit.py** parses the observations and implements the shared orbit, linear nuisance parameters and covariance model.
- **run.py** writes the fit comparisons, radial velocities and omitted-transit tests. **checks.py** varies the jitter, starting points and time blocks.
- **plot.py** writes fit.png. The comparison panel uses fixed literature and pilot values. **note.py** optionally rebuilds the short PDF from the figure and manually transcribed numbers. Update those values if changing the model.
- **reference/** contains the original outputs. The student guide uses the original archive layout. In this repository the scripts run from the root and write new files there.

See [DATA.md](DATA.md) for instrument groups, units, limitations and source links. Cite the originating surveys and publications when using their measurements. This repository is a research pilot and has no affiliation with ESA.

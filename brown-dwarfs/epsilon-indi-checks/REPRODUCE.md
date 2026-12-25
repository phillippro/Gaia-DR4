# Reproduce the ε Indi checks

The [results](README.md) use the measurements and model in [companion-data](../companion-data/README.md) together with the [wider survey simulations](../moons/results/expanded_recovery.csv). The three sibling directories in this checkout include the inputs needed for these checks. This analysis adds model tests and simulations. It introduces no new observations.

## Offline run

Use a disposable copy of the checkout for regeneration. The programs write CSV tables, a figure and an HTML report in this directory. The reference environment used Python 3.9 and the [companion-data dependencies](../companion-data/requirements.txt). Install them once in a separate environment. From the repository root, run the following commands.

```sh
cd brown-dwarfs/epsilon-indi-checks
python3 -m pip install -r ../companion-data/requirements.txt
python3 render.py
```

This validates the shipped tables, checks their agreement with the two summary tables and renders the reading copy. To refit and repeat the simulations offline, run the following from the same directory.

```sh
python3 review.py
python3 naco_check.py
python3 blind.py
python3 figure.py
python3 render.py
```

The first three scripts accept an optional path to the companion-data folder. The survey summary additionally reads the sibling moons folder. Rendering the precomputed tables alone skips the simulations. The blind search is the slowest step. This rerun excludes the original image reductions, earlier raw-data downloads and initial selection of targets. See [the original separation and angle measurements](../companion-data/results/indi_naco_log.csv) and [the additional epochs](../companion-data/results/indi_extra.csv) for the adopted times and errors.

## What each check measures

- [review.py](review.py) repeats the three-source fit with selected measurements given zero weight, eliminates the fitted long-orbit terms and maximizes the sky-plane semimajor axis in the pointwise four-coefficient Gaussian region. It uses the same analysis functions as the joint search. Every fit uses the same mass and parallax conversion. The image-only fit adopts these values only for the conversion. Images on their own cannot assign the host. For each variant at 100 days the script verifies a nearly extremal amplitude by refitting the binary nonlinearly. The largest difference from the nominal Δχ² of 13.277 is below 0.013. The additional 95 frequencies are selected from the existing survey of 10–180 days. The calendar-year deletions apply to NACO only. The fit using just Gaia and the 32 published NACO positions retains the reconstructed observing times and the common mass conversion.
- [naco_check.py](naco_check.py) independently solves Kepler’s equation for the 32 published NACO positions with three nonlinear orbital parameters and four sky projection coefficients. It fits the measurements projected onto the observed radial and tangential directions and compares with an exact wrapped separation and position-angle fit. It propagates the inverse normal matrix to formal errors on the period, angular semimajor axis and eccentricity without scaling the errors by the residuals. Each prediction excludes an entire calendar year. In units of quoted errors the predictive covariance includes orbital uncertainty from the training Jacobian. The fitted-scale version uses a Student t prediction with a log-flat scale prior and a locally flat parameter prior. The seasonal alternative adds a shared scale and rotation error within each NACO year. Its radial offset for the five new nights is inapplicable to this 32-position check. Overlapping training sets preclude treating the score sums as independent evidence.
- [blind.py](blind.py) uses the joint search code and a new seed of 82615207. In each of 4,096 trials the 10–180 day search tests 4,432 frequencies and both hosts. It searches the full grid before checking that the winner is on the correct host and within 0.5 divided by the observing span in frequency. Injections use uniform phases and nodes, isotropic orientations and timing uncertainty within each imaging window. The two fixed thresholds are the values stored in the original FORS2 search table. The simulation is conditional on a linearized binary fit, fixed covariance and the chosen data. No noise amplitude is estimated during the blind simulation.
- The noise column distinguishes grouped sign changes, the baseline Gaussian model, and Gaussian noise with extra shared NACO calibration errors. For the last case, the search either ignores these shifts or whitens with the specified covariance. Additional shifts are drawn in the units used by the fit, and the code verifies the whitening algebra. The Gaussian and grouped thresholds are tested on the same simulations. Null counts repeat across hosts, masses and periods, and the same random numbers are reused for paired comparisons. Never add the row counts to obtain independent sample sizes. The 95% Wilson intervals describe Monte Carlo sampling only.
- [figure.py](figure.py) generates the diagnostic chart. [render.py](render.py) builds the HTML and checks the relative links, illustration and numerical claims against their source tables.

## Files

The [100-day and comparison fits](epsilon_indi_tests.csv) contain bounds in Jupiter masses. The [nearby period grid](epsilon_indi_near_100d.csv) uses the same units. The [image diagnostics](imaging_scatter.csv) use the diagonal of the residual projection to compute the expected χ² contribution per instrument. The [32-epoch timing check](naco_timing.csv) and [yearly predictions](naco_predictions.csv) retain several assumptions on timestamps. The [fresh noise trials](blind_trials.csv) contain detection, attribution and alias counts. The [survey summary](survey_sensitivity.csv) estimates the sum of injection efficiencies for each mass and period.

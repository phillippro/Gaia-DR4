# Test an along-scan offset in Gaia epoch astrometry

Use Python 3 and NumPy. If NumPy is missing, install it in your Python environment with `python3 -m pip install numpy`. Run these commands from the unpacked folder, with `community/` and `uniform/` beside each other. Everything runs offline once NumPy is installed. The bundled `gaia_al.py` matches the [public code used in the Letter](https://github.com/phillippro/Gaia-DR4/blob/d5b198484a9f91e3e66389aba5374dd37648b3ef/tau-ceti/apjl_followup/annual-orbits/community/gaia_al.py). The [observer guide](https://github.com/phillippro/Gaia-DR4/blob/main/tau-ceti/apjl_followup/annual-orbits/community/README.md) describes the method.

## 1. See how the offset changes the τ Ceti fit

```bash
python3 community/quickstart.py
```

The example reads 59 measured visits of τ Ceti. It holds the shape of the reported 385.2-day orbit fixed. The scale s = 1 corresponds to 590 μas. Refitting the five sky terms gives s = 0.875. A free along-scan (AL) offset gives s = 0.765. The weighted cosine of +0.7593 means 57.7% of the residual template power is shared with a free constant. Genuine orbital motion can also be lost.

Excluding the target's sky region leaves 173 comparison stars at 3 ≤ G < 4. Their median of −95.52 μas gives s = 0.562 if treated as exact. Propagating a working width of 127.41 μas gives s = 0.736. Centering that same width on zero gives s = 0.780. These comparisons measure sensitivity. **Do not use these numbers as a universal correction.**

## 2. Inspect a complete two-gate example

```bash
python3 community/quickstart.py --demo-dir example
```

Choose a new folder. The script writes a synthetic visit table, a synthetic calibration, `models.json` and `adjusted.npz`. It checks the adjusted measurements and covariance against matrix calculations and compares the orbit statistic against a direct fit with two explicit offset parameters. These simulated gate levels are for testing only. To run this check without retaining files, use `--self-test`.

## 3. Try your own visits

Prepare a [visit table](https://github.com/phillippro/Gaia-DR4/blob/main/tau-ceti/apjl_followup/annual-orbits/community/README.md#prepare-another-target) for a single star, with the AL measurements and their errors in μas. Replace the trial period with the period of interest.

```bash
python3 community/gaia_al.py my_visits.tsv --period 385.2
python3 community/gaia_al.py my_visits.tsv --period 385.2 --scan periods.tsv
```

Compare the orbit to the corresponding no-orbit fit on identical visits. The pairs are M3 with M0 for five sky terms, M4 with M1 for a free AL constant and M5 with M2 for supported gate differences. Check rank, the gate counts and time coverage. Without `--fixed`, each trial fits four orbital coefficients. The option `--fixed I NODE OMEGA` takes angles in degrees and gives a signed fitted amplitude in μas.

## 4. Export only with an independent calibration

Estimate gate offsets and predictive covariance for a new star from matched comparison stars. Withhold sky regions, check the interval coverage, and rerun your full search on noise and injections with and without offsets. If validation is weak or missing, report the matched fits and skip the export.

```bash
python3 community/gaia_al.py my_visits.tsv --period 385.2 --prior my_prior.json --export adjusted.npz
```

Follow the [calibration schema](https://github.com/phillippro/Gaia-DR4/blob/main/tau-ceti/apjl_followup/annual-orbits/community/README.md#apply-an-external-prediction-only-after-validation). A validation flag records your own check. It cannot validate the calibration for you. In the NPZ file, use `mean_adjusted_uas` and `effective_cov_uas2` **together** in both fits. With gate weight shares Z and independent Gaussian offsets of mean m and covariance V, they are y − Zm and Σ + ZVZᵀ. Retain off-diagonal elements and omit redundant free offsets for the same effect. If the calibrators and target share unmodeled errors, model their covariance before applying a correction.

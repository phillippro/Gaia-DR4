# Barnard’s Star · Gaia DR4

[中文研究指南 / Chinese PDF](Barnard_Star_Gaia_DR4_CN.pdf) · GJ 699 / HIP 87937

How much of a cold planet’s astrometric signal remains after fitting stellar motion?
This student project combines a literature review with a reproducible forecast.
See pages 4–5 for the conditional joint pilot. Raw observations are excluded.

## Reproduce the forecast

Use Python 3.9+ and NumPy. From the repository root run

~~~sh
python3 -m pip install numpy
python3 -m unittest -v
python3 forecast.py > my_forecast.csv
~~~

Compare against [forecast.csv](forecast.csv). The first six columns reproduce
page 2, using 0.16 solar masses, 1.83 pc and the report’s rounded coefficient
of 10.26 microarcseconds per Earth mass per au. The function scales() uses
the unrounded conversion. These are full reflex semimajor axes for a faint,
low-mass companion. They cannot be read as detection thresholds.

The final column is a separate synthetic experiment. For each radius we reuse
60 random scan times and directions over 5.5 years and 500 circular orbits
with isotropic orientations and uniform phases (seed 699). We project each
orbit along scan, remove two position and two proper-motion components by
least squares and report the median residual RMS divided by input RMS.
This intentionally omits parallax, noise, perspective effects and the actual
Gaia scanning law. It measures geometric attenuation only.

## Observational work ahead

Follow page 3 before interpreting real residuals. Model light travel time and
perspective acceleration consistently across Hipparcos, Gaia and RV. Group
CCD measurements by transit. Calibrate false alarms on null simulations and
refit nuisance parameters for every injected orbit. Report trend detections
separately from period recovery.

本仓库复现理论估算，并用模拟扫描展示长周期信号的衰减。第 4–5 页增加了联合拟合与注入恢复。质量上限以固定圆轨道和指定噪声为条件。

## Sources and report build

- [Gaia Collaboration, nearest-star dynamics](https://arxiv.org/abs/2612.03619), section 3.9 and figures 1, 6, 18.
- [Basant et al., MAROON-X and ESPRESSO](https://arxiv.org/abs/2503.08095).

The PDF is a fixed snapshot. To rebuild it on macOS with ReportLab and
STHeiti Light/Medium installed, run python3 make_report.py in a temporary
directory containing the script and profiled.csv. Page 5 reads this CSV. Other tables and commentary are fixed snapshots.

## Joint pilot (2026-12-19)

The [ESA test fixture](https://github.com/esa/gaia-supdate/tree/main/tests/test_data/perspective_acceleration)
is AGIS 4.7. Its equivalence to the archive DR4 epoch product remains unverified.
The fixture has 60 transits. We retain 491 CCDs in 56 transits after the AGIS
mask, a 1 mas uncertainty cut and iterative six-sigma clipping.
Hipparcos contributes 83 residuals. The 874 historical velocities yield 521
instrument-day bins. ESPRESSO and MAROON-X are absent.

Use Python 3.10+, numpy, scipy, pandas and pyarrow. Set TARGET to a local
directory containing the following whitespace tables with one header line.
These preprocessed historical inputs are not redistributed. Reproducing the
joint numbers requires access to the same reductions.

* GJ699_hip2.abs columns BJD IORB EPOCH PARF CPSI SPSI RES SRES.
  EPOCH is years from 1991.25. RES and SRES are mas. The reference Hip2
  parallax and proper motions are hard-coded for HIP 87937.
* rv_pexo/GJ699_NAME.rv for NAME in APF HARPSpost HARPSpre KECK PFS UVES.
  Columns are BJD, relative RV and uncertainty in m/s. Long-baseline slopes
  suggest prior secular correction. Verify provenance before substituting
  data. Do not feed uncorrected RV into this model.

~~~sh
python3 download.py
python3 prepare.py agis47.parquet ccd.dat
python3 noise.py ccd.dat "$TARGET"
python3 joint.py ccd.dat "$TARGET" --scale .681 --days 100 --red 2.516 --out profiled.csv
python3 joint.py ccd.dat "$TARGET" --scale .681 --days 100 --red 2.516 --no-trend --out notrend.csv
python3 joint.py ccd.dat "$TARGET" --out pilot.csv
python3 joint.py ccd.dat "$TARGET" --red 0 --out white.csv
python3 joint.py ccd.dat "$TARGET" --omit KECK --out nokeck.csv
python3 joint.py ccd.dat "$TARGET" --floor .22 --red 2.5 --out high.csv
python3 -m unittest
~~~

Use **profiled.csv** for the primary results. The other files are sensitivity
checks. The no-Keck case pairs with pilot.csv (300 days, 1.5 m/s), not the
profiled model. At 1.45 au, log evidence ratios against zero mass change
from +22.83 (white) to −1.96 (profiled). A grid search with correlated noise
gives global FAP 0.75. No robust detection.

The null RV restricted likelihood profiles a common scale on the total
instrument errors and an exponential covariance amplitude for discrete
timescales. Scale includes empirically estimated jitter. The 900-day fit
hits the amplitude ceiling. We condition on the best tested noise setting.
The covariance may absorb planets. Linear nuisance terms have a shared
flat prior and are projected out after whitening. We propagate a fixed
space velocity with differential light time, linearize position, parallax
and proper-motion corrections, and allow independent Hip position offsets.
This omits the full absolute baseline and higher-order frame calibration.

M95 is a conditional posterior quantile in Earth masses at fixed au, with
uniform mass 0–40, isotropic planes, uniform phase and circular orbits.
detectN is the fraction above a 1% global threshold. recoverN also requires
a period within 20%. N is injected Earth masses. Each cell uses 1000 draws
at real times with synthetic Gaussian errors, including correlated RV.
The scan maximizes six sinusoidal coefficients independently across the
161 trial radii. The posterior uses a shared physical orbit. Search edges
can favor recovery. Noise parameters and data cuts stay fixed in the trials.
Never interpret M95 as 95% survey completeness.

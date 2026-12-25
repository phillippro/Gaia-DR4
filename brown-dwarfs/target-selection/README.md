# Extending the brown dwarf companion search

This initial selection predates the [RV and imaging follow-up](../companion-data/REPORT.md). The [target table](additional_targets.csv) contains 123 possible hosts in 107 distinct Gaia pairs beyond the four-system study. Some pairs contribute both components. Only a subset have well established substellar masses. The list measures feasibility and contains no new detections.

## Where to start

* **GQ Lup B** has [11 KPIC radial velocity epochs](https://arxiv.org/abs/2408.10299) and [GRAVITY, SPHERE and NACO positions plus CRIRES+ spectroscopy](https://doi.org/10.3847/1538-4357/ae0c15). With an assumed 30 Jupiter mass host, a dark one Jupiter mass satellite on a circular, edge-on 100-day orbit gives a velocity semiamplitude of 0.46 km/s. The median KPIC uncertainty is 1 km/s. Measure completeness at the actual observation dates before interpreting a null result.
* **HD 206893 B** has a [tentative 0.76-year astrometric signal](https://arxiv.org/abs/2511.20091). Model the host star's motion due to c and test whether new epochs follow the predicted phase. The [Gaia cross-match](../moons/results/ucs_screen.csv) found only the primary for both this system and GQ Lup. They are outside the table.
* **2M1633−6808 B** gives the strongest 300-day Gaia sensitivity. Verify its age and substellar mass before investing in a radial velocity campaign. **2M1559+4403 B** has seven relative positions and 66 Gaia visits on B. Its predicted 100-day semiamplitude for the same edge-on satellite is 0.36 km/s.

Fit the outer orbit and one physical inner orbit simultaneously, sharing period, phase and orientation between the sky positions and resolved velocities. Account for repeated observations across publications, velocity offsets, correlated errors and the number of trial periods. Compare the predictions against independent epochs.

## Reading and reproducing the table

Run `python3 screen.py` here using the Python standard library. The script selects tested rows in [paired Gaia inputs](../moons/results/expanded_joint_inputs.csv) and excludes 2M1510 B, the sole overlap with the four-system study. It joins [host properties](../moons/results/searched.csv) and [existing injections](../moons/results/expanded_recovery.csv) on the target Gaia ID. Read both ID columns as text. The formal pair flag identifies a Gaia joint solution. Treat the imported reliability flag and mass assumptions as part of the selection.

Recovery counts use the original 126-host threshold and 256 simulated signals per target and period in the individual Gaia time series. They do not include extra velocity or imaging information. See the [survey methods](../moons/METHODS.md). Rows are ordered by 300-day recovery, with ties sorted by name. The edge-on circular velocity semiamplitude is 2π times the host reflex semimajor axis in metres divided by period in seconds. The angular axis divided by parallax gives the physical axis in au. Inclination reduces the circular velocity by a factor of sin i.

The historical imaging counts in [screen.py](screen.py) record positive matches in the [SCR analysis](../moons/METHODS.md) and a 24 December 2026 imaging crossmatch. Blank entries were unverified at selection time. The subsequent [observational inventory](../companion-data/REPORT.md) and its [imaging positions](../companion-data/results/imaging_positions.csv) and [companion velocities](../companion-data/results/companion_rvs.csv) supersede this availability check.

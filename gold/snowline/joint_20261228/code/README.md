# Analysis code

For a fresh checkout use [run.py](../run.py), [check_release.py](../check_release.py) or [render.py](../render.py) in the parent directory. These entry points use the [public numerical inputs](../PROVENANCE.md). The original scripts that operate on measurements are included for inspection. They expect additional files from the project reductions and can write to `results/`. Keep the reference copy intact when experimenting.

| Stage | Source | Inputs and outputs |
|---|---|---|
| Source preparation | [Parent](../sources/b25.py), [RV](../sources/velocities.py), [Gaia](../sources/reduce_scans.py), [Hipparcos](../sources/history.py), [field](../sources/independent.py), [CLS](../sources/california.py) | Survey files, archive queries, target cross-matches, published recoveries and the earlier numerical selection library. |
| Observations | [Nightly and scan reductions](observations.py), [RV fits](rvfit.py), [time check](timecheck.py) | Instrument-specific velocities, activity terms, trends, scan geometry and calibrated historical positions. |
| Mass estimation | [Inclinations](inclinations.py), [direct fits](direct.py), [pairs](pairs.py), [chains](chain_check.py), [posterior checks](posteriors.py), [median audit](orbit_audit.py) | Local Keplerian fits and posterior draws from measurements. The public tables give the [mass comparisons](../results/mass_comparison.csv). |
| Detection and recovery | [Search](search.py), [calibration](recoveries.py), [noise tests](noise_check.py), [measured data](intact.py), [known periods](target_recovery.py) | Null and injected schedules in the same observation windows. |
| Population model | [Catalogue integration](catalogues.py), [disk evolution](disks.py), [likelihood](likelihood.py), [comparisons](inference.py) | [export.py](../export.py) converts integration inputs from the full project. The public replay uses the same background design, priors, disk functions and optimizer. |
| Validation | [Held-out fits](validation.py), [stellar bins](host_groups.py), [broad maxima](turnover.py), [location scan](forecast.py), [bootstrap](uncertainty.py), [search correction](family.py) | Holdout, bootstrap and location analyses use the full grouping information. The public replay resimulates the power tests from their compressed inputs. |
| Alternative data | [Literature comparisons](comparison.py), [eccentricity](eccentricity.py), [CLS](legacy.py), [replacement](replacement.py), [archived trials](cls_replay.py), [selection masks](cls_calibration.py), [paired surveys](second_survey.py), [extra RV fits](second_orbits.py) | Comparisons and substitutions for overlapping survey data. |
| Report | [Figures](figures.py), [PDF](report.py) | [render.py](../render.py) uses the eight published [mass examples](../results/mass_examples.csv) in place of the full posterior products. |

See the [result index](../RESULTS.md) for data definitions and the [methods](../METHODS.md) for the assumptions used in each calculation.

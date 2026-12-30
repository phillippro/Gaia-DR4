# Testing motion on B with an independent measurement of A

[Report](REPORT.md) · [Equations and simulations](METHODS.md) · [Python program](scripts/host_sum_test.py) · [Tests](scripts/check_host_sum.py)

An absolute position of A and a measurement of B minus A at the same time give an absolute position of B. In a common tangent plane the two occurrences of any short displacement of A have opposite signs. A planet around A therefore cancels even when its orbit is unknown. The sum retains a displacement on B, including one due to variable light or blending. A significant residual would call for a physical orbit fit and independent confirmation.

Use this check when both positions are available as two-dimensional measurements. **One Gaia along-scan position alone supplies only one projection.** The existing science fits use the actual scan directions and times. They do not insert artificial east and north positions for Gaia. The [timing audit](results/image_epoch_summary.csv) shows why the original imaging sample cannot provide this simultaneous check.

## Run a synthetic example

From `evidence-survey` with Python, NumPy and SciPy available, run

```sh
python3 scripts/check_host_sum.py
python3 scripts/host_sum_test.py inputs/synthetic_sum.csv --independent
python3 scripts/host_sum_test.py inputs/synthetic_sum.csv --independent --omit 1
python3 scripts/host_sum_test.py inputs/synthetic_sum.csv --independent --controls 48 49
```

The [seven synthetic visits](inputs/synthetic_sum.csv) use real calendar choices and fabricated sky positions. The injected signals have periods of 92 and 171.4 days. With no deletion the result is χ² = 7.212 for 7 residual degrees of freedom, p = 0.407. This realization misses the injected signal. The result illustrates why a large p-value is insufficient to exclude a satellite. With an independent scale estimate based on 48 degrees of freedom and a standardized residual sum of 49, F = 1.009 and p = 0.437. These numbers have no bearing on the current evidence for CD−35 2722 B.

## Prepare a new data table

Use one row per visit, in the same order as the noise matrix. Transform all positions, projections and uncertainties to the same tangent plane. Account for differential parallax, perspective, frame rotation and changes of scale as needed. Enter **microarcseconds** for all coordinates and standard errors. Quote east as Δα cos δ, north as Δδ. An arbitrary constant origin on each instrument is harmless. The covariance and error assumptions determine the significance.

| CSV columns | Meaning |
|---|---|
| `A_bjd`, `rel_bjd` | Effective BJD in TDB for the two positions. The default requires a common epoch to within 10⁻⁹ day. |
| `A_E`, `A_N` | Absolute coordinates of A. |
| `rel_E`, `rel_N` | East and north components of B minus A. Check the sign of the original reduction. |
| `pf_E`, `pf_N` | Dimensionless parallax factors for a positive common parallax. |
| `s_A_E`, `s_A_N`, `s_rel_E`, `s_rel_N` | Standard errors if using `--independent`. |
| `wide_E`, `wide_N` | Optional prediction of B's absolute wide-orbit displacement. The program subtracts these before fitting the frame. Omit both if the residual wide motion is demonstrably smooth enough. |
| `season` | Optional group label for `--season`. This fits separate position zero points by season. |

**Wide orbit.** A quadratic can fail even over a few years. Before treating the p-value as calibrated, use past data to check the wide-orbit residual over the new dates. With a fixed external wide prediction, propagate its uncertainty into the covariance, including any correlation with the measurements. A prediction that already used these new measurements requires a joint fit or prospective simulation. [The multi-system experiment](results/sum14_nulls.csv) calibrates against ensembles from earlier observations.

**Full covariance.** Use `--covariance covariance.csv` in place of `--independent` for a headerless 4N × 4N comma-separated matrix in µas². Order each visit as A east, A north, relative east, relative north. Supply all visits, both triangles, and any cross-instrument or cross-date covariance. If A also supplied the origin of relative astrometry, there can be a negative cross term. With a raw covariance C and a summation matrix U containing [I₂ I₂] in each visit block, the covariance of the sum is UCUᵀ. This test is a transformation of the data. Reusing the sum as an additional observation in a likelihood that contains its inputs would double count information.

**Timing.** The `--allow-lag` option reports a diagnostic for mismatched times. A residual from A or a drifting wide orbit can then mimic a short orbit on B. Do not round dates to force a match. In a bracketing design evaluate the mean parallax factors, covariance and wide motion of the actual exposures, and simulate the remaining nonlinear motion on A. The [seven-night forecasts](results/cd_sum_weights_summary.csv) do this explicitly. The basic command assumes the time and parallax factor of the absolute measurement are supplied.

## Interpret the output

The generalized least-squares fit uses a position, velocity and acceleration in each coordinate plus a shared parallax. With no optional grouping and full rank it leaves 2N − 7 degrees of freedom. Gaussian errors and a correctly specified mean and covariance give a χ² test. With `--controls DF SUMSQ`, an independent estimate of a common scale replaces that known variance. The statistic divides the reduced χ² by SUMSQ / DF. This F test requires independent controls that measure the same multiplicative variance scale. It cannot correct unmodelled coordinate-dependent systematics.

Choose the nuisance model, the number of deletions and the false-alarm budget before inspecting the data. With `--omit k` the output includes every subset with k visits removed. `maximum_p` is the largest of their p-values. Reject only if the entire set passes the specified threshold. If the positions of up to k compromised nights are fixed independently of the uncontaminated measurement noise, at least one subset is clean. Its test bounds the probability of falsely rejecting the null. This protection costs power. It is stronger than deleting a pre-identified weather loss. A pattern on many dates can still evade the diagnostic. Repeated searches across targets, thresholds and different rules need their own calibration.

For the full simulation tables, `sA` and `sR` refer to per-coordinate precision. The seven-visit cancellation forecast uses a 30 µas absolute estimate and a 30 µas relative estimate, giving 42.43 µas on their sum under independence. The more detailed spectral campaign uses different observables, scenarios and calibrations. Each forecast answers its own conditional question.


# Independent check of sky curvature

Replay the 34-source test with NumPy using the supplied epoch extract and reference medians. Paths are relative to a directory containing these files.

```bash
python systematics.py epoch.json.gz --controls common_mode.csv --out check
```

To reconstruct the controls, install gaiamock 1.1.0 and obtain the full observed archive `gjcc06/v06/external/field/SB.json.gz` from the v0.6 benchmark. The extract of 34 targets alone lacks the reference stars.

```bash
python systematics.py SB.json.gz --rebuild refit_34.csv --out full
```

## Reference-star test

The 34 stars were excluded from all reference fits. Each candidate reference star in the same regional sample needs at least 30 accepted transits over at least a year and a five-parameter reduced chi-square no higher than 1.5. We computed an unweighted median along-scan residual from reference transits in the same field of view within 90 seconds on either side of each target epoch. This diagnostic can probe an offset shared by the field. It cannot remove arbitrary source-dependent blending, spatial variations or reference-star fitting biases.

The table records the number of qualifying regional stars (`region_refs`), matched transits per epoch (`n_ref`), median residual in mas (`correction_mas`, set to zero if fewer than eight), perspective displacement when available, the gaiamock field template T and its source-level within-group score Z. For each source, `matched` counts epochs with at least eight references. `median_refs` and `median_abs_uas` are medians over all its epochs, including unmatched ones. Subtract both displacements from the original along-scan measurements to replay the corrected test.

## Geometry and prediction test

The reference model fits sky position, proper motion and parallax. The bent path adds two accelerations and two time derivatives of acceleration, projected onto the scan direction. Both models are also fitted with six nuisance columns representing sine and cosine at three and five times the scan angle, field sign, and T. These nuisance terms are fitted irrespective of Z. All fits use the same accepted transits and the archive scale factor times each formal uncertainty. No extra noise is fitted. The uncertainty of the reference median is omitted for this sensitivity test.

Gains are reductions in weighted squared residuals. Positive values favor the more complex model. They are diagnostic scores on a preselected sample with correlated data, not calibrated probabilities.

| Columns | Comparison |
|---|---|
| `raw_gain`, `raw_controlled_gain` | Add curvature to the five-parameter model before reference subtraction, without and with nuisance terms respectively. |
| `corrected_gain`, `controlled_gain` | Repeat after subtracting the reference median. |
| `groups4d`, `min_delete_gain` | A new group begins after each gap longer than four days. Report group count and the minimum controlled training gain when deleting any one group. |
| `cv_gain` | Sum of controlled gains on the omitted groups, predicting each group only from the others. |
| `raw_nuisance_gain`, `nuisance_gain`, `cv_nuisance_gain` | Add the six nuisance terms to the cubic fit, before reference subtraction, after subtraction, and in held-out prediction after subtraction. |
| `redchi2_15` | Corrected residual chi-square divided by the number of transits minus 15. |

These tests assess curvature and sensitivity to observing geometry. A cubic path can approximate a partial orbit or a non-orbital shift. The test gives no period, mass or companion confirmation.

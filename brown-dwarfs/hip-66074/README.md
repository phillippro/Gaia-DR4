# HIP 66074 and G 255−34 B

**Analysis, 1 January 2027.** The 27 later Gaia scans of B favor an unresolved binary in B over a single B in the tested models. Removing the 28 external positions changes which binary periods are preferred. The separate satellite experiment has too little sensitivity to resolve an additional short-period object.

## Testing the later scans of B

Both models allow the planet orbiting A, the wide orbit and their dynamical effects. The training observations include 86 Gaia scans and 136 velocities of A and the earlier 52 Gaia scans of B. A full fit adds the remaining 27 scans of B. The comparison below gives natural-log predictive ratios for those 27 scans, positive when the model with an unresolved binary in B predicts them better. Values in parentheses are the ranges after deleting one run. They measure sensitivity to numerical repeats and do not give confidence intervals.

| Gaia covariance prior | Without the 28 external positions | With all 28 positions |
| --- | ---: | ---: |
| U, all 16 choices | +5.99 (5.80 to 6.11) | +5.69 (5.64 to 5.73) |
| S, three large, slow choices | +4.54 (4.44 to 4.62) | +4.97 (4.96 to 5.00) |

Conditional on the binary model and all Gaia scans, the probability of a period from 500 to 2,000 days changes from 97.4% to 65.4% for U when the field positions are included. For S it changes from 73.3% to 12.7%. The other band is 2,000 to 7,000 days. The prior assigns each band its logarithmic width. The period choice depends strongly on the covariance prior and inclusion of the field positions. The two prior choices use the same observations.

## What this says about satellites

A planet around A moves A's absolute astrometric track and changes its velocities. A dark satellite orbiting B1 or B2 changes the light-weighted position of B. A relative offset B minus A contains both terms with opposite signs. The 28 field positions measure B, so counting them again as independent relative separations would overstate the evidence. Both satellite scenarios include the existing model for A's planet and the B binary.

The tests placed a dark, one-Jupiter-mass satellite on a 3- or 10-day circular orbit around one component of B. The 2,048 trials use random phases and orientations conditional on the study's mass and separation cuts. For the combined period bands, power at a one-sided 1% test size was only 1.006% to 1.122% even for specified signals. Some effective numbers of independent ancestral samples were as low as 9.07. The results cannot support a detection, exclusion or occurrence rate. Longer trial periods have geometric eligibility checks only.

## Verification and limits

- The satellite replay checked 16 controls, 184 tighter integrations and 64 zero-mass tests. An independent projection of 16 selected trials shared the integrator and observations. The log-ratio check across all trials agreed within 2.03 × 10⁻¹⁴.
- The field replay verified the three existing Mac fits and completed the other 45 in a separate Linux workspace. All 48 field-omitted fits passed replay, with 160,750 retained samples. The imported fits were evaluated against separate cross-platform tolerances. All 12 initial file hashes matched at the end.
- A separate audit checked 47 saved full-field runs containing 245,122 samples against the Mac hashes. Their archived posterior samples were used as supplied. The audit included 17 tables, 13,043 rows and 9,008 deletion checks. All 40 direct scores passed the support rules. Of 400 total scores, 162 indirect estimates failed support and should be left out of inference. The 40 direct values were also recomputed from the per-run normalizations with maximum absolute discrepancy below 9 × 10⁻¹⁴.

## Reading the tables

In [scores.csv](field_refit/tables/scores.csv), select `route=direct`, `support=1` and `metric=later_Gaia`. The case `base` includes the field positions and `no_field` omits them. The metric `short_full` gives the conditional short-band probability. This is a retrospective prediction test. The target, period bands and split were informed by the same system. The two noise priors are sensitivity checks on shared data.

[Field-omitted runs](field_refit/tables/fits.csv) and [full-field runs](field_refit/tables/original.csv) provide per-run log normalizations. Within each model, average the normalizations in linear space before taking logs. Combine the two binary bands in proportion to their log-period widths. Subtract the training binary-versus-single log ratio from its full-data counterpart to obtain the later-scan score.

For [satellite comparisons](satellite_probe/tables/comparison.csv), select `band=combined`. Host 1 denotes B1 and host 2 denotes B2. Power applies to known signals and is not survey completeness. See [geometry](satellite_probe/tables/geometry.csv), [numerical controls](satellite_probe/tables/precision.csv), [independent projections](satellite_probe/tables/independent.csv) and [likelihood validation](satellite_probe/tables/validation.csv).

## Code and data availability

The two analysis directories preserve separate versions of the physical model in `src/` and the inference and validation programs in `study/`. The requirements files record the original environment. The Linux replay used Python 3.10 and REBOUND 4.6.0. The native build scripts require C and C++17 compilers.

- Field analysis proceeds from `fits.py` and `validation.py` through `edges.py`, `comparisons.py`, `methods.py`, `orbits.py` and `audit.py`. The [replay wrapper](replay_field.py) runs from the field_refit directory. For the three imported runs, strict repeatability is checked between Linux integrations. The largest archived-to-Linux RV difference was 0.000056 m/s, exceeding the original 0.0000001 m/s repeatability threshold. Separate cross-platform checks used 0.001 mas, 0.001 m/s and 0.01 log likelihood.
- Satellite analysis uses `extension.py`, `prepare.py` and `experiment.py` for the five-body trials, then `likelihood.py`, `summary.py`, `independent.py`, `validate.py` and `audit.py`. The independent projection shares IAS15 and the observations with the primary implementation.

This release provides analysis source and summary tables. Full numerical replay requires the original observations, input ledgers, fitted ensembles, trajectory archives and intermediate tables, which are omitted. The published tables can be inspected without those inputs.

# Snow-line sensitivity to window width, host mass and sample selection

28 December 2026 · [中文研究简报](Snowline_review_CN.pdf) · [方法与数据说明](METHODS_CN.md) · [后续检验](NEXT_STEPS_CN.md) · [Zhang et al. cross-match](zhang/) · [Project overview](../)

**The location of the broad peak remains uncertain.** In the California Legacy Survey (CLS), the apparent local excess changes sign when we narrow the counting window. The data also have limited ability to distinguish a peak at fixed period from one that follows a linear snow line. The host lists, signal definitions and unobserved stars matter for both questions.

## Which sample answers which question?

| Selection | Stars and orbits | What we can test |
|---|---|---|
| [CLS dwarf selection](results/supp16.csv) | 505 search stars, 14 hosts, 16 orbits | Local density at 3–13 Jupiter masses in projected mass, 0.5–10 au |
| [CLS survey assignment](results/main_CLS52.csv) | 342 search stars, 44 hosts, 52 orbits | Influence of individual systems at 0.3–13 Jupiter masses in projected mass, 1–10 au |
| [Zhang et al.](zhang/README.md) | 70 known systems, 159 catalogue orbits, 46 pairs with constrained orientations | Overlap, orbit comparisons and sensitivity to the selection of known multiple systems |
| [Nearby Gaia census](../selection/README.md) | 339,385 search stars, 448 selected OpenOrbit detections | Selection of nearby stars and catalogue membership |

The two CLS selections share [324 stars](results/membership_719.csv). The first uses CLS stellar masses of 0.6–1.2 solar masses and log g above 4. The second uses the stellar masses and primary survey assignments of [Bonomo et al., Tables 3 and 6](https://zenodo.org/records/15855983). Membership and stellar mass can both change. Keep Gaia identifiers as strings or exact integers.

### How sensitive is the local count?

For stellar mass m in solar units, use R = 2.7 m au and y = log10(a/R). Windows have boundaries −3h, −h, h and 3h. We calculate the difference D between the central density and the mean of the two side densities, in planets per 100 search stars per unit ln(a/R). Each cell uses the mean of per-star recovery rates. The intervals resample whole stars 10,000 times.

| Minimum projected mass in Jupiter masses | h in dex | Inner / central / outer | D | Central 95% bootstrap interval |
|---:|---:|---:|---:|---:|
| 3 | 0.100 | 2 / 5 / 2 | +1.44 | −0.74 to +3.93 |
| 3 | 0.075 | 2 / 2 / 3 | −0.36 | −2.61 to +1.99 |
| 1 | 0.100 | 6 / 7 / 8 | −0.11 | −3.27 to +3.33 |

[Three signals](results/mass_perturbation.csv) around HD 50554, HD 74156 and HD 66428 move across the central boundary. At h = 0.075 dex and a fixed outer span of ±0.30 dex, [D is −0.25](results/fixed_span.csv). All these estimates use overlapping data. The inner side bin here differs from the separate window centred at 2m au in the [three-survey comparison](results/survey_rules.csv).

### How strongly does stellar mass constrain the peak?

Only [HD 219134 h](results/low_end.csv) contributes an orbit from the 92 stars at or below 0.8 solar masses. Its projected mass is 0.308 Jupiter masses with catalogue quantiles of 0.294 and 0.322. Raising the minimum to 0.31 leaves no such orbit.

The conditional check fixes the detected hosts and two projected-mass classes. It fits two intercepts, a common specified slope and 0.25 dex width in log radius, with a [binned CLS recovery response](results/design_response.csv). Positive differences in maximized log likelihood favour a linear snow line over fixed period.

| Test | Change in log likelihood |
|---|---:|
| All 44 hosts | +0.412 |
| [Omit both HD 128311 orbits](results/conditional_deletions.csv) | −0.041 |
| [Omit overlaps with the 15 wide pairs](results/zhang_sensitivity.csv) | +0.134 |
| Omit overlaps with all 70 Zhang hosts | −0.478 |

All [256 ways to retain one orbit per host](results/one_per_host_256.csv) give differences from −0.764 to +0.954. They share observations. A [conditional simulation](results/slope_forecast.csv) with a true linear slope picks it over fixed period in 64.4% of 5,000 realizations at this width. That percentage measures the performance of a two-model comparison under the chosen design. It gives no probability that the physical snow line follows either model.

### How much does Zhang et al. add?

The [70-host catalogue](zhang/inputs/hosts.tsv) shares [18 of the 44 CLS hosts, accounting for 26 of the 52 CLS orbits](results/cls_zhang.csv). This includes all eight hosts with two selected orbits. Removing that overlap also changes the multiplicity distribution. The [separate 15-pair subset](results/zhang15.csv) is a dynamics comparison.

Only 25 of the 70 systems enter the existing nearby Gaia parent sample. The main Gaia table lacks parallaxes for [20 systems](zhang/missing_parallax.tsv). Substituting available alternative parallaxes would admit another 17 among these known hosts. A revised occurrence calculation needs the same selection and recovery tests on the whole sky sample, including non-detections.

## Reproduce the checks

Run from `gold/snowline/review_20261228/`. Python 3.9 or later is sufficient for the first command. It checks hashes, host identities, the four Zhang comparisons against the existing RV pilot and selected numerical invariants.

```sh
python3 -B check_release.py
```

If you have only this directory, use `python3 -B check_release.py --standalone`. This skips checks against the parent Gaia catalogue, RV worklists and pilot routines.

The full numerical replay requires NumPy, pandas and SciPy. It works offline once these are available. The [tested environment](requirements.txt) uses Python 3.9. Choose a new output path or omit `--out` to use a temporary directory.

```sh
python3 -m pip install -r requirements.txt
python3 -B run.py --out /tmp/snowline-review-results
```

The runner compares all [26 tables](results/) against the checked-in results. It uses [categorical trial records](data/trial_cells.csv.gz) derived from 719,000 [CLS I injections](https://github.com/leerosenthalj/CLSI/tree/689d49178f8cab5a0c8d5291035786423c530953). The default replay and Zhang checks need neither the 883 MiB archive nor live catalogue services. [Input reconstruction and units](METHODS_CN.md) describe the upstream data needed to change cuts beyond the supplied grid.

## Limits and follow-up

The seven-page note labels earlier project summaries as **前期汇总**. The 100-host, 113-orbit sample and its reported 44.8% bound on the aligned narrow component have no exact per-orbit reconstruction here. Adding 0.05 dex of scatter raises that reported bound to 50.3%. The [idealized interval checks](results/toy_upper_tests.csv) test a special case. The conditional fits, two alternate RV selections and energy calculations do not reproduce the original population likelihood, joint orbit posteriors or scattering runs.

[81 low-mass stars](results/low_mass_81.csv) have paired observing schedules outside the original pilot. Their labels are omitted from that file. They are candidates for blind injection and recovery, without an independent validation claim. The [analysis plan](NEXT_STEPS_CN.md) specifies controls, recovery categories and what the proposed test could establish.

Credit [Rosenthal et al.](https://arxiv.org/abs/2105.11583), [Bonomo et al.](https://zenodo.org/records/15855983), [Zhang et al.](https://arxiv.org/abs/2612.36627v1), ESA/Gaia/DPAC, AIP and [El-Badry et al.](https://arxiv.org/abs/2612.30798). The [input notes](METHODS_CN.md) and [Zhang source inventory](zhang/inputs/source_sha256.txt) record the transformations and attribution.

# K2A0 survey coverage and other candidate signals

The earlier [survey table](https://github.com/phillippro/Gaia-DR4/blob/main/k2a0-k3/K2A0_1102.csv) contains 1,102 unique Gaia DR4 sources and 99,339 visits. This audit recounts the stored results. It performs no new orbit fits. The later detailed study of Gaia DR4 1310908754150989824 used 60 additional stars as calibration references.

Both local fits converged on 1,047 sources. One refined period falls outside 10–1,500 days. Of the 1,046 usable results, 76 have ΔBIC > 10 and 34 have ΔBIC > 20. The detailed target ranks 22nd by ΔBIC among all usable results and ninth in the strict subset. Excluding it leaves 75 and 33 above those thresholds, respectively.

## Other systems above ΔBIC 20

The [search](https://github.com/phillippro/Gaia-DR4/blob/main/k2a0-k3/search.py) fits an extra circular astrometric orbit to two-orbit systems. Higher ΔBIC favours that added component under the adopted model. The larger of the two per-source false-alarm rates is shown. Every [survey-wide proxy](https://github.com/phillippro/Gaia-DR4/blob/main/k2a0-k3/tables.py) equals 1 after correction and truncation. Most simulations have insufficient resolution for a 1,102-target search. No row establishes a new companion.

Gaia DR4 5001623663985701120 has a 101.153-day peak close to its existing 99.612-day orbit. Check the two frequencies jointly before treating the peak as distinct.

### Strict sample (15)

| Gaia DR4 source ID | Known periods (d) | Extra period (d) | ΔBIC | Larger FAP | Trials per noise model |
|---|---:|---:|---:|---:|---:|
| 4429177537873460608 | 260.014 / 2699.867 | 21.951 | 132.3 | 0.600% | 499 |
| 5001623663985701120 | 2107.003 / 99.612 | 101.153 | 101.1 | 1.000% | 499 |
| 1183288920550744576 | 1863.003 / 188.764 | 20.639 | 77.3 | 0.400% | 499 |
| 5088266279769174656 | 568.508 / 42.394 | 524.164 | 44.4 | 0.800% | 499 |
| 6532985006309102976 | 2218.217 / 71.969 | 12.820 | 40.5 | 60.200% | 499 |
| 5663221693276440320 | 1253.946 / 22.055 | 63.696 | 38.6 | 0.200% | 499 |
| 6127163858734511488 | 693.403 / 50.633 | 10.211 | 35.4 | 0.200% | 499 |
| 4747090226849408896 | 117.296 / 6.218 | 52.073 | 34.7 | 0.775% | 3999 |
| 6346818549353136512 | 3059.289 / 181.198 | 11.543 | 25.0 | 3.750% | 3999 |
| 3313329950449219200 | 1251.541 / 34.976 | 30.295 | 25.0 | 0.400% | 499 |
| 1030561768994572672 | 2166.920 / 264.579 | 50.733 | 24.4 | 2.800% | 499 |
| 5564112647159866496 | 271.324 / 5.644 | 133.701 | 22.6 | 0.400% | 499 |
| 5655205639330731520 | 1444.317 / 117.647 | 27.458 | 22.6 | 0.800% | 499 |
| 2876186319338366464 | 743.882 / 65.154 | 18.354 | 20.7 | 98.600% | 499 |
| 1118834930455090816 | 2122.209 / 69.607 | 47.176 | 20.3 | 1.025% | 3999 |

### Outside strict sample (17)

| Gaia DR4 source ID | Known periods (d) | Extra period (d) | ΔBIC | Larger FAP | Trials per noise model |
|---|---:|---:|---:|---:|---:|
| 4215887400373540864 | 1872.725 / 121.973 | 15.628 | 159.8 | 0.200% | 499 |
| 3797206978968367616 | 2426.903 / 122.120 | 54.737 | 49.2 | 0.200% | 499 |
| 176434889994209152 | 1636.081 / 89.199 | 32.210 | 44.9 | 0.400% | 499 |
| 2616849665655714048 | 396.055 / 18.050 | 29.410 | 42.4 | 0.200% | 499 |
| 2182429705248617472 | 2203.807 / 24.322 | 107.125 | 41.8 | 0.200% | 499 |
| 2199178978194353024 | 655.361 / 30.661 | 33.924 | 39.1 | 0.800% | 499 |
| 5290612531367373056 | 558.850 / 90.054 | 11.009 | 35.2 | 2.400% | 499 |
| 403690818040248832 | 16.635 / 100.808 | 17.616 | 34.1 | 2.600% | 499 |
| 6572223552647639552 | 1593.707 / 678.670 | 24.440 | 32.7 | 0.200% | 499 |
| 1882470254440324864 | 221.210 / 9.529 | 20.223 | 32.0 | 0.400% | 499 |
| 6224937792798662784 | 1929.622 / 395.753 | 95.163 | 31.3 | 48.000% | 499 |
| 2179683709314021504 | 6241.443 / 21.132 | 31.950 | 31.3 | 0.600% | 499 |
| 1627145856125324544 | 435.710 / 6.847 | 35.215 | 30.7 | 8.200% | 499 |
| 3539548180030720384 | 166.237 / 10.981 | 11.185 | 26.3 | 0.200% | 499 |
| 4240824049220607360 | 128.772 / 2508.821 | 248.040 | 24.5 | 3.800% | 499 |
| 4237555510387302400 | 2806.309 / 251.615 | 10.378 | 24.2 | 0.200% | 499 |
| 1515952176488267008 | 1724.915 / 22.954 | 12.038 | 23.3 | 0.200% | 499 |

### Missing validation record (1)

| Gaia DR4 source ID | Known periods (d) | Extra period (d) | ΔBIC | Larger FAP | Trials per noise model |
|---|---:|---:|---:|---:|---:|
| 2283636417682933760 | 3973.455 / 23.062 | 40.957 | 23.8 | 1.400% | 499 |

## Files

[Original table](../../K2A0_1102.csv) · [Other 33 signals](other_33.csv) · [55 requiring refits](refit_55.csv) · [One out-of-band solution](out_of_band.csv) · [Audit script](audit.py)

Import source_id as text to preserve all digits. The original table matches Git blob f2583966b0f8a908f50a4002f326b3d1e1775bde.

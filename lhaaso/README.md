# Gaia DR4 × 1LHAASO

[Chinese report](LHAASO_Gaia_CN.pdf) · [Tables and code](LHAASO_matches.zip) · [Analysis](match.py)

No positional match for the six HipDR4 priority candidates or BH 41–52. The full parent sample shows an excess in extended regions, sensitive to the spatial null model. The closest individual pairs are consistent with chance.

| Sample | Stars | Center hits | Extended hits | Mean extended hits under shifts of 3–12° |
|---|---:|---:|---:|---:|
| HipDR4 | 10,307 | 5 | 50 | 42.01 |
| Adopted orbits | 303 | 0 | 3 | 4.14 |
| Priority candidates | 6 | 0 | 0 | 0.10 |
| BH 41–52 | 12 | 0 | 0 | 0.00 |

Hits count distinct gamma-ray sources. The 50 extended hits involve 219 pairs and 174 stars. The 303 and six are subsets of HipDR4. The archive's older selected_* files refer to a separate 304-row selection. Use adopted_* for the published 303.

## Reproduce

Install numpy, pandas, scipy and astropy. From Gaia_RV_Acceleration_Kepler_2026-12-24.zip copy gaia_only/inputs/parent.csv and gaia_only/inputs/results/Hipparcos_DR4_10307.csv into this directory, renaming the latter hip.csv. These project inputs are external. The script embeds positions from [1LHAASO](https://arxiv.org/abs/2305.17030) and [El-Badry et al.](https://arxiv.org/abs/2612.41239).

```sh
python3 match.py > stats
mkdir -p wide
cp hip.csv parent.csv wide/
(cd wide && python3 ../match.py 12 30 > stats)
```

Keep source IDs as integers. Filter CSV rows to ratio <= 1 for matches. Other rows provide nearest neighbors. The ratio divides angular separation by the statistical 95% radius or its quadrature sum with 2.448 × r39. Extension upper limits are treated as point sources. global_p measures the frequency of an equally close or closer normalized pair anywhere in that sample under shifts.

Stats columns are sample, mode, stars, observed hits, null mean, fraction with any hit, upper-tail count p, minimum ratio and global minimum-ratio p. Each run uses 10,000 rigid Galactic longitude shifts at fixed latitude. The extended count gives p=0.0109 locally and zero exceedances at 12–30°. Shifts change survey coverage and local density. Confirm with matched control stars before interpreting the excess.

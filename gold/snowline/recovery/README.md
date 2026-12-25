# Does period recovery change the snow-line comparison?

[Three-page report](output/pdf/Snowline_recovery_EN.pdf) · [Catalogue study](https://github.com/phillippro/Gaia-DR4/tree/d0644a15ac53fe3fa3169e4d3f6be08ab66d9dde/gold/snowline) · [Pilot inputs](https://github.com/phillippro/Gaia-DR4/tree/ff090391eabf1ef3dbb642987c9c87f07258c407/gjcc-multipeak/v06) · [Tables](results/)

**23 December 2026.** The central counts differ by two, yet 164 of the 461 unflagged OpenOrbit hosts change membership when the model changes. In an injection experiment with a fixed-period peak, the linear snow-line band can contain the larger share after requiring accurate periods. The comparison needs a model of which orbits survive selection.

[Companion mass and eccentricity](../eccentricity/README.md) extends the comparison to the mass bins used by Gilbert et al. and tests eccentricity-dependent period recovery.

## Catalogue evidence

The original 22 December OpenOrbit v2.4 and Gaia DR4 NSS snapshot defines the sample. There are 109,140 candidate hosts, 3,017 OpenOrbit hosts after quality, distance and mass cuts, 1,125 after the contamination screen, and 461 with zero native warnings. We retain exact integer source IDs. The GOLD list defines overlap only. OpenOrbit and NSS use shared Gaia observations.

| OpenOrbit sample | Hosts | Both centres | Linear only | Period only | Neither |
|---|---:|---:|---:|---:|---:|
| Screened | 1,125 | 478 | 81 | 437 | 129 |
| Any warning | 664 | 303 | 0 | 354 | 7 |
| Zero warnings | 461 | 175 | 81 | 83 | 122 |
| Zero warnings outside GOLD | 257 | 111 | 34 | 46 | 66 |
| Zero warnings with an agreeing selected NSS fit | 309 | 95 | 70 | 46 | 98 |

Among hosts with warning bit 4 set, 647 of 649 lie in the fixed-period band. Removing warnings reduces the fixed-period count from 915 to 258 and the linear count from 559 to 256. The change shows how strongly the diagnostic depends on the warning cut. A warning alone cannot establish whether the companion is real.

## Injection evidence

The analysis reuses the native OpenOrbit decisions from the GJCC 0.6 experiment on Gaia cadences. The subset contains 11,974 dark-companion draws on 735 stars in 12 regions. Each draw has two noise backgrounds and two paired no-companion controls. The empirical background resamples observed residuals. Synthetic noise provides a separate sensitivity check. The same geometries enter both. No new orbit fits were run.

| Linear band, empirical background | Injected | Detected | Detected and period within 5% | Recovery per draw | Equal weight per matched star |
|---|---:|---:|---:|---:|---:|
| Inner | 1,464 | 251 | 224 | 15.3% | 13.1% |
| Centre | 1,764 | 333 | 226 | 12.8% | 12.9% |
| Outer | 1,710 | 145 | 38 | 2.2% | 1.7% |

The last column averages within each star and then across the 351 stars sampled in all three bands. Omitting each contributing sky region in turn leaves a centre-minus-outer gap of 9.8 to 12.2 percentage points. These ranges describe sensitivity to the regions. They do not give statistical confidence limits. The input period ceiling of 4,000 days truncates some outer bands. Restricting the linear test to hosts of at most 1.1 solar masses removes that truncation and leaves a 13.8-point gap on 272 matched stars.

**Where the models disagree**, compare stars with injections in both exclusive sets. For 178 such stars, the average recovery rates are 15.3% in the linear-only set and 10.0% in the period-only set. The difference depends on host mass. It is +11.1 points below 0.8 solar masses (74 stars), +23.4 points from 0.8 to below 1.0 (43), and -14.3 points from 1.0 to 1.4 (61). These comparisons match hosts. The individual draws can differ in eccentricity, mass, orientation and period. Zero recoveries in a finite set do not imply zero sensitivity.

## A fixed-period counterexample

The [scenario table](results/forward.tsv) reweights the same injections to a baseline flat in log period and log companion mass. Three illustrative alternatives add a Gaussian enhancement at a fixed radius, a fixed period or a linear snow line. The peak amplitude equals the local background and the adopted width is 0.075 dex, half the central band width. The scenarios are sensitivity tests with fixed inputs. No peak parameters were fitted.

For each stage, sum the weights in each true central band and divide by the total weight passing that stage. Subtract the period share from the linear share. The bands may overlap. In the **fixed-period scenario** the difference goes from -1.35 percentage points at input, through -2.30 after detection, to +5.30 after detection and period recovery within 5% on empirical residuals. The last stage has 656 successful trials on 160 stars. Omitting one of the 12 regions at a time gives +1.51 to +10.30 points. The synthetic-noise result is +2.02 points, with an omission range from -1.02 to +4.28. The smooth scenario also yields a positive difference (+8.38 points with empirical noise).

This example isolates selection on **true** orbits. The compact trial records supply a detection flag and two period tolerances. They lack the fitted orbital parameters and native warning bits needed to reconstruct the catalogue selection. The 5% recovery criterion requires knowledge of the truth and cannot be applied to real candidates. The observed catalogue uses fitted periods. The pilot stars have a different distance and brightness distribution. Dividing catalogue counts by these pilot rates would give an unsupported occurrence estimate.

## Definitions and estimators

- Both samples use distance at most 500 pc, host mass M from 0.6 through 1.4 solar masses and companion mass m from 5 to below 20 Jupiter masses. The catalogue uses inferred quantities and the pilot uses injected m and P with the pilot host estimates. The low, mid and high host bins break at 0.8 and 1.0, including the lower boundary.
- For P in days, a in au is the cube root of (P / 365.25)² (M + m / 1047.35). The scales are 2.7 M au, 2.7 (M + m / 1047.35)^(1/3) au, and 2.7 au. The second gives the exact fixed period 365.25 × 2.7^(3/2) days. Bands use lower-inclusive edges -0.225, -0.075, 0.075 and 0.225 in log10(a / scale). Outside bins remain in the denominators for central shares.
- The pilot allocated equal numbers to 25 log-period and log-mass cells within each brightness stratum and distributed them over stars. Under the randomized allocation, inverse proposal weights are proportional to Δln P × Δln m / n_geom, using the full original cell widths and each star's allocation before cuts. The mass cut restricts the integration domain. Do not clip the cell widths a second time. This targets equal expected baseline weight per eligible star. The realized weights vary with the finite draws. Eccentricity remains uniform from 0 to 0.9 in the input design.
- Each peaked case multiplies the baseline weight by 1 + exp[-0.5 (log10(a / scale) / 0.075)²]. Effective hosts are (sum W)² / sum W² after summing weights W within each host at the specified stage. This measures weight concentration. It cannot account for all correlations on the sky.
- The matched-star and scenario calculations answer different questions. The first averages empirical rates for stars with coverage in each requested bin. The second projects a specified population across the pilot, including stars without successful recoveries. Both reuse the same pilot.

## Reproduce offline

Run from `gold/snowline/recovery/` with the original `../Snowline_OpenOrbit_repro.zip` present. The bundled `pilot.csv.gz` is sufficient for all five tables. No downloads or account credentials are needed after installing the packages.

```bash
python -B analyze.py
python -B -m unittest -v test_recovery
python -B analyze.py --out /tmp/snowline-new-results
python -B report.py
```

The first command compares the regenerated tables against the references. The third writes a fresh directory and refuses to overwrite it. The last rebuilds the report from the checked tables and the written interpretation for this snapshot. Run it after the checks. The report uses ReportLab only. The analysis uses NumPy, pandas and PyArrow. Tested locally with Python 3.9.7, NumPy 1.26.4, pandas 1.3.4 and PyArrow 21.0.0. The PDF was rendered separately with Python 3.9.0 and ReportLab 5.0.1. The prior study's Python 3.12 environment was unavailable for this run.

### Rebuild the compact trial file

In the full repository at `ff090391eabf1ef3dbb642987c9c87f07258c407`, the following optional check reads the 12 regional Parquet files plus their manifest and host layout. For a separate checkout, pass `--v06 /path/to/gjcc-multipeak/v06` to the first command.

```bash
python -B prepare.py --out /tmp/snowline-pilot-new.csv.gz
python -B analyze.py --pilot /tmp/snowline-pilot-new.csv.gz
```

The extractor checks the SHA-256 of the layout, manifest and every regional file. It replays seed 619122026 with the exact source ID as the second seed component, checks trial ordering, noise, brightness, period, mass and eccentricity bins for all 2,000,000 rows, and verifies 211 native control alarms, 237,868 detections and 205,550 period recoveries within 5%. It retains one record per geometry. The zero-based geometry index j maps to control trials j and n_geom + j and signal trials 2 n_geom + j and 3 n_geom + j, in synthetic then empirical order. Hit codes 0, 1 and 2 mean outside 5%, within 5% only, and within 1%. Recovery always requires detection and uses strict error thresholds.

| File | Contents |
|---|---|
| [hosts.tsv](results/hosts.tsv) | One row per screened OpenOrbit host with GOLD membership, native flags, orbit summaries, model bands and NSS checks. Import source_id as text or signed 64-bit integer. Missing NSS fits stay blank. |
| [membership.tsv](results/membership.tsv) | Overlapping subsamples, split by host mass. Each row partitions hosts into four disjoint classes. NSS agreement uses the original sagree field. |
| [trials.tsv](results/trials.tsv) | Per-draw outcomes by sample, band and noise. The control alarm counts refer to the matched no-companion rows. Models and cuts overlap. |
| [paired.tsv](results/paired.tsv) | Equal-host rates and differences a minus b. Linear comparisons require all three bands. Exclusive comparisons require both exclusive sets. |
| [forward.tsv](results/forward.tsv) | Weighted true-band shares, differences and region-omission ranges. Rates and differences are fractions. Multiply differences by 100 for percentage points. |

## Next measurement

Retain every eligible star and non-detection, inject on the corresponding scan times and angles, and store fitted periods, masses, eccentricities, errors, warning bits and both pipelines' selection decisions for each trial. Estimate transfers from true bins to fitted bins, including missed detections. Test whether a fixed-period population is misidentified as a moving peak on held-out sky regions before interpreting any fitted slope.

## Sources

Credit ESA/Gaia/DPAC and [El-Badry et al., OpenOrbit](https://arxiv.org/abs/2612.30798). This work uses the project's [catalogue release](https://github.com/phillippro/Gaia-DR4/tree/d0644a15ac53fe3fa3169e4d3f6be08ab66d9dde/gold/snowline) and the archived GJCC [host allocation](https://github.com/phillippro/Gaia-DR4/blob/ff090391eabf1ef3dbb642987c9c87f07258c407/gjcc-multipeak/v06/native6.py), [generator](https://github.com/phillippro/Gaia-DR4/blob/ff090391eabf1ef3dbb642987c9c87f07258c407/gjcc-multipeak/science/inject.py), [compact outcomes](https://github.com/phillippro/Gaia-DR4/tree/ff090391eabf1ef3dbb642987c9c87f07258c407/gjcc-multipeak/v06/counts) and [AI4Gaia replay](https://github.com/phillippro/Gaia-DR4/blob/ff090391eabf1ef3dbb642987c9c87f07258c407/gjcc-multipeak/ai4gaia/reproduce.py). Checksums for the Snowline archive and the uncompressed pilot extract are pinned in [analyze.py](analyze.py).

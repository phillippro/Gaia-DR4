# HipDR4 · Joint orbits for Gaia DR4 acceleration sources

[中文方法及字段](README_CN.md) · [中文报告 · 30 页](Gaia_DR4_Acceleration_CN.pdf) · [10,307 源总表](results/Hipparcos_DR4_10307.csv) · [303 个轨道候选](results/union.csv) · [优先观测目标](results/priority_rv.csv) · [上级项目](../)

## HIP 62350 without ELODIE

[Independent astrometric fit and RV forecasts](five/hip62350/) · [12-night calendar](five/hip62350/tables/hybrid_dates.csv) · [Held-out model comparison](five/hip62350/tables/validation.csv)

Pages 1–7 test HIP 62350 with 72 Hipparcos and 69 Gaia astrometric observations only. The median photocentre period is 7.58 years (16th–84th percentiles 6.83–9.51). A single dark companion would have a mass of 7.96 Jupiter masses. The period aliases, a luminous twin and a second companion remain viable. No tested 2027–28 schedule reliably separated all three RV hypotheses. Twelve nights are proposed to measure a trend and check the spectra.

## Five-target Bayesian follow-up

[Analysis and posterior samples](five/) · [Evidence by model](five/tables/models.csv) · [Archive velocities](five/rvsearch/) · [Keck imaging](five/imaging/)

Pages 8–16 of the report revisit the five priority stars. HIP 62350 has a conditional period of 7.58 years and mass of 8.45 Jupiter masses. Its period discrimination depends on an ELODIE velocity and the cross-instrument zero point. HIP 70253 has a single-epoch Keck point source. No new planet or brown dwarf is confirmed.

## What the analysis measures

How often can a Gaia acceleration be resolved into a 5–50 year orbit? The 2026-12-23 snapshot combines Hipparcos IAD, Gaia DR4 along-scan astrometry and radial velocities from Gaia, APOGEE and LAMOST. The model fits a single Keplerian orbit with instrument offsets, corrects for frame orientation, spin and perspective effects, and checks for contamination from luminous companions.

| Selection | Stars | Data |
| --- | ---: | --- |
| Parent sample, one row per DR4 source and HIP identifier | 10,307 | [Per-source results](results/Hipparcos_DR4_10307.csv) |
| Uniform observations, strict selection | 294 | [Stage counts](results/cuts.csv) and [fits](results/strict.csv) |
| With supplemental HIRES and HARPS measurements | 303 | [Adopted fits](results/union.csv), including 11 passes with 2 overlaps |
| Absent from both standard NSS orbit tables and OpenOrbit v2.4 | 263 | Select `no_kepler` in the adopted fits |
| Follow-up targets with uncertain periods or RV amplitudes | 11 | Select `retain_watch` in [the 13 targets reviewed](results/watch.csv) |
| Highest priority for new velocities | 5 | [Conditional parameters and competing periods](results/priority_rv.csv) |

**These are candidate solutions.** Among the 294 uniformly selected systems, 24 have an external 5–50 year period for comparison. In 18 cases even the nearest catalogue value differs by at least 10%. Multiple companions and period aliases need individual review. All four recovered substellar-mass orbits in the expanded sample have prior records. A missing catalogue entry alone cannot establish a discovery.

In the original survey fit, HIP 62350 illustrates the limitation. The survey dark-companion fit predicts a period of 7.33 years and an RV amplitude near 51 m/s. A 5.81-year solution remains competitive, and a free RV amplitude gives 20 ± 92 m/s. Use this target to plan follow-up.

## Check the snapshot offline

From the repository root, run the following commands with Python 3. The first check uses only the standard library. It verifies the [checksums](SHA256SUMS), source identifiers, sample overlaps, observed counts and agreement of the published tables.

```bash
cd rv-accelerations/HipDR4
python3 start.py
```

Read `source_id` as a string or 64-bit integer. In the parent table, `strict` refers to the uniform sample. Use `any_complete` for the combined selection, `any_curved` for independent RV curvature, and the `use_` columns for adopted parameters. Periods are in Julian years, angles in degrees, RV amplitudes in km/s and conditional companion masses in Jupiter masses.

```python
import pandas as pd

stars = pd.read_csv("results/Hipparcos_DR4_10307.csv", dtype={"source_id": "string"})
missed = stars[stars.any_complete & stars.no_kepler]
print(len(missed), missed.any_curved.sum())  # 263, 218
print(stars.loc[stars.recommend, ["hip", "dark_P", "dark_alt_profile", "dark_Mdark"]])
```

## Refit two examples

Use Linux, Python 3.12, g++ with C++17 and Python development headers. The full report also requires Pango and Noto Sans CJK. Run from this directory. Only installation requires a package source.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash build.sh
python make_dark.py
bash build_dark.sh
python test_orbit.py
python start.py --fit
```

The first test compares the compiled kernels to an independent Kepler solver. The second loads all three observation sets, fits HIP 66586 with a free RV amplitude and HIP 62350 with a linked amplitude, and compares periods, amplitudes and conditional masses against the snapshot. Expect approximately 14.052 and 7.331 years, respectively.

## Refit all sources

Run `bash run_all.sh` from this directory in the same environment. The script creates a new `work/` directory and refuses to replace an existing run. Use `bash run_all.sh work-second` for another run. It compiles the kernels, runs the main and control fits, tests competing periods, resamples residuals, adds historical velocities and regenerates tables and figures. The report template includes commentary specific to this snapshot. Review the text before using it with other data or cuts.

The fit can run from these reduced inputs without external archives. The [Hipparcos](hip/), [Gaia along-scan](al/) and [RV](vel/) inputs preserve the columns consumed by the fit. The Hipparcos scan and velocity Parquet datasets are split into ordered parts. Reference-frame coefficients are in [frame.json](frame.json). Supplemental [instrument-night velocities](spectra/) and rapid-variation diagnostics are precomputed. The release excludes raw survey archives, service jobs, compiled libraries and intermediate fits.

See [host and twin diagnostics](phot/), [external binary catalogues](knownbin/), [historical velocities](spectra/) and the [Chinese method notes](README_CN.md) for attribution and provenance. Use [optional dependencies](requirements-archives.txt) for acquisition scripts. Those scripts require external catalogues and, in some cases, earlier all-sky cross-match files. Run them in a separate directory. Please credit the original surveys, catalogues and software when using these data.

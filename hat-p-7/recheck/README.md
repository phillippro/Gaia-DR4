# HAT-P-7 imaging and paired orbit checks

[Research note](output/pdf/HAT-P-7_recheck.pdf) · [Initial conditions](results/initial.tsv) · [Branch records](results/branches.tsv) · [Paired tests](results/tests.tsv) · [Boundary cases](results/boundary.tsv)

The [direct follow-up](../direct/README.md) restarts all 96 pairs from time zero using IAS15, spin tides and relativistic precession. Its 2 Myr results distinguish first hot-Jupiter entry, survival, physical loss and incomplete follow-up. The results below describe the preceding imaging and screening stage.

**23 December 2026.** In a new experiment using the exploratory KPF orbital sample, the pericentre of companion c fell below 10 au in 28 of 52 eligible phases with the wide star B and in zero without it. Seven orbital draws account for every crossing. The effect persisted when the numerical time step was halved. Planet b's eccentricity was sensitive to the time step. These results concern early orbital perturbations. Tidal capture, ejection and long-term survival remain unmeasured here.

The [original batch](../hat-p-7-cascade/README.md) used a non-KPF posterior weighted by the masking data. Its original `cascade/draws.csv`, `batch/ic.csv`, `batch/outcomes.csv` and underlying weighted posterior were unavailable. The 24 new draws have their own IDs. Do not pool the two experiments or interpret the difference between them as the effect of KPF. The [KPF notes](../HAT-P-7c_KPF/START.md) explain the assumed velocity errors and the limitations of the pilot observations.

## Keck imaging replay

The [imaging manifest](results/imaging.json) records input hashes, counts, environments and maximum absolute discrepancies. The input is the 19 December 2026 [imaging pilot](../HAT-P-7c_analysis/README.txt), archived as `HAT-P-7c_analysis.zip` with SHA-256 `5ced5e6bfc41338627f64b3a3b50e0340a3c949bf28b3877dfcad45aa1f896e5`. All 16 input and reference files matched the ZIP. Credit [Keck Observatory Archive](https://koa.ipac.caltech.edu/) and WMKO. The script reruns the original prediction, adaptive-optics and closure-phase programs in a temporary directory. It compares all columns with the archived tables.

| Product | Input and selection | Rows reproduced | Maximum absolute difference |
|---|---|---:|---:|
| Predicted sky positions | 30,000 exploratory KPF samples, with repeats | 12 | 1.14 × 10⁻¹³ |
| Adaptive optics | 102 aligned short exposures in eight stacks | 8 | 0 |
| K′ nine-hole mask | 8 target frames and 47 of 111 reference frames, 6 of 14 fields | 1,066 | 1.04 × 10⁻¹⁶ |

[Peak and reference fits](results/imaging.tsv) use the same 50–100 mas and 230–270° detector search window on 13 August 2014 UT. Angles on the sky are east of north. The pilot peak is 1.041% at 84 mas and 238°. Five of six held-out controls have higher peaks. The pilot fit at the predicted centre of 74 mas and 250° is 0.095%. In the 28-dimensional closure-phase basis with 65% covariance shrinkage, the peak moves to 72 mas and 230°, at the edge of the search. Two controls have higher peaks. Omitting one reference at a time leaves five of six peaks on that edge. These fitted flux ratios do not establish a detection or a false-alarm probability.

The projection uses the weighting in [fit.py](../HAT-P-7_NRM_analysis/fit.py) on **pilot** phases in radians. The later reduction used different pixel rejection. It requires its own frames and phase arrays. The 2012 mask data and the original FITS reduction were unavailable. The local partial NIRC2 download contained only July 2012 entries and was excluded.

## New Newtonian experiment

The [run manifest](results/run.json) records both seeds and the original screen checksum. The sampler draws 96 row indices uniformly with replacement from the KPF resample, retains zero-based draws 50–73, and assigns four new mean-anomaly triples to each of the 24 distinct source rows. Each of the 96 realizations starts with identical inner Jacobi elements in the two branches. The companion flag B is 0 or 1, and `j = 8*(id-50) + 2*phase + B`. There are 192 branch records per step. The repeated step adds no independent systems.

The [archived screen](../hat-p-7-cascade/batch/screen.py) places b on a circular 3 au orbit, c at 10° to the initial planet plane, and B at 730 au with mass 0.15 solar masses and eccentricity 0.7. The inclination of B is uniform in angle from 40° to 140°. In the initial table, `star` is in solar masses, `mass` is in Jupiter masses, lengths are in au, times are in years and angles are in radians except `IB` in degrees. The time origin is the simulated initial state. The randomized angles do not reconstruct the primordial system.

| WHFast step | Direct integration needed at start | Stopped for handover | Reached 1 Myr | Numerical failures |
|---|---:|---:|---:|---:|
| 0.125 yr | 40 | 52 | 100 | 0 |
| 0.0625 yr | 40 | 49 | 103 | 0 |

Initial pericentre below 8 au routes the system directly to IAS15. For the rest, WHFast checks every 100 yr and discards the first state with eccentricity of b above 0.65, semimajor axis of b outside 2.2–3.8 au, pericentre of c below 6.5 au or absolute fractional energy drift above 10⁻⁴. The largest drift among accepted states was 3.25 × 10⁻⁵ at the original step and 3.38 × 10⁻⁶ at half step. The flags in the table describe routing. A handover may have a numerical or physical trigger. This screen does not distinguish the trigger causes. No relativistic or tidal integrations were run. Blank events denote ineligible or unobserved cases, never failed migration.

![Phase counts by orbital draw and time step, with and without B](results/comparison.png)

**Matched exposure.** In the branch table, `paired_yr` is the earlier last accepted checkpoint in a pair, following [windows.py](../hat-p-7-cascade/batch/windows.py). The new `shared_yr` takes the minimum across both branches and both time steps for that phase. It ranges from 2,300 to 1,000,000 yr among the 76 screened pairs. Neither definition removes censoring caused by early termination. Events between checkpoints can be missed. Each interval uses 50,000 paired bootstrap resamples of entire draws. The two-sided exact sign-flip test changes the sign of a whole draw's four-phase contrast. Both endpoints are exploratory and the P values are unadjusted.

- **Pericentre of c below 10 au.** Require initial pericentre strictly above 10 au. All 104 eligible branch classifications agree at both steps. The increase was 53.85 percentage points, with a 95% bootstrap interval of 23.08 to 76.92 points and P = 0.015625. Draws 51, 56, 59, 60, 65, 68 and 70 contributed all four phases each.
- **Eccentricity of b above 0.4.** Require initial pericentre of c at least 8 au. Using the original paired windows, counts without and with B were 12 and 36 at the original step, then 13 and 31 at half step. With exposure also matched across steps they were 8 and 25, then 10 and 24, each out of 76. The classification changed for 29 of 152 branches. The apparent enhancement is sensitive to integration settings.
- **Third time step.** Three branches switched from handover to the full horizon when the step was halved. Both members of each affected pair were rerun at 0.03125 yr. Branch 0 reached 1 Myr again. Branches 158 and 168 again stopped early, with last accepted times of 196,200 and 478,500 yr. These targeted checks are excluded from the paired rates.

## Reproduce

Run from this directory in a fresh environment. The recorded environment used CPython 3.9 on macOS x86_64. The main checkout does not need a working directory change for any other project. Keep new integrations in an unused directory. The commands below preserve the reference outputs.

```bash
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

# Check the saved outcomes and regenerate the two-page snapshot note.
python -m unittest -v
python report.py

# Run both steps from the saved initial conditions without the full posterior.
python screen_kpf.py --out work/replay --workers 7
python compare.py --work work/replay --out work/replay/results
python boundary.py --work work/replay --out work/replay/results
(cd work/replay && python ../../../hat-p-7-cascade/batch/windows.py)
```

For the imaging replay and independent regeneration of the initial conditions, supply the extracted pilot package. Use its data files alongside the scripts in this checkout. The original execution used the following commands with the extracted archive in Downloads.

```bash
pilot="$HOME/Downloads/HAT-P-7c_analysis"
python imaging.py "$pilot" --out work/imaging
python screen_kpf.py "$pilot/KPF_posterior.csv" --out work/from_posterior --workers 7
python compare.py --work work/from_posterior --out work/from_posterior/results
python boundary.py --work work/from_posterior --out work/from_posterior/results
```

The reference run used `work/` directly and wrote the compact tables to `results/`. The original paired tests agreed with the independent calculation at both steps. Different builds can diverge on individual chaotic paths. The report contains snapshot-specific interpretation and should be reviewed before reuse with new data. See [the next calculation](../direct/README.md) for the comparison of first attainment with survival.

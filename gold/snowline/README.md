# Does the giant-companion peak follow the water snow line?

[Research plan](postdoc/output/pdf/Snowline_research_plan.pdf) · [Working paper](postdoc/output/pdf/Snowline_paper.pdf) · [Selection report](selection/output/pdf/Snowline_selection_EN.pdf) · [Wide-orbit report](outer_orbits/output/pdf/Outer_orbits_EN.pdf) · [GOLD project](../)

## 28 December 2026 · Testing an evolving snow line with Gaia, Hipparcos and RV

[Joint population analysis](joint_20261228/) · [Seven-page report](joint_20261228/Snowline_joint_population.pdf) · [中文研究方案](joint_20261228/POSTDOC_CN.md) · [89 follow-up targets](joint_20261228/results/followup.csv) · [Reproduce the fits](REPLAY.md#joint-population-analysis)

**The combined sample does not confirm a narrow pile-up.** After removing 786 overlapping RV targets, the independent Gaia field contains 443 OpenOrbit candidates on 338,599 stars. The RV analysis uses 132 orbits on 117 hosts among 1,157 targets. The surveys use different mass selections. The cold RV list was reconstructed from a published figure and archive records, and its completeness model remains provisional.

A local doubling at the static reference radius lowers the [penalized log likelihood](joint_20261228/results/amplitudes.csv) by 5.91. In simulations, detection power for the same doubling falls from **86.5% for a static line to 10.1–11.8% for two evolving models**. The data still allow a concentration that follows a moving ice front. [Adding a second RV series](joint_20261228/results/second_recovery.csv) to 57 stars increased recovery of injected 4–10 au periods within 5% from 18.5% to 38.2% across the full projected-mass range.

## 28 December 2026 · Sensitivity to stellar mass and sample selection

[Updated results](review_20261228/) · [中文研究简报](review_20261228/Snowline_review_CN.pdf) · [Zhang et al. 70-system cross-match](review_20261228/zhang/) · [81 low-mass targets](review_20261228/results/low_mass_81.csv) · [Next tests](review_20261228/NEXT_STEPS_CN.md)

In the 505-star CLS sample, narrowing the log-radius half-width from 0.100 to 0.075 dex changes the completeness-corrected central excess from **+1.44 to −0.36** planets per 100 stars per unit natural log radius. Both [bootstrap intervals](review_20261228/results/widths.csv) include zero. In a second selection of 342 stars, only one orbit comes from the 92 search stars at or below 0.8 solar masses.

Of the 44 detected hosts in this second sample, [18 also appear in Zhang et al.](review_20261228/results/cls_zhang.csv), including all eight hosts with two selected orbits. The available data do not establish whether the broad peak tracks a linear snow line. See the [conditional fits and simulations](review_20261228/README.md) for the effect of removing individual hosts.

## 24 December 2026 · Nearby Gaia sample

The detected period peak stays close to 1,400 days across stellar masses of 0.6–1.4 solar masses. The data do not yet establish an intrinsic excess at the water snow line.

The [nearby survey](selection/README.md) starts with 339,385 stars. It contains 448 unflagged OpenOrbit detections with fitted companion masses from 5 to below 20 Jupiter masses. The [measured period peaks](selection/results/volume_scaling.tsv) are 1,396, 1,426 and 1,348 days in order of increasing stellar mass. The high-to-low ratio is **0.966** (95% host bootstrap interval 0.876–1.063). The reference snow line at 2.7 au per solar mass would give 1.62 before selection.

At fixed period, Kepler’s law already makes orbital radius grow roughly as the cube root of host mass. The measured radius exponent of 0.275 (0.162–0.403) is consistent with this effect. Of the 448 detections, 204 lie within ±0.075 dex of the reference line. [Exchanging periods among similar detections](selection/results/local_shuffle.tsv) predicts 206.83. Poor recovery of longer periods limits the test, particularly for higher-mass stars.

## 24 December 2026 · Original RV and astrometry pilot

[Download the postdoc package (5.8 MB)](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/gold/snowline/Snowline_postdoc_2026-12-24.zip) · [SHA-256](Snowline_postdoc_2026-12-24.zip.sha256) · [First tasks](postdoc/START_HERE.md) · [Proposed protocol](postdoc/PROTOCOL.md)

The [California Legacy Survey pilot](rv_feasibility/README.md) begins with 546 RV targets. Of these, 490 have at least 13 retained Gaia transits, contributing 84,612 velocities and 36,502 transits. The [inner](rv_feasibility/results/warm_targets.tsv) and [outer](rv_feasibility/results/cold_targets.tsv) target lists contain published RV companions. The [joint study](joint_20261228/) extends this pilot to population fits and paired recovery tests. A complete blind search for new companions remains open.

The package includes the [editable plan](postdoc/Research_plan.md), [LaTeX manuscript](postdoc/Snowline_paper.tex), reduced pilot data, worklists and synthetic trials. After extraction, run `python3 -B tools/verify.py` from `Snowline_postdoc/`. Keep the synthetic trial inputs separate from the observed sample.

## Inspect and reproduce the results

Run these offline checks with Python 3.9 or newer from `gold/snowline/` in a checkout. They use the standard library.

```sh
python3 -B release_data.py
python3 -B check_summary.py
python3 -B postdoc/tools/verify.py
python3 -B review_20261228/check_release.py
python3 -B joint_20261228/check_release.py
```

See the [reproduction guide](REPLAY.md) for the scope of each check and the separate archive needed to repeat the full fits.

| Research question | Evidence and methods |
|---|---|
| Can disk evolution hide a narrow excess? | [Ice-front models](joint_20261228/METHODS.md) · [Power simulations](joint_20261228/results/power_window_stress.csv) · [Refit the population](joint_20261228/run.py) |
| Does the peak move with stellar mass? | [Study summary](UPDATE.md) · [Host-mass tests](host_mass/README.md) · [Nearby sample and selection](selection/README.md) |
| Could selection conceal a second population? | [Period recovery](recovery/README.md) · [Two-component analysis](selection/mass_mix/README.md) · [Gilbert et al. comparison](selection/gilbert.md) |
| Which wide companions belong in the sample? | [Joint orbit fits](outer_orbits/README.md) · [Inventory and observing priorities](outer_orbits/inventory/README.md) · [Eccentricity tests](eccentricity/README.md) |
| How can RVs and Gaia probe both sides of the peak? | [Survey coverage](rv_feasibility/README.md) · [Pilot methods](rv_feasibility/METHODS.md) · [Worklists](postdoc/worklists/) |

The nearby and original samples use different selection criteria. OpenOrbit and Gaia NSS also share observations. Their catalogue counts cannot be added as independent detections.

## Original GOLD and OpenOrbit study

[English report](Gaia_GOLD_OpenOrbit_Snowline_EN.pdf) · [Reproducibility package](Snowline_OpenOrbit_repro.zip) · [GOLD project](../) · [All projects](../../)

**22 December 2026.** Does the concentration of giant companions move with host mass? The linear snow-line model places 256 of 461 unflagged OpenOrbit candidates in the central band. A fixed period places 258 there. These counts alone cannot establish an occurrence peak. The apparent eccentricity enhancement at 10–20 Jupiter masses is sensitive to long-period warnings.

Pages U1–U3 present the OpenOrbit v2.4 and Gaia DR4 NSS cross-match. The original five-page GOLD study follows. The archive reproduces the catalogue diagnostics on U1–U3. It contains selected candidates only. Inferring occurrence rates still requires non-detections and injection–recovery tests.

### Reproduce the catalogue diagnostics

Run the following from `gold/snowline/` with Python 3.12. Choose a fresh working directory for each run. The ZIP contains the script, both input tables and the reference outputs. After installing dependencies, the analysis runs offline.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy==2.3.5 pandas==2.2.3 pyarrow==27.0.0
python -m zipfile -e Snowline_OpenOrbit_repro.zip run
cd run
python analysis.py > regenerated.txt
diff -u summary.txt regenerated.txt
```

The script regenerates `profiles.csv` and `unflagged.csv` in the run directory. Read Gaia `source_id` values as 64-bit integers or strings. The first period-shuffle experiment should give 92, 256 and 74 hosts in the three bands with a central-count tail fraction of 0.0932 (5,000 shuffles, seed 1222).

- [Analysis script](analysis.py) computes the binned profiles, bootstrap intervals and period-shuffle controls.
- [Reference summary](summary.txt) includes overlap counts, the three permutation experiments and the warning-bit table.
- [Reference profiles](profiles.csv) gives the bin counts and eccentricity contrasts for each selection. The archive also includes the 461-host table.

### Data and attribution

The input snapshot uses a 1,800-row GOLD working list and 109,140 candidate hosts from the OpenOrbit–NSS comparison. Each catalogue can select the same Gaia source. Their fits use shared Gaia observations. Credit ESA/Gaia/DPAC and [El-Badry et al. (2026), OpenOrbit](https://arxiv.org/abs/2612.30798). The report lists the GOLD and comparison studies.

ZIP SHA-256: `85d65ab1a0b03ac172e4ad7b71ecd73360b2fb0f3f7a2cc7a4ca80432cc9c5e3`

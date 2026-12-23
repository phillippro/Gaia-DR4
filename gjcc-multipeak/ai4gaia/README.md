# AI4Gaia · Gaia DR4 Joint Companion Catalogue

[English science case and pilot report, 37 pages](AI4Gaia_Research_Report_EN.pdf) · [GJCC v0.6 中文说明](../README.md) · [中文基准测试报告](../GJCC_ML_Pilot_CN.pdf)

AI4Gaia asks whether the scarcity of brown dwarfs follows companion mass or mass ratio, how many cold giants are missed when Gaia sees only a short arc, and how frequently nearly equal stellar pairs imitate planetary signals. The report explains the science on pp. 1–8, tests calibration on pp. 9–14, and examines companion recovery on pp. 15–21. Pages 22–29 cover validation, follow-up, team roles, reproducibility and references. Pages 30–37 present the independent refits.

**Scope.** The all-sky search is proposed. The pilot uses 12 bright-sky regions. Its dark-companion trials measure recovery under a specified injection distribution. They cannot determine occurrence rates or planet purity. None of the 34 refit targets is confirmed by the period-boundary test.

## Physical follow-up of the two stars with RV drift

[Chinese report, pp. 5–11](AI4Gaia_34_Refits_CN.pdf) · [Shared-orbit model](refit34/physical/) · [Mass posteriors and checks](refit34/physical/results/joint.csv) · [RV forecasts](refit34/physical/results/velocity_forecast.csv)

The new fit ties the photocentre and the primary velocity to the same orbit. For 3675257498632709248 a single dark companion gives 0.43 (0.33–0.58) solar masses and has modestly higher evidence than a short plus a long orbit. For 1956818887114347904, the 1.06 (0.61–2.20) estimate drops to 0.80 (0.54–1.15) if a lighter main-sequence companion is assumed. Most of this change follows from imposing mass ordering. Both periods remain uncertain.

## Independent refits of all 34 boundary sources

[中文简报](AI4Gaia_34_Refits_CN.pdf) · [Decisions for each star](refit34/targets.csv) · [Fit results](refit34/fits.csv) · [Model and replay](refit34/README.md) · [Velocity sources](refit34/spectroscopy/) · [Catalogue matches](refit34/catalogues/)

The 10-day to 100-year search used 2,858 observed Gaia transits. The free-offset likelihood adds 698 RV epochs for 22 targets. Neither Hipparcos reduction has a counterpart. Two stars, **3675257498632709248** and **1956818887114347904**, retain a velocity trend when entire observing groups or years are omitted. Neither has a secure period. All 34 original 3,343.78-day estimates came from the same frequency limit. The new models fit the original transit data independently of the published and pilot periods.

## Run from a public clone

Run these commands in `gjcc-multipeak/`. The first check uses only the Python standard library. For the other two, use Python 3.12 with NumPy 2.3.5, pandas 2.2.3 and PyArrow 25.0.1. No external archive or fitted model is needed for these checks.

```bash
python -B ai4gaia/check_calibration.py
python -B v06/compact.py
python -B ai4gaia/reproduce.py
```

The last command recomputes and checks all four tables below. To write fresh copies, pass `--out run/ai4gaia` with a new directory name. The code applies the matched threshold once to the entire test set. The shared 211 alarms per million controls are a comparison condition. Frozen deployment thresholds give different counts.

| Report | Table | Reading the result |
|---|---|---|
| pp. 6, 16 | [Mass and period grid](results/mass_period.csv) | 40,000 positive trials per cell. The 5% period criterion succeeds 7,935 versus 1,568 times in the two brown-dwarf examples. |
| p. 18 | [Alarms by background](results/control_alarms.csv) | 168 of 186 empirical alarms come from hosts selected on observed data. The same sky observations enter both analyses. |
| pp. 19, 27 | [34 original boundary cases](results/refit_34.csv) | All reach the doubled-seed frequency limit. Refit with independent starting points and compare with partial orbits before interpreting a 3,343.78-day peak. |
| p. 21 | [Recovery by distance](results/distance.csv) | 50,662 positive trials from 25,331 draws on 5,810 stars. Only 142 hosts lie within 200 pc. Sky coverage, stellar properties and precision vary with distance. |

The main inputs are the [12 compact files](../v06/counts/), [host layout](../v06/external/layout.csv.gz) and [observed decisions](../v06/observed.csv.gz). The code reproduces the period and mass draws from [the original generator](../science/inject.py), then joins by integer source ID and trial. The distance analysis selects 15 ≤ mass < 35 Jupiter masses and 300 ≤ period < 3,000 days. It uses no cut on published membership. The original GOLD host selection is different.

The suffix `_p5` counts selected injections with first-period relative error below 5%. Divide by all positive trials for recovery. The `p_bin` edges are 10, 100, 365.25, 1,000, 2,000 and 4,000 days. The `m_bin` edges are 1, 13, 80, 200, 500 and 1,000 Jupiter masses. Both indices start at zero. Read `source_id` as text or a 64-bit integer and `region` as text. In the refit table periods are in days, `n` counts accepted transits and a stored v0.5 period may be below its selection threshold. Consult `v5_deploy`.

## Calibration and signal preservation

- [Neighbour timing](results/comparison.csv) and [regional means](results/regional_mae_uas.csv) test whether nearby-in-time reference stars predict opposite-field differences.
- [Mean spectra](results/xp_transits.csv) and [20 shuffled controls](results/xp_20controls.csv) test held-out along-scan residuals. The 0.0305% gain against broad features does not establish absolute astrometric accuracy.
- [Detector screening](results/ccd_screen.csv) measures recovery of extreme pairs in two fields. Use these flags for review and keep the original observations.
- [Projection tests](calibration/transfer/README.md), [power](results/power.csv) and [selection changes](results/transfer_selection.csv) quantify the orbital motion absorbed by nuisance fits.

### Optional refit from the separate calibration archive

For a full replay of the core calibration models, obtain the existing `Gaia_DR4_Calibration_Pilot.zip` project archive. The repository contains the scripts and summary tables. The reduced per-CCD measurements, spectra and transit-level inputs are in that archive. From `gjcc-multipeak/` use a fresh environment and a new output directory.

```bash
python -m pip install -r ai4gaia/calibration/requirements.txt
python -B ai4gaia/calibration/replay.py /path/to/Gaia_DR4_Calibration_Pilot.zip run/calibration
```

The runner extracts six input files, then runs the checked-in Python scripts in the new directory. It fits the field and XP models including the original shuffle, tests detector flags and computes signal retention. It does not regenerate the separate 20-shuffle sensitivity study or rerun the two million orbital fits. The standard-library check above verifies the summaries, including the 20 archived controls. Software versions may affect refits.

## Data credit

Credit ESA/Gaia/DPAC, the Gaia ESA Archive, the Flatiron DR4 mirror and the authors of OpenOrbit and gaiamock. See [Gaia acknowledgements](https://www.cosmos.esa.int/web/gaia-users/credits), [OpenOrbit](https://arxiv.org/abs/2612.30798) and [the parent benchmark](../v06/README.md).

# Snow-line pile-up in Gaia DR4 GOLD and OpenOrbit

[English report](Gaia_GOLD_OpenOrbit_Snowline_EN.pdf) · [Reproducibility package](Snowline_OpenOrbit_repro.zip) · [GOLD project](../) · [All projects](../../)

**22 December 2026.** Does the concentration of giant companions move with host mass? The linear snow-line model places 256 of 461 unflagged OpenOrbit candidates in the central band. A fixed period places 258 there. These counts alone cannot establish an occurrence peak. The apparent eccentricity enhancement at 10–20 Jupiter masses is sensitive to long-period warnings.

Pages U1–U3 present the OpenOrbit v2.4 and Gaia DR4 NSS cross-match. The original five-page GOLD study follows. The archive reproduces the catalogue diagnostics on U1–U3. It contains selected candidates only. Inferring occurrence rates still requires non-detections and injection–recovery tests.

## Reproduce the catalogue diagnostics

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

## Data and attribution

The input snapshot uses a 1,800-row GOLD working list and 109,140 candidate hosts from the OpenOrbit–NSS comparison. Each catalogue can select the same Gaia source. Their fits use shared Gaia observations. Credit ESA/Gaia/DPAC and [El-Badry et al. (2026), OpenOrbit](https://arxiv.org/abs/2612.30798). The report lists the GOLD and comparison studies.

ZIP SHA-256: `85d65ab1a0b03ac172e4ad7b71ecd73360b2fb0f3f7a2cc7a4ca80432cc9c5e3`

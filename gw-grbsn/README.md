# Gaia DR4 GW/AGN-Flare & GRB-SN Cross-Match (`gw-grbsn`)

Live ESA Gaia Archive (`gaiadr4`) cross-match and baseline variability diagnostics for **(1) O1–O3 Gravitational-Wave (GW) electromagnetic / AGN flare candidates (2015–2020)** and **(2) 2014–2020 GRB-associated supernovae (GRB-SNe) / bright GRBs**.

实时 ESA Gaia Archive DR4（`gaiadr4`）交叉证认与光变基线诊断：覆盖 **21 个文献核实目标**（`GW170817/AT2017gfo`、12 个 Graham et al. 2023 O3 BBH-AGN 耀发候选体 及 8 个 2014–2020 年 GRB-SN / TeV 伽马暴）。

## Headline Results / 核心结果

- **Sample & Coverage**: `21` verified targets queried (`r <= 2.5"` on `gaiadr4.all_source_astrometry`), **`15` unique DR4 matches** (`12/12` AGN flares, `3/8` GRB-SNe; pulled DR4 epoch window **MJD 56870.60–58863.52**, 2014-08-01 to 2020-01-15).
- **`GW170817` / `AT2017gfo`**: **`0` matches** within `2.5"` in `gaiadr4.all_source_astrometry`.
- **O3 BBH-AGN Flares (shifted off-event null controls outside `[-120, +450] d`)**:
  - **`J140941.88+552928.1`** (`GW190425`, **2D only** in Veronesi+2025): **`63.15σ` vs `1.56σ`** baseline max null (`p_emp = 0.0526`, alerted **`Gaia19bpt`**, `has_epoch_xp = True`).
  - **`J163641.61+092459.2`** (`GW190620`, **2D only** in Veronesi+2025): **`15.29σ` vs `3.19σ`** baseline max null (`p_emp = 0.0417`, unalerted, `has_epoch_xp = True`).
  - **`GW190521` / `ZTF19abanrhr` (`J124942.30+344928.9`, 3D match)**: **`3.66σ` vs `2.17σ`** baseline max null (`flare_pm45_peak_snr = 2.98σ`, `p_emp = 0.0400`, unalerted, moderate brightening `G = 19.07 -> 18.89`).
  - `J183412.42+365655.2` (`GW190706`, 3D): marginal (`3.25σ` vs `2.60σ`, `p_emp = 0.0385`).
  - Remaining covered AGNs (`J224333`, `J233746`, `J181719`, `J053408`, `J120437`, `J152433`) are consistent with normal 2014–2020 AGN flicker. `J154342` (post-DR4) and `J143536` have `0` transits inside `[0, +220] d`.
- **Recovered 2014–2020 GRB-SNe (all `in_gaia_source = False` pure transients)**:
  - **`GRB 161219B` / `SN 2016jca`** (`2910350761252706304`, sep `0.028"`): **UNALERTED**, **`4` transits** (`+20.56` to `+20.88 d`), peak `G = 20.41 mag` (**`44.69σ`**), raw `BP-RP = 0.62 mag`, `has_epoch_xp = True`.
  - **`GRB 171205A` / `SN 2017iuk`** (`3565784211097202688`, sep `0.627"`): alerted **`Gaia18aap`**, **`4` transits** (`+27.09/+27.16 d` and `+47.42/+47.59 d`), peak `G = 18.63 mag` (**`88.63σ`**), raw `BP-RP = 1.18 mag`, `has_epoch_xp = True`.
  - **`GRB 180728A` / `SN 2018fip`** (`5929817086562488320`, sep `1.234"`): **UNALERTED**, **single transit (`N = 1`, cautious)** at `+7.71 d`, `G = 20.66 mag` (`20.67σ`), no BP/RP, `has_epoch_xp = False`.

## Gaia DR4 Schema Notes / 数据架构说明

- **Two-stage ADQL query**: cone search (`r <= 2.5"`) on `gaiadr4.all_source_astrometry`, followed by `WHERE source_id IN (...)` joins on `gaiadr4.science_alerts` and `gaiadr4.vari_summary` (with retry/backoff for HTTP 503 load shedding).
- **DataLink**: `RETRIEVAL_TYPE=EPOCH_PHOTOMETRY`, `DATA_RELEASE=Gaia DR4`, `DATA_STRUCTURE=DATAMODEL_STANDARD`, `FORMAT=csv`. Time conversion: `MJD = g_obs_time + 55197.0`.
- **Live Vega Zero-Points**: `G = 25.623715`, `BP = 25.331338`, `RP = 24.774657` mag.
- **Baseline Exclusion & Null Controls**: baseline excludes `[-120, +450] d` around trigger MJD; sliding off-event null windows (`90 d` width for AGNs, `120 d` for GRBs, `60 d` step) quantify empirical exceedance (`p_emp_vs_baseline`).

## Directory Structure / 目录结构

```
gw-grbsn/
├── README.md
├── requirements.txt
├── SHA256SUMS
├── scripts/
│   └── gaia_dr4_gw_grbsn_search.py
├── data/
│   ├── gw_grbsn_2014_2020.csv
│   ├── gaia_dr4_gw_grbsn_summary.csv
│   ├── gaia_dr4_gw_grbsn_null_controls.csv
│   └── gaia_dr4_gw_grbsn_transits.csv
└── figures/
    └── gaia_dr4_gw_grbsn_diagnostics.png
```

## Reproduction / 复现命令

```bash
pip install -r requirements.txt
python3 scripts/gaia_dr4_gw_grbsn_search.py
sha256sum -c SHA256SUMS
```

*(Raw per-source DataLink caches are excluded from this archive to keep it compact.)*

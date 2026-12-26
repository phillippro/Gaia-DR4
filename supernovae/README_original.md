> **Archived input release.** Use the [current guide](README.md) for analysis, figures and reproduction.

# Gaia DR4 Supernova Forensics (`supernovae/`)

End-to-end live Gaia DR4 archival supernova cross-match, host-subtracted epoch photometry, null-control validation, epoch BP/RP & RVS spectrum extraction, `GaiaXPy 3.0.0` DR4 dispersion mapping, and Paper 1 (`ApJL` / `A&A Letters`) foundation matching `phillippro/Gaia-DR4` repository conventions.

> **中文简介：** 本目录汇总了基于 ESA Gaia DR4 在线归档（2014–2020）的超新星/潮汐瓦解事件取证完整管线、已核验输出数据表、诊断图与 Paper 1 英文提纲骨架。为保持仓库轻量，原始 DataLink VOTable/pickle 缓存未打包进压缩包，可通过下方命令在本地一键重拉。

## Directory Layout / 目录结构

- `scripts/` — All finalized Python pipelines (`crossmatch` v1, `pipeline_v2`, `pipeline_v3`, `theory_analysis`, `epoch_spectra`, `xp_calibrate`, `joint_fit`).
- `data/` — Primary verified DR4 CSV tables (`tns_2014_2020_batch.csv`, `v3_summary`, `v3_null_controls`, `v3_transits`, `theory_constraints`, `spectra_inventory`, `paper1_constraints`).
- `data/archive/` — Earlier v1/v2 pilot CSV tables preserved for provenance.
- `figures/` — Diagnostic and publication-grade PNG figures (`v2`, `v3`, `theory_focus`, `epoch_spectra`, `paper1_fig`).
- `paper/` — `PAPER1_DRAFT_OUTLINE.md` (ApJL / A&A Letters outline & draft skeleton with Chinese author notes).
- `requirements.txt` — Exact verified Python dependency versions.
- `SHA256SUMS` — Integrity manifest (`sha256sum -c SHA256SUMS`).

## Verified Headline Results / 已核验核心结果

- **Batch Cross-Match (v3, 35 verified 2014–2020 targets, 2.5″ cone):**
  - **`34/35`** targets matched in `gaiadr4.all_source_astrometry` (`AT2015gb` unmatched within 2.5″).
  - **`17`** targets detected with host-subtracted peak **`SNR ≥ 5σ`** (`detected_host_sub_ge_5sig`), including **`11` unalerted** events absent from `science_alerts`.
- **`ASASSN-15lh` Pre-Discovery Flare (`MJD 57144.89`, `dt = -42.11 d`):**
  - Host-subtracted `G = 19.20` mag (`SNR = 8.2`), **5.1 days earlier** than Dong et al. (2016) earliest $V$-band detection (`MJD 57150.0`).
  - Narrows direct non-detection-to-detection onset bracket from `41.1 d` (`MJD 57108.91–57150.0`) to **`36.0 d`** (`MJD 57108.91–57144.89`). Formal $F \propto (t-t_0)^2$ fit yields `t0 = 57107.21 ± 0.47` MJD (vs. `57137.96 ± 45.22` MJD without `MJD 57144.89`; systematic error dominated by rise exponent $\alpha$ and sparse gap).
  - `GaiaXPy 3.0.0` DR4 dispersion-mapped XP difference spectrum confirms extreme blue excess: `ΔBP_sum = +462.6`, `ΔRP_sum = +47.2 e⁻/s`, **`ΔBP/ΔRP = 9.801`** (cooling to `2.552` at `+16.7 d`).
- **`SN2017hcc` vs. `SN2015da` Late-Time Bifurcation (clean `[-120, +750]` d baseline):**
  - **`SN2017hcc` (`+100..+680 d`, `n = 22`, `n_base = 8`):** decays at **`1.148 ± 0.018 mag/100 d`** (`β = 3.57 ± 0.22`), reddening from **`BP−RP = +0.29 → +1.92`** (dust formation).
  - **`SN2015da` (`+140..+840 d`, `n = 43`, `n_base = 65`):** decays at **`0.599 ± 0.011 mag/100 d`** (`β = 2.48 ± 0.10`), turning bluer from **`BP−RP = +1.30 → +0.76`** (sustained CSM shock interaction; XP `ΔBP/ΔRP`: `0.426` at `+216.5 d` → `1.107` at `+726.3 d`).
- **Secondary Validation (`AT2017kjm`):** DR4 XP difference spectra track clean post-peak cooling: `ΔBP/ΔRP = 1.971` (`+11.0 d`) → `0.631` (`+38.6 d`) → `1.057` (`+72.9 d`).

## Live Gaia DR4 Archive Notes & Quirks

- **Official DR4 Vega Zero-Points:** `G = 25.623715`, `BP = 25.331338`, `RP = 24.774657`.
- **DataLink Parameters:** Must use `data_structure='DATAMODEL_STANDARD'` with `astroquery>=0.4.12`. Valid epoch-spectrum `retrieval_type` values in DR4 are **`EPOCH_SPECTRUM_XP`** and **`EPOCH_SPECTRUM_RVS`** (legacy `XP_EPOCH_SPECTRUM` / `RVS_EPOCH_SPECTRUM` are rejected; `XP_CONTINUOUS` returns HTTP 500 `No services found`).
- **XP Availability & Masking:** All 10 tested targets have `has_epoch_xp = True` (5/10 have `has_epoch_rvs > 0`). Some individual transits contain empty/`NaN` BP or RP arrays (e.g., `SN2017hcc +280.1 d`, `SN2015da +76.8 d` RP) and must be masked per epoch.
- **Transient HTTP 503:** ESA archive intermittently returns HTTP 503 upstream connect resets; all pipelines implement per-target caching and retry/backoff.

## Reproduction Commands / 复现命令

```bash
pip install -r requirements.txt

# 1. Verify bundle integrity
sha256sum -c SHA256SUMS

# 2. Re-fetch live DR4 epoch photometry (v3 batch, 35 targets)
python3 scripts/gaia_dr4_sn_pipeline_v3.py \
  --input-csv data/tns_2014_2020_batch.csv \
  --base-pre-days 120 --base-post-days 450

# 3. Re-fetch live DR4 epoch XP & RVS spectra (caches locally; ~2.5 MB total)
python3 scripts/gaia_dr4_sn_epoch_spectra.py

# 4. Run GaiaXPy 3.0.0 DR4 dispersion mapping (add --photpipe-lib for full 2 GB PhotPipe cal)
python3 scripts/gaia_dr4_sn_xp_calibrate.py

# 5. Re-run Paper 1 joint fitting & 2x2 figure (add --ground-csv-dir for full ground LCs)
python3 scripts/gaia_dr4_sn_joint_fit.py \
  --transits-csv data/gaia_dr4_sn_v3_transits.csv
```

## Two Local-Only Follow-Ups Before ApJL Submission

1. **External 2 GB ESA DR4 PhotPipe Calibration Library:** Pass `--photpipe-lib /path/to/dr4_photpipe_lib` to `scripts/gaia_dr4_sn_xp_calibrate.py` to upgrade from `DR4_DISPERSION_MAPPED_RELATIVE` mode (`TabulatedDispersionFunction-DR4-v461zv198u.csv`) to full forward-modeled absolute $F_\lambda$ flux calibration and formal reddening-corrected $T_{\rm bb}$ uncertainties.
2. **Full Ground-Survey Light Curve CSVs:** Place `<target>.csv` (`mjd,mag,mag_err,band`) for `ASASSN-15lh` (Dong+2016 / Margutti+2017 / Leloudas+2016), `SN2017hcc` (Prieto+2017 / Smith & Andrews 2020), and `SN2015da` (Tartaglia+2020) in a local directory and pass `--ground-csv-dir <path>` to `scripts/gaia_dr4_sn_joint_fit.py` (VizieR mirrors returned HTTP 404 / IP rate limits from the cloud sandbox).

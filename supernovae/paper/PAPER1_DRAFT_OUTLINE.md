> **Superseded on 26 December 2026.** This historical outline predates the ground photometry and PhotPipe fits. Use [the discussion draft](PAPER1_DISCUSSION.md) for current estimates and limitations.

# Paper 1 Foundation: ApJL / A&A Letters Outline & Draft Skeleton

**Working Title:** *Archival Supernova Forensics with Gaia DR4 Epoch Photometry and BP/RP Spectra: A Pre-Discovery Flare in ASASSN-15lh and Divergent Late-Time Evolution in Type IIn SNe 2017hcc and 2015da*

**Target Format:** *The Astrophysical Journal Letters (ApJL)* or *Astronomy & Astrophysics Letters* (~3,500 words, 4 figures/tables).

> **中文导读说明（给作者的定位备注）：**
> 本文定位为 Gaia DR4 首批时域超新星取证（archival forensics）短快报，主打两个不可替代的太空观测亮点：
> 1. **`ASASSN-15lh` 爆发前 5.1 天的早期蓝 flare 探测（`MJD 57144.89`）**，并用 `GaiaXPy 3.0.0` 官方 DR4 色散映射的历元 XP 差谱证实其极端偏蓝（`ΔBP/ΔRP = 9.80`）。
> 2. **两颗长时标 IIn 型超新星 `SN2017hcc` 与 `SN2015da` 的晚期（`+100..+840 d`）演化分岔**：纯净宿主扣除后，`SN2017hcc` 衰减更快且显著变红（尘埃形成），而 `SN2015da` 衰减近乎慢一半且持续偏蓝（持续 CSM 激波相互作用）。
> - 所有数值严格限定于当前已验证的实时 Gaia DR4 数据及已核实文献锚点；尚未完成的 2 GB PhotPipe 全前向绝对通量定标与 VizieR 完整地面光变曲线联合拟合均已明确标记为 **TODO**，绝不编造数据。

---

## Abstract (Draft Skeleton)

We present an archival time-domain analysis of three landmark optical transients—**ASASSN-15lh** (SLSN-I / TDE candidate), **SN 2017hcc**, and **SN 2015da** (long-lived Type IIn supernovae)—using newly released Gaia Data Release 4 (DR4) epoch photometry (`G`, `BP`, `RP`) and, for the first time, individual-transit BP/RP prism spectra (`EPOCH_SPECTRUM_XP`). Applying a widened quiescent host-baseline exclusion window (`[-120, +750]` d relative to discovery) and off-event null-control testing, we recover three principal results:

1. For **ASASSN-15lh**, Gaia DR4 detects a host-subtracted brightening at **`MJD 57144.89`** (`dt = -42.11` d relative to the June 2015 discovery announcement; isolated `G = 19.20` mag, `SNR = 8.2`), **5.1 days earlier** than the earliest published ASAS-SN $V$-band detection (`MJD 57150.0`; Dong et al. 2016). Using `GaiaXPy 3.0.0` with the official DR4 dispersion function (`TabulatedDispersionFunction-DR4-v461zv198u.csv`), the host-subtracted BP/RP difference spectrum at `MJD 57144.89` exhibits an extreme blue excess (`ΔBP_sum = +462.6`, `ΔRP_sum = +47.2` e⁻ s⁻¹, `ΔBP/ΔRP = 9.801`), qualitatively confirming a hot continuum prior to ground-based discovery.
2. Combining `MJD 57144.89` with DR4 peak-region transits (`MJD 57203.63–57203.88`) narrows the direct non-detection-to-detection onset bracket from `41.1` d (`MJD 57108.91–57150.0`) to **`36.0` d** (`MJD 57108.91–57144.89`). Under a fixed $F \propto (t - t_0)^2$ rise model, the formal fit yields `t_0 = 57107.21 ± 0.47` MJD (dominated systematically by the assumed rise exponent and the `36.0` d gap; cf. `57137.96 ± 45.22` MJD without `MJD 57144.89`).
3. Over `+100` to `+840` d post-discovery, **SN 2017hcc** and **SN 2015da** diverge sharply in both decline rate and color evolution. SN 2017hcc fades at **`1.148 ± 0.018` mag/100 d** (power-law flux decay index `β = 3.57 ± 0.22`, `n = 22`) while reddening strongly from **`BP−RP = +0.29` to `+1.92`**. By contrast, SN 2015da fades nearly half as fast at **`0.599 ± 0.011` mag/100 d** (`β = 2.48 ± 0.10`, `n = 43`) while evolving blueward from **`BP−RP = +1.30` to `+0.76`**, consistent with sustained circumstellar interaction versus post-shock dust condensation.

*(Draft note: Add final absolute flux-calibrated blackbody temperature from PhotPipe once the 2 GB DR4 library is run locally.)*

---

## Section 1: Introduction

- **Context:** Gaia DR4 releases 66 months of mission data (2014–2020), including unalerted/archival `EPOCH_PHOTOMETRY` and `121` billion partially calibrated `EPOCH_SPECTRUM_XP` transit spectra.
- **Why these three events:**
  - `ASASSN-15lh`: Extreme luminosity, enduring SLSN-I (Dong et al. 2016; Margutti et al. 2017) vs. SMBH TDE (Leloudas et al. 2016) debate. Early-rise onset timing and blue SED shape constrain shock-breakout / fallback / magnetar power.
  - `SN 2017hcc` (Prieto et al. 2017; Smith & Andrews 2020): Exceptionally luminous, polarized Type IIn SN with strong IR excess indicating dust formation.
  - `SN 2015da` (Tartaglia et al. 2020): Long-lived Type IIn SN with extended massive CSM interaction.
  - `AT2017kjm` (secondary validation case): Clean multi-epoch BP/RP spectral cooling (`+11.0 d → +38.6 d`).
- **Key question:** How can host-subtracted space-based epoch photometry and low-resolution XP difference spectra from Gaia DR4 break degeneracies left by ground-based seasonal gaps and host blending?

---

## Section 2: Observations, Calibration & Host-Baseline Control

- **Archive Queries:** `gaiadr4.all_source_astrometry`, `all_source_flags`, and DataLink `EPOCH_PHOTOMETRY` + `EPOCH_SPECTRUM_XP` (`data_structure='DATAMODEL_STANDARD'`).
- **Photometric Zero-Points (DR4 Vega):** `G = 25.623715`, `BP = 25.331338`, `RP = 24.774657`.
- **Widened Host-Baseline Window:** `[-120, +750]` d exclusion around discovery (`n_base_G = 69` for `ASASSN-15lh`, `8` for `SN 2017hcc`, `65` for `SN 2015da`).
  - *中文备注：强调从 `[-60, +450]` d 放宽到 `[-120, +750]` d 后，成功消除了 `SN2017hcc` 原先在 `+450..+750` d 的 48σ 晚期尾流泄漏污染，是方法学上的关键加分项。*
- **Null-Control Validation:** Off-event shifted windows (`ASASSN-15lh`: `0/4` windows `≥5σ`, max `SNR = 0.65`; `SN 2015da`: `1/6` residual window at `5.26σ`).
- **XP Spectral Wavelength Mapping (`gaia_dr4_sn_xp_calibrate.py`):**
  - `GaiaXPy 3.0.0` installed; **running in `DR4_DISPERSION_MAPPED_RELATIVE` mode** using the official bundled `TabulatedDispersionFunction-DR4-v461zv198u.csv` (290–1230 nm) and DR4 basic response curves (`bp_dr4_v461z-q15_response.npz`, `rp_dr4_v198u-q18_response.npz`).
  - Explicitly state that full PhotPipe internal/absolute flux calibration requires the external ~2 GB ESA DR4 PhotPipe library (hook built into `--photpipe-lib`).
  - Explicitly flag missing/masked transit arrays (`SN 2017hcc` `+280.1 d` BP/RP `NaN`; `SN 2015da` `+76.8 d` RP `NaN`).

---

## Section 3: Results

### 3.1 Pre-Discovery Flare & Extreme Blue Excess in ASASSN-15lh
- `MJD 57108.91` (`-78.09 d`): quiescent baseline (`g_flux = 55.3 ± 2.6 e⁻/s`).
- **`MJD 57144.89` (`-42.11 d`)**: isolated `G = 19.20` mag (`g_flux = 493.0 ± 8.7 e⁻/s`, `SNR = 8.2`), **5.1 d earlier** than Dong et al. (2016) `MJD 57150.0`.
- `MJD 57203.63 / .70 / .88` (`+16.63..+16.88 d`): optical peak (`2541–2564 e⁻/s`).
- **Power-law rise fit ($F \propto (t-t_0)^2$):**
  - Without `MJD 57144.89` (`n = 3` peak transits only): `t0 = 57137.96 ± 45.22` MJD (unconstrained).
  - With `MJD 57144.89` (`n = 4`): `t0 = 57107.21 ± 0.47` MJD (formal statistical error; physically bounded by the `MJD 57108.91` non-detection to `57108.91 ≤ t0 < 57144.89`, i.e., **36.0 d bracket**).
- **XP Difference Spectrum:**
  - At `-42.11 d`: `ΔBP_sum = +462.6`, `ΔRP_sum = +47.2` e⁻ s⁻¹ (`ΔBP/ΔRP = 9.801`, core ratio `7.309`), saturating the diagnostic blackbody grid (`T_bb_diag ≥ 100,000 K`, qualitative lower-limit indicator under uncalibrated relative response).
  - At `+16.7 d`: `ΔBP_sum = +2218.5`, `ΔRP_sum = +869.4` (`ΔBP/ΔRP = 2.552`, `T_bb_diag ≈ 13,017 K`).
- **Secondary Validation (`AT2017kjm`):** Demonstrates clear post-peak cooling in identical DR4 dispersion-mapped units: `+10.96 d` (`ΔBP/ΔRP = 1.971`, `T_bb_diag ≈ 11,714 K`) → `+38.63 d` (`ΔBP/ΔRP = 0.631`, `T_bb_diag ≈ 4,822 K`) → `+72.94 d` (`ΔBP/ΔRP = 1.057`, `T_bb_diag ≈ 5,698 K`).

### 3.2 Divergent Late-Time Evolution of SN 2017hcc and SN 2015da
| Target | Window (d) | `n_pts` | `n_base_G` | Decline (mag/100 d) | Power-law `β` | `BP−RP` Early → Late | XP Diff. Trend (`ΔBP/ΔRP`) |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| SN 2017hcc | `+100..+680` | 22 | 8 | `1.148 ± 0.018` | `3.57 ± 0.22` | `+0.29 → +1.92` | `+57.8 d`: `1.356`; `+666.2 d`: `1.577` (faint) |
| SN 2015da | `+140..+840` | 43 | 65 | `0.599 ± 0.011` | `2.48 ± 0.10` | `+1.30 → +0.76` | `+216.5 d`: `0.426` → `+726.3 d`: `1.107` |

- **Physical Interpretation:**
  - `SN 2017hcc`: Faster fading (`1.15 mag/100d`) paired with pronounced photometric reddening (`Δ(BP−RP) ≈ +1.63 mag`) supports efficient post-shock/ejecta dust condensation (consistent with Smith & Andrews 2020 and its mid-IR excess).
  - `SN 2015da`: Sustained slow decline (`0.60 mag/100d`) and blueward color drift (`Δ(BP−RP) ≈ −0.54 mag`, mirrored by `ΔBP/ΔRP` rising from `0.426` at `+216.5 d` to `1.107` at `+726.3 d`) point to prolonged forward-shock interaction within an extended massive CSM shell (Tartaglia et al. 2020).

---

## Section 4: Discussion, Caveats & Next Steps

- **Methodological Takeaway:** Widening the baseline exclusion window and combining `EPOCH_PHOTOMETRY` with `EPOCH_SPECTRUM_XP` turns Gaia DR4 into a reliable archival transient forensics facility—even for unalerted or host-blended events.
- **Explicit Caveats (TODO before submission):**
  1. Run `gaia_dr4_sn_xp_calibrate.py --photpipe-lib <path>` locally with the official ~2 GB ESA DR4 PhotPipe library to derive absolute $F_\lambda$ units and formal reddening-corrected blackbody temperatures ($T_{\rm bb}$ + uncertainty) for `ASASSN-15lh` at `MJD 57144.89`.
  2. Supply full ground-survey photometry CSVs (Dong+2016 / Margutti+2017 / Leloudas+2016; Prieto+2017 / Smith & Andrews 2020; Tartaglia+2020) via `gaia_dr4_sn_joint_fit.py --ground-csv-dir <path>` to perform free-exponent `α` joint fits and cross-check filter-transformation offsets (`V`/`r`/`R` vs. Gaia `G`).
  3. Inspect `SN 2015da`'s single `5.26σ` off-event null window to verify whether it reflects residual late-time (`>750 d`) CSM emission or an archival calibration outlier.

---

## Planned Figures & Tables
- **Figure 1 (`gaia_dr4_sn_paper1_fig.png`):** 2×2 summary figure: (a) `ASASSN-15lh` early-rise & `t²` fit; (b) `GaiaXPy 3.0.0` DR4 dispersion-mapped XP difference spectra for `ASASSN-15lh` (`-42.1 d`) & `AT2017kjm` (`+11.0 d`); (c) `SN 2017hcc` vs. `SN 2015da` late-time decay; (d) `BP−RP` color evolution.
- **Table 1 (`gaia_dr4_sn_paper1_constraints.csv`):** Quantitative constraints summary (early-rise `t0`, late-time decline slopes, `β`, `BP−RP` evolution).
- **Table 2 (from `gaia_dr4_sn_spectra_inventory.csv` & `xp_cal_results.csv`):** Gaia DR4 XP/RVS epoch spectrum inventory and dispersion-mapped integrated excesses.

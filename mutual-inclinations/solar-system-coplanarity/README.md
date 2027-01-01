# Solar System coplanarity

[**Eccentricity and alignment in 82 detected pairs**](eccentricity/) asks whether eccentricity predicts mutual inclination and how Jupiter and Saturn compare. The analysis includes joint orbit likelihood grids, numerical tests and a downloadable interactive comparison. Both model families leave the alignment-only classification uncertain. [Methods](eccentricity/METHODS.md) · [Data](eccentricity/DATA.md)

[**Earlier comparison of 44 hosts**](analysis/) examines the evidence for a separate low-inclination population using published constraints. [中文报告](analysis/REPORT_CN.md)

[最新研究](eccentricity/)以 82 个系统的联合轨道拟合为基础，比较木星与土星的互倾角和总角动量亏损。下文保留早期审计和研究方案，样本与模型均有区别。

## Original audit and three-level research plan

基于 `phillippro/Gaia-DR4`（`main` 分支）中 `mutual-inclinations/` 目录的技术审计、2025–2026 年 12 月最新 Gaia DR4 文献综合，以及从木星–土星共面性（L1）扩展至完整太阳系三层级架构（L1–L3）的联合检验方案。

The original audit reviews `mutual-inclinations/`, compares published studies and sets out a three-level (L1/L2/L3) Solar System research plan. Results and proposed steps below describe that earlier stage.

## Directory Structure

- `GAIA_DR4_THREE_LEVEL_COPLANARITY_REPORT.md` — Full updated Chinese technical audit and L1/L2/L3 uniqueness test report (`P(L1) × P(L2) × P(L3 | L1, L2)` with ΔΩ marginalization).
- `MUTUAL_INCLINATIONS_JUPITER_SATURN_ROADMAP.md` — Focused giant–giant (`mutual-inclinations/`) audit, source disagreement diagnosis, and ApJL vs. ApJ/AJ publication strategy.
- `gaia-dr4-mutual-inclinations-audit.html` — Zero-JS static mobile-first HTML companion report.
- `model_sensitivity_summary.csv` — Verified subset of `mutual-inclinations/common_models.csv` across `H`, `L`, `K`, `KHL`, `HLK`, `LKH`, `KHL_audit`, `KHL_no876`, `KHL_nores`, and the 12 common hosts.
- `solar_system_levels.csv` — Reference L1/L2/L3 angles computed directly from `mutual-inclinations/solar_elements.csv` (J2000).
- `literature_matrix.csv` — Curated matrix of 21 verified papers (2014–Dec 2026) with exact arXiv/DOI identifiers, samples, priors, key results, and selection-function notes.
- `SHA256SUMS` — SHA-256 checksums for all files above (`sha256sum -c SHA256SUMS`).

## Key Verified Findings

- **Unit tests & reproduction**: All `14/14` unit tests in `mutual-inclinations/` passed in `0.480s` (`test_analysis.py`, `test_project.py`, `test_solar.py`).
- **44-host prior sensitivity (`KHL`, `normal`, `Δi ≤ 1.25°`)**: Half-Normal `5.92%` (`σ = 16.84°`), Fisher `0.75%` (`σ = 10.21°`), Single Rayleigh `0.74%`, Dual-Rayleigh `1.99%` (`95% CI: 0.62%–27.44%`, flat prior) vs. `10.76%` (`log` prior).
- **Published CDFs at `1.25°` vs. `15°`**: `H = 16.87% / 77.93%`, `L = 6.64% / 68.27%`, `K = 0.84% / 70.29%`.
- **Quantile audit & leverage**: 3 host fits exceed `0.03` max CDF error (`HD 37605` in L: `0.1098`; `HD 204313` in K: `0.1043`; `HD 66428` in K: `0.0693`). Dropping `GJ 876` moves Dual-Rayleigh median from `1.99%` to `1.22%` (`95% CI` upper bound `27.44% → 8.87%`).
- **5 pc injection test (`base`, `n = 2,048`)**: `90/2,048` tilted detections (`4.39%`) vs. `91/2,048` flat controls (`4.44%`), SNR-limited by the ~5.5 yr DR4 baseline; positive controls (`÷100` / `÷1000` errors) recover `47.3%` and `97.9%` (`1.2545°` median vs. true `1.2519°`).
- **Solar System three-level benchmark (`solar_elements.csv`)**: L1 Jupiter–Saturn = `1.252°`; L2 Venus–EMB = `3.395°`, Mars–EMB = `1.850°`, Venus–Mars = `1.941°`, Mercury–EMB = `7.005°`; L3 offset from invariable plane = `0.326°` (Jupiter), `0.932°` (Saturn), `1.578°` (EMB), `1.679°` (Mars), `2.195°` (Venus), `6.344°` (Mercury).

## Original proposed next steps

1. Replace quantile reconstructions with joint `(i₁, Ω₁, i₂, Ω₂)` MCMC / nested-sampling posteriors (e.g., uniform `Octofitter` refits with `Student-t` outlier handling).
2. Add end-to-end injection-recovery completeness `p(det | Δi, P₁, P₂, e₁, e₂, M₁, M₂, d)` across the full Z26 70-host parent sample and transiting + DR4 cross-matches.
3. Implement the joint L1–L3 hierarchical Bayesian likelihood with explicit `ΔΩ ∈ [0, 2π)` marginalization for transiting inner planets (`i_in ≈ 90°`) and test correlation between L1 and L3 alignment.

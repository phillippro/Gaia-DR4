# τ Ceti and the calibration of bright Gaia DR4 stars

25 December 2026 · Working research release

**[Read the 22-page working paper](Tau_Ceti_DR4.pdf)** · [Explore 284 stars offline](Explore.html) · [Column guide](Tables.md) · [Observations and references](Sources.md) · [Verification](checks/Verification.md) · [中文摘要](#中文摘要)

**The external correction improves prediction in the original magnitude interval. The 385.2-day and 15.96-year hypotheses remain unconfirmed.** The strongest evidence concerns an instrumental calibration that can change near-year power. We cannot identify the physical cause of the bias from the present stars alone.

## Findings

| Test | Result |
|---|---|
| First 33 new colour controls | The brightness-only correction preferentially reduced fitted power at 385.2 days in 27 stars. The median RMS contrast against 160 and 642 days was 50.6 µas, with a 95% interval of 13.5 to 102.5 µas. |
| Visit model versus the earlier brightness and colour model | Predictions improved for 24/33 stars in the first group and 43/66 in a second group. Pooling these 99 stars by fixed colour strata gives a median gain of 16.8 µas, with a 95% interval of 8.6 to 27.2 µas. The weighted-CCD gain was 5.5 µas with an interval spanning zero. |
| Companions in the calibration | Removing ten catalogued orbit hosts from training changed the median gain by −0.1 µas. Restricting training to 31 screened stars improved only 21 of the 99 new stars relative to using all 58. We retain the full model. |
| Limits of transfer | The visit model loses ground on the reddest stars. Its linear extrapolation increased near-year maxima from 3 to 21 in 40 fainter stars. A capped version improved 43/51 median-CCD results in a further sample. Both the weighted-CCD gain and the near-year count failed the adoption rule. |
| Positive controls | The recovered β Pic c reflex scale was 705 µas, compared with a predicted 640 µas. The external period for υ And d improved prediction under both reductions. The much smaller RV signal of υ Leo b has a projected scale of 7.2 µas at the same 385.2-day period as the proposed τ Ceti signal. |
| τ Ceti | Correcting visits reduced the five-parameter prediction RMS from 387.7 to 335.1 µas. Adding a 385.2-day orbit raised it to 340.9 µas. The signed scale at the reported geometry was 131 µas. The reported 590 µas central orbit would imply 45.2 m/s, versus a conditional public Lick bound of 2.20 m/s. |
| Long baseline | 21/80 comparison stars had at least as large a refitted Gaia departure with median CCDs, and 59/80 with weighted CCDs. The previous circular search had 2,871 equal or stronger cases in 10,000 simulated searches. |

The four-coefficient orbit at 385.2 days can reproduce 91.2% of the squared parallax vector. Fitting parallax removes only 42.6% of the projected power of the **specific reported orbit**. These are different projections. Phase, orientation, the scan pattern and the relative drift of the two periods all matter.

The [existing imaging calculator](https://phillippro.github.io/Gaia-DR4/tau-ceti/) remains useful for a hypothetical long-period companion. Its forecasts assume a planet. The analysis here supplies no reliable imaging ephemeris.

## What is independent?

The fit used 58 training stars. The earlier 25 held-out stars and 99 new colour controls share the original magnitude interval. Two magnitude tests added 49 and 51 stars. τ Ceti and β Pictoris are separate. Each star appears in one group. The viewer contains 20,242 visits and 177,539 accepted CCD observations. Its brightness option is an experimental sensitivity check.

In the 282 comparison stars there are 55 catalogue orbit entries at the star level, 80 stars with other warnings and 147 screened stars. Only eight screened stars have the additional historical RV stability label. Lack of a catalogue warning cannot establish that a star has no companion. The new colour tests contain 18 stars with listed orbits, 35 with warnings and 46 screened stars. The median-CCD visit model improved 15, 28 and 24 of them, respectively, relative to the original affine fit.

The [NADC mirror](https://nadc.china-vo.org/res/r103471/) and ESA tables agree on every typed entry for τ Ceti, 79 transits by 37 columns. We used 59 accepted visits in 30 time groups, counted once. The mirror check validates data access. The target remains outside the calibration.

## Apply the correction to a visit table

Only Python's standard library is needed for this step. Run the commands in this folder.

```sh
python3 correct.py output/tau_input.tsv > tau_corrected.tsv
python3 correct.py output/tau_input.tsv --method weighted > tau_weighted.tsv
```

Use a tab-separated table with `source_id` as the exact Gaia decimal ID, DR4 `G` and `color` (BP−RP), `fov` (1 or 2), `row` (1–7), `year_offset` in Julian years from J2017.5, and `ac_rate` and `zeta` in the archive convention. Include `median` or `weighted` in µas to obtain the immediate corrected response. The [sample](output/tau_input.tsv) and [full input](output/correction_input.tsv) use the expected convention.

Subtract `bias_uas` once, or equivalently add `add_to_al_uas`. The tool does this in `corrected_uas` and uses a 57-star fit if the ID belonged to the training set. Refit position, proper motion and parallax on the corrected visits. For example, the first τ Ceti response of +132.927 µas receives a bias estimate of −90.434 µas, yielding +223.361 µas before the refit. The visit table contains signed along-scan residuals from the specified CCD reduction. The prescription does not apply to published catalogue positions, sky-coordinate pairs or raw individual CCD positions.

The nominal selection was 2.81 ≤ G ≤ 3.81, 0.545 ≤ BP−RP ≤ 1.545, with at least 95% Gate 4. The 58 training stars actually span G = 2.860–3.805 and BP−RP = 0.722–1.540. `outside_training_ranges` reports departures from their observed ranges. Verify gate and visit quality separately. The tool evaluates a supplied row even if it extrapolates. `--mode capped` limits only G in the linear term to [2.81, 3.81]. It is experimental. Both modes agree for τ Ceti. The scientific β Pic control uses the original model.

## Reproduce the analysis

Use a working copy of the offline ZIP. In a source-only checkout, the project keeps caches and selected data files out of version control. With the matching ZIP available, run `python3 restore_inputs.py /path/to/release.zip` to add missing files verified against the local manifest. The main run writes generated tables and figures. It needs no network after installation. The saved scientific inputs are sufficient for the default calculation, including the original training reductions, historical catalogue matches, previously generated ExoFit curves and earlier multi-instrument RV summaries.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 verify.py --archive
python3 reproduce.py --paper
python3 verify.py
```

We tested Python 3.9.0. `--archive` checks the exact packaged bytes, including the distributed PDF. Use it before rebuilding. Plain `verify.py` checks scientific consistency, which is also appropriate after rebuilding. The numerical run is `python3 reproduce.py`. Use `--figures` for the vector figures, or `--paper` for figures and pdfLaTeX. The latter needs newtx, Source Sans Pro, microtype, booktabs, fancyhdr and hyperref. An existing complete TeX Live installation worked here. Use regular Python with assertions enabled.

- Run `node checks/browser.js` for the browser script tests. The viewer itself runs offline with no server. Download it and open it locally if a website shows the HTML source. The checks exercise its data, filters, charts and exports under a simulated DOM.
- Add `--exofit` to rerun the optional independent code check with the original `~/Desktop/ExoFit.zip`, or set `EXOFIT_ZIP` to its path. [The loader](optional/open_exofit.py) checks the original SHA-256 and works in a disposable folder. The notebook compatibility adjustments for Python 3.9 leave the fitting code unchanged. The archive is not bundled.
- `--phase baseline`, `--phase target`, `--phase cohorts`, `--phase brightness` and `--phase products` allow partial runs. Use them with earlier results available. [reproduce.py](reproduce.py) lists the exact dependency order. [packets.py](packets.py) verifies archive hashes and can restore missing per-ID cache tables with `--expand`.
- Optional re-extraction of the NADC source uses PyArrow and `python3 mirror/fetch.py tmp/region410.bin --fetch` after creating `tmp/`. It requests the footer and one row group. The included CSV and footer suffice for offline checks. The optional historical catalogue, field and training preparation scripts require the external snapshots identified in [Sources.md](Sources.md).
- The archived multi-instrument velocities are represented by aggregate coefficients and covariance. The offline archive includes the 638-row public Lick series in `raw/lick_public.tsv`. The analysis rebuilds its 608 bins and six sensitivity tests. The earlier long-period grid is an archived result. Its fixed orbit is reprojected in this study.

## 中文摘要

本研究将鲸鱼座 τ 星排除在定标样本之外，用 58 颗亮星估计 Gaia DR4 沿扫描方向的系统偏差，并在 99 颗新增的同星等范围亮星上检验。与原有星等和颜色模型相比，加入视场、CCD 行等观测信息后，67 颗星的预测误差减小，配对改善量的中位数为 16.8 微角秒。剔除有已知轨道的定标星没有明显改善结果。通过筛查也不能证明一颗星没有伴星。模型不宜直接外推到更暗或更红的恒星。

中国国家天文科学数据中心镜像与 ESA 的 79 次过境记录逐项核对一致。质量筛选后保留 59 次过境。校正后，加入 385.2 天圆轨道使留出观测的预测误差从 335.1 增至 340.9 微角秒。视差只能吸收所报告轨道投影功率的 42.6%。公开 Lick 视向速度也不支持该中心轨道参数。约 16 年的候选信号仍未得到确认。论文第 20–21 页集中讨论伴星筛查和定标方法对结论的影响。


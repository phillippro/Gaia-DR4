# Gaia DR4 supernovae

## Paper 1 · ASASSN-15lh

[Read the revised Letter](output/pdf/ASASSN-15lh_ApJL_v2.pdf) · [LaTeX, data and numerical checks](paper/apjl_v2/) · [RVS audit](data/rvs/) · [Input sources](data/ground/sources.json)

Gaia recorded a blue optical excess at MJD 57144.888. The ASAS-SN stack taken May 4–11 is about four times brighter in V. A rise that starts quadratically and flattens toward maximum fits better than a quadratic sustained to peak. The expansion constraint depends on the assumed luminosity and velocity ceilings. No published Gaia RVS spectrum is available for ASASSN-15lh. The host environment favors tidal disruption qualitatively. The early photometry alone leaves the power source open.

The Letter is an author-review draft. The earlier [discussion](paper/PAPER1_DISCUSSION.md) and [three-object checks](output/paper1_checks.pdf) document the analysis that preceded it.

**中文摘要**　已用 GaiaXPy 3.0.0 和 ESA PhotPipe 历元响应矩阵拟合 ASASSN-15lh 的早期光谱，并用三组地面测光重做时域分析。现有数据可以支持一次发现前增亮，无法判断是否为独立前兆。自由幂律和光滑转折模型的起始时刻相差约 5.3 天。峰后 XP 色温与文献多波段结果尚有明显偏差，不能据此断言冷却。两颗 IIn 型超新星的衰减快慢关系在 G 和 V 波段均成立，颜色变化幅度受宿主背景影响。

![Main results](output/paper1_results.png)

## Paper 2 · SN 2015da and SN 2017hcc

[Combined Letter (PDF)](paper/iin_combined/output/pdf/Type_IIn_combined_ApJL.pdf) · [Source and data (ZIP)](paper/iin_combined/output/pdf/Type_IIn_combined_ApJL_source.zip) · [Reproduction guide](paper/iin_combined/README.md) · [Matched W1 and G measurements](paper/iin_combined/matched_bands.csv)

*Where Does the Shock Power Go? Optical Fading and Dust Reprocessing in SN 2015da and SN 2017hcc with Gaia DR4 and NEOWISE* is a six-page draft for author review. Of the G-band flux lost between rest-frame days 245 and 610, SN 2015da lost 33.0% after day 430 and SN 2017hcc lost 8.6%. A constant host cancels in this comparison. In SN 2015da the timing agrees with the tested steady-wind models, yet those models overpredict the remaining optical flux at fixed conversion.

The Gaia red photometer shows a persistent Hα-region excess in SN 2015da. NEOWISE W1 brightened as G faded in both objects. Gaps in the Gaia measurements limit the comparison of W1/G changes. The echo test depends on the assumed onset of local fading and calibration. The fraction of the infrared emission that compact dust can supply depends on the distance and velocity assumptions.

**中文摘要**　结合 Gaia DR4 测光、历元光谱与 NEOWISE 红外观测，比较两颗 IIn 型超新星的光学衰减与尘埃辐射。在静止系第 245 至 610 天的 G 波段总通量降幅中，第 430 天之后的部分在 SN 2015da 和 SN 2017hcc 中分别占 33.0% 和 8.6%。SN 2015da 的衰减时序与稳态星风模型相符，但若激波功率转化为光学辐射的比例恒定，模型会高估剩余光通量。红外回声的时间延迟和宿主距离的不确定性限制了对尘埃贡献的判断。

To verify the combined results offline from the supernovae directory, run the following commands. The numerical checks use only the Python standard library. Rebuilding the PDF also requires pdfLaTeX.

```sh
cd paper/iin_combined
shasum -a 256 -c SHA256SUMS
python3 check.py
python3 build.py
```

The combined package includes the reduced infrared tables used in the Letter. The original image cutouts and the full infrared reduction are outside this release. The [earlier optical Letter](output/pdf/Type_IIn_Gaia_DR4_ApJL.pdf), [Gaia inputs](paper/iin/inputs/), [original fits](paper/iin/results/) and [optical analysis guide](paper/iin/README.md) remain available.

## Reproduce Paper 1

Use Python 3.12 and the versions in [requirements-paper1.txt](requirements-paper1.txt). The input preparation script uses curl and Poppler's pdftotext. Run commands from this directory. The three ground tables are already in [data/ground](data/ground/). The original 35-target survey and its archived results are retained. The main analysis replays the three selected targets only.

```sh
python3.12 -m venv intermediate/venv
source intermediate/venv/bin/activate
python -m pip install -r requirements-paper1.txt
python scripts/paper1_inputs.py --download
python scripts/gaia_dr4_sn_joint_fit.py --transits-csv data/gaia_dr4_sn_v3_transits.csv --ground-csv-dir data/ground
python scripts/gaia_dr4_sn_xp_calibrate.py --photpipe-lib intermediate/calibrations.h5
python scripts/paper1_colour_test.py
python scripts/paper1_verify.py
python scripts/paper1_figures.py
```

For the self-contained Letter checks, follow [the analysis guide](paper/apjl_v2/README.md). They use the stored projected responses. Rebuilding the calibration from the original inputs requires the full ESA library. To refresh the CCD export, download the CCD file specified by the [source manifest](paper/apjl_v2/data/sources.json) into intermediate/xp before running paper/apjl_v2/export.py.

The ground parser reads the V series from [Dong et al. Table S4](https://arxiv.org/pdf/1507.03010), optical measurements from [Moran et al. Table A.1](https://www.aanda.org/articles/aa/pdf/2023/01/aa44565-22.pdf) and optical tables A.1 and A.2 from [Tartaglia et al.](https://doi.org/10.26093/cds/vizier.36350039). It retains Vega and AB passbands separately, keeps limits, and leaves a missing I uncertainty blank. These selected optical tables contain 17, 510 and 790 rows respectively. The individual fits use the bands and phase cuts described in the draft. Published times are used to the precision required by the rise comparison. The Gaia times are barycentric TCB.

## Paper 1 results and cautions

| Output | Interpretation |
| --- | --- |
| [Photometry audit](output/gaia_audit.csv) | Independent Gaia downloads for three sources agree with the supplied epoch photometry. IDs remain 64-bit integers. |
| [Early fits](output/early_fits.csv) and [profiles](output/onset_profile.csv) | Fit shared shapes with separate G and V normalizations and censored V limits. The peak time and assumed scatter are conditional inputs. |
| [Spectral bins](output/xp_bins.csv) and [covariance](output/xp_bin_covariance.npz) | Observed-frame piecewise constant flux densities. Covariance keys are early, post and control. Bin order follows the CSV. Use the early fit for inference. The control and post-peak bin fits have poor residuals. |
| [Continuum fits](output/xp_fits.csv) and [model samples](output/xp_continuum.csv) | F550 is corrected for Galactic extinction. Model samples include extinction. An empty upper interval endpoint denotes an open profile. A grid optimizer is not a temperature measurement. |
| [Validation](output/host_validation.csv), [injections](output/injections.csv), [background](output/xp_sensitivity.csv) and [colour test](output/xp_colour_test.csv) | Cross-validation of the host template, 4000 noise realizations, foreground and passband sensitivity. The post-peak comparison with Dong et al. remains unresolved. |
| [Decline fits](output/decline.csv) and [colour sensitivity](output/colour.csv) | Slopes in mag per 100 observer days. The host column gives the G subtraction in electrons per second. Ground photometry is taken as published. |

The [original README](README_original.md), original [paper outline](paper/PAPER1_DRAFT_OUTLINE.md), `data/gaia_dr4_sn_paper1_constraints.csv`, and the figure under `figures/` document the initial archive. Their early-time and temperature interpretations are superseded. The flag `--legacy-gaia-only` reproduces the older photometric calculation. The dispersion-only mode uses the older, trusted local pickles. The forward analysis uses the Gaia data model in XML, following the [epoch tutorial](https://gaia-dpci.github.io/GaiaXPy-website/tutorials/current/epoch-spectra-tutorial.html).

To verify the release files on macOS run `shasum -a 256 -c SHA256SUMS`. The large library, environment and temporary files stay outside the release manifest. See the [Paper 1 verification record](paper/VERIFICATION.md) and [Paper 2 reproduction guide](paper/iin_combined/README.md).

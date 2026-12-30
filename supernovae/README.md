# Gaia DR4 supernovae

## Paper 1 · ASASSN-15lh

[Read the revised Letter](output/pdf/ASASSN-15lh_ApJL_v2.pdf) · [LaTeX, data and numerical checks](paper/apjl_v2/) · [RVS audit](data/rvs/) · [Input sources](data/ground/sources.json)

Gaia recorded a blue optical excess at MJD 57144.888. The ASAS-SN stack taken May 4–11 is about four times brighter in V. A rise that starts quadratically and flattens toward maximum fits better than a quadratic sustained to peak. The expansion constraint depends on the assumed luminosity and velocity ceilings. No published Gaia RVS spectrum is available for ASASSN-15lh. The host environment favors tidal disruption qualitatively. The early photometry alone leaves the power source open.

The Letter is an author-review draft. The earlier [discussion](paper/PAPER1_DISCUSSION.md) and [three-object checks](output/paper1_checks.pdf) document the analysis that preceded it.

**中文摘要**　已用 GaiaXPy 3.0.0 和 ESA PhotPipe 历元响应矩阵拟合 ASASSN-15lh 的早期光谱，并用三组地面测光重做时域分析。现有数据可以支持一次发现前增亮，无法判断是否为独立前兆。自由幂律和光滑转折模型的起始时刻相差约 5.3 天。峰后 XP 色温与文献多波段结果尚有明显偏差，不能据此断言冷却。两颗 IIn 型超新星的衰减快慢关系在 G 和 V 波段均成立，颜色变化幅度受宿主背景影响。

![Main results](output/paper1_results.png)

## Paper 2 · SN 2015da and SN 2017hcc

**[Read the current Letter · Discussion draft v3](paper/iin_review_v3/output/pdf/SN2015da_SN2017hcc_ApJL_review_v3.pdf)** · [Editable LaTeX project](paper/iin_review_v3/output/pdf/SN2015da_SN2017hcc_v3_source.zip) · [Guide to the revisions](paper/iin_review_v3/REVISIONS.md)

[Browse the data, code and verification guide](paper/iin_review_v3/) · [Download the complete analysis package (21 MB)](paper/iin_review_v3/output/SN2015da_SN2017hcc_v3_analysis.zip)

*How Fast Can a Dust Echo Brighten?* compares simultaneous Gaia G photometry and RP spectra with NEOWISE light curves. During the W1 rise in SN 2015da, the Hα blend grew more prominent as its absolute flux fell. It accounts for 12.2 ± 3.8% of the G decline in the reference fit. Substituting published ground-based line luminosities gives 29.8%. Both estimates place most of the fading outside the blend.

The Letter derives a limit on how fast complete spherical dust shells can brighten once the grains start to cool. Its application depends on heating, calibration and the choice of dates. Figure 4 shows how a patchy echo can reproduce the infrared data alone or with a substantial contribution from compact dust. The 40% compact contribution to the measured W1 flux near day 518 is an input to the second example.

**中文摘要**　Gaia 同次过境的测光和光谱显示，SN 2015da 在 W1 增亮期间，Hα 混合线的绝对通量下降，但它在 G 波段中的占比上升。参考模型估计该混合线占 G 波段总降幅的 12.2 ± 3.8%，代入已发表的地面光谱测量后为 29.8%。两种估计均表明，大部分光学衰减来自混合线以外的辐射。新版推导了球壳回声的增亮上限，并比较了非均匀尘埃回声单独供能和叠加内区尘埃辐射两种情形。

From the `supernovae` directory, check the published measurements and model results with standard Python 3.

```sh
cd paper/iin_review_v3
python3 -B check.py
python3 -B verify.py
```

### SN 2015da power sources

[Three-page research note](paper/iin_engines/output/pdf/SN2015da_power_sources.pdf) · [Analysis and model comparison](paper/iin_engines/) · [Run or verify the simulations](paper/iin_engines/REPRODUCE.md)

In 177 fits, interaction with surrounding gas explains more of the light curves than radioactive decay or magnetar heating alone. A continuous wind with changing radiative efficiency fits the optical decline. A smooth change in mass per radius can generate the same heating. The leading model underestimates the early W1 rise and the brightness in a withheld optical interval. These tests are separate from the Letter.

**中文摘要**　SN 2015da 的光变支持持续的星周物质相互作用。激波辐射效率随时间改变，或星周物质的密度分布连续变化，都能产生相同的加热历史。现有拟合无法确定是否存在分离的壳层，也低估了早期 W1 的增亮幅度。

Earlier versions include [discussion draft v2](paper/iin_review_v2/), the [combined Letter](paper/iin_combined/) and the [optical Letter](paper/iin/).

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

To verify the release files on macOS run `shasum -a 256 -c SHA256SUMS`. The large library, environment and temporary files stay outside the release manifest. See the [Paper 1 verification record](paper/VERIFICATION.md), [Paper 2 reproduction guide](paper/iin_review_v2/README.md), and [SN 2015da simulation instructions](paper/iin_engines/REPRODUCE.md).

# TIC 52869343 与 TIC 63082902 的光谱、紫外和伴星辐射检验

本目录以两个目标的 Gaia DR4 标识为索引，独立检查可见星半径、双线迹象和伴星辐射。这里的参数扫描用于检验模型是否自洽，不提供新的联合轨道后验。目录内的结果表使用原始浮点精度，论文引用宜按系统误差取舍有效数字。

## 复现

在本目录下运行。将随报告的 TIC_Pair_Epoch_Pixels.zip 解压到上级目录即可取得 raw 目录。仓库已提供GaiaXPy 标定后的平均 XP 光谱和 GALEX 最近邻表，离线重算只需安装 requirements.txt 中 GaiaXPy 以外的包。各个脚本会覆盖同名衍生表格。

```bash
python sed.py
python wd.py
python optical.py
python gravity.py
python rvs.py
python lamost.py
python ancillary.py
python check_results.py
```

如需重新取得公开数据，在上述命令前依次运行以下命令。fetch.py、extra.py、models.py 和 xray.py 复用本地 raw 目录中的文件。请在空目录运行全新下载，或先备份已有文件。galex.py 会读取约 25 MB 的单次观测源表，只保存距离最近的三行。不同时间重查档案可能遇到服务超时或版本调整。

```bash
python fetch.py
python extra.py
python models.py
python xray.py
python galex.py
python calibrate_xp.py
```

## 数据与方法

- TIC 52869343 对应 Gaia DR4 5583084926455785728。TIC 63082902 对应 Gaia DR4 668547707285277440，也称 2MASS J07515777+1807352。距离取 [GAMS](https://tap.gams-triage.org/tap) 校正轨道视差 2.36972995、7.23789763 mas 的倒数，分别为 421.99、138.16 pc。Gaia NSS 的轨道质量和亮度比见 raw/nss_masses.csv。此表的负亮度比下界反映测量不确定性。
- 从 [ESA Gaia 归档](https://gea.esac.esa.int/archive/) 获得 DR4 平均 XP、RVS 光谱、逐历元 RVS 光谱和配套各次 RV。GaiaXPy 3.0.0 标定 XP。在 425–1000 nm 的 25 nm 量级分箱和 2MASS JHKs、AllWISE W1/W2 上，拟合 [CK04 大气](https://ssb.stsci.edu/trds/grid/ck04models/) 温度、半径和消光。取 log g = 4.5，金属丰度分别为 −0.5、0、+0.2，使用 CCM89 消光律和 R_V = 3.1。温度以 GSP-Phot 为中心取 200 K 软约束，E(B−V) 分别为 0.090 ± 0.035、0.032 ± 0.025，后者截于 0.054。给 XP、红外分别 3.5%、4.5% 权重误差。没有将 XP 重采样点当成独立高精度约束。未拟合的蓝端只作核验。CK04 的恒星紫外外推不含色球层。
- [Gaia RVS 逐历元光谱说明](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html) 和[平均光谱合并规则](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_mean_spectrum.html)。rvs.py 按 transit_id 联结观测，用各次有效 RV 的基频与一阶谐波估算主星速度，移到主星静止系后按观测噪声加权。用近圆轨道速度反相和 NSS 质量比预测第二套 Ca II 三重线轨迹。固定线深 0.25、0.50、0.42，宽度 σ 取 20、35、55 km/s。每个波长扣除自由的静态主星模板，误差用逐次删除的刀切法估计。结果只适用于该线型，不能排除谱线宽或无可见窄线的伴星。RV 与光谱源自相同数据，不宜重复计入联合似然。
- [LAMOST DR11](https://www.lamost.org/dr11/v2.0/) 两次低分辨率光谱 92610126、881908028 的 FITS 头给出 UTC 中心时间、日心修正及红移。Hα 在真空静止波长 6559–6570 Å 上积分，以 6540–6555 和 6574–6589 Å 为伪连续谱。吸收取正，统计误差未计连续谱、窗口和相邻像素相关。跨谱段互相关 RV 差有约 10 km/s 差异，保留为外部检验。
- [MAST ObsCore](https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync) 在两目标周围查找 GALEX GR6 单次观测，将 DR4 的位置按自行传播到曝光日期。*_galex_match.csv 包含下载 URL、角距、曝光和质量标志。不同曝光不与合并星表重复计数。取 2″ 内、FUV 和 NUV 伪像标志均为 0 的记录。未使用两次伪像标志为 256 的观测。星表误差没有涵盖所有系统偏差。TIC 52869343 在本次 MAST 范围内没有 GALEX 访问记录，不能给出紫外上限。VizieR [GUVcat](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/335)、Swift UVOTSSC1、XMM-SUSS5、4XMM-DR10、2SXPS、eRASS1 和 2RXS 的查询半径与匹配情况列于 archive_summary.csv。未匹配不代表有灵敏度充分的覆盖。TIC 63082902 的 4XMM J075157.6+180734 与自行修正位置相距 2.05″，目录位置误差 1.74″。表中为未校正吸收的表观 X 射线光度，无法区分暗伴星吸积与 K 星活动。

## 辐射模型与交叉检验

借助 [Montréal 白矮星冷却序列](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) 的纯氢和纯氦绝对星等，以 A_FUV、A_NUV 分别为 8.06、7.95 倍 E(B−V) 作近似修正，参见 [Bianchi 等](https://doi.org/10.3847/1538-4365/aa7053)。以 log g 和质量计算序列半径。固定序列检验另加 5% UV 通量误差下限。自由归一化检验固定大气光谱对应的重力，仅将通量乘以面积比例，所得半径用于诊断。更完整的 gravity.py 则把模型换算成单位面积通量，在温度与 log g 方向插值，每个试验半径按固定质量重新计算重力。该检验允许偏离标准质量半径关系。两个波段约束温度、半径，第三个波段留作预测，没有把两点拟合本身作为证据。

Montréal 表中无直接 TESS 波段。optical.py 对 Pan-STARRS grizy 的 AB 星等和 2MASS J 的 Vega 星等换算出的 Fν，在对数波长上用保形三次插值重建平滑光谱，再按 [SVO 的 TESS.Red 响应](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=TESS/TESS.Red) 及 CCM89 积分。用 SDSS griz 代替 Pan-STARRS 作交叉核验。这是宽带近似，未解析谱线。全食深度取 F₂/(F₁+F₂)，假定无第三光、无额外亮度变化。

- TIC 52869343 采用主星 0.0249 Jy、422 pc、E(B−V) = 0.09843。若全食深度的条件 95% 上限为 511 ppm，1.25 倍太阳质量的纯氢大气、半径固定为 0.0049 倍太阳半径时，温度相应上限约 28,100 K。改用序列自身随温度变化的半径则为 26,900 K。未出现全食或存在稀释时该换算失效。仍可容纳较冷的大质量白矮星，不能据此证实中子星。
- TIC 63082902 的主星模型约 0.03264 Jy。将深度 3613 ppm、E(B−V) = 0.03、质量 1.08 倍太阳质量与最深的 MIS 曝光配对，纯氢大气的 FUV 与 TESS 解为 11,557 K 和 0.935 个地球半径，尚缺约 115 μJy 的 NUV。FUV 与 NUV 解则预测约 11,961 ppm。不同观测并非同时，主星活动、大气模型和额外源均可能影响推断。这里的质量、消光和深度扫描属于条件灵敏度检验。简单 12 km、100 万 K 热中子星模型只给出约 3.6 ppm 的全食，无法独立解释次食和强 NUV。该检验不覆盖吸积盘、非热辐射或未分辨的多星结构。

相关文献包括 [Motherway 等，2026](https://doi.org/10.3847/1538-3881/ae3b42) 与[预印本](https://arxiv.org/abs/2601.14378v2)，以及 [David Jimenez Alba 2026 的候选体检索记录](https://doi.org/10.5281/zenodo.25403884)。本工作使用了 ESA Gaia 任务、DPAC、MAST GALEX、LAMOST、2MASS、WISE、XMM-Newton、CDS VizieR、SVO 与 Montréal 模型团队的公开产品。正式发表请遵循各归档及模型页的致谢和引用要求。

## 稳健性与复现注意事项

直接在 Gaia XP 合并光谱上积分 TESS.Red，1020 nm 以外沿用端点 Fλ，该段只占平坦 Fν 响应约 1.3%。TIC 52869343、63082902 得到 0.02492、0.03357 Jy，包括可能存在的伴星光。与主星模型差异分别约 0.02% 和 2.8%，后者远小于紫外和次食模型的分歧。不可把同一 XP 的直接积分和模型结果当作两个独立测量。

63082902_apertures.csv 为三次干净曝光的[固定孔径星等](https://www.galex.caltech.edu/researcher/faq.html)，保留 GR6 原始仪器数值。第二个历元从单次曝光对应的合并表重新核验，该表与单次观测的位置和自动孔径星等一致，未另计为独立数据。ancillary.py 对 FUV、NUV 分别加零点 18.82 和 20.08，仅比较相同半径随时间的差异，未做绝对孔径损失校正。若以 galex.py 重查，使用单次观测表返回的相同字段。自动孔径、6″、9″ 半径孔径在增加 0.05 等独立误差后，FUV 恒定假设的名义 p 值分别为 0.0041、0.0145、0.0075，NUV 均高于 0.98。三个孔径使用相同光子，三次曝光不能区分本征变化与未建模系统误差。

重新解释 511 或 3613 ppm 条件时，须把光变分析对全食几何、星斑、稀释和误差分布的假设一并纳入。阈值在 optical.py 与 gravity.py 直接列出，以便独立替换。

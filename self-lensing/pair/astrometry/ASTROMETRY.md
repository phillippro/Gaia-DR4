# 两个双星的 Gaia 历元数据和地面 RV 时间核验

在本目录运行下列命令。需要 numpy、pandas、scipy、astropy、requests 及 Poppler 的 pdftotext。下载脚本保留已有的原始数据，再运行时可跳过。严格复现本次拟合宜保留归档文件，特别是 NEID 有重新处理不同数据版本的可能。

```bash
python fetch_gaia.py
python reduce_gaia.py
python motherway.py
python fetch_ground.py
python ground_bjd.py
python compare_gaia.py
python heldout.py
```

## DR4 沿扫描方向天测和径向速度

| TIC | Gaia DR4 source_id | 原始至有效天测过境 | 有效 AF | 原始至有效 RVS |
|---|---|---|---|---|
| 52869343 | 5583084926455785728 | 108 → 101 | 886 | 53 → 52 |
| 63082902 | 668547707285277440 | 81 → 77 | 684 | 33 → 33 |

- `ast.fits` 和 `rv.fits` 来自 ESA DataLink，保留原始标志。TAP 原始表为 `gaia_source.csv`、`nss_two_body_orbit.csv` 与 `nss_masses.csv`。Gaia 源号和过境号均按整数或字符串读取。
- `ast_ccd.csv` 以 `use` 标记 AF1–AF9 中用于 AGIS、沿扫描位置和角度有限且形式误差为正的测量。天测时刻以 J2010.0 为零点，将卫星的 obs_time_tcb 加上 obs_time_bary_corr，两者单位均为 ns。观测量 centroid_pos_al 是相对于 ra0、dec0 切点的局部坐标，单位 mas。扫描角 θ 以度给出。沿扫描坐标等于东向位置乘 sin θ 加北向位置乘 cos θ，并加上视差项。东向赤经差应包含 cos δ。
- `ast_transit.csv` 以 transit_id 分组，按沿扫描位置形式误差的逆方差平均。sigma_al 仅反映独立形式误差。同一过境中的相关误差需另行建模，不能将单 CCD 和过境均值作为两组独立数据。dt_tcb 是相对 J2017.5 的日数，自行项应除以 365.25。btjd_tdb 是 BJD TDB 减 2457000。
- `rv.csv` 的 obs_time_rv 已是 BJD TCB 减 2455197.5，不再添加重心改正。use 要求 rv_validity_flag 为真且速度、时间和正的速度误差均为有限值。速度及误差单位为 km/s。
- 用 NSS 原始视差和 J2017.5 位置核验，TIC 52869343 和 TIC 63082902 的天测残差 RMS 分别为 0.0352 与 0.0359 mas。前者的 AstroSpectroSB1 解与 RVS 的符号相符。后者的 Orbital 解只给出节点模 180° 的方向。保持轨道天球投影，同时将 Ω 和 ω 都加上 180° 时，RV 残差 RMS 从 90.2 降至 8.55 km/s。另一个独立的 SB1 解给出 4.63 km/s。比较时遵循恒星远离观测者为正的约定。NSS 和这里用于检验的历元数据有重叠，不能再次作为独立似然相乘。

## TIC 63082902 的地面观测

`motherway.py` 从 Motherway 等（2026）表 1 读取三个 APOGEE 和十五个 NEID 速度与形式误差。表中日期只写 JD，精度到 0.001 天。以仪器、目标、相差小于 0.01 天的唯一档案观测及速度差小于 0.15 km/s 复核。在 15 个 NEID 历元中，前 12 个表列时刻与 OBSJD 一致至 0.0005 天，后 3 个与 CCFJDSUM 一致至 0.0005 天。直接按同一种时标转换会产生偏差。

`ground_bjd.csv` 保留原文的径向速度和误差。拟合时使用 btjd_tdb，其中 NEID 取 L2 的 CCFJDSUM，APOGEE 取 DR17 apogeeVisit.jd，假定为 UTC，使用 Apache Point 的位置作太阳系重心改正。archive_rv 用于核对，不能与同一曝光的文献速度重复计入。只拟合这 18 个速度并给每种仪器独立常数项时，等权残差 RMS 由直接使用印刷日期的 0.089 降至 0.059 km/s。此处的对照拟合没有使用 Gaia 或 TESS。

`heldout.csv` 给出未在表 1 使用的三次 NEID 速度，以及 LAMOST V/162 的两次速度。NEID 的筛选条件为未被标记且 0 < DVRMS < 1 km/s，另一次 DVRMS 为 9999 的记录被排除。LAMOST 的 UTC 取观测编号 92610126 和 881908028 的 DR11v2.0 公开 FITS 文件 DATE-OBS。这里暂以 NEID 零点作比较，未校准低分辨率光谱的绝对零点。LAMOST 第二次观测偏离 −16.3 km/s，应保留为单独核查项。

## 来源

- ESA/Gaia/DPAC 的 [epoch_astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) 和 [rvs_epoch_parameters_single](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html)，参见 [Gaia 署名及许可](https://www.cosmos.esa.int/web/gaia-users/license)。
- [Motherway et al. 2026, AJ 171, 159](https://doi.org/10.3847/1538-3881/ae3b42)，[表 1 所用版本](https://arxiv.org/abs/2601.14378v2)。
- [WIYN/NEID Archive](https://neid.ipac.caltech.edu/help.php) 和 [L2 数据格式](https://neid.ipac.caltech.edu/docs/NEID-DRP/dataformat.html)，[SDSS DR17](https://skyserver.sdss.org/dr17/)，[LAMOST V/162](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=V/162)。发表时请依各档案馆的要求注明数据来源和项目致谢。

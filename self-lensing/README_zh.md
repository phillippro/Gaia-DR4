# 用 Gaia DR4 的实际测光过境检查双星自透镜

[课题首页](README.md) · [系统搜索报告](study.pdf) · [逐 CCD 与 TESS 联合搜索](survey/) · [覆盖率总表](results/coverage.csv)

本页只说明最初三个系统的覆盖率工具。后续全样本分析见 [survey](survey/)。本工具计算已知轨道的测光覆盖率和理想信噪比。它只做第一轮选样，不能把单点异常判定为自透镜，也未实施全天盲搜。

## 离线复算

Python 3.12 已验证。在仓库的 `self-lensing/` 目录运行以下命令。自检会在临时目录重算五张结果表，最后一条命令会重写 results 下的同名表。

```bash
python -m pip install -r requirements.txt
python test_pilot.py
python check_windows.py
```

- results/coverage.csv 汇总穿盘和采样覆盖。p_cross 为暗伴星中心进入亮星视圆面的轨道权重。p_visit_if_cross 是给定穿盘，至少一次 G 波段过境平均时刻落在脉冲内的后验比例。p_visit_any 已含几何因素。p_two_conjunctions_if_cross 要求至少两个不同的轨道周次。它们都没有施加测光显著性阈值。
- results/*_visits.csv 保留每次观测的 Gaia transit_id、BTJD、相对最近前合相的时间差和采样概率。delta_h_median 与 nearest_dt_equalweights_h 用等权样本，负值表示提前。prev_delta_ppm 是相对紧邻的上一次测量的通量差，只有在间隔合适、前一测量在脉冲外且基线足够稳定时才有意义。光变活动、相关噪声和经验零分布仍需另外处理。
- TIC 119830871 最近的一次视场过境编号为 46850765025081041。九个 AF 的中心时刻跨度约 39 秒，逐 CCD 记录见 results/TIC119830871_nearest_AF.csv，af_flux_error 是原始形式误差。它们共同组成一次过境，不能和过境平均值重复计数。Gaia DR4 的源号、过境号应用整数或文本读取。
- 主分析对 TIC 119830871 使用早前天测与 RV 约束的等权 30,000 组轨道。wt 是另外加入五像素 TESS 测光后的权重，仅用于敏感性比较。几何计数采用过境中心，时间换为 BJD_TDB 减 2457000。按点透镜大光源近似计算理想信噪比，用 TESS 的临边昏暗抽样近似 G 波段，去掉 TESS 第三光稀释。取完全已知的基线和轨道、独立过境误差。没有计入光斑与闪焰。该值只用于衡量可测性，不能当作实测显著性。
- SLB5 和 SLB6 使用文献团队的前合相参考时刻和后验中位周期，时长按近圆轨道弦长除以相对速度估算。两行各用一条名义轨道，0 与 1 是名义覆盖指示量，未对其轨道不确定度积分。附 RVS 速度用于检查前后合相符号。用圆轨道近似算得正确符号的残差散布约 0.78 和 0.67 km/s，反号为 29 和 70 km/s。
- 程序只做有效数值筛选，保留表内原始记录。真实搜寻须按官方标志检查门控、混叠、校准、扫描角与相邻源，必要时合并重复过境。已确认系统即使没有 Gaia 脉冲覆盖，仍适合检验窗口计算。不要用它们在 Gaia 中的非检出来估计完整率。

## 换一个源

在 data/targets.csv 添加一行并保存相应 source_id.fits。使用 ESA DataLink 的 Gaia DR4 EPOCH_PHOTOMETRY 原始 FITS，DATA_STRUCTURE 取 DATAMODEL_GAIA，VALID_DATA 取 false。可另存 source_idccd.fits 和 source_idrv.fits。extra_g_fov 按 G 视场平均表线性插值得到，单位电子每秒，程序将其与原始 g_flux_error 按平方和开方合并。已重标误差的数据须把此项置零。

有后验时将 draws 设为该目录下的文件名。每行提供 P、tc、b 和 duration_h，依次为天、BTJD、无量纲投影距离和全时长（小时）。保留不穿盘的样本并设时长为零。默认等权。可提供 u、tau、A0 计算理想信噪比，分别为线性临边昏暗系数、横越一个主星半径的天数及盘中心增亮 ppm。若要使用已有的其他归一化权重，请相应更改程序中的 wt 列名或输出模型标记。无后验时将 draws 留空，给出近圆轨道的 P、tc、R1（太阳半径）、a_au 与 cosi。只有提供 RV 文件时才用到 K 与 gamma（km/s）。仅有天测轨道时要分别保留两种节点解。

## 来源

ESA/Gaia/DPAC 提供观测产品。单次测光误差修正来自 ESA/Gaia/DPAC/CU5 的 Gaia DR4 coefficients for photometric error renormalisation，Saad Ahmed 与 Dafydd Wyn Evans 制作，参见 Evans 等 Gaia Data Release 4: Photometric calibrations and catalogue。包内仅记录三个目标的插值修正值。

- [Gaia DR4 逐过境测光](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html)
- [逐 CCD 测光](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry_ccd.html)
- [ESA 系数](https://www.cosmos.esa.int/web/gaia/dr4-coefficients-for-photometric-error-renormalization) 与 [Gaia 数据许可](https://www.cosmos.esa.int/web/gaia-users/license)
- [Kawahara 等 2026](https://arxiv.org/abs/2612.16695) 和 [作者仓库](https://github.com/HajimeKawahara/GaiaTessSLB)。使用 results/doc_slb6_slb5_orbit_inset_20261208/tic272090787_joint_fit_pulsedip_epochs.json 与 results/runs/slb6_secondary_DA_v4_20261208/figure2/tic382044802_joint_fit_orbit_inset.json 的 conjunction_btjd.primary，周期及几何量取对应 full_DA 和 slb6_secondary_DA_v4_20261208 的 analysis.json。
- [Rowan 2026](https://arxiv.org/abs/2612.19298) 与 [Agol 2003](https://arxiv.org/abs/astro-ph/0303457)。
- TIC 119830871 的轨道样本取自 2026-12-22 的 TIC119830871_Analysis.zip，使用 tic/out/samples_robust.csv.gz 的必要列，A0 按 amplitude / D 计算。复算本项目所需的全部抽样列已收录在 [tic119830871.csv.gz](data/tic119830871.csv.gz)，无需另行下载原始分析包。

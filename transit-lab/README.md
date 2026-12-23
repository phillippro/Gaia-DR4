# 用 Gaia DR4 寻找 TESS 和 Kepler 的重复凌星

[打开在线实验](https://phillippro.github.io/Gaia-DR4/transit-lab/) · [中文指南 PDF](Gaia_Transit_Guide_CN.pdf) · [主星表 CSV](Gaia_Transit_Student_Catalog.csv) · [完整离线包 ZIP](https://phillippro.github.io/Gaia-DR4/transit-lab/download.html) · [English instructions](README_EN.md) · [English lab](https://phillippro.github.io/Gaia-DR4/transit-lab/en.html)

**五分钟入门**　打开 [TOI-1895.01，n = 10](https://phillippro.github.io/Gaia-DR4/transit-lab/?signal=TIC384159646-01&n=10) 和 [KIC 7204722，n = 1](https://phillippro.github.io/Gaia-DR4/transit-lab/?signal=KIC7204722-01&n=1)，分别数一数 Gaia 测光点和独立轨道周次。复制地址可分享目标和双次信号的分频数。手输周期、单次凌星选中的测光点只保留在当前页面。在线实验无需登录、安装软件或提供 Gaia 令牌。离线使用或复现计算时请下载并解压完整 ZIP。

2026-12-23 教学数据快照。适合按信号分工，先复现对照，再寻找新的计时约束。所有 G、BP 和 RP 记录均来自实际归档数据。目录并非完备样本，不能据此直接估计行星发生率或宣称新发现。

## 直接开始

1. 在本地浏览器打开 Gaia_Transit_Explorer.html。初始列表是 data/first_pass.csv 的 17 个目标。搜索框可跨组查询。用鼠标悬停或点击测光点。单次信号可用选中的 Gaia 时间估计分频，双次信号可直接切换 n。图上纵坐标为变暗量，向下为变暗。若浏览器预览屏蔽脚本，请下载后在本地打开。
2. 阅读 Gaia_Transit_Guide_CN.pdf。组内分工请用 signal 作为主键，记录每个分析步骤的选择。多个事件共用同一宿主测光时不要重复计算星数、视场过境数或试验数。
3. Gaia_Transit_Student_Catalog.csv 有 610 条主样本信号，来自 605 颗星。data/all.csv 包括另外 230 条对照、待复核和原稿剔除信号。data/review_and_controls.csv 单列这 230 条。data/signals.csv 是质控分组前的中间表，最终分组以 all.csv 为准。

| 任务 | 单次 | 双次 | 主表恒星 | 通过质控的 G 记录 |
|---|---:|---:|---:|---:|
| TESS | 468 | 62 | 525 | 37,888 |
| 原始 Kepler | 68 | 12 | 80 | 6,688 |

主表按可开展的练习选取。88 条主表记录有近邻提示，102 条主表记录的宿主有 DR4 双体轨道，二者可能重叠。轨道可能来自其他天体。正式判断前查看原始像素、质心、混光、后续星历和光谱。

## 安装与验证

在解压后的项目目录运行以下命令。已使用 Python 3.12、NumPy 2.3.5、pandas 2.2.3 和 Astropy 8.0.3 测试。依赖装好后，以下分析不需要网络。

```bash
python -m pip install -r requirements.txt
python verify.py
python search.py TIC384159646-01 --n 10
python search.py KIC7204722-01 --n 1
python search.py TIC224279805-01 --test 200 --save
python search.py TIC161686293-01 --pmin 30 --test 50
```

全量离线重建可执行 sh run.sh，或依次执行 assemble.py、prepare.py、make_view.py、make_view_en.py 和 verify.py。它们根据 src 中的快照重建合表、时标、误差、窗口、主表和网页。重建会覆盖相应派生文件，自己的结果请另存。可选的 guide.py 与 test_html.py 需要 Playwright、Chromium 和中文字体，可用 CHROME 环境变量指定浏览器路径。原始测光快照与已处理表均使用 gzip 压缩，pandas 可直接读取。

## 记录和来源

- CV9 是提供的 Chauhan 等 Kepler v9 稿件，表 7、8 共 46 个单次信号，表 12 有 10 个双次信号。表 11 的 17 条 EB 标记、15 条跨目标同时触发剔除项，以及另一个被拒的双次信号 KIC 2835289 均在 veto 组。数值摘录见 src/base，参见[作者数据和代码](https://github.com/eklavyachamba/kepler_transit_code)。T1、T2 对 KIC 7204722、7770569、9408440 采用此前独立局部拟合中首组 PDCSAP 结果，误差为该拟合的形式值，形状沿用目录代理值。KIC 7204722 两次事件分别在 Q14 和 Q15。
- KM19 为 [Kawahara & Masuda 2019](https://doi.org/10.3847/1538-3881/ab18ab) 表 3 和图 13–15。排除三个三次信号，对上 14 条 CV9 信号，额外 50 条。KIC 5732155 和 8681125 依 KM19 升级为双次。表中 t0 作为 T1，双次的 T2 由拟合周期和周次数推算，二者并不独立。t1_err_d 用较大的单侧误差。仅 KM19 的 50 条的时长与深度为从模型图读取的近似值，不能代替测光拟合。见 src/km/README.md 及独立核查表。KIC 8636333 的单双次分类有文献分歧，列为 review。
- H24 为 [Hawthorn 等 2024](https://doi.org/10.1093/mnras/stad3783) 附表 A1–A3 的 85 个历史双次信号。深度为两个扇区的算术平均。src/haw/hawthorn_detail.csv 保留个别值。8 颗已编目的行星和 1 个褐矮星另作对照。参考 src/haw/known_controls.csv。
- S26 为 [Salinas 等 2026 v2](https://arxiv.org/abs/2610.24882v2)。使用表 5 的 108 个单次和表 7 的 8 个分开信号。表 6 的 57 个多次信号仅见源表。表 7 同一颗星的两个候选不能直接配成双次。四个表 5 信号与 H24 重合。TIC 347472067 已见四次 TESS 事件，留在对照组。TOI-1895.01 另作教学对照，采用 S12 和 S39 局部拟合中心，S100 留出，见 src/base/tess/toi1895_TESS.csv 和 [Eisner 等 2021](https://arxiv.org/abs/2011.13944)。
- CTOI 来自 [ExoFOP-TESS](https://doi.org/10.26134/ExoFOP5)。通过注释、空或零周期、时间、深度、时长和处置筛查，从 724 条初筛记录保留 510 条，7 条与其他 TESS 样本重合。原注释提到单次搜索算法也可能入选。结合 NASA Exoplanet Archive、[McBee 2026](https://doi.org/10.3847/2515-5172/aec2b9) 和已知后随结果分组，见 src/ctoi/CTOI_README.md 和 ctoi_audit.csv。未被 McBee 复核的记录标 unchecked。M26 中 TIC 159614322 用 2458703.8277 和拟合间隔 719.7208 天构造双次，因另有部分第三次作对照。TIC 229055790 用历史 CTOI T1 加存档候选间隔 1838.9452 天，需复测两个中心。
- 合并要求 TIC 或 KIC 相同且事件落在对应时长的半宽附近。保留 H24 的双次和 S26 的测量优先级，Kepler 的例外见上。data/overlaps.csv 记录 25 次合并，offset_minutes 为最近一对中心之差。仍有同宿主多信号时分别编号。文献类别随新观测可能改变，pool 仅决定课堂用途。control 也包括已发现重复的候选和疑似恒星系统。review 包括身份不清、其他星历、事件不一致或混淆风险、质控后少于 15 次，以及 Gaia 自动凌星表匹配等。各项判据见 assemble.py 和 prepare.py。各组的名称不代表行星概率。

## 交叉匹配和 Gaia 处理

- src/hosts.csv 为匹配快照，含少量未用于合表的参考目标。Kepler 采用 [Bedell 一对一匹配](https://users.flatironinstitute.org/~mbedell/gaia-kepler/kepler_dr4_1to1.fits)。TESS 采用 ExoFOP 或 TOI 坐标附近的 Gaia DR4 源。初选半径 5 角秒，对近邻及高自行目标另查宽场。CTOI_PM_2015.5 将输入坐标视为约 J2015.5，按每年毫角秒的自行线性传播到 J2017.5，另有 J2000 的试配。未带 PM 的方法使用来源坐标直接比较。sep_as 是相应匹配下的角秒差，ra_deg、dec_deg 优先为 Gaia 坐标。近邻提示来自 Kepler 4 角秒内多源、TESS 次近源小于 3 角秒或人工标记，不是统一完备的污染度。请独立核对。
- 整个 840 条信号库涉及 834 颗星。832 个 DR4 匹配中 8 个只供查错，另有 KIC 8025222、TIC 3181884 未采用 DR4 ID。这 10 个 host 均标为 hold 并留在 review。外部 ID 一律作为字符串，主表 gaia_dr4 带文字前缀。不得把 DR2 或 DR3 编号直接当作 DR4 编号。
- 对 832 个 ID 查询 gaiadr4.vari_planetary_transit、vari_eclipsing_binary 和 nss_two_body_orbit。对应 dr4_transit、dr4_eb、dr4_orbit 只标识宿主是否上表。原始字段以源表时标保存，匹配到 2、1 和 162 个不同源。nss_hint 仅为部分旧样本提示。不要把源表周期直接当作凌星周期。
- src/visits.csv.gz 保留 73,124 条唯一 source_id 与 transit_id 组合的主要字段，来自 [ESA Gaia Archive](https://gea.esac.esa.int/archive/) 与 [Gaia@AIP Data Delivery](https://gaia.aip.de/cms/services/data-delivery-service)。四颗重叠星的 376 条对应观测核对了通量、时刻与关键标志，未重复计数。data/gaia_fov.csv.gz 保留所有记录，其中 62,117 条 keep_g=True。光变与目录通过 gaia_dr4 连接。visit 是文字形式的 FoV 过境编号。
- 根据[DR4 逐历元测光定义](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html)，各波段 obs_time 加 2455197.5 后用 Astropy 由 TCB 转至 TDB。g_bjd_tdb 等为完整 BJD。Kepler BKJD 加 2454833，TESS BTJD 加 2457000。CTOI 直接用提交 BJD，时标未逐条核实。t1_err_d、t2_err_d 空白即未知。spacing_d 是两事件间隔。
- G 要求有限时刻、正通量和正误差，g_n_obs ≥ 5，AF1–9 至多两片置位预筛标志 bit 6，无卫星事件 bit 8，transit_proc_flags 低四位为 0 或 4。bit 7 离群数 af_outlier 保留，避免直接删掉深食。BP、RP 要求基本值有效且各自未触发掩码 8、32、64、256 或 8192。仅作辅助检查。一个 FoV 内的颜色与 G 相关。
- 各源各波段用通过筛选的中值归一化。drop_ppt = 1000 × (1 − F / median)，变暗为正。带通差异、稀释、门控和扫描角会改变观测深度。err_ppt 由归档通量误差和 ESA 随星等附加误差平方相加后开根号。sigma_ppt 在逐点取修正误差与 1.4826 × MAD 较大值后，在每星取中值。目录 depth_over_noise 是原任务深度除以该噪声，不是已测显著性。
- 本项目使用 ESA Gaia 任务数据，由 Gaia DPAC 处理。误差表由 ESA/Gaia/DPAC/CU5 的 Saad Ahmed 和 Dafydd Wyn Evans 准备，见 [DR4 误差说明](https://www.cosmos.esa.int/web/gaia/dr4-coefficients-for-photometric-error-renormalization) 和 coefficients.zip。使用时请引用 D. W. Evans et al., Gaia Data Release 4: Photometric calibrations and catalogue 及原始巡天和相应论文。下载刷新脚本见 README_AIP.md。运行 python refresh.py 另存 fresh_visits.csv.gz，不替换本次快照。

## 选取任务与统计边界

1. mono 的 window_fraction 以 30–2000 天对数均匀为课堂假定。对每个有效 G 点及整数 n，合并 (|t−T1| ± W/2) / n 的所有区间，求在 log P 中所占比例。W 使用天。它没有扣除原巡天窗口，不等于发现概率。
2. duo 的 data/duo_windows.csv 枚举 ΔT/n ≥ 10 天的标称中心，列出 FoV_in、cycles_in 和 min_offset_h。H24 用 round(ΔT / Pmin) 给出最大 n，避免 A2、A3 舍入差异。TIC 229055790 采用 M26 的 26.7 天下限。n_above_min 与 n_covered_above_min 仅应用这些下限。相同测光点能支持多个选项。未施加完整 TESS 缺口筛选，文献 n_alias 未参与计数。
3. 对 26 个非剔除 Kepler 双次信号使用 src/kep_windows 中的 410 份 [MAST 长节奏产品](https://archive.stsci.edu/missions-and-data/kepler) 所提供的 1,402,477 个有效时刻。若试探周期预言另外一个 Kepler 窗口，其中有效采样达到持续时间除以 0.0204336 天所得点数的 60%，则 kepler_extra_windows 增加 1。优先考察此数为零的选项，数量见 n_gap_only 与 n_covered_gap_only。此检验只看时间，不能据此断定原光变中没有事件。窗口表的空白值为未做这项筛查。
4. duo 的 window_fraction 是保留的周期选项中至少有一个有效 Gaia 点的比例。TESS 主样本 62 个双次信号共有 1,829 个选项，442 个有覆盖，涉及 50 个信号。Kepler 主样本 12 个双次信号有 14 个优先选项，无标称覆盖。两组使用不同的原巡天限制，不能据此直接比较任务效率。
5. 任务内同类记录按 score = min(8, depth_over_noise) × window_fraction 排序。空 rank 表示零覆盖或样本不足。start 另要求单一记录、匹配清楚、无已知双体解、RUWE < 1.4、有效 G 点 ≥ 30、时长 ≤ 24 h、深度 ≤ 18 ppt、深度噪声比 ≥ 1.5、非零覆盖和部分文本标志筛选，详见 prepare.py。符合 172 条。每组取至多 6 条得到第一轮 17 条。该排序不使用最深 Gaia 低点。
6. search.py 以固定 T1 和 W 扫描。mono 按窗口边界取每个区间的中点，输出周期只是其中一个代表值。duo 默认采用上面的窗口预选，指定 --all-aliases 可试所有分频，--n 可单试。用窗内外加权平均深度差与形式误差构造 box_stat。相同 visit_set 表示同一组测光点，不应独立计为多个发现。--save 输出所有有覆盖的试探，包括重复访问集合。
7. --test N 将相邻间隔不超过 1 天的记录组成块，连同误差一起打乱块次序，重做全周期搜索，用加一修正估计单目标最大统计量的经验尾部比例。再在置换数据上随机注入目录深度的箱形信号。双次在试探周期中均匀抽样，单次在对数周期中均匀抽样。sampled 是实际采到的注入数，top_set_above_null95 要求最佳点集完全一致且超过经验 95% 阈值。这只测试采样点集的恢复，不等于精确轨道周期恢复。真实活动、扫描角相关误差和深度变化未建模。报告候选前须传播星历误差、检查不同基线、注入形状和多目标选择效应，不得用此比例替代天体物理假阳性概率。

## 维护教学网页

在未修改的发布目录内运行 `python build_site.py ../site`，程序先验证清单，再生成离线包和静态网页。下载页会合并分块，浏览器验证 SHA-256 后即可保存一个 ZIP。输出目录须为空。将输出目录的内容发布到 `gh-pages` 分支根目录。重建或修改后请先检查结果，更新 SHA256SUMS，再生成网页。公开版的 CV9 输入仅保留练习需要的列，未附原稿及不参与计算的原稿周期汇总。

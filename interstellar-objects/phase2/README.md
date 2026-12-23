# 八组 Gaia DR4 优先短弧的逐 CCD 复核

[第二阶段中文报告及原报告附录](Gaia_DR4_ISO_CN.pdf) · [17 次过境](results/Gaia_ISO_8_sources.csv) · [8 组关联](results/sources.csv) · [全部逐点剔除](results/loo.csv) · [复现与后续工作](STATUS.md)

**六组在八种设定下均强烈支持拆分。** −4159224401 受曲率先验影响，−4168496208 缺少第二次逐 CCD 测量。没有可信的星际轨道。−4165652495 在两次扫描中均同时出现两处光源。−4172920543 第一次过境可作为单独的追查线索。两组的单次斜率对相关光心漂移模型敏感。

## 离线复现

在仓库根目录执行下列命令。基准环境为 Linux x86-64、Python 3.12、g++、Pango、Noto CJK 和 DejaVu 字体。请使用独立的可写副本，复算将替换第二阶段结果、图片和报告。报告解读及回归断言针对 2026-12-23 快照，换数据后需同步检查。

```bash
cd interstellar-objects
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r phase2/requirements.txt
bash phase2/replay.sh
```

脚本调用启动验证、四个基准轨道回归、逐 CCD 斜率、星场统计、漂移模型、地面短弧试配、多体留出预测、DECam 孔径检查、制图与五项测试，最后生成 PDF。天测、星表查询、星场截取、MPC 地面片段、Horizons 返回、已知天体筛查结果和一张 DECam 图已随库保存。离线复现使用已有查询和 MPCORB 预筛表，不再下载全库。单独运行测试可用 `python3 phase2/tests/test_review.py`。

## 数据与模型

- 用带符号 int64 或字符串加载 source_id、tid、transit_id、obs、excluded 等 ID。有空白的地面拟合表应使用 `pd.read_csv(path, dtype={"tid":"string","tag":"string","station":"string"})`。将电子表格的 ID 列设为文本。历元 epoch 为 TCB JD 减 2455197.5，utc 为 UTC 时间，动力学采用 TDB。天球坐标为度，星表及已知天体角距为角秒，逐 CCD 投影为 mas，斜率为 mas/s。G、BP、RP 按过境去重。
- [原始 99 行](results/all_ccds.csv) 中 71 行满足 astrometric_outcome_ccd = 1。[测量点](results/points.csv) 中 sigma 含 3 mas 底噪。按每点局部切平面旋转 α* 与 δ 的随机协方差，公共截距积分消去。独立尺度混合为 0.97 的正常标准差及 0.03 的十倍标准差，枚举每个标签组合。自由速度先验 N(0, 15²)。[斜率表](results/slopes.csv) 中 logBF 为自由对静止模型的十进对数证据比，lo、hi 为条件 95% 等尾区间，loo_min / max 为删去一行后中位数的极值。[每组图](figures/) 下排误差线为删点后区间。
- [关联模型](results/models.csv) 给定星载首尾位置，只比较斜率。关联模型使用端点速度偏移标准差 0.25、共同二维角加速度、端点每轴 150 mas 和 0.05 mas/s 独立抖动。静止、原关联、混合、全自由四个模型等先验，混合模型内部等权。logBF_split_link 的分子为三个拆分模型边际似然的算术平均，分母为原关联。每次仅改变底噪、加速度幅度或自由先验宽度一项。[严选](results/strict.csv) 仅记录因两点弱过境而变化的组。
- [漂移模型](results/drift.csv) 为固定与孤立运动两种情形加入相同的线性光心漂移，结合 0.5″ 内是否在其他窗口复现。错位控制点给出局部机会概率，取 Jeffreys 平滑。另假设真固定星至少复现一次的概率为 0.3、0.7 或 0.95。这是带假设的诊断，可能受窗口关联、混叠、母样本选择与场覆盖影响。禁止再乘以关联证据。未以 DR3、Pan-STARRS 及 SkyMapper 匹配作为额外独立概率。对照集没有独立真值。
- [地面搜索](results/ground_fits.csv) 使用观测对应的 Gaia 与地面站心、光行时、短弧网格和局部细化。初筛沿用上一阶段的二维天测权重，系统误差按过境点数膨胀，地面每轴 0.8″，UT1 近似 UTC，忽略极移。逐 CCD 混合模型用于天测诊断。地面动力学筛查沿用高斯误差。E2 仅是拟合参数，差拟合的正能量没有发现意义。[多体复核](results/heldout.csv) 采用 DE440s、DOP853 与最小二乘，从通过的单次解出发，预测未用过境。位置为名义解，未对全部可能距离做后验预测。near_arcsec 只对已截取星场求最近邻，预报可能在截取范围外。

## 档案来源与重新下载

以下脚本均从 interstellar-objects 目录运行。可选全量步骤需联网、zlib 开发包和独立缓存。建议将 P2_CACHE 设为以 /cache 结尾的绝对路径。请在副本内运行，远端表会更新，日志与输入也会被替换。读取归档的校验和可区分版本。

| 数据源与脚本 | 查询范围与保存位置 |
|---|---|
| ESA Gaia / DPAC，src/revisit.py | 使用基准清单中 Gaia DR4 CommandedScanLaw 及 OnboardDetectionAfXp。按每组平均坐标另选 6 个近场扫描，距原历元超过 3 天。65 个窗口覆盖 2017-01-31 至 2020-01-06，原窗口 300″、其他 15″、同视场 ±95 秒。62 个数据分块，62 个时段有记录。observations/gaia_files.csv、gaia_windows.csv、gaia_field.csv.gz。重叠查询按 ref_tid 与 transit_id 去重。|
| src/field.py、src/alternative_check.py | 其他窗口 0.5″ 复现检验，每处 72 个错位位置。另以 1″ 至 300″、星等差小于 1.2、速度偏差不超过 3 倍合成误差搜索可替代位置。16,824 对是宽松筛选条目，887 对在两端的重复位置过滤后留下，拥挤场中仍有大量偶合。对 −4172920543 首次的唯一剩余配对另查外部星表。|
| src/catalogs.py、src/ps1_detections.py | CDS VizieR DR3 每处 7″，MAST PS1 DR2 均值表、SkyMapper DR4 photometry 各取适用天区 0.002°。IRSA ZTF sci SIZE=8，首过境前后 7 天。另查 PS1 DR2 detection 半径 0.25°，超时的一处改用 0.05°。见 observations/catalogs.csv、alt_catalogs.csv、ps1_detections.csv 与 catalogs/。|
| src/noirlab.py、src/exposures.py、src/imaging.py、src/pixels.py | NOIRLab SIA calibrated_all 0.8° 方框，按 date_obs 前后 7 天过滤，以 obs_id 去重。−4168496208 达到 10,000 产品上限。DECam 2017A-0210 的 Y 图取自 2017-04-05，固定位置 4 像素半径，6–10 像素局部背景，80 个 20 像素步长的错位孔径。对照尺度取 1.4826 MAD。单张图只检验固定位置。其余四次曝光返回 500。见 observations/sia_*、cutouts.csv、results/decam_diagnostic.csv。|
| [Minor Planet Center](https://data.minorplanetcenter.net/iau/)，src/clip.py | ITF/itf.txt.gz 与 ECS/MPCAT-OBS/ 的 UnnObs.txt.gz、CmtObs.txt.gz。各原始时刻 ±7 天，最早 2017-01-24，最晚 2019-10-08，近似切面半径 5° + 0.7°/天 × 绝对时间差。筛地面光学记录，按站、标签、整晚分组，至少两点且跨度 ≥3 分钟。保存 observations/*_digest.txt 和 *_local.csv.gz。NumObs 没有完整纳入。|
| src/known.py、src/horizons_check.py | [MPCORB](https://data.minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz) 哈希见 observations/mpcorb_info.txt。1,602,935 条中 1,602,934 条合格。中点两体 5° 预选，随后太阳和八大行星系统、1 天 RK4、光行时与 Gaia 视点，保留每过境最近五个。近遇、长时间传播、单冲及轨道不确定性均可能导致漏配。NASA/JPL Horizons 另查 4 个目标共 12 次预报，见 observations/jpl/ 与 results/jplcheck.csv。|

重新提取时先运行 robust.py、revisit.py、catalogs.py、field.py、alternative_check.py，再运行其他联网脚本和 replay.sh。catalogs.py 与 horizons_check.py 对已有回应优先读缓存。快照日期 2026-12-23，当前目录中的 src、results、observations 均位于 phase2 下。感谢 ESA、Gaia DPAC、NASA/JPL、Minor Planet Center、CDS、MAST、Pan-STARRS、SkyMapper、IRSA、ZTF 与 NSF NOIRLab 提供资料。

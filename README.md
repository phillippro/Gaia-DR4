# Gaia DR4 研究项目 · Research projects

共 **55 个课题**，各目录提供代码、报告或阶段性说明。点击目录名查看各课题的使用说明。代码包含先导分析、模拟和后随观测工具。各项目的观测数据、运行环境及验证程度不同，解读结果前请核对相应说明。

## 学生如何开始

**TESS / Kepler 重复凌星实验**　[中文在线实验](https://phillippro.github.io/Gaia-DR4/transit-lab/) · [English lab](https://phillippro.github.io/Gaia-DR4/transit-lab/en.html) · [中英文说明与代码](transit-lab/) · [离线包](https://phillippro.github.io/Gaia-DR4/transit-lab/download.html)

从 17 条练习信号开始，在 Gaia DR4 测光中寻找重复凌星。打开 [TOI-1895.01](https://phillippro.github.io/Gaia-DR4/transit-lab/?signal=TIC384159646-01&n=10) 和 [KIC 7204722](https://phillippro.github.io/Gaia-DR4/transit-lab/?signal=KIC7204722-01&n=1)，比较测光点数和独立轨道周次。在线版无需安装。

下表列出各课题的报告、指南和分析材料。新增的 21 份中文研究简报按原分析记录整理，说明数据、对照实验和验收标准。历史数值没有在本次更新中重新测定。另有 9 项在原报告旁补充复验任务。完整观测和受限输入需按项目说明准备。

推荐从 [τ Ceti 复验说明](tau-ceti/) 和 [近周年信号研究简报](tau-ceti/study.pdf) 开始。先运行离线自检，再比较 CCD 权重、视差简并和逐组删除的影响。涉及真实档案的 12 个实践课题另见[数据指南](DATA.md)。

## 共用工具 · Gaia DR4 逐历元天测镜像

[使用说明](epoch-astrometry-mirror/) · [中文 PDF](epoch-astrometry-mirror/Gaia_DR4_Faint_Epoch_CN.pdf) · [Python 主程序](epoch-astrometry-mirror/dr4_mirror.py) · [下载完整工具包](https://github.com/phillippro/Gaia-DR4/raw/refs/heads/main/epoch-astrometry-mirror/Gaia_DR4_Faint.zip)

按约 80 TB 可用容量规划，保留一套原始天测和主表，按 `source_id` 查询过境记录。程序只读盘点已有目录，按发布方 MD5 复用完整分片，通过 Globus 补齐缺口，并在每个天区建立 SQLite 索引。严格筛选平均 G > 16 的目标时使用 `--faint-only`。

交大传输节点请先看[一键试跑说明](epoch-astrometry-mirror/SJTU.md)。配置后运行 `bash run_sjtu.sh` 实测一个天区。加 `--start-all` 后，只有 Globus 实传、亮星复用、原片校验、暗星逐源核对和空间检查全部通过才会启动全天同步。

[下载监控与告警](epoch-astrometry-mirror/MONITOR.md)随一键流程自动启动。用 `bash run_sjtu.sh --monitor --once` 查看累计传输、亮星复用、平均速度、可用空间和北京时间预计完成时间。已有任务可以单独运行[监控脚本](epoch-astrometry-mirror/sjtu_monitor.py)。

[HEALPix 网页监控](epoch-astrometry-mirror/WEB.md) · [演示截图](epoch-astrometry-mirror/dashboard_demo.png) · [中文手册第 10–11 页](epoch-astrometry-mirror/Gaia_DR4_Faint_Epoch_CN.pdf)。在传输节点设置同一 `ROOT`，另开终端运行 `bash run_sjtu.sh --web`，通过 SSH 隧道与查看口令访问。可按天区查看下载、亮星复用、校验和索引，追踪速度曲线、磁盘使用量及预计完成时间。

[逐源查询与学生指南](epoch-astrometry-mirror/QUERY.md) · [坐标检索预览](epoch-astrometry-mirror/cone_preview.png) · [天测时序图预览](epoch-astrometry-mirror/query_preview.png)。管理员可用 `bash run_sjtu.sh --web --query` 开启查询。学生通过独立查询口令，按 DR4 `source_id` 或天球坐标查找已索引源，在线查看 AL 时序并导出 Parquet、CCD CSV 或 PNG。详见中文手册第 12–13 页。

[在线天测分析](epoch-astrometry-mirror/ANALYSIS.md) · [网页实测截图](epoch-astrometry-mirror/analysis_preview.png) · [216 个源的检查结果](epoch-astrometry-mirror/validation_801032.csv)。从查询页进入，拟合五参数、检查离群过境和残差、比较两种 Lomb–Scargle 周期图，初拟光心轨道并检验后段预测。中文手册第 14–16 页含两个真实 DR4 示例。

[NSS 与 OpenOrbit 自动对照](epoch-astrometry-mirror/CATALOGS.md) · [197 源逐源结果](epoch-astrometry-mirror/orbit_comparison_197.csv) · [轨道偏差图](epoch-astrometry-mirror/orbit_precision.png)。网页按 DR4 编号匹配星表，显示周期、偏心率、光心角半长轴和倾角的差值。中文手册第 17–20 页含更新、对照和案例复查步骤。

[OpenOrbit 白矮星与 NSS 加速度解](wd-openorbit/README.md) · [中文报告](wd-openorbit/WD_OpenOrbit_DR4_CN.pdf) · [153 个两表均无天测轨道的加速度源](wd-openorbit/data/acceleration_no_orbit.csv)

## 已有代码与报告

| 课题 | 研究问题与方法 | 报告 |
| --- | --- | --- |
| [同视场残差协方差 · Epoch covariance](epoch-covariance/) | 在麦哲伦云两个天区，利用 1,219 颗恒星的 85,319 次配对过境测量时空协方差。跨天区验证中，沿扫描方向天测与 G 带测光的残差 RMS 分别下降 1.82% 和 2.45%。 | [英文报告](epoch-covariance/Gaia_DR4_Self_Supervised_Calibration.pdf) · [协方差表](epoch-covariance/results/covariance.csv) · [验证结果](epoch-covariance/results/performance.csv) |
| [星际天体搜寻 · Interstellar objects](interstellar-objects/) | 复核 1,957 组未识别源并回溯 1I、2I。8 组优先短弧完成逐 CCD 检查，6 组强烈支持拆分，保留 1 次过境继续追查。 | [中文报告](interstellar-objects/phase2/Gaia_DR4_ISO_CN.pdf) · [逐过境结果](interstellar-objects/phase2/results/Gaia_ISO_8_sources.csv) · [Codex 入门](interstellar-objects/START_HERE.md) |
| [小行星掩星 · Stellar occultations](stellar-occultations/dr4/) | 实测筛选 1,045,761 次小行星过境，并对 30 颗小行星回算扫描。三次标称几何相交尚无可靠掩星证据。含逐 CCD 复核、空间错位对照和 150 万次条件注入。 | [中文实测报告](stellar-occultations/Gaia_DR4_Occultations_v3.pdf) |
| [巴纳德星 · Barnard’s Star](barnards-star/) | 结合 Gaia 天测、Hipparcos 和历史视向速度，研究恒星运动拟合对冷行星信号的影响。比较相关噪声模型，并用圆轨道注入恢复评估灵敏度。 | [中文研究指南](barnards-star/Barnard_Star_Gaia_DR4_CN.pdf) |
| [CD−35 2722 B](cd-35-2722/) | 检验 Gaia 能否独立确认褐矮星周围的 171 天视向速度信号。联合分析 23 次视向速度观测与 16 次 Gaia 过境，估计伴星质量及轨道倾角的条件限制。 | [研究报告](cd-35-2722/results/CD35_2722_DR4_Epoch_Report.pdf) · [限制图](cd-35-2722/results/limits.pdf) |
| [行星系统互倾角 · Mutual inclinations](mutual-inclinations/) | 统一比较三篇 DR4 论文的 [44 颗宿主星](mutual-inclinations/overlap.csv)。用 8 组实测时序模拟 5–100 pc 的太阳系，木土 1.25° 互倾角与完全共面难以区分。另保留 [49 系统质量依赖分析](mutual-inclinations/Mass_Study.pdf)。 | [英文报告](mutual-inclinations/Gaia_DR4_Mutual_Inclinations.pdf) · [太阳系共面性审计与三层级研究方案](mutual-inclinations/solar-system-coplanarity/) · [极冷族群逐星预测检验](mutual-inclinations/solar-system-coplanarity/analysis/REPORT_CN.md) |
| [超新星 · Supernovae](supernovae/) | 用 Gaia DR4 研究 ASASSN-15lh 的发现前增亮，结合 NEOWISE 检验 SN 2015da 和 SN 2017hcc 的光学衰减、激波供能与尘埃回声。 | [ASASSN-15lh 初稿](supernovae/output/pdf/ASASSN-15lh_ApJL_v2.pdf) · [IIn 型超新星论文 v3](supernovae/paper/iin_review_v3/output/pdf/SN2015da_SN2017hcc_ApJL_review_v3.pdf) · [数据与复验](supernovae/paper/iin_review_v3/) |
| [引力波与伽马暴光学对应体 · GW & GRB-SNe](gw-grbsn/) | 将 963 次 Gaia 过境合并为 515 次访视，分析活动星系核在耀发峰值附近的光变和 SN 2017iuk 匹配位置的亮度衰减。用模拟耀发检验观测采样对检出率的影响。 | [分析报告](gw-grbsn/ANALYSIS.md) · [访视测光](gw-grbsn/results/visits.csv) · [诊断图](gw-grbsn/results/visit_diagnostics.png) · [GW190521 微透镜检验](gw-grbsn/gw190521/) · [Letter 工作稿](gw-grbsn/gw190521/output/pdf/Gaia_GW190521.pdf) · [LaTeX](gw-grbsn/gw190521/manuscript/) |


## 行星与多星系统

| 课题目录 | 研究内容 | 材料 |
|---|---|---|
| [K2A0 · 第三轨道搜索](k2a0-k3/) | 在 1,102 个系统中筛出 47 个信号，对 48 个目标核查 Hipparcos 和地面光谱，并对 6 个目标重新搜索周期、检验预测能力。尚未确认新伴星。 | [全样本结果](k2a0-k3/survey/RESULTS.md) · [六个目标的复验](k2a0-k3/survey/validation/ground/deep/REPORT.md) · [41 天信号中文报告](k2a0-k3/field-test/output/pdf/Gaia_K3_Field_CN.pdf) |
| [AI4Gaia / GJCC 0.6 · 多峰开普勒伴星搜寻](gjcc-multipeak/) | 12 个独立天区、100 万次暗伴星注入及等量对照。按同一假阳性率比较 0.6、0.5 和原版 OpenOrbit，另对 34 个边界源进行独立拟合，2 个源显示稳健的 RV 漂移。 | [双源质量与零点检验](gjcc-multipeak/ai4gaia/refit34/physical/) · [34 源轨道复核](gjcc-multipeak/ai4gaia/AI4Gaia_34_Refits_CN.pdf) · [逐源结论](gjcc-multipeak/ai4gaia/refit34/targets.csv) · [英文科学报告](gjcc-multipeak/ai4gaia/AI4Gaia_Research_Report_EN.pdf) · [复验与数据](gjcc-multipeak/ai4gaia/) · [中文报告](gjcc-multipeak/GJCC_ML_Pilot_CN.pdf) · [离线复验](gjcc-multipeak/v06/compact.py) · [结果表](gjcc-multipeak/v06/results/summary.csv) |
| [hat-p-7](hat-p-7/) | 逐轨配对检验远距伴星 B 对行星损失与热木星存留的影响。两组模拟均显示早期损失增加，存留率变化尚不确定。 | [论文初稿](hat-p-7/paper/output/pdf/HAT-P-7-draft.pdf) · [博士后指南](hat-p-7/POSTDOC.md) · [早期报告](hat-p-7/hat-p-7-cascade/postdoc/HAT-P-7_Postdoc_EN.pdf) |
| [hd20794](hd20794/) | HD 20794 的冷行星质量、倾角及外伴星约束 | [中文研究简报](hd20794/study.pdf) · [复验说明](hd20794/) |
| [hd41004](hd41004/) | HD 41004 的双星混光、图像拟合和行星信号恢复 | [报告](hd41004/HD41004-Gaia-DR4/HD41004_Gaia_DR4_Student.pdf) |
| [hd4113](hd4113/) | HD 4113 的 Gaia 倾角检验、Hipparcos 校准与双伴星轨道拟合 | [中文研究简报](hd4113/study.pdf) · [公开数据联合拟合](hd4113/calibration/inference/) |
| [ltt1445](ltt1445/) | LTT 1445 三星系统的相对天测与轨道分析 | [报告](ltt1445/ltt1445-gaia-dr4/docs/Gaia_DR4_HST_JWST_LTT1445_CN.pdf) |
| [pi-men](pi-men/) | π Mensae 的视向速度与天测联合轨道拟合 | [报告](pi-men/pi-men-gaia-dr4/Pi_Men_Gaia_DR4_Student_Guide.pdf) · [报告2](pi-men/pi-men-gaia-dr4/reference/Pi_Men_Joint_Fit.pdf) |
| [proxima](proxima/) | 比邻星 c 的参考星校准及视向速度检验 | [中文研究简报](proxima/study.pdf) · [复验说明](proxima/) |
| [sirius](sirius/) | 天狼星 AB 的多任务天测轨道 | [报告](sirius/Sirius-AB/docs/Sirius_AB_HST_CN.pdf) |
| [τ Ceti · HD 10700](tau-ceti/) | τ Ceti 周围参考星的天测系统误差检验 | [中文研究简报](tau-ceti/study.pdf) · [复验说明](tau-ceti/) |
| [transit-lab](transit-lab/) | 用 Gaia DR4 测光检验 TESS 和 Kepler 的 536 条单次、74 条双次凌星信号 | [中文指南](transit-lab/Gaia_Transit_Guide_CN.pdf) · [English guide](transit-lab/Gaia_Transit_Guide_EN.pdf) · [星表](transit-lab/Gaia_Transit_Student_Catalog.csv) · [在线实验](https://phillippro.github.io/Gaia-DR4/transit-lab/) |
| [transit-followup](transit-followup/) | 利用轨道后验样本筛选凌星后随目标 | [中文研究简报](transit-followup/study.pdf) · [复验说明](transit-followup/) |
| [v3101-cyg](v3101-cyg/) | V3101 Cyg 双星轨道联合分析 | [中文研究简报](v3101-cyg/study.pdf) · [复验说明](v3101-cyg/) |
| [brown-dwarfs](brown-dwarfs/) | 在 113 个系统的 132 个超冷天体中搜寻卫星，利用双源天测、视向速度和成像检验信号。尚无可信的新卫星探测。 | [巡天报告](brown-dwarfs/moons/output/pdf/gaia-companion-search.pdf) · [观测与分析](brown-dwarfs/companion-data/REPORT.md) · [复验](brown-dwarfs/REPRODUCE.md) · [早期简报](brown-dwarfs/study.pdf) |

## 白矮星、黑洞与致密伴星

| 课题目录 | 研究内容 | 材料 |
|---|---|---|
| [双星自透镜 · Self-lensing](self-lensing/) | 5,807 个系统初筛、双目标联合拟合与像素注入，TIC 63082902 的白矮星半径、紫外次食与天语自透镜预报 | [中文报告](self-lensing/study.pdf) · [HST 与天语](self-lensing/pair/mass_radius/observing/) · [两年日历](self-lensing/pair/mass_radius/observing/results/TIC63082902_Windows_2027_2028.csv) · [质量与半径](self-lensing/pair/mass_radius/) · [双目标](self-lensing/pair/) · [全样本](self-lensing/survey/) |
| [g3425](g3425/) | G3425 隐藏内双星的光谱搜索、轨道约束和注入恢复 | [中文研究简报](g3425/study.pdf) · [复验说明](g3425/) |
| [gaia-bh4](gaia-bh4/) | Gaia BH4 的 TESS 光变与天测轨道分析 | [报告](gaia-bh4/Gaia-BH4/docs/BH4_TESS_Gaia_CN.pdf) · [报告2](gaia-bh4/Gaia-BH4/docs/Gaia_BH_1PN_CN.pdf) · [报告3](gaia-bh4/Gaia-BH4/docs/Gaia_BH_Relativity_CN.pdf) |
| [black-hole-relativity](black-hole-relativity/) | 黑洞双星的相对论轨道效应及注入实验 | [中文研究简报](black-hole-relativity/study.pdf) · [复验说明](black-hole-relativity/) |
| [gd133](gd133/) | GD 133 的白矮星脉动计时与伴星灵敏度 | [报告](gd133/docs/GD133_Injection_CN.pdf) |
| [gd66](gd66/) | GD 66 的脉动时延与天测行星检验 | [中文研究简报](gd66/study.pdf) · [复验说明](gd66/) |
| [pulsators](pulsators/) | 适合脉动计时研究的恒星样本筛选 | [中文研究简报](pulsators/study.pdf) · [复验说明](pulsators/) |
| [wd-transits](wd-transits/) | 白矮星单次深凌星搜索与天语后随 | [报告](wd-transits/docs/Gaia_DR4_WD_Transits_Tianyu.pdf) |

## 跨巡天天测、成像与恒星近遇

| 课题目录 | 研究内容 | 材料 |
|---|---|---|
| [ab-aur-pds70](ab-aur-pds70/) | AB Aur 与 PDS 70 的 Gaia 残差图像和行星位置检验 | [中文研究简报](ab-aur-pds70/study.pdf) · [复验说明](ab-aur-pds70/) |
| [euclid](euclid/) | Gaia 目标与 Euclid 历史成像交叉匹配 | [中文研究简报](euclid/study.pdf) · [复验说明](euclid/) |
| [euclid-1440788221583803008](euclid-1440788221583803008/) | Gaia 1440788221583803008 的 Euclid VIS 天测 | [中文研究简报](euclid-1440788221583803008/study.pdf) · [复验说明](euclid-1440788221583803008/) |
| [gj710](gj710/) | GJ 710 的视向速度和天测联合轨道拟合 | [中文研究简报](gj710/study.pdf) · [复验说明](gj710/) |
| [hst-csst](hst-csst/) | Gaia、HST 与 CSST 联合天测精度预估 | [中文研究简报](hst-csst/study.pdf) · [复验说明](hst-csst/) |
| [hst-jwst](hst-jwst/) | Gaia 目标与 HST、JWST 曝光覆盖交叉筛选 | [中文研究简报](hst-jwst/study.pdf) · [复验说明](hst-jwst/) |
| [microlensing](microlensing/) | 半人马座 α 星和比邻星的微引力透镜事件预报 | [中文研究简报](microlensing/study.pdf) · [复验说明](microlensing/) |
| [天测加速度与 RV · HipDR4](rv-accelerations/HipDR4/) | 联合拟合 10,307 颗星的 Hipparcos IAD、Gaia DR4 逐历元天测和 RV。303 个 5–50 年轨道候选中，263 个在 NSS 标准轨道表和 OpenOrbit 中均无轨道记录。 | [中文报告](rv-accelerations/HipDR4/Gaia_DR4_Acceleration_CN.pdf) · [逐源表](rv-accelerations/HipDR4/results/Hipparcos_DR4_10307.csv) · [早期交叉匹配](rv-accelerations/) · [独立 RV 档案复核与 200 个跟进目标](rv-accelerations/rv-archive/) |
| [solar-encounters](solar-encounters/) | 太阳系近遇恒星的轨迹与不确定性 | [中文研究简报](solar-encounters/study.pdf) · [复验说明](solar-encounters/) |

## 恒星活动与光回声

| 课题目录 | 研究内容 | 材料 |
|---|---|---|
| [solar-rv-activity](solar-rv-activity/) | 太阳光谱活动噪声消除：散布改善、微弱信号保留检验与独立恒星迁移限制（配套研究） | [当前结论](solar-rv-activity/CONCLUSIONS.md) · [后续任务](solar-rv-activity/PROVENANCE.md) |
| [au-mic](au-mic/) | AU Mic 的 TESS 耀斑光回声及多波段验证（配套研究） | [报告](au-mic/au-mic-flare-echoes/AU_Mic_TESS_Echo_CN.pdf) |
| [flares](flares/) | 耀斑期间的光心偏移与未分辨伴星检验 | [中文研究简报](flares/study.pdf) · [复验说明](flares/) |

## 学生研究实践 · 12 个可独立运行的课题

以下项目均提供两页中文研究报告、输入字段定义、模拟数据生成和数值自检。两页教学报告中的图表来自模拟。各课题另有真实档案下载程序，实测分析单独标注。请先看 [下载与预处理指南](DATA.md) 及 [12 项复验记录](VALIDATION.md)。2 个课题直接生成先导拟合输入，6 个支持显式情景分析，4 个先输出观测诊断并提供补充表模板。

[Luhman 16 AB 双滤光片联合分析](luhman-16/two_filter/periods/README.md) 结合 Gaia DR4 的 155 次分量过境与 HST 的 12 次双滤光片访问，未发现显著行星信号。对 10–400 天内的 1,008 个周期逐次注入并重拟合双星轨道、参考系与噪声，分别给出 [A、B 的质量上限和盲搜恢复率](luhman-16/two_filter/periods/results/grid.tsv)。[214.48 天专项检验](luhman-16/two_filter/README.md) 另包含固定质量拟合及逐次剔除访问的检验。

从仓库根目录运行以下命令可复验先导拟合并核对质量上限表。其他课题的数据准备要求请看对应目录。

~~~bash
cd luhman-16
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python download.py --out observed
python run_joint.py --data observed --out joint_fit
python plot_joint.py
python -m unittest -v test_joint
python verify_results.py --run joint_fit
python refit/verify.py
python two_filter/periods/verify.py --checksums
~~~

在 `luhman-16/` 下运行 `python3 two_filter/periods/verify.py --checksums` 可离线核对双滤光片质量上限，运行 `python3 two_filter/periods/explore.py` 可生成交互图。完整注入实验请看[复现说明](luhman-16/two_filter/periods/REPRODUCE.md)。原有的[离线模拟和自定义 CSV 示例](luhman-16/README.md#离线模拟与安装)仍可独立运行。

| 课题目录 | 研究内容 | 材料 |
|---|---|---|
| [luhman-16](luhman-16/) | Luhman 16 AB 的 Gaia 与 HST 联合轨道拟合、10–400 天行星质量上限和注入恢复 | [下载](luhman-16/download.py) · [联合拟合](luhman-16/run_joint.py) · [实测报告](luhman-16/RESULTS.md) · [质量上限](luhman-16/two_filter/periods/README.md) · [灵敏度图](luhman-16/two_filter/periods/results/mass_limits.png) · [模拟报告](luhman-16/report.pdf) |
| [gj229](gj229/) | GJ 229 系统的天测约束 | [下载](gj229/download.py) · [代码](gj229/analysis.py) · [报告](gj229/report.pdf) · [自检](gj229/test_demo.py) |
| [epsilon-indi](epsilon-indi/) | 联合拟合 A、Ba、Bb 的 Gaia 天测及相对成像。假设周期为 100 天的暗伴星沿圆轨道运行，Ba 和 Bb 的 99% 质量上限分别为 1.46 和 1.63 个木星质量。 | [双星轨道](epsilon-indi/RESULTS.md) · [卫星搜寻](epsilon-indi/SATELLITES.md) · [三源分析与灵敏度检验](brown-dwarfs/epsilon-indi-checks/README.md) · [下载](epsilon-indi/download.py) |
| [epsilon-eridani](epsilon-eridani/) | ε Eridani b 的轨道偏心率 | [下载](epsilon-eridani/download.py) · [代码](epsilon-eridani/analysis.py) · [报告](epsilon-eridani/report.pdf) · [自检](epsilon-eridani/test_demo.py) |
| [wide-binaries](wide-binaries/) | 宽距双星引力检验与未分辨伴星污染 | [下载](wide-binaries/download.py) · [代码](wide-binaries/analysis.py) · [报告](wide-binaries/report.pdf) · [自检](wide-binaries/test_demo.py) |
| [wd-accelerations](wd-accelerations/) | 从白矮星加速度解约束长周期轨道 | [下载](wd-accelerations/download.py) · [代码](wd-accelerations/analysis.py) · [报告](wd-accelerations/report.pdf) · [自检](wd-accelerations/test_demo.py) |
| [neutron-stars](neutron-stars/) | 中子星候选体的天测筛选 | [下载](neutron-stars/download.py) · [代码](neutron-stars/analysis.py) · [报告](neutron-stars/report.pdf) · [自检](neutron-stars/test_demo.py) |
| [gold](gold/) | GOLD 样本的质量比、轨道周期、金属丰度与雪线附近的伴星分布 | [下载](gold/download.py) · [代码](gold/analysis.py) · [报告](gold/report.pdf) · [自检](gold/test_demo.py) · [雪线英文报告](gold/snowline/Gaia_GOLD_OpenOrbit_Snowline_EN.pdf) · [复现包](gold/snowline/Snowline_OpenOrbit_repro.zip) · [雪线新分析与博士后研究计划](gold/snowline/) · [外木星与内侧巨行星、超级地球](gold/earth-jupiter/) · [英文报告](gold/earth-jupiter/Gaia_DR4_Earth_Jupiter.pdf) · [太阳系角动量与选择效应](gold/angular-momentum/) |
| [obliquity](obliquity/) | 恒星自转轴与行星轨道的夹角、内外行星互倾角 | [303 颗主星](obliquity/outer-companions/) · [互倾角](obliquity/outer-companions/mutual_inclinations/) · [动力学检验](obliquity/outer-companions/mutual_inclinations/dynamics/) · [下载](obliquity/download.py) · [教学代码](obliquity/analysis.py) · [教学报告](obliquity/report.pdf) · [自检](obliquity/test_demo.py) |
| [xray-binaries](xray-binaries/) | X 射线双星的动力学质量 | [下载](xray-binaries/download.py) · [代码](xray-binaries/analysis.py) · [报告](xray-binaries/report.pdf) · [自检](xray-binaries/test_demo.py) |
| [kepler-long-transits](kepler-long-transits/) | 利用 Gaia 振幅与 Kepler 双次凌星周期别名 | [下载](kepler-long-transits/download.py) · [代码](kepler-long-transits/analysis.py) · [报告](kepler-long-transits/report.pdf) · [自检](kepler-long-transits/test_demo.py) |
| [direct-imaging](direct-imaging/) | 可直接成像的伴星目标筛选 | [下载](direct-imaging/download.py) · [代码](direct-imaging/analysis.py) · [报告](direct-imaging/report.pdf) · [自检](direct-imaging/test_demo.py) |

## 使用方法

克隆仓库后，先进入课题子目录，再执行该目录 README 中的命令。原文中的 “repository root” 指相应课题目录。建议各项目使用独立 Python 环境。原始观测数据的下载要求见各项目说明。

~~~bash
git clone https://github.com/phillippro/Gaia-DR4.git
cd Gaia-DR4/stellar-occultations
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python test.py
~~~

部分原始说明引用完整工作包中的数据和中间结果。公开快照不包含全部观测输入、后验链或本地依赖。请按各子目录要求另行准备。根目录的 verify.py 用于语法检查和三个小型离线示例，另需安装 stellar-occultations/requirements.txt 中的依赖。

## 来源版本

以下为合并时的快照，原仓库后续提交不会自动同步。

- [Barnard-Star-Gaia-DR4 · 4e035f14](https://github.com/phillippro/Barnard-Star-Gaia-DR4/tree/4e035f144da3a0069934c846163c01745cbe69ae)
- [CD-35-2722 · c6898a37](https://github.com/phillippro/CD-35-2722/tree/c6898a37b481a0e56934378e934ca4911db1c315)
- [gaia-dr4-mutual-inclinations · c5e7e9b4](https://github.com/phillippro/gaia-dr4-mutual-inclinations/tree/c5e7e9b4c06b9acc9bee3c0564e01a90a29a0270)


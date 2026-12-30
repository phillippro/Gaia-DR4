# Gaia DR4 中子星候选双星的自透镜检验

[两颗候选体复核与多站观测时段](follow/) · [中文补充报告](follow/Gaia_SL_Followup_CN.pdf) · [NGTS、TRAPPIST、SPECULOOS 和冷湖排班表](follow/Gaia_SL_Followup_2027_2029.csv)

[中文研究报告](Gaia_DR4_NS_Self_Lensing_CN.pdf) · [逐星清单](results/systems.csv) · [轨道复核](results/epoch_fit.csv) · [合相过境](results/events.csv) · [天语观测窗口](tic/results/nights.csv)

2026 年 12 月 30 日。对 845 颗星的 1,215 组备选轨道进行检验。现有数据没有同时确认自透镜脉冲和中子星身份。暗伴星近似下的动力学质量会受到主星参数、光心运动、发光伴星和层级多星影响。

## 样本与结论

- 用[上游巡天](../survey/)中经过筛选的 5,807 个源作母样本，保留至少一个解满足 1.2 ≤ M₂/M☉ ≤ 2.5 的源。NSS 399 个，补充天测与单线光谱解 1 个，OpenOrbit 815 个，两支交集 370 个。另行查询 [GAMS 和 ESA](gams/) 复核了质量筛选，合格的 400 个 GAMS 源全部在并集中。未穷尽所有低质量、低置信度或没有可靠质量估计的天测双星。
- [逐解表](results/solutions.csv)保留每个可用来源。不同来源可能共享 Gaia 数据。preferred 按 NSS、补充表、OpenOrbit 的顺序确定，每颗星只给一次初值。phot_primary 为按同一顺序出现穿盘抽样的首解。systems.csv 的 active 对所有解取并集，epoch_fit.csv 的 active 只记初始化用的解。source_id 用字符串或 64 位整数读取，事件表中的过境号加 id 前缀以免丢失精度。
- 148 个系统在星表抽样中出现穿盘。有限抽样没有命中时，真实几何概率仍可非零。初筛的 143 个系统有可用 Gaia AF 逐 CCD 序列，96 个系统有 TESS 光变。三色检验在 89 个源找到 1,476 次可落入模型脉冲的不同过境，均未通过多重检验。没有把一次过境的 9 块 CCD 计成 9 次独立事件。
- 全部 845 个源的真实 AL 时间序列共 72,464 次有效过境。逐历元测光共 78,139 条，G、BP、RP 分别保留 77,885、70,650、68,765 条，三色均可用的有 67,567 条。[数据量](results/inventory.csv)与[星表 RV 一致性](results/rv_check.csv)按源和解分别列出。
- 188 个源共有 4,632 次有效 Gaia RV。150 个有至少 8 次，联合拟合收敛 147 个，通过局部质量检查 103 个，12 个出现穿盘抽样，其中两个在初筛之外。其余源没有可用于严格联合推断的局部星历，表中留空。12 个系统的质量点估计均低于 1.44 M☉。该阈值仅用于分组，无法单独确定伴星类型。
- [局部轨道联合搜索](results/joint_scan.csv)及[三色逐过境结果](results/joint_events.csv)与星表搜索共享观测。新增两颗星单独补查了 QLP。[QLP 复核表](extra_tess/summary.csv)还包括 TIC 418092669，第 35 扇区关键 42 次曝光都带 4096 标记，质量筛选后未见可靠增亮。TESSCut 仅有时刻的扇区不计为光变检验。
- [地面检验](ground/)合并两个目标清单，19 个源有 126,211 条去重后的测光。TIC 52869343 的信号随星历改变，而且在相同采样和模板下远强于透镜预期。TIC 119830871 的[专项分析](tic/)给出 M₂ = 1.296（1.251–1.340）M☉，未见三色同步增亮。TESS 五像素模型无法区分点透镜与半径 0.004 R☉ 的暗白矮星。

## 统计量与局限

星表轨道沿用上游 NSS 协方差与 OpenOrbit 七维边缘抽样，节点未定时混合两种朝向。大光源近似下，均匀盘的点透镜增亮为 2(R_E/R₁)²。经线性临边昏暗修正，默认系数 0.5。TIC 119830871 的 NSS 分支使用原有逐样本参数。主搜索忽略透镜自身遮挡。白矮星模型另见两个重点目标分析。

refit.py 对每颗星先在给定轨道形状下拟合位置、自行、视差和两项投影，再对历元充分的源在主解周期附近尝试两个节点。采用 soft_l1 损失，RV 额外误差 2 km/s，AL 额外误差从残差估计并限制在 0.04–0.6 mas。要求无参数碰界、两类约化残差平方和均低于 5、两节点损失差的两倍超过 9、e < 0.975、质量相差小于 40%，再检验矩阵条件数和物理抽样数。每个合格解用局部协方差生成 32,768 个样本。固定主星质量和半径，假定光心跟随主星。该近似不能反映其他周期峰和未建模系统误差。tc16、tc50、tc84 为相邻同一周期的前合相中心分位数，BTJD = BJD TDB − 2457000。周期为天，dur_h 为小时，peak_ppm 为穿盘条件下峰值中位数。

- [三色搜索](results/colours.csv)以三个波段标准化残差的最小值为分数。G 要求至少 5 个测点，所有波段均要求有效时间、正流量和正误差。保留三色相对时间，循环错位后重搜允许窗口。p_min_family 对 104 组有完整合相观测的解作 Bonferroni 校正。Gaia DR4 6779088904410704000 的[逐 CCD 数据](results/flash_ccd.csv)与[两组各 200 万次轨道抽样](results/flash.csv)排除了这次增亮作为所检验轨道的可信脉冲，瞬变性质未定。
- [联合搜索](results/combined.csv)对有采样的 115 组解分别循环平移 Gaia 和各 TESS 扇区残差 3,999 次。最多使用 128 个模板。重复分数至少为 6、重复搜索假警概率乘以 115 后不超过 0.01、正向强于反向、拟合振幅在预报的 0.25–4 倍以内才通过。得分最高的 Gaia DR4 514904254531254656 重复分数 8.51，局部 p = 0.03925，反向更强，振幅为预期的 18.8 倍。
- [配对试验](results/paired.csv)选用 86 个有两种测光且能留出轨道的系统。每源最多 256 条留出轨道，在至少一个任务覆盖脉冲的条件下比较相同的 7,229 条注入。原幅恢复数分别为 Gaia 13、TESS 45、联合 77。单次恢复要求超过局部 99% 阈值和分数下限 5，且模板内积至少 0.5。每个源复用噪声，试验不独立。联合 1.07% 为已采到事件的条件恢复率，未包含像素提取、未采样轨道或总体选择函数。零振幅的模板误匹配率与全局假警概率含义不同。

## 冷湖排班

[专项日历](tic/results/nights.csv)对 TIC 119830871 优先于其他表。按含 TESS 的模型，单夜首选北京时间 2027 年 8 月 17 日 21:57 至次日 05:40。p_full_TESS = 0.1808，分母含不穿盘轨道。多夜联合概率见[三夜组合](tic/results/triplets.csv)。应在执行前补充 RV，更新星历和设备可用性。

[批量预报](results/lenghu.csv)采用 5 分钟网格和局部轨道，12 个系统中 7 个有完整窗口，共 429 行。[几何汇总](results/visibility.csv)也列出不可见的源。luminous 提示暗伴星假设存疑。另有[星表预报](results/catalogue_windows.csv)，49 个源按每个轨道来源最多保留 5 个窗口，主要供补充 RV 规划。三表不能相加。要求太阳高度 ≤−15°、目标高度 ≥30°、脉冲前后各留 30 分钟，时间为北京时间 UTC+8。完整覆盖概率未计天气、月光或实际信噪比。

## 复算

从本目录运行。表间检查只需 NumPy 和 pandas。用 Python 3.12 和 requirements.txt 中的版本完成计算。报告需要 WeasyPrint、Pango 和 Noto Sans CJK SC。report.py 含本次快照的固定文字和统计摘要，更新数据后应重新核对摘要。

```bash
python verify.py
(cd tic && python verify.py)
python report.py
```

完整搜索使用本仓库相邻的 survey、data 和 pair。先按[上游说明](../survey/)准备输入。已有 Gaia_DR4_SelfLens_Data.zip 可解压到 ../survey，或依上游下载步骤重建时序。专项重拟合另需 [TIC 119830871 离线输入](tic/README.md)，未重复上传原始档案和中间轨道链。联网重算请使用独立工作副本，避免更新后的时序覆盖原快照。运行中本地缓存含异步任务地址，无需提交到仓库。

```bash
export OPENBLAS_NUM_THREADS=1
python ../survey/verify.py
python search_ns.py
python epochs.py
python epochs.py --extra
python rvs.py
python reduce.py cache/epoch_*.vot additional/epoch_*.vot
python rv_diag.py
python refit.py
python colour.py
python flash.py
python update_colour.py
python calendar_ns.py
python catalogue_windows.py
python extra_tess/check.py
(cd ground && python ground.py && python validate_b1.py && python nearby.py && python b1_gaia.py && python b1_scale.py && python refit_ground.py)
python verify.py
```

[GAMS 复核](gams/README.md)、[地面测光](ground/README.md)与[专项轨道](tic/README.md)给出单独复算方法。使用 ESA Gaia / DPAC、Gaia@AIP、Flatiron、NASA TESS / MAST、MIT QLP、ASAS-SN Sky Patrol V3 和 ZTF / IRSA 数据。参考 [Shahaf 等](https://arxiv.org/abs/2612.15890)、[OpenOrbit](https://arxiv.org/abs/2612.30798) 和 [Agol 的大光源近似](https://doi.org/10.1086/376833)。

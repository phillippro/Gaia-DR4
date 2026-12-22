# Gaia DR4 小行星掩星搜索

[中文报告](../Gaia_DR4_Occultations_v3.pdf) · [48 对轨道复核](results/external.csv) · [所有目标的核查状态](results/audit_events.csv) · [逐 CCD 数据](results/joint_ccd.csv) · [恢复率](results/recovery.csv) · [统计摘要](results/summary.json)

2026 年 12 月 22 日。完成 1,045,761 次真实小行星过境的几何筛选，保留三次有直径依据的标称穿越。**目前没有可靠的掩星检出。** 两次有同步恒星数据，最大预期信噪比仅约 0.11 和 0.064。另一例缺少同步恒星观测。不同流程样本重叠，不能将方案 B 的窗口数加到方案 A 的过境数上。

| 事件或样本 | 观测和判断 |
|---|---|
| 1527，2015-10-01 11:19:36.214 UTC，恒星 4071609209744126720 | 弦时长 0.340 秒。AF1 曝光重叠 0.110 秒。AF7 明显变暗比星历晚 26.90 秒。光心漂移与小行星投影运动一致。 |
| 10，2017-03-19 00:53:18.949 UTC，恒星 4076997946254180352 | 预报持续 16.15 秒。小行星产品只有 4 条 CCD 记录，最近的恒星测量距预测扫描中心约 1.77 小时。 |
| 10，2017-08-09 20:03:08.430 UTC 入掩，恒星 4066583685674458112 | 同期无小行星行。门控 8 的 AF8 与 AF9 处于预报掩内。恒星对混合光贡献约 159 ppm。窗口内没有足以证实掩星的独立减光。 |

## 实测范围

- 方案 A 从 ESA SsoObservation 与 SsoSource 的 00、01、02 分区读取 9,042,028 条 CCD 记录。以小行星 source_id 和 transit_id 分组，只保留 type=3、至少 5 个未被轨道解剔除的有效位置和 15–60 秒跨度。12 个观测分片跨边界合并。对 41,598 颗小行星的 1,045,761 次合格过境，在 GAVO gaia.dr4lite 查询 5″ 圆内恒星，36 个批次返回 283,545 对。初筛用观测减去 Gaia 轨道残差，另保留原始拟合。恒星缺少自行或视差时用零近似做初筛，并标记 pm_ok。20 mas 内 44 对全部取得 JPL 星历。34 对有完整传播参数，17 对有直径，兼具两者的有 12 对。
- 方案 B 选择编号 1–20 和 120–129 的 30 颗小行星，先按 Gaia 视角 JPL 轨迹和指令扫描律预测 2,176 个窗口，后与已发布过境在 60 秒内关联。预报命中 1,501/1,626 次已发布过境。675 个预报窗口没有 SSO 对应行，可能包括停机和漏配。804 个配对全部按有限扫描区间和角半径检查，其中 66 对缺少完整传播参数。对距离最近的 4 对另算精细 JPL 位置，含两次 10 号小行星穿越。B 仅是反向回算试验，未覆盖全体小行星。
- 两组复核对象均取回逐 CCD 测光、逐历元天测和影像。A 有 39 对唯一同步过境，全部与小行星共享 transit_id。其余 4 对没有同步过境，311120 号有两个同时窗口而排除。唯一同步的 39 对中，25 个窗口可用统一 3 秒模板评分，测光和影像联合触发 0 次。B 有 2 次同步，按未门控规则均不合格，10 号门控窗口另行积分。恒星 AF1–6 沿扫描漂移与 JPL 投影速度的 Spearman 相关系数为 0.870。两产品可能记录同一份移动源光子。
- 对 A 轨迹沿法向平移 ±1.5″ 得 48、52 对。原轨迹为 44 对。共检查 20 个非零平移量（含上述两个），见 [shift_grid.csv](results/shift_grid.csv)。中央区域的恒星面密度低于远端环带，不宜把几何配对数之比当成污染率。在短弧预报的最近时刻前后各移动 12 秒，A 可测的 19 个提前窗口和 26 个延后窗口均未联合触发。它们共享原过境，不能视作 45 次独立观测。
- 空间错位的 100 个配对中，96 个具备三类恒星产品，68 个有同步过境，58 个可评分。测光与影像联合触发 0/58，95% Wilson 区间为 0.00%–6.21%。未取得产品或没有有效曝光的情形单独记录。 反复查询后，仍有 4 个对照没有返回三类逐历元产品。3 个来自 gaia_source_environment，另 1 个来自 crowded_field_source。处理来源与数据缺失的因果关系没有验证。
- 从 129 颗恒星的 5,076 个非目标过境、44,078 个有效 CCD 构建噪声样本，排除目标过境后重新计算基线。150 万次条件注入中，等亮、3 秒全掩的新增同 CCD 测光与影像联合触发率为 54.86%，按星重抽样 95% 区间为 48.7%–60.9%。 仅用方案 A 恒星的其他过境时为 39.60%，按星 95% 区间为 30.5%–47.7%。
- 每个非目标过境在片段中心随机偏移 ±12 秒一次。3 秒伪时窗中 6/5061 个有效窗口触发测光和影像，比例为 0.119%，按过境独立近似的 95% Wilson 区间为 0.054%–0.258%。对每个过境取 128 个等距相位，平均联合触发率为 0.102%。重复相位未当作独立样本。

## 离线复核

建议 Python 3.11 或 3.12。在本目录运行，无需下载数百万行数据。脚本默认工作路径是当前目录。用一个工作副本可保留原快照。

```bash
python -m pip install -r requirements.txt
python -m unittest -v test_tracks
python test_epoch.py
python validate.py --replay
python robust.py
python strata.py
python phase_null.py
python motion.py
python signal_scale.py
python window_probability.py
python edge1527.py results/external.csv
python ingress.py
python orbit_quality.py
python verify_snapshot.py
```

validate.py 读取 noise.npz，使用固定种子 20261222 重放所有注入，并逐列比较 recovery.csv、controls.csv。robust.py 用 2,000 次按星重抽样和逐星删除评估恒星样本敏感性。verify_snapshot.py 交叉核验分片、产品状态、错位计数、方案 B 过境、曝光重叠和非目标过境数量。report.py 是本次快照的图文源，依赖 WeasyPrint 70 和 Noto Sans CJK SC。其叙述对应这次特定样本，新样本需另行校订。

## 从档案重建

在本目录新建独立工作目录。大批量网络查询可能遇到限流或空响应。先检查批次计数及标志，保留本地缓存。不要并发写入同一文件。建议在稳定网络上运行。原始大文件与全量 FITS 没有放入 Git。

```bash
mkdir -p run/results
cd run
python ../build_tracks.py --bins 0 1 2 --out tracks
python ../pair_stars.py --workers 2 --parts 3
python ../audit_pairs.py --parts 3
python ../select_tracks.py
python ../shift_grid.py
python ../getscan.py
python ../b_ephem.py $(seq 1 20) $(seq 120 129)
python ../backscan.py
python ../match_b.py
python ../big10.py
python ../audit_b.py
python ../physical_b.py
python ../screen.py
python ../horizons.py predict.csv external.csv
python ../diameter_bounds.py external.csv results/bounds.csv
python ../datalink_batch.py predict.csv fits 3
python ../datalink_batch.py targets.csv fits 3
python ../snapshot.py
python ../source_check.py
python ../details.py --fits fits --results results --draws 100000
python ../edge1527.py results/external.csv
python ../ingress.py
python ../orbit_quality.py
python ../validate.py --replay
python ../robust.py
python ../strata.py
python ../phase_null.py
python ../motion.py
python ../signal_scale.py
python ../window_probability.py
python ../verify_snapshot.py
```

只补取恒星产品时可以直接复制归档的 results/targets.csv 和 results/external.csv 到工作目录，再运行 datalink_batch.py 与 details.py。下载器跳过已有 FITS，可能需要重试。每次补齐后应重新计算统计量和所有依赖这些恒星的表。核验脚本的部分断言针对本批次，新增样本或外部轨道解更新时须核对差异。原始服务器的新版星历、目录及返回顺序可能影响重新查询的结果。

## 表、时间和判据

| 文件 | 用途及限制 |
|---|---|
| [archive.json](results/archive.json)、[audit.json](results/audit.json)、[counts.csv](results/counts.csv) | 原文件 URL、ESA MD5、批次哈希、分母、静态面密度。短弧轨迹以观测减 O−C 估计，无法用于独立确认。 |
| [b_windows.csv](results/b_windows.csv)、[published_b.csv](results/published_b.csv)、[b_physical.csv](results/b_physical.csv) | 预报窗口、真实 SSO 过境、配对与圆盘边缘距离。时刻由指令扫描律估计，实际有无测量仍须查询恒星历元。 |
| [targets.csv](results/targets.csv)、[external.csv](results/external.csv) | star 是恒星 source_id。t0 为 Gaia 处 TCB，单位为 JD 2455197.5 后的日数，tc 是粗筛最近时刻相对 t0 的秒数。tca_offset_s 为用 JPL 替换后的偏移，b_signed_mas 是有符号冲击参数。全部 ID 用整数或文本读取。 |
| [products.csv](results/products.csv)、[audit_events.csv](results/audit_events.csv) | 每个产品的可用性与本地拆分后文件的 SHA256，以及逐配对状态。incomplete 缺产品，no_joint_epoch 无唯一同步三产品过境，insufficient_quality 未通过未门控质量条件，outside_good_exposure 无重叠，tested 才可计入 3 秒窗口分母。 |
| [joint_ccd.csv](results/joint_ccd.csv)、[motion.csv](results/motion.csv)、[signal_scale.csv](results/signal_scale.csv)、[contact.csv](results/contact.csv)、[image_samples.csv](results/image_samples.csv) | 逐 CCD 测量、光心斜率、两源完全混光的通量和额外光心偏移、两次有测量交会的实际曝光重叠和背景扣除后的窗口样本。单独处理门控 8 和未门控。 |
| [edge1527.csv](results/edge1527.csv)、[gated_overlap.csv](results/gated_overlap.csv)、[probability.csv](results/probability.csv)、[bounds.csv](results/bounds.csv) | 1527 用星表五参数协方差，10 号及批量初排用保守的各向同性恒星误差。p_cross_only 只表示固定半径下无限轨迹的近似值。p_dip10 仅按完全混光估计降幅过阈值的几何概率。反照率场景不是实测直径。 |
| [source_check.csv](results/source_check.csv)、[orbit_quality.csv](results/orbit_quality.csv) | ESA 主表中 148 个 ID 的处理来源、天测和测光质量标志。A 组 34 个有完整传播参数的源中有 22 个天测被标记为不可靠。另用完整五参数协方差重算，列名末尾 0、1、5 代表额外各向同性误差的 mas 数。标志为空不能当作通过。 |
| [recovery.csv](results/recovery.csv)、[strata.csv](results/strata.csv)、[sensitivity.csv](results/sensitivity.csv)、[controls.csv](results/controls.csv)、[null3.csv](results/null3.csv)、[phase_null.csv](results/phase_null.csv) | 真实噪声注入、按星分组不确定度、每次独立过境的伪时窗、有效覆盖和相位平均。single_image_new 为原来未触发、注入后同一 CCD 两路同时触发的次数。 |

将天测本地 TCB 与扣除重心改正的逐 CCD 测光时刻对齐，容差 0.03 秒。基线按恒星、CCD 和窗口类别分组，留出整个待测过境，至少有 5 次其他测量。只在至少 6 块 CCD 有效的未门控过境上统计。单点要求下降至少 10% 且显著性达到 5σ，相邻双点要求每点下降至少 10% 且达到 3σ。影像和测光共享窗口，两路显著性不可直接相乘。summary.json 中每个分支均以配置的窗口为分母，报告的空白试验则按 null3.csv 的 effective 和 two_effective 划分有效重叠。

注入使用恒星通量与窗口求和的实测残差，全掩损失按曝光重叠计算，噪声固定。未模拟额外前景光子噪声、双源 PSF、光心注入、窗口重新分配或门控改变。JPL 解可含历史 Gaia 数据，不能等同于剔除该次过境后的独立定轨。当前结果不提供全流程完备度、逐个候选的假阳性概率或全天掩星率。

## 来源

数据来自 [ESA Gaia DR4](https://cdn.gea.esac.esa.int/?prefix=Gaia/gdr4/)、[GAVO gaia.dr4lite](https://dc.g-vo.org/tableinfo/gaia.dr4lite)、[ESA Gaia Archive](https://gea.esac.esa.int/archive/)、[JPL Horizons](https://ssd.jpl.nasa.gov/horizons/manual.html) 与 [SBDB](https://ssd-api.jpl.nasa.gov/doc/sbdb.html)。感谢 ESA Gaia 任务、Gaia Data Processing and Analysis Consortium、GAVO 与 NASA/JPL。发表时请遵循各数据提供方的致谢和引用要求。

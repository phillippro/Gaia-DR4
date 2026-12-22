# GJCC 0.6 · 多峰排序与周期可靠性

这个目录从上一级的 0.5 和 0.4 管线读取模型。请在包含 `multi/`、`hybrid/`、`v06/` 的项目根目录执行命令。仅在可信来源加载 joblib 文件。使用 Linux、Python 3.12、C++17 和支持 fork 的运行环境，保留 Python 断言。依赖版本见 [requirements-physical.txt](../requirements-physical.txt)。

## 只用公开仓库即可做的工作

```bash
python -B v06/test_eval6.py
python -BS v06/histdiag/verify_hist.py
python -B v06/compact.py
python -B v06/example6.py
python -B v06/observed6.py --data example/SB.json.gz --out run/example6.csv --jobs 2
```

- 旧难例的[数值干预与分组](histdiag/README.md)和[逐级回放](history/historic.csv)可直接核查。前两条命令验证评估口径和 0.5 版旧样本统计。压缩的 CSV 用 gzip 解码，始终将 `source_id` 读为 64 位整数或十进制字符串，`region` 按文本解析。
- 第三条命令读取 [counts/](counts/) 的 12 个分区。每条记录的 `source_id,trial` 是主键，`*_rank` 是全体分数从小到大的整数序号，同分保留相同序号，数值越大分数越高。`*_hit` 取 2 表示误差小于 1%，1 表示至少 1% 但小于 5%，0 表示其余情况，含负例。命中标志本身不要求检出。先由原版误报数重新求两个分数的界线，再分别计算全局、分背景和固定门槛的分组结果，复核 A/B/C 级。该格式不含连续周期及分数，能复核计数，不能自行改成 3% 容差。
- 最后两条命令从真实过境数据推断。首次运行需编译本地 C++。输入沿用 [0.4 说明](../hybrid/README.md)的 SB.json.gz。拒绝样本另存为 `*_skipped.csv`。相同输入、同一模型经不同数学库复拟合仍可能有细小数值差异。
- 报告可用 `python -BS v06/report/build.py` 和 `python -B v06/report/wp.py run/summary.pdf` 排版。请先建立 run 目录并安装 Pango、Noto Sans CJK SC。报告文字针对本次实验，换数据后应重新审核解释与内嵌数值。

## 解释输出

| 文件或字段 | 解释 |
|---|---|
| `v6`、`v6_deploy` | 检出分数及旧校准区冻结门槛判定。不能当作后验概率 |
| `v6_period`、`v6_p2` 到 `v6_p5` | 首选与顺次去重的备选周期，单位为天。N 级的候选只供数值检查 |
| `multi`、`v6_origin` | 是否增搜 12 个起点及获胜通道。未触发时沿用旧首选 |
| `p_*`、`r_*`、`v6_r_*` | 各分支的周期、旧版分数与新版分数。负分占位表示未参与排序。实测输出中 `primary_origin` 指 0.5 首选 |
| `v6_raw`、`margin` | 获胜候选原始分，与周期偏离首选至少 5% 的最强竞争分之差。没有竞争解时用零作参照 |
| `reliability`、`grade` | 冻结门槛入选条件下，首选周期相对误差小于 5% 的校准频率。A ≥ 0.95，B 为 [0.70,0.95)，C 低于 0.70，N 未入选。实测表将 N 级可靠性留空 |
| `oo`、`oo_period` | gaiamock 1.1.0 原版入表标志及返回周期。部分未入表的拟合亦有候选周期 |
| [主表](results/summary.csv) | matched 对齐全局测试误报，within 在各噪声背景内部对齐，deploy 冻结门槛。correct 和 correct1 同时要求检出及误差小于 5% 和 1%。分母均为该组的全部注入数 |
| [区间](results/intervals.csv) | 分层单位是天区或宿主，重抽 2,000 次。matched 每次重新对齐误报。各差值为比例差，乘 100 转换为百分点 |
| [排序与检出分解](results/attribution.csv) | old_new 固定旧检出、换新周期。new_old 则相反。两种替换次序的边际贡献取平均，属于统计分解 |
| [可靠性](results/grades.csv) | 0.5 原始分、0.5 另行保序校准分、0.6 原始与校准分并列，误入的对照算作不正确。校准针对本实验的质量、周期和正负样本分布 |
| [联合变化](results/changes.csv) | 逐行比较正确周期得失。gained 和 lost 包括检出判定变化 |
| [排名路径](results/rankpath.csv) | first 只看首选，correct 同时要求入选。three_missed 固定 0.4 在测试对照等误报下检出且原三路失手，three_covered 再要求新增候选中有正确解 |

## 完整 0.6 实验档案

`GJCC06_benchmark.zip` 和 `GJCC06_predictions.zip` 在同一空目录解压，进入 gjcc06。主包包含新天区过境、输入参数、原版逐条输出、历史校准输入、模型、代码、图表及结果。第二包含 200 万行原始预测。两包均保留原始锁文件。公开仓库使用仅核验推断依赖的锁文件，原始锁的副本是 `v06/full_lock.json`、`full/multi/lock.json` 和 `full/hybrid/lock.json`。两种目录应分开使用。

```bash
sha256sum --quiet -c SHA256SUMS_06.txt
sha256sum --quiet -c SHA256SUMS_predictions.txt
sha256sum --quiet -c v06/protocol.sha256
python -B v06/verify6.py --regenerate --sample 256 --seed 281231
```

独立检查过程见 [verify6_CN.md](verify6_CN.md)。若要重算连续周期和重抽区间，在工作副本中执行以下命令。它们会重写 results 下的相应文件。

```bash
python -B v06/measure.py
python -B v06/measure.py detail
python -B v06/explain6.py
python -B v06/explain6.py --historic
python -B v06/compact.py --write
python -B v06/observed6.py --jobs 4
```

## 从逐历元观测开始重跑

在主包的独立工作副本内进行。输入文件已包含在内。若需重取原始分片，按 [新天区说明](external/README.md) 操作。在本次重跑中无需再次拟合模型。先运行第一条，然后可在第二终端启动第二条。两条命令会按宿主和批次分别保存断点。不要混合不同运行产生的 `_native/`、`_blind/` 和已提交结果。并行调度会改变预测行顺序和文件摘要，比较数值应用整数键连接。

```bash
python -Bu v06/native6.py --jobs 9
python -Bu v06/stream.py --jobs 2
```

第一条生成 200 万行原版结果，第二条使用原版可观测量和两个混合模型生成预测。两者都结束后再执行上面的测量与复核。原版按 0.5 的设置运行，关闭可选 jackknife，不改变入表筛选。输入哈希、布局和模型锁防止误用不兼容缓存。数值失败按原版结果记未检出，并以同一向量重试确认。按已验证的档案重新评分比这一步快得多。

## 重训与旧区重放

训练专用的 0.5 开发数据、历史逐条拟合缓存不在以上两个 0.6 包内。需要时先解压原有 `GJCC_ML_Pilot.zip`、`GJCC_05_orbits.zip` 到独立工作区，按旧包说明恢复 multi 下的三批拟合数据。在原项目根目录加入完整 0.6 的 v06 子目录。先运行 `python -B v06/common.py development` 再运行 `python -B v06/rank.py`。后者重写模型、校准表与锁。历史重放还需分别执行 `python -B v06/common.py historic`、`python -B v06/common.py fresh` 和 `python -B v06/history.py`。这些步骤不会用于调节本次盲测评分。请保留原来已冻结的副本供比对。

观测来自 ESA Gaia 任务和 Gaia DPAC。详见 [Gaia 数据致谢](https://www.cosmos.esa.int/web/gaia-users/credits) 和 [gaiamock](https://github.com/kareemelbadry/gaiamock)。

## 补充诊断与实测队列

- `python -B v06/repeats.py` 从两个完整档案重做 [重复背景检查](results/repeat_sensitivity.csv)。4 颗星各有一对完全相同的实测残差对照，删除多余副本后所有主计数不变。正例没有重复。
- `python -B v06/field_summary.py` 汇总原始实测结果，输出 [107 颗待复核源](results/review_stars.csv)。两版共同入选且周期差至少 5% 的 70 颗星全部为 C 级。另有 30 颗仅被 0.6 选中、6 颗仅被 0.5 选中，1 颗只被原版选中。没有真实标签，不能把差集当作新确认的伴星。
- `python -B v06/review6.py --input run/example6.csv --out run/review.csv` 保留 0.5 冻结入选决定，另列 0.6 的周期、分歧标记与按旧名单条件校准的等级。运行前先按上文生成输入。附加字段均以 review_ 开头。用主包中的旧区校准表执行 `--freeze` 可重建这份额外的保序映射，`--check` 需要两个完整档案。该组合是揭盲后诊断，不替代正式三方比较。结果见 [review.csv](results/review.csv)。

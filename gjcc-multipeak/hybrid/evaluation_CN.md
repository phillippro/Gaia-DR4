# 独立盲测与配对区间

在项目根目录运行。程序只读取指定的盲测表，不训练模型，也不修改模型参数和部署门槛。

```bash
python -B hybrid/tests_eval.py
python -B hybrid/evaluation.py <盲测表.parquet> <结果目录>
```

在 Python 中调用 `evaluate(df, outdir)` 会写出同样的文件，并返回以 summary、intervals、overlap、decisions 为键的四个 DataFrame。

## 输入约定

每行对应一个试验，主键为 source_id、trial。source_id、trial、pair 要用精确整数或十进制整数字符串，region 建议用字符串保留开头的零。每颗宿主只属于一个天区和一个星等。每组 source_id、noise、pair 恰好含一个正例和一个无新增轨道对照。每组的 p_bin 和 m_bin 相同，仅用于配对分层。不要把同一对照对应的额外发光版本重复放入主表。

- positive 为布尔真值，P 为注入周期，单位为天。G、g_bin、p_bin、m_bin 为来自模拟设计的星等及分组。noise 是 synthetic 或 empirical。
- oo 为公开程序入表布尔决定。ml、hy 是 ML4 和新混合管线的有限连续分数，数值越高越优先。ml_deploy、hy_deploy 是在盲测前已独立确定的部署决定。未拟合出周期时仍保留该行和预先规定的分数。
- oo_period、ml_period、hy_period 为各自首选周期，单位为天。空缺、非正和非有限周期均不计作正确。必须在打分和冻结模型后才能把试验真值交给本脚本。天区、训练样本互斥和盲测冻结需在调用方核验。

## 三种口径与分母

summary.csv 中的 method 取 oo、ml、hy。主行筛选 group=all。负例总数为 n_neg，正例总数为 n_pos，统计权重按每条模拟序列相等。正负例分别统计。各行的概率是 0–1 比例，乘 100 得百分比。

| protocol | 用途 |
| --- | --- |
| matched | 保留原版决定。在全部盲测负例上给两套 ML 方法分别匹配原版的误报数。全局门槛统一用于各分组，各组内的实际误报数可不同。 |
| deploy | 保留独立校准的部署决定，在盲测中直接统计，不重配误报数。 |
| within | 每种噪声背景单独在本背景的负例上匹配原版误报数。用于诊断背景敏感性。 |

matched 和 within 需要评估集中的对照标签。它们比较同等经验误报率下的排序能力。真实部署时的外推性能应看 deploy。若部分原始恒星有未建模轨道，重采样对照的误报率不能解释为所有真实单星的误报率。

- fp 和 tp 分别是错误入选的对照数和检出的正例数。fpr=fp/n_neg，detection=tp/n_pos。
- 以绝对相对周期误差 |P_fit/P−1| 严格小于 5% 为正确。correct、recovery、purity_P 分别为检出且周期正确的数量、该数量除以 n_pos、该数量除以 tp。tp=0 时最后一项留空。correct1 和 recovery1 使用严格小于 1% 的容差。unfiltered_match 是仅看周期是否正确、未要求入选的数量。
- group 还包含 noise_背景、region_天区、g_bin_星等档、p_bin_周期档、m_bin_质量档、pm_周期档_质量档、gpm_星等档_周期档_质量档。无信号对照所属的周期与质量档只反映配对设计，各组的分母不可跨维度相加。
- 若原版误报 k 次，先取第 k+1 高的负例分数 cut，要求分数严格大于 cut。k=0 时高于最高负例才能通过。原版所有对照均过线时用负无穷作为门槛。若严格门槛导致少于 k 个误报，仅在边界同分者中按 source_id、trial 的固定 BLAKE2b 哈希值由小到大择取，直到负例误报数恰好等于 k。相同的规则同时施加于所有正例。n_neg_tied、n_neg_ties_kept 和 tie_hash 记录校准集合中同分的负例数、从中选入的负例数和首个未入选的边界哈希。未拆分时 tie_hash 留空。哈希参数见 evaluation.json，重新读入门槛时应保留双精度。

## 交并集和误差区间

- decisions.parquet 保留逐条主键和每种口径的入选决定。matched 与 deploy 另提供 5% 及 1% 正确周期的逐条布尔值。
- overlap.csv 按 protocol、group、metric 给出互斥的八种组合，oo、ml、hy 各取 0 或 1，n 为数量。detection 对应正例中各自是否检出，recovery 和 recovery1 对应正例中各自是否检出且周期正确，fpr 对应对照中各自是否误报。至少一个 1 对应并集，全部 1 对应三者交集。两法交集包含第三法也命中的记录。
- intervals.csv 对全局样本分别以 region、source_id 为 cluster 成对有放回重抽，每次抽取与原组数相同的组，重复 2,000 次。一个组的所有试验及所有方法共用相同的重复权重。matched 每轮以重抽的原版误报数及同轮对照重新定门槛。重复抽到同一边界行且需要拆同分时按副本序号排在行哈希之后，确保精确匹配该轮误报数。deploy 每轮保留预先冻结的入选决定。zero_budget_draws 表示原版零误报的重抽轮数。
- 通过 comparison 读取 hy、ml、oo 的率与 hy-oo、hy-ml、ml-oo 的配对差，estimate 为原始点估计，lo、median、hi 为重抽分布的 2.5%、50%、97.5% 分位数。差值乘 100 得百分点。天区少时区间离散，只有一个组时区间退化。零误报时不能由退化的 bootstrap 区间断言总体误报率为零。区间只反映当前模型和采样条件下的组间变化，未包含重新训练、重新观测、物理模型误差或多指标同时覆盖。

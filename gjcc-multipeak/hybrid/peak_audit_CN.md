# 盲测后的候选周期诊断

在 `blind.py reveal` 完成后，从项目根目录执行 `python -B hybrid/peak_audit.py`。脚本只读 predictions.parquet、external_features.parquet、external/native.parquet 和 results/decisions.parquet，按整数 source_id 和 trial 一对一关联，复核原版候选、混合首选峰、入选及 5% 判定。输出仅为 `hybrid/results/peak_audit.csv`，不会训练、调阈值或替换入选决定。

- protocol 为 matched（盲测全局等误报）或 deploy（独立校准后冻结）。subset 为 hy_selected（混合检出正例）、both_selected（混合与原版共同检出正例）、hy_only（仅混合检出正例）。另列 all_positive（所有正例）和 hy_not_selected（混合未检出的正例）。共同入选仅要求两法都检出，没有要求给出相同周期。
- score_bin 取三个候选的最高排序分数，区间为 [0,0.5)、[0.5,0.8)、[0.8,0.95)、[0.95,1]。all 为合计。缺失的原版候选以 −1 分排除。排序分数与混合检出分数是不同的量，分组不改变入选决定。
- 任一候选相对周期误差严格小于 5% 记为该候选正确。n_correct 为首选正确数，n_any 为至少一个可用候选正确数。n_misrank 为有正确候选但首选错误数，n_all_wrong 为所有可用候选都错的数量。三种互斥结果满足 n_correct + n_misrank + n_all_wrong = n。correct_rate 和 any_rate 均以本行 n 为分母。空分组的比例留空。三峰不要求彼此不同。
- 在 all_positive 行，前述两项比例仅描述未施加入选条件时的候选能力。实际恢复总数为 n_recovered。完整分解满足 n_recovered + n_selected_misrank + n_selected_all_wrong + n_missed = n。未入选但候选中有正确周期的数量为 n_missed_with_any。recovery_contribution 用 n_recovered 除以全部注入正例总数 n_positive。
- n_available_oo 只统计有有效原版候选的记录。n_chosen_raw、n_chosen_clean、n_chosen_oo 按最后选中的三种峰计数。若首选分数相同，沿用冻结模型的固定列顺序。

任何候选正确率只描述已有候选集合的上限，需要事后真值才知道哪一个正确。此表限于正例，不能解释为真实候选的纯度或新的独立验证性能。

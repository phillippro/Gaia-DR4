这里保存第一次在已用过的 0.4 诊断区打分之前的脚本与原指纹。诊断区第一次写出统计表后，发现 pandas.DataFrame.equals 会把值逐行相同的 int32 trial 与评估器规范化的 int64 trial 判断为不同。仅将 bench.py 与 diagnose.py 中这项汇总后检查改为 NumPy 对整型数组逐个数值比较。源号保持 int64。新表揭示之前更新 multi/protocol.sha256，保留原模型、门槛、评分规则、0.4 复盘的预测文件及其指纹。比较用的旧脚本存档不应单独运行。
复盘 CSV 中的 trial 也以 int64 解析，核验旧 4,590 个键时先将表内 trial 统一到 int64，再逐行核对源号、试验编号与 64 位十六进制向量指纹。

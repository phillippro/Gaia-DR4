# 用 OpenOrbit v2.4 公开代码复算同一组人工注入

0.3 已完成其余 197,952 条正式测试。新增部分在本次主机上的公开求解器合计耗用 10,560 CPU 秒，约 2.93 核时。归档的完整结果是 full_test.parquet，统计见 ../science/legacy_summary.csv。下文保留原先抽查 2,048 条测试和 640 条校准时的命令及估算。临时的全量 CSV 可用 continue_all.py 从头生成。新版本主结果不再依赖生产时间外推。

## 从逐条拟合结果快速核算

在本目录运行下列命令。第一条仅用 Python 标准库。第二条需安装主项目的 NumPy，逐源重建相同的模拟观测并核对 SHA-256。重算散列需使用相同的 NumPy、硬件及数学库实现，浮点末位差异也会造成散列不一致。

```bash
python -B replay.py
python -B replay.py --verify-y
```

`replay.py` 核对样本索引、初选通过者的必要条件、Rule A、绝对星等和最终目录决策。初选阶段的双精度拟合及扩展区重拟由公开代码决定，快速脚本不重新拟合。如果已经运行同批机器学习盲搜并保留缓存，可加 `--ml-cache ../benchmark/cache` 直接交叉核对观测散列、类别及周期。标准输出为可重定向的 CSV，拒绝原因写入标准错误。按类型及正负例汇总的行有重叠。默认 `period_ok` 要求有拟合且 |P_fit/P_inj − 1| < 0.05，包含未过目录筛选的拟合。 `accepted_period_ok` 还要求 `in_catalog=1`。分母列 `n` 为这组的全部注入，负例的周期恢复留空。可用 `--limit 0.01` 改变容差。

## 重跑盲搜

在 Linux 安装 `gaiamock==1.1.0` 及其依赖。原实验若存在 `../../refits/lib`，优先使用其中的同版本发行包。保持 `../benchmark/draws.py`、`../benchmark/layout.csv`、`../newtest/SB.json` 的相对位置。各进程的 BLAS 和 OpenMP 线程均设为 1。

```bash
python -B run.py --jobs 1 --m 8 --first 1 --last 1 --out smoke.csv
python -B run.py --jobs 3 --m 8 --out repeat.csv
python -B replay.py --fits repeat.csv --verify-y
```

`--first` 和 `--last` 指 layout 的数据行序号，从 1 起、两端均含。默认不覆盖结果，需续跑时在相同命令末加 `--resume`，已完成行会核对模拟观测散列。只可在版本、输入及生成方法均未改变时续跑。多进程完成顺序可变，比对请用 `source_id,trial`，以文本或完整 64 位整数读取标识。CPU 和墙钟计时也会变化。 `benchmark.py` 与 `benchmark.csv` 是计算耗时的独立预试验，不计入正式试验，使用另一组采样模板。

## 抽样与拟合边界

- `fits.csv` 每行一个序列。按 layout 指定的 Gaia 模板，对每种类型预先取 8 条。每源各类独立随机生成，未按可检出性或任何方法的得分筛选。若加大 `--m`，应明确记录并在统计时同步指定。
- `trial` 是该源 `draws.make(d)['Y']` 中从 0 起的行号。`kind` 为 0 纯噪声、1 仅扫描角谐波、2 纯轨道、3 轨道叠加扫描角谐波。`slot` 为类内从 0 起的行号。`period, ecc, snr` 仅供事后评价，分别为注入周期（天）、偏心率以及光心半长轴与单过境误差中位数之比。 `y_sha256` 是该行小端 float64 观测向量的 SHA-256。
- 实际求解器为 `gaiamock.dr4.fit_catalog_solution`。使用与 ML 相同的沿扫描观测，包含模板视差项，传入真实过境时间、扫描角、视差因子、过境 ID、正式误差、G、颜色和暂定视差偏差等。公开函数自行标定误差，未将已经乘过 k 的误差重复传入。光谱参数、注入参数和标签均未传入。模拟没有透视加速度项，所以不扣除该项。
- 公开代码执行模板测试、覆盖度及单星拟合预选、全周期盲搜、轨道拟合、异常点剪裁、协方差估计、必要时扩展区重拟、扫描角及备选周期检验、入表判定和长周期后验。 `run_jackknife=False` 省略入表后针对大质量函数的逐可见期复拟，只影响警示位，故本实验只评价 `in_catalog`，没有声称通过所有质量警示。模拟从已合并的过境数据开始，不涵盖 CCD 筛选及源表构建损失。
- `status` 是求解器状态，`reason` 汇总可能同时触发的拒绝条件。`boundary` 包括周期或偏心率碰边，`a0` 与 `parallax` 为显著性未过，`gof` 为拟合后约化卡方至少 2，`rule_A` 表示初筛通过后未过扫描角和备选周期规则。未开展的拟合或检验保留空值或 nan。 `period_days, eccentricity, a0_mas` 及其误差为拟合值，含未入表者。 `F2_gaiamock_binned` 使用每次过境等效 8 次 CCD 的近似，不能直接当作真实 Gaia NSS 的 F2。
- 该结果是已知注入在选定采样和噪声模型下的回收实验。它既不测量全天目录完备率，也不代表完整 Gaia NSS 生产软件。

## 扩展到全部注入

```bash
python -B run.py --jobs 3 --all
python -B replay.py --all
```

上述命令默认使用独立的 `fits_all.csv`。全部试验含校准区 2 万条、测试区 20 万条，每区正负例对半。若只跑测试区，可用 `python -B run.py --jobs 3 --all --first 21`，随后用 `python -B replay.py --all --partial`。这些是完整重跑的入口，随附的正式对照是预定抽样，不能将抽样统计直接说成全量实测。

## 真实 SB1 盲搜

`python -B real.py --out repeat96.csv` 在单进程中对原先抽取的 96 个真实 SB1 重跑同版程序。输入为完整的 `../newtest/SB.json`，顺序来自 `../newtest/selection.csv`。 real96.csv 以 `in_catalog` 表示本次按公开代码重跑是否入选，`period_days` 是盲搜拟合周期，未拟合则留空。历史目录中的非入选是原抽样条件，不能拿这组数据推断所有 SB1 的完备率。

`gaiamock/dr4/epochs.py` 中 `reduce_transit` 对各 CCD 相对固定参考点的 `centroid_pos_al` 加权平均。真实 `ast_obs` 已含视差与自行，按原值输入。脚本先做独立加权五参数拟合，核对所得视差及 gaia_source 视差是否相符。随后传入 `perspective_inputs` 和原始位置，求解器自行决定是否需透视加速度修正。真实样本启用默认的入表后检查 `run_jackknife='auto'`。仅在盲搜结束后用光谱周期评估恢复，`match5` 允许未入表解，`accepted_match5` 还要求通过目录选择。未入表的周期相近只可作为后续核查线索。

`python -B real_check.py` 直接读 real96.csv，在 1%、2%、5%、10% 四档相对误差下统计未筛选拟合与 SB1 的周期相符数。另将每个有效拟合周期与其余 95 个光谱周期逐一错配。 `expected_if_shuffled` 是禁止源与自身配对的随机置换下，96 条记录中相符数的期望值，即所有错配命中数除以 95。错配组合重复使用同一批源，并不相互独立。该参照只能检查谱期与轨道拟合周期之间的对应关系，不能用作全天误报率。

## 可选的原版全量扩展

已完成的配对测试是 64 个独立模板各 32 条，共 2,048 条。另有 640 条校准。若具备计算资源，可复用测试的全部 2,048 条，补齐余下 197,952 条，在每条测试观测上执行 OpenOrbit 公开版。此扩展尚未全部执行，报告没有把规则近似当作全量原版运行。以下命令从解压目录的根目录运行。

```bash
python -B openorbit/full_array.py
python -B openorbit/full_array.py --part 0 --stop-after 1
sbatch openorbit/array.sh
```

第一行检查所有分片。第二行测试一条，已完成的行将被复用。第三行适用于 Slurm，提交 256 个互斥任务，每个任务只用一个 CPU 核。脚本没有设置账户或分区，使用集群默认值。也可自行设置任务数组并对 0 至 255 的不同索引各执行一次 `python -B openorbit/full_array.py --part INDEX`。默认输入为 openorbit/fits.csv 和 benchmark/layout.csv。每个任务在 openorbit/parts 目录写独立文件，可以用同一个索引续算，中断产生的不完整末行应先检查。请勿并行执行重复索引。全部任务结束后，依次执行下列两行。

```bash
python -B openorbit/full_array.py --merge
python -B benchmark/compare.py --public-only --fits openorbit/full_test.csv
```

合并时强制验收 200,000 个不同的测试键，比较时逐个核对 SHA-256。结果另存于 benchmark/full_public_comparison.csv 和 benchmark/full_paired_public.csv。该入口扩展 OpenOrbit 公开程序，无法替代未公开的 Gaia NSS 生产流程。

## 旧主机的历史抽查成本

随附的 `summary.csv` 来自 `python -B replay.py`。校准区 640 条拟合耗用 424.418 CPU 秒，测试区 2,048 条耗用 1,756.891 CPU 秒。按两区各自均值线性估算，测试区 20 万条约需 47.66 核时，另加校准区 2 万条约需 3.68 核时。只计求解器耗时，不含导入、模拟生成、排队及读写。搜索区间、历元数、异常点剪裁、处理器类型和并发负载都会改变实际用时。

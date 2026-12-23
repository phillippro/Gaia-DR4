# 10,307 个 Hipparcos 交集源的视向速度和双线诊断

> GitHub 版的 `rv.parquet/` 是分片数据集，保留 `source_id, t, rv, err, inst, robust` 六列。双线检验、速度扫描和灵敏度使用已归算结果。以下原始下载和标记说明用于重建完整速度表，原始缓存、巡天访问表及分块查询响应需另备。重建请使用没有该分片目录的新副本。

## 数据与复核

按上级目录 `parent.csv` 中的 64 位 Gaia DR4 `source_id` 逐源查询。时间 `t` 是相对 J2017.5（JD 2457936.875）的儒略年。视向速度 `rv`、原始测量误差 `formal`、含附加误差的 `err` 均用 km/s。合并表 `rv.parquet` 保留有正式误差的合格观测，并用 `robust` 区分较严的质控。时序诊断取 robust 为真。联合程序对无严格速度的目标可保留合格层用于探索拟合，标记 rv_ok=false 并排除在通过样本之外。拟合时须为各仪器分别拟合零点。只有单次观测的仪器在消去零点后没有轨道形状约束。附加误差按平方和开方，属于本次分析的假设。仪器零点随时间变化、恒星活动和同夜相关性会使实际不确定度更大。

| 来源 | 仪器代码 | 附加误差 | 合格历元 | 严格质控历元 | 严格质控源数 |
|---|---|---:|---:|---:|---:|
| Gaia DR4 | G | 0.15 | 379,670 | 379,591 | 10,274 |
| APOGEE DR17 | AP1、APN、APS | 0.10 | 4,041 | 1,229 | 384 |
| LAMOST DR12 v2.0 | LRS | 3.00 | 1,019 | 972 | 688 |
| LAMOST DR12 v2.0 | MRS | 0.50 | 482 | 405 | 194 |
| 合计并按源去重 | | | 385,212 | 382,197 | 10,292 |

- Gaia 单线数据来自 [Gaia@AIP](https://gaia.aip.de/metadata/gaiadr4/rvs_epoch_parameters_single/)。13 个分块保留 383,263 条原始过境及相应查询，JSON 的摘要对应服务器返回字节流，本地 Parquet 已重压缩。合格条件为 `rv_validity_flag`、时间及速度有限，误差有限且为正。逐源比对旧表的有效历元数、首末时刻及平均误差，检查 `source_id,transit_id` 唯一性。114 个与上轮实取时序重叠的源共 5,087 条原始过境，10 列数值和标志完全一致。另对按编号排序的前 7,200 个目标中至少有 10 条有效过境的一组随机样本，直接经 ESA DataLink 核实 15 个源共 630 条过境（627 条有效）。与 AIP 在来源和过境编号、速度、误差、时间及五个标志列上均吻合。最大速度差 0.0000037 km/s，最大时间差低于 10⁻¹² 天。按 [ESA 单线表说明](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html) 的异常点编码，在严格层排除 `outlier_status` 为 1、4、5、6、9、11、13、15 的 79 条。原始时间为 BJD(TCB) − 2455197.5 天。双线与发射线警告另存，单线表中保留的速度也可能受谱线混合污染。
- 地面数据沿用前次匹配的 `apogee/visits.parquet` 和 `lamost/lamost_rv.parquet`，原归算使用目标子集 `raw_apogee.parquet` 和 `raw_lamost.parquet`。APOGEE 限无歧义匹配，保留每源每 MJD 测量误差最小的合格访次。原筛选为 S/N ≥10、0 < vrelerr < 2、|VHELIO| < 1500，2450000 < JD < 2460000，排除 STARFLAG 位 0、3、4、19、22。严格层另排除 [STARFLAG 第 20 或 21 位](https://www.sdss4.org/dr17/irspec/apogee-bitmasks/) 命中的 2,812 个访次。AP1、APN、APS 分别为 APO 1 m、APO 2.5 m 和 LCO 2.5 m。取 [VHELIO](https://www.sdss4.org/dr17/irspec/use-radial-velocities/) 及原始 JD。
- LAMOST 按来源、夜晚去重。原表 1,522 条中无正式误差的 21 条不参加计算。经 [DR12 v2.0 SQL](https://lamost.org/dr12/v2.0/sql) 按 obsid 重新取质量字段，逐条与 z × c 或 rv_br1 核对。LRS 要求 STAR，g、i 波段最高 S/N ≥10。MRS 要求最高波段 S/N ≥10、bad_b、bad_r、rv_br_flag 均为零，若蓝、红两臂均有有效误差，要求速度差 ≤5 倍合成误差。LRS 与 MRS 合成谱用观测日 MJD + 0.75 近似，单次 MRS 用 LMJM 转换值加 10 分钟近似。地面时标未做逐秒 TCB 归一，适用于年尺度比较，短周期警告只能作粗筛。
- `coverage.csv` 列出合格层及严格层的历元数、零点数、最早和最晚时刻，以及各仪器计数。15 个源严格层没有保留速度，另有 51 个源只剩单次仪器观测。10,241 个源有正的历元数减零点数。9,908 个源有至少 10 次观测且首末间隔至少 3 年。地面严格层有 1,093 个源，其中部分与 Gaia 重叠。

## 双线污染

`double.parquet` 为 [Gaia 双线表](https://gaia.aip.de/metadata/gaiadr4/rvs_epoch_parameters_double/) 中 688 个双分量均有有效记录的目标，共取回 15,792 条，其中 15,554 条两分量均有效。双线表只用于污染诊断，避免重复计入单线似然。保留两速度差在 10–500 km/s 之间、分量误差都低于 10 km/s 且速度绝对值低于 800 km/s 的分离良好历元。

`wilson.py` 逐历元允许主、次分量交换。令 m 为两速度均值，d 为速度差绝对值，按 0.01 步长扫描质量比 q = 0.10–1。对每个 q，在 m ± d(1−q)/[2(1+q)] 两个分支中选使系统速度一致性最佳的分支，同时拟合公共速度。先将两个分量误差都取较大者，与 1 km/s 误差底合成，再乘 √(1+q²)/(1+q) 得到系统速度误差。此法假设分量误差独立，混线和分量归属不确定会影响 q。

`wilson.csv` 中 438 个源至少有 8 个保留历元、至少 5 组相隔超过 4 天的观测且跨度超过 180 天。其中 373 个源排序后的高低两条速度曲线相对常数的 χ² 都超过 4(n−1)。再要求 q ≥0.90、χ²/(n−2) <2.5、相对 q ≤0.80 最优解的 Δχ² >16，得到 68 个 `twin_warn`。在 0.5、1、2 km/s 三个误差底同时通过的 `twin_stress` 有 32 个。两者属于速度对诊断，与恒星颜色亮度标志独立。双线可能来自内双星，这些量既不确定外轨道质量，也不构成完整轨道解。

## 时序诊断与可测性

`rvscan.csv` 逐源给出纯 RV 的常数、斜率、曲率和单谐波圆轨道拟合。每台仪器分别消去一个零点。至少 10 个历元、减去零点后至少 7 个独立维度且跨度 ≥2 年时，分 1 天–2.5 年、2.5–5 年和 5–50 年搜索频率。各段在网格最优点周围细化。C++ 网格最大值逐次通过 NumPy 直接最小二乘复核。短周期比长周期改善 χ² >25、比常数改善 >50 且 χ² 小于长周期的一半，记为 `short_warn`。长周期胜过另外两段、比直线改善 χ² >16、比常数改善 >25 且 χ²/(n−仪器数−3) <3，记为 `long_curve`。这些标签未校正频率搜索试验次数、偏心率、混叠和恒星活动，仅供审查，不能视为检出。纯 RV 诊断未使用天测或透视项。

`limits.parquet` 与 `limits_summary.csv` 用实际严格层的时刻、误差及 `phot/hosts.csv` 主星质量，计算圆轨道、侧视条件下的理想信号范数。将加权余弦和正弦投影到各仪器常数的正交补，或额外消去一条共同斜率，计算二阶 Gram 矩阵。最大、平均和最小特征值的平方根乘速度半振幅，分别得到最佳相位、均方根、最差相位信号范数。汇总列为达到阈值的源数。常数基线用 5，直线基线用 4。`clean_new` 指 clean_host 与 no_prior_known 同时为真。该试验没有模拟噪声、检测效率或联合轨道恢复概率。

`summary.csv` 按源汇总。10,307 个源中 9,940 个满足频率扫描条件，883 个有短周期警告，867 个有长周期圆轨道曲率。970 个 `clean_new` 源中相应数字为 961、14 和 16。对这 970 个源注入 5 倍木星质量的圆轨道信号，在 5、10、20 和 50 年四个网格点，即便选取最佳相位，四组均无一源达到常数基线的理想信号范数 5。13 倍木星质量时相应为 28、6、0、0，30 倍木星质量时为 418、242、12、0。天测约束、偏心率、主星质量误差、亮伴星和真实噪声都可能改变结论。

## 复算

在本目录运行。依赖 Python 3、NumPy、pandas、PyArrow、SciPy、requests、C++17。运行在线 LAMOST 查询还需 DuckDB。在上级目录保留 `parent.csv` 与 `phot/hosts.csv`。若不含 `gaia/` 或 `double.parquet` 缓存，先执行查询两步。缓存已经存在时可离线复算。

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python fetch.py
python fetch_sb2.py
python ground.py
python assemble.py
python wilson.py
python rv_limits.py
g++ -O3 -std=c++17 -shared -fPIC period.cpp -o period.so
python rvscan.py
python summary.py
```

`python check_esa.py` 核查 ESA 缓存，移走 esa_probe.csv 后可在线重查。`python get_lam.py` 可在线重查 LAMOST 质量表。`python audit.py` 另需上次分析的 `../prevcode/rv/` 五批时序。各来源使用时请遵循 ESA/Gaia、DPAC、Gaia@AIP、SDSS 和 LAMOST 署名与引用要求。

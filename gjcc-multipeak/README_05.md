# GJCC 0.5 · 多峰开普勒伴星搜寻

[中文报告（18 页）](archive05/GJCC_ML_Pilot_CN.pdf) · [算法与数据字典](multi/README.md) · [五天区主表](multi/results/summary.csv) · [配对区间](multi/results/intervals.csv) · [4,590 次旧失败逐条记录](multi/retrospective.csv.gz)

本目录提供可独立运行的天测伴星搜寻管线、冻结模型和离线验证数据。新版从 0.4 的两路开普勒解和原版 OpenOrbit 候选出发，对疑似信号增加 12 个起点，比较半周期、倍周期、年和频与差频、长周期、其它独立峰以及原峰再拟合。每个起点均采用中低偏心率和高偏心率两条优化路径。候选排序与检出评分分别训练。原版是否入表不作为特征，两个混合版本都需要运行原版求解器。

## 主要结果

在 5 个新天区，以 3,478 颗 G<16 恒星的真实观测时刻、扫描几何和误差为基础，将 50,000 套暗伴星轨道各注入受控噪声和实测残差重采样背景，产生 100,000 次注入和 100,000 个配对对照。沿用原版入表规则，两版模型在测试对照上对齐同一误报数。

| 方法 | 误报 / 对照 | 伴星检出率 | 检出且周期误差 <5% | 检出且周期误差 <1% |
| --- | ---: | ---: | ---: | ---: |
| GJCC 0.5 | 12 / 100,000 | 41.698% | 32.015% | 23.219% |
| GJCC 0.4 | 12 / 100,000 | 40.817% | 31.688% | 23.061% |
| 原版 OpenOrbit | 12 / 100,000 | 27.340% | 23.864% | 18.375% |

上述三列率的分母都是全部注入。0.5 相对 0.4 新增 1,042 个正确周期，同时损失 715 个，净增 327 个。按天区配对重抽的恢复率增益 95% 区间为 +0.13 至 +0.71 个百分点，按宿主重抽为 −0.19 至 +0.68 个百分点。原版有 11 次误报集中在同一天区。直接用独立校准区冻结的门槛，三法依次误报 24、27、12 次。实际部署请用冻结模型，避免套用测试区门槛。均衡分层模拟不能直接给出全天星表纯度。

在原 0.4 的 4,590 次旧失败中，候选覆盖 1,617 次、去重前三命中 1,052 次、首选正确且入选 259 次。将容差收紧到 1% 时只恢复 53 次。旧区只作回顾性诊断。另见[起点对照](multi/results/choices.csv)、[高偏心率初值检验](multi/results/e_sensitivity.csv)、[误报门槛的敏感性](multi/results/stability.csv)、[未注入实测评分](multi/observed.csv.gz)和[周期发生变化的 110 颗星](multi/nsscheck/changed110.csv)。实测候选仍需外部验证。

## 离线复验

从总仓库进入本目录。建议 Linux、Python 3.12、C++17 编译器、支持 fork 的系统，以及 [gaiamock](https://github.com/kareemelbadry/gaiamock) 的编译依赖。只加载可信来源的 joblib 模型。避免使用 Python 的 -O 模式。

```bash
cd gjcc-multipeak
sha256sum -c --quiet PUBLIC_SHA256SUMS.txt
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-physical.txt
python -B example/check.py
python -B recheck.py
python -B multi/test_refine.py
python -B multi/test_eval5.py
```

- example/check.py 运行四颗真实 Gaia 恒星，复查原版及两版模型的分数、周期与决定。首次运行自动编译本地 C++ 代码，需目录可写。
- recheck.py 合并 [evaluation/](evaluation/) 中五份 Parquet，直接从 20 万行冻结分数、首选周期和注入真值复算全局与分组统计，以及两组各 2,000 次重抽的区间。它还逐条检查旧失败名单、候选和正式恢复数。此过程不需要训练文件。
- 读取 CSV 时将 source_id 解析为 int64 或十进制文本，将 region 解析为字符串。source_id 与 trial 构成试验主键。
- 从汇总表重新排版报告需要 Pango 和 Noto Sans CJK SC。运行 `python -S multi/report/build.py` 和 `python multi/report/wp.py run.pdf`。文字解读针对本次冻结实验。

## 在其他目标上运行

```bash
python -B multi/observed.py --jobs 2 --data example/SB.json.gz --out run/candidates.csv
```

用同一格式的过境文件替换示例即可。字段与单位见[输入说明](hybrid/README.md)，天测拟合见[精化器说明](multi/refine_CN.md)。输出包含 0.4 和 0.5 版冻结判定、原版决定、各候选周期和打分。当前验证范围是 G<16、至少 30 次合格过境、跨度至少 1 年。

## 公开版本与完整工作包

本目录包括模型、推断代码、新版训练与评估代码、分区与下载脚本、实测示例、完整主指标的精简逐行输入及分层结果。用于推断的两份 lock.json 只核验运行时依赖，非推断文件的散列另存于 excluded_for_inference。未改动的两份锁文件和揭盲前协议在 [full/](full/)，完整工作包的离线命令见 [full/README.md](full/README.md)。实验数据来源、镜像文件和 ESA 核查方式见[观测说明](multi/external/README.md)。

完整工作包 GJCC_ML_Pilot.zip 和可选缓存 GJCC_05_orbits.zip 另行归档，未加入 Git 历史。全量训练、逐条重跑原版及重拟合全部轨道需要完整工作包中的旧版开发样本和逐历元数据。请在独立目录解压主包和缓存，保留包内原始清单。不要把公开推断清单覆盖到完整包中。两份压缩包的 SHA-256 记录在 [ARCHIVES.txt](ARCHIVES.txt)。

数据来自 ESA Gaia 与 DPAC。使用观测请遵守 [Gaia 致谢要求](https://www.cosmos.esa.int/web/gaia-users/credits)。原版比较采用 gaiamock 1.1.0 中 OpenOrbit 公开实现，只关闭入表后的 jackknife 诊断。

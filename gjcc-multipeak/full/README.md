# GJCC 0.5 | Gaia DR4 多峰开普勒伴星搜寻

2026-12-22。配套中文报告为 GJCC_ML_Pilot_CN.pdf。当前入口在 `multi/`。0.4 的说明和报告保留在 `README_v04.md`、`archive/GJCC_ML_Pilot_CN_v04.pdf`，其代码及历史数据仍供本版使用。

## 结论与边界

- 在原 0.4 的测试天区，以全体对照重新对齐误报后，锁定的 4,590 次失败中，新版有 1,617 次候选命中，1,052 次位于去重后的前三，259 次首选且入选。最后一项才是 5% 周期容差下的正式恢复数。1% 容差下为 53 次。原始输入键、逐条真值、15 路周期、打分与命中标记分别见 `multi/cases4590.csv` 和 `multi/retrospective.csv`。
- 新测试使用独立天空区域 101、3223、5002、831 和 A12033 的 3,478 颗 G<16 母星。50,000 套暗伴星轨道各置于受控噪声与实测残差重采样背景，共有 100,000 次注入及 100,000 个配对对照。采用真实过境几何和宿主参数。10 万次注入共用宿主和轨道构型，按宿主或天区配对重抽。

| 口径 | 方法 | 误报 | 检出数 | 检出率 | 周期正确数 | 恢复率 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| matched | 原版 OpenOrbit | 12 | 27,340 | 27.340% | 23,864 | 23.864% |
| matched | 0.4 | 12 | 40,817 | 40.817% | 31,688 | 31.688% |
| matched | 0.5 | 12 | 41,698 | 41.698% | 32,015 | 32.015% |
| deploy | 原版 OpenOrbit | 12 | 27,340 | 27.340% | 23,864 | 23.864% |
| deploy | 0.4 | 27 | 43,738 | 43.738% | 32,973 | 32.973% |
| deploy | 0.5 | 24 | 43,909 | 43.909% | 33,088 | 33.088% |

三法的检出及恢复以全部注入为分母。恢复要求入选且首选周期相对误差严格小于 5%。matched 依原版实际入表的对照数在同一盲测对照上分别调整两个模型分数门槛。deploy 使用独立校准区预先锁定的门槛。不要把测试对照上得到的门槛用于部署。模型使用了原版轨道特征，不依赖原版最终判决。结果衡量增加计算后的完整管线，不能推断全天伴星发生率、真实星表纯度或运行加速。

## 先复核归档

在 Linux 和 Python 3.12 环境中，使用 C++17 编译器及 [gaiamock 上游依赖](https://github.com/kareemelbadry/gaiamock)。多进程入口使用 fork。报告渲染另需 Pango 和 Noto Sans CJK SC 字体。以下命令在项目根目录运行。不要使用 python -O。仅加载来源可信的 joblib 文件。平台或 BLAS 变化可能引起浮点、序列化与哈希差异，需在副本中追查，不能跳过断言。

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-physical.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
sha256sum -c --quiet SHA256SUMS.txt
sha256sum -c --quiet multi/protocol.sha256
python -B multi/test_paths.py
python -B multi/test_refine.py --historical
python -B multi/test_eval5.py
python -B multi/verify5.py --regenerate
```

主包可直接重建 20 万个新区沿扫描向量、核对哈希和数值失败、检查旧失败名单及统计口径。初次生成本地动态库需要项目目录可写。核对通过后再用副本重算结果。脚本细节见 `multi/verify5_CN.md`。归档清单覆盖包内文件，主协议另固定评估前的关键文件。诊断区内修正整型比较的记录在 `multi/audit/`。

## 结果与输入

- `multi/README.md` 介绍多峰算法、触发与判决、输入输出。另见 `multi/refine_CN.md`、`multi/eval5_CN.md`、`multi/e_sensitivity_CN.md`。真实观测、抽区与 ESA 回执见 `multi/external/README.md`。
- `multi/external/native.parquet` 包含全部新注入、对照、输入向量指纹、公开原版拟合和决定。`multi/predictions.parquet` 是两代混合管线的冻结输出。`multi/results/decisions.parquet` 给出逐行检出与正确性。统一以 source_id、trial 为键，source_id 用 int64 或文本，region 用字符串，禁止经浮点数转换主键。
- `multi/results/summary.csv` 选择 group=all 与 protocol=matched 为主表。protocol=deploy 为冻结门槛，within 是各噪声背景内部另行对齐。95% 配对区间见 intervals.csv。完整分层、混叠、选峰对照及新增损失见同一目录。旧区表在 `multi/former/results/`。分组结果不会修改模型。
- `multi/observed.csv` 为 3,489 颗直接实测源的冻结预测，`multi/nsscheck/changed110.csv` 是两版共同入选但周期改变的目标。六张 NSS 表按源号交叉，见 `multi/nsscheck/README.md`。独立光谱解不足以确认这些变化。使用以下命令可对同格式实测文件运行推断。默认使用归档的五区输入。

```bash
python -B multi/observed.py --jobs 4 --data multi/external/field/SB.json.gz --out run/observed.csv
python -B multi/nsscheck/analyze.py
```

第二条默认复查归档 multi/observed.csv 的实测交叉表。换一批目标时需要重新准备对应的 NSS 回执。Gaia 观测来源为 ESA 与 DPAC，数据致谢与来源网址在外区说明和中文报告中。

## 从缓存复算评分

可选的 GJCC_05_orbits.zip 只含可重建的轨道中间量和特征、逐候选表及校验清单。解压到主包根目录，两个 multi 目录合并。下列命令会覆盖副本中的输出。第一项校验应在运行脚本前执行。

```bash
sha256sum -c --quiet SHA256_ORBITS.txt
for region_set in historic fresh
do
    python -B multi/bench.py "$region_set" predict
    python -B multi/bench.py "$region_set" reveal
    python -B multi/diagnose.py "$region_set"
    python -B multi/comparison.py "$region_set"
    python -B multi/window.py "$region_set"
    python -B multi/choices.py "$region_set"
    python -B multi/e_sensitivity.py "$region_set" --jobs 7
done
python -B multi/stability.py
python -B multi/verify5.py --regenerate
```

predict 保存打分及指纹，reveal 核验后才合并真值。window、choices、e_sensitivity、stability 为事后诊断。e_sensitivity.py 会实际重新拟合关闭高偏心率初值的对照，耗时比只读缓存更长。

## 从观测和原版拟合重建缓存

在未改动的主包副本中执行。仅重建中间量时使用随包原版 native.parquet 和冻结模型，无需网络。若要连原版一起重做，另在下列命令前执行 `python -B multi/external_trials.py --jobs 9`。其 _native 目录按恒星断点续跑，不能在配置或代码改变后复用。若需重训 0.5，执行 development 后、其余两组评分前再运行 `python -B multi/learn.py`。重训会替换模型和 lock.json，需要保留原清单和项目副本，先核对冻结模型是否复现。

```bash
python -B multi/historical.py
python -B multi/peaks.py development --jobs 8
python -B multi/peaks.py historic --jobs 8
python -B multi/base.py both --jobs 8
python -B multi/peaks.py fresh --jobs 8
```

再执行上节从 for 开始的命令复算评分。0.4 的更早处理和开发数据构建见 README_v04.md。报告用下列命令重建，默认读取原归档结构。统计表按 CSV 生成，本文和报告中针对这一批数据的文字与历史数字在新一批实验中须重新审阅。

```bash
python -S multi/report/build.py
python multi/report/wp.py GJCC_ML_Pilot_CN.pdf
```

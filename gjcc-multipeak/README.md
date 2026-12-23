# GJCC 0.6 · Gaia DR4 伴星搜寻与周期可靠性

[中文报告（22 页）](GJCC_ML_Pilot_CN.pdf) · [代码与复现步骤](v06/README.md) · [分组结果](v06/results/summary.csv) · [区间估计](v06/results/intervals.csv) · [实测复核名单](v06/results/review_stars.csv)

**0.6 多找到了伴星信号，精确周期目录仍应保留 0.5 的入选记录。** 新版在同一个多峰开普勒候选池上重排，用独立分类器选择伴星信号，并在旧校准区估计首选周期的可靠性。两版均调用原版 OpenOrbit 求解器。

## AI4Gaia · 34 个周期边界源的独立贝叶斯拟合

[中文逐源简报](ai4gaia/AI4Gaia_34_Refits_CN.pdf) · [分类及证据表](ai4gaia/refit34/targets.csv) · [复现代码与输入](ai4gaia/refit34/) · [完整后验摘要](ai4gaia/refit34/fits.csv)

在 10 天至 100 年范围内重新分析 2,858 次真实天测过境，结合 22 个目标的 698 个有效 RV 历元。两版 Hipparcos 星表均无对应源。优先补测 3675257498632709248 和 1956818887114347904。两者的天测弯曲与速度漂移在分组删除检验中都能保留，尚不能确定完整轨道。全部 34 个旧周期均受搜索边界影响。

**两颗稳健 RV 漂移源的物理拟合**　[中文报告第 5–11 页](ai4gaia/AI4Gaia_34_Refits_CN.pdf) · [模型与复验](ai4gaia/refit34/physical/) · [后验与灵敏度表](ai4gaia/refit34/physical/results/joint.csv)

将光心和主星径向速度投影到同一三维轨道后，3675257498632709248 的单暗伴星质量中位数为 0.43 个太阳质量（中央 68% 区间 0.33–0.58）。单长周期相对短轨加外伴星的证据比约 3.2∶1，仍无法排除双轨。1956818887114347904 在单暗伴星和较轻的主序伴星假设下分别为 1.06 和 0.80 个太阳质量，尚不能判断是否为致密天体。

## AI4Gaia · 科学目标与逐历元定标

[英文研究报告（37 页）](ai4gaia/AI4Gaia_Research_Report_EN.pdf) · [复验说明与代码](ai4gaia/) · [34 个周期触及搜索边界的源](ai4gaia/results/refit_34.csv) · [按距离分组的注入恢复](ai4gaia/results/distance.csv)

报告前八页介绍褐矮星沙漠与主星质量的关系、长周期伴星的漏检，以及近等质量双星如何模拟行星信号。第 21 页分析 5,810 颗宿主上的 50,662 次注入，说明不同距离的周期恢复率如何影响样本选择。第 27 页列出本次重拟合的 34 个源，第 30–37 页给出逐源结果。它们的 3,343.78 天首选周期恰好落在同一搜索边界上，不能据此认定存在伴星。

在本目录运行 `python -B ai4gaia/reproduce.py` 可用仓库已有数据复算四张表。运行 `python -B ai4gaia/check_calibration.py` 可核对定标汇总。逐历元定标模型的完整复验另需先导研究数据包，详见[运行说明](ai4gaia/README.md)。全天搜索仍是研究计划。

## 12 个新天区的配对盲测

6,221 颗 G<16 的 Gaia 宿主，50 万套暗伴星轨道，各自配以受控噪声和实测残差背景，共 100 万次注入与 100 万个同噪声对照。保留原版判定，在同一批对照上对齐两版模型的误报数。两项恢复率均以全部注入为分母，并要求已检出。

| 方法 | 每百万对照误报 | 检出率 | 周期误差 <5% | 周期误差 <1% |
|---|---:|---:|---:|---:|
| GJCC 0.6 | 211 | 39.5433% | 28.7919% | 20.0846% |
| GJCC 0.5 | 211 | 39.1647% | 28.8565% | 20.1981% |
| 原版 OpenOrbit | 211 | 23.7868% | 20.5550% | 15.5672% |

- 相对 0.5，检出率增加 0.3786 个百分点，按天区成对重抽的 95% 区间为 +0.155 至 +0.578。5% 恢复率变化为 −0.0646 个百分点，区间为 −0.213 至 +0.052。1% 恢复率变化为 −0.1135 个百分点，区间为 −0.205 至 −0.046。
- [旧难例回放](v06/histdiag/README.md)发现许多候选依赖频率窗口。对得分最高的正确候选再优化，只放开局部频率窗后仍命中的次数由 1,585 减至 224。固定的 1,617 次难例中，0.6 将 259 次首选正确提升到 306 次，通过门槛后为 305 次。
- [检出与排序的拆分](v06/results/attribution.csv)显示，固定 0.5 入选名单、换成 0.6 排序得到 289,264 个正确周期，净增 699 个。这是揭盲后的交叉比较，仍需独立验证。建议对长周期候选保留多个解，对精确周期目录单独校准。
- [门槛与校准](v06/results/grades.csv)采用独立的旧区校准，不保证相同误报。冻结门槛下 0.5、0.6 各有 267、302 次误报。0.6 的 A 级共 216,253 条，其中 215,169 条首选周期正确。该比例针对本实验的质量和噪声配额。
- [来源与选择](v06/external/README.md)说明真实观测几何、FLAME 主星质量、残差重采样和旧天区隔离。全量观测向量已重建，原版直接抽验 256 条及全部 21 条失败记录。4 对实测残差对照重复，去重后主计数未变。参见[核验记录](v06/audit.log)。

## 快速复算与实测

在 Linux 下进入本项目根目录，建议 Python 3.12 与 C++17。仅从可信来源加载 joblib 模型。完整依赖和命令见 [v06/README.md](v06/README.md)。

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-physical.txt
python -B v06/compact.py
python -BS v06/histdiag/verify_hist.py
python -B v06/example6.py
python -B v06/observed6.py --data example/SB.json.gz --out run/example6.csv --jobs 2
python -B v06/review6.py --input run/example6.csv --out run/review.csv
```

公开仓库的 `v06/counts/` 包含 200 万条精简记录，可在不重跑原版的情况下复算 954 行主表以及 A/B/C 级计数。文件核验命令为 `sha256sum --quiet -c PUBLIC_SHA256SUMS.txt`。完整的 GJCC06_benchmark.zip 和 GJCC06_predictions.zip 另行归档。第一包已含模型、代码、原版结果、观测和实测名单，第二包补齐每次试验的原始预测。请在同一空目录解压两个包，在 gjcc06 内运行核验命令。独立使用完整包时，文件校验清单为 SHA256SUMS_06.txt 与 SHA256SUMS_predictions.txt。

0.5 版的[算法与实验](multi/README.md)和 0.4 版的[输入说明](hybrid/README.md)保留在原目录。两个历史测试集只用于回放。上述比较没有重新运行 Gaia NSS 的官方筛选流程。

数据来自 ESA Gaia 任务与 Gaia DPAC。参见 [Gaia 数据致谢](https://www.cosmos.esa.int/web/gaia-users/credits) 和 [gaiamock](https://github.com/kareemelbadry/gaiamock)。

[0.5 版项目页](README_05.md) · [0.5 版中文报告](archive05/GJCC_ML_Pilot_CN.pdf)

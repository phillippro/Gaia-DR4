# HipDR4 五个优先目标的贝叶斯复核

[中文报告，第 8–16 页](../Gaia_DR4_Acceleration_CN.pdf) · [模型比较](tables/models.csv) · [逐次积分](tables/repeats.csv) · [后验样本](posterior) · [上级项目](../)

最新的 [HIP 62350 独立天测检验与 2027–2028 年速度模拟](hip62350/) 在报告第 1–7 页。下表保留此前含 ELODIE 的结果。

本次只复核 2026 年 12 月 23 日快照中列为优先观测的五颗星。[前期母样本](../results/priority_rv.csv)的候选筛选分数和最佳周期保留原值。五颗星均未在当时比对的 NSS 标准轨道表及 OpenOrbit 中匹配到轨道。现阶段没有可以确认的新冷巨行星或褐矮星。

| HIP | 主要结果 | 优先的独立检验 |
| --- | --- | --- |
| 62350 | 有标准星校准的单暗伴星后验为 7.58 [7.31, 8.07] 年、8.45 [7.51, 9.61] 倍木星质量。近等质量双星的 Δln Z 约 −9.1，双暗伴星约 −1.3 | 用同一光谱仪跨季测量，检查谱线活动与混光 |
| 46754 | 10.4 和 18.7 年两个窗口分别对应约 66 和 43 倍木星质量。证据对采样重复敏感 | 测量 RV 曲率，保留两个周期分支 |
| 72933 | 暗伴星和发光伴星的 Δln Z 绝对值不足 0.2，DR4 有 6 次解混速度 | 先检查高分辨率光谱的双线 |
| 89558 | 周期上限放宽到 500 年后，单暗伴星周期中位数约 76 年 | 延长速度基线，约束恒星质量分支 |
| 70253 | NIRC2 仅一个历元。若近邻造成加速度，发光伴星的质量中位数约 0.177 倍太阳质量 | 2027 年 2 月复拍。束缚发光伴星分支约 0.69″、178°，固定背景源约 1.98″、141° |

## 数据与独立检验

- [精密 RV](rvsearch/) 包括 9 条已发表速度、标定样本统计和新增 Keck HIRES 原始光谱清单。2004 年的 ELODIE 单点对 HIP 62350 尤其重要。7.33 年相对 5.81 年周期窗的 Δln Z 从标准星校准下的 5.25 降至独立零点下的 1.56。SOPHIE 单独的新增预测 ln B 为 −0.23。两个窗口均由原分析指定。
- [成像](imaging/) 包括五源检索、HIP 70253 的 Keck NIRC2 裁图和逐帧表、2MASS 固定背景检验。HIP 62350 的 OSIRIS 原始帧未提供可用的对比度约束。未归约的档案未作为非检出使用。
- [恒星与混光](stellar/) 包括亮度、近邻、质量映射、静止背景轨迹。亮度检验与轨道采用的光度信息相关，不能叠加计分。L′ 颜色推断与动力学质量存在差异。成像条件模型未将该颜色推断加入似然。
- [HIP 62350 天测](tables/hip62350_scans.csv) 按原行顺序记录归一化残差和逐点剔除重加权。最大影响点是索引 68、2019.969 年的 Gaia 过境。另以三次完整采样复核，删点后的周期 7.81 [7.41, 8.81] 年、质量 7.58 [6.62, 8.87] 倍木星质量。参见[参考架与噪声](tables/hip62350_robust.csv)及[轨道细节](tables/hip62350_detail.csv)。
- [速度预报](tables/RV_predictions.csv) 单位 m/s，相对 2027.25，已扣除透视漂移。2028.25 两周期窗分别预报 −60 和 +11 m/s。未加测量噪声。[相对位置](tables/conditional_positions.csv) 的角距、东西和南北偏量用 mas，方位角自北向东用度。优先读取 imagefit 组。

## 离线核查与完整复算

Linux、Python 3.12、GNU C++17 和上级 requirements.txt 中的软件版本。图表和报告需 Noto Sans CJK、Pango、WeasyPrint。联网重查归档另需 Astropy 和 requests。在 HipDR4 目录执行以下命令。

```bash
python -m pip install -r requirements.txt
python start.py
cd five
python verify.py
python figures.py
python report.py
```

报告写入 tmp/Gaia_DR4_Acceleration_CN.pdf，默认从上一级同名报告提取末尾 14 页，不会在原文件上递归追加。复算主模型时，可直接使用 input 中的五个压缩线性设计。要重新构造设计，从 HipDR4 开始执行下列命令。完整计算需要多核 CPU，在独立签出中运行以保留原始快照。

```bash
bash build.sh
python five/prepare.py
cd five
bash run.sh
```

run.sh 调用上级 joint.py 的步骤需要先编译上级 corbit 扩展。对各模型作 3 次退火序贯蒙特卡洛积分。已存在的采样缓存会跳过，变更模型、编译器或先验后请在干净的工作目录中运行。自适应重采样会放大机器精度差异，跨机器请比较分布与重复波动。父目录 report.py 仅重建历史 14 页，本目录的 report.py 重建 23 页，生成完整 30 页报告请参见 [hip62350](hip62350/)。

## 结果字段与证据解释

每个基础组合的三个种子等粒子数，先在线性空间平均证据。合并时每个粒子的权重与 exp(logZ_run) 成正比。请勿对合并后的 Parquet 简单求平均。下列示例只依赖已保存的数据。

```python
from posterior import get, weight, quant
a = get("calibrated", 62350, "single")
w = weight(a)
print(quant(a.P.values, w))
print(quant((1047.3486 * a.M1 * a.q).values, w))
```

- chains 用原有天测和速度。calibrated 对 62350 和 70253 加入档案速度，另三颗以 chains 为主。single 为 q 在 0.0003–0.1 的暗伴星，stellar 为 0.1–0.8 的发光伴星，twin 为 0.8–1，double 为两颗暗伴星。双伴星以层次开普勒近似并限制轨道不交叉，未做长期 N 体稳定性积分。
- windows 中 w0 和 w1 依次对应 HIP 62350 的 7.33 和 5.81 年，HIP 46754 的 10.39 和 18.82 年。半宽为自然对数周期 0.08。freewin 对 HIP 62350 的独立零点直接积分，优先于重加权的 windows_free。omit 对 HIP 62350 删去高影响过境后直接积分。
- extended 把周期上限扩到 500 年。imagefit 假定 HIP 70253 的点源是天测外伴星，用角距和方位角直接积分。mixed 加入内侧暗伴星。该假设未确认。附加的 image1 和 image2 后缀是 30 mas、3° 及双倍误差的条件重加权。极少数粒子承担大部分权重的结果只供诊断。
- chains_free、chains_sophie、chains_jitter、chains_cal 是原始粒子对不同历史速度处理的重加权。IS_N 是 1/sum(w²)，不能反映重采样祖先间的相关性。请对照 repeats 中的 families 与 logZ 离散程度。不同数据、先验范围或零点处理的绝对 logZ 不能直接比较。表中的 dlogZ 以同星同组最佳者为零，报告第 6 页以同星 single 为零。lnB_null 以无轨道线性模型为参照，含成像位置时留空。
- 粒子中 P 单位为年，M0、node、omega 为 J2017.5 基准下主星轨道的弧度，K 用 km/s，M1 用太阳质量，q 相对主星。inner_ 为内轨，q_in 是内侧质量比。parallax、eparallax 是轨道条件下线性视差的估计和 Student t 尺度，单位 mas。模型表中的 plx 仅汇总条件估计，第 3 页使用 diagnostics.py 积分条件分布后的视差。
- 汇总表中质量以木星质量、K 以 m/s、i 以度、a0 以 mas 表示。后缀 2、16、50、84、98 分别表示 2.5、16、50、84、97.5 百分位。p_planet、p_BD、p_star 对应 13、80 倍木星质量的操作性分界，在双伴星情形只描述外伴星，均以所选模型为条件。

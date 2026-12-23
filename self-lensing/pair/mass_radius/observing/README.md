# TIC 63082902 的紫外次食与天语联合观测

[中文报告](../../../study.pdf) · [两年观测日历](results/TIC63082902_Windows_2027_2028.csv) · [档案核验](archive/) · [HST 通带与计数率](instrument/) · [天语](tianyu/) · [上游轨道与能谱联合拟合](../)

Observing forecast dated 2026-12-23. We find no indexed HST or Swift/UVOT coverage. The five GALEX visits miss the predicted secondary eclipses. The joint forecast compares two families of atmosphere and orbit solutions. Its principal sensitivity is how much excess UV light disappears in eclipse. No scheduled HST observations or independent geometric radius measurement are implied.

## 读表与决策

- 档案中的 GALEX 5 次访问都有 FUV 和 NUV 曝光。两条 FUV 记录有热区标记。三组星历抽样均无重叠。[相位表](results/archive_phase.csv)中 dt50_h 为曝光中点减最近次食中心，正号表示食后。nearest_edge_h 是曝光与第一至第四接触区间的有符号间隔中位数。请按字符串读取观测 ID。
- [次食](results/back.csv) 用地心 UTC，[前合](results/front.csv) 用冷湖站心时刻，cst 为北京时间 UTC+8。日历按北京时间 2026-12-24 至 2028-12-23 两端含当日选取。btjd_tdb 为 BJD_TDB − 2457000，周期编号与上游 tc、occ 参考时刻相配。tc 和 occ 已含双星内部一阶光行时修正。对每行传播 t₀+nP 及其接触时刻。中值采用 native 解，中心 95% 时间区间取 native 和 inflated 两解的 2.5%–97.5% 外包络，并非两解等权混合。安全全食区间取两解中较晚的第二接触 97.5% 分位和较早的第三接触 2.5% 分位。未来极移、UTC 闰秒、未知周期变化和新星历需在执行前再核查。
- 对 HST，先查 2027-11-30 00:11 UTC 和 2027-12-10 07:20 UTC。优先级依据食中前后 3 小时地心日月距每半小时采样。除了 60.3° 太阳规避角，月距 20° 的复核标记及日距 90° 和月距 45° 的优选阈值均是本研究偏好。26 个 preferred 均需 [APT 核查](https://hst-docs.stsci.edu/hsp/hst-general-science-policies/reduced-gyro-mode-tips-and-resources)。SBC 要求全轨避开南大西洋异常区。还需核实全场亮源安全、导星、地球遮挡、姿态、开销和灵敏度。序列中心并非访问开始时刻。
- 天语的 full 和 pulse_only 共七晚有完整脉冲，其中 full 前后各约 45 分钟基线。后四晚为 2027-10-25、11-25、2028-04-06、12-10，以北京时间中心日期计。按每 5 分钟 407–553 ppm 的逐晚典型白噪声和 100 ppm 夜内红噪声、50 ppm 跨夜公共振幅误差，七晚指定半径的 3σ 功效约 41.5%。这些是模拟预算，未折算天气及设备可用率。

## 辐射假设和统计量

固定 0.91 与 1.54 个地球半径的检验沿用两种不同的辐射分解。HST 固定半径表先用两组后验各自的温度、消光和额外紫外分量重算表面重力与通量。单独的仪器表给出未加权汇总。为接近条件分布，hst.py 又对原始半径施加 0.018 个地球半径宽的高斯核，按累积权重系统重采样至 1200 行。两类原始行的权重有效数约 1136、194，不代表独立的 MCMC 样本数。单独的天语 fixedR 控制实验只替换遮挡半径，保留整组轨道及其稀释，不加核权重。联合 fixedR 采用相同的窄核权重乘以通过临边昏暗检验的每行联合概率。posterior 使用两套原始半径分布。以上均是后验预测，未把新模拟的光变重新当作实测资料。

| 任务 | 文件与解读 |
|---|---|
| 单次曝光模拟 | [hst_trials](results/hst_trials.csv) 使用两通带、两种半径处理、两个真模型、1 至 3 个轨道、6 组时序与残差假设，每格 20,000 次。框选 26 个优选日期，假定能得到所需连续轨道。序列偏移与星历抽样误差分开。三轨为 −96、0、96 分钟，两轨为 −109、−13 分钟，单轨 −58.5 分钟。食内和食外各至少两帧。坏帧或覆盖失败计入失败。sigma_depth 为保守的误差预算，emp_rms 为模拟测量误差的经验散布 |
| 单带判别力 | [hst_power](results/hst_power.csv) 取两方向较小功效，食深误差取两类中较大者。1% 残差是相对食外流量的逐轨独立加性偏移。[hst_precision](results/hst_precision.csv) 的 sigma95_3 和 sigma95_5 为使两方向功效均达到 95% 的最大食深标准差，以 0–1 份额存储。fixed_depth 忽略物理参数散布，co25 至 co100 代表额外光固定有 25% 至全部被遮挡 |
| 紫外光来源 | [origin](results/origin.csv) 把额外紫外光被遮的比例 η 设为 0、1 或两带共享的均匀随机量。后者采用 120 点求积。使用两种网格间距。两次不同时期的 [独立 η](results/stability.csv) 对每个波段分别解析积分，只保留同一行物理参数产生的相关性 |
| 联合设计 | [combined](results/combined.csv) 以 128 点积分同一个 η，假定不同次食之间稳定。对同一行同时计算双波段食深和地面振幅，再卷积独立测量噪声。两次三轨的食深标准差取 0.0165、0.0126。各波段的 6 轨表示两次三轨，误差按独立测量缩减。amp_step 为 40 或 24 ppm，两套紫外网格间距分别为 (0.010, 0.008) 和 (0.006, 0.005)。只在覆盖成功条件下比较，不含排程成功率 |
| 天语的额外检验 | [frames](tianyu/frames.csv) 检验 0.3 秒短曝光及吞吐率。[improve](tianyu/improve.csv) 保持两组成分各自均值，按 scale 缩减组内振幅散布。不同白噪声会改变入出食的权重，非单调时读取 intervals_p3 或 intervals_p5。缩小散布为假设情景 |

单带模拟取食深的一侧拒绝域。联合模拟用两种后验预测密度的似然比排序，将错误模型一侧累积概率限制在 Φ(−k) 以内，再计算另一模型落入拒绝区的概率。power3 和 power5 取相反方向中较低者。balanced_acc 是等先验最优分类的平均正确率。3σ、5σ 均为指定信号和模型尾部外推，不能据此声称已实证过百万分之一误报率，也不保证真实系统属于这两个模型之一。若两种通带之间的 η 改变，或光球谱形和红噪声有误，功效可显著降低。

## 复算

使用 Python 3.12。在此目录执行。第一组只检查仓库文件，无需下载原始观测或重新采样。后续步骤会重新生成相应 CSV。在其他日期或版本复算时，应保留原快照并检查上游数据差异。

~~~sh
python -m pip install -r ../requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python verify.py
~~~

~~~sh
python archive/archive.py
python crossmatch.py
python windows.py
python hst.py
python uv_origin.py
python stability.py
test -s ../lens/grid.bin || python ../lens/build.py
(cd tianyu && python simulate.py && python frames.py && python improve.py)
python combined.py
python calendar_cn.py
python verify.py
~~~

天语和联合模拟需要 C++17。重新生成图表和报告需 WeasyPrint、PyMuPDF、Noto Sans CJK、Noto Serif CJK，运行 python report_obs.py。也可用 --prior 指向此前的 25 或 26 页报告，用 --output 指定新文件。报告叙述以本次结果为准，更换参数后请对照检查。在线刷新档案见 [archive](archive/)，更新响应曲线见 [instrument](instrument/)。数据表所需的下载缓存未纳入仓库。

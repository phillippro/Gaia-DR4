# TIC 63082902 的 HST 紫外计数率

本目录把[联合轨道与辐射样本](../../results/)投影到 ACS/SBC F150LP 和 WFC3/UVIS2 F225W。两个相机分开计算，假定额外辐射源不随白矮星消失。下表对应将每个模型的所有样本强制到指定半径后的数值，未再按半径加权。使用窄半径窗口重新加权会略微改变数值。

| 半径与辐射假设 | F150LP 孔径计数率 | F150LP 全食深度 | F225W 孔径电子率 | F225W 全食深度 |
|---|---:|---:|---:|---:|
| 0.91 R⊕，额外近紫外 | 7.59 s⁻¹ | 73.6% [67.7%, 78.3%] | 221.9 s⁻¹ | 41.5% [37.1%, 46.8%] |
| 1.54 R⊕，两段均有额外源 | 7.27 s⁻¹ | 1.55% [0.83%, 2.96%] | 218.7 s⁻¹ | 9.74% [6.23%, 14.59%] |

这是宽带谱形假设下的计划估算，区间为对应模型样本的第 16 与 84 百分位。两组温度和额外辐射成分各不相同，食深差异不能单独证明半径差异。若两类模型中都允许任意共食发光区，还需分相位光谱或其他约束。

## 复算步骤

在本目录执行，环境沿用 [mass_radius](../../requirements.txt)。首条命令可离线运行，只依赖仓库内的结果。后续步骤用于重新下载通带与重算。先按[紫外档案说明](../../../uv3/README.md)准备 pair/uv3/raw，或者用 --uv 指定该缓存。需要其中的 GALEX.FUV.xml、GALEX.NUV.xml 与 CK04 的 ckm05、ckp00 两组 4000 至 4750 K 大气谱。

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python check.py
python fetch.py
python rates.py
python check.py
~~~

[下载脚本](fetch.py)获取 [SVO HST 通带](https://svo2.cab.inta-csic.es/theory/fps/)与 [STScI 角孔径、主光学系统和探测器表](https://ssb.stsci.edu/trds/comp/)，每个文件由 [SHA-256 表](inputs.sha256)核对。SVO 可能更新曲线，请检查差异后重新标定。脚本不调用 ETC，也不模拟 HST 在指定时刻的完整工作状态。

## 通量与通带

- 主星的 CK04 表面流量按 [Fe/H] = −0.081 混合，采用 CCM89 和 Rᵥ = 3.1，按主星温度、重力、消光插值。白矮星用[独立质量、半径的大气表](../../sed/README.md)在 GALEX 两段的预测流量锚定，带内斜率用相应温度的普朗克谱近似。没有逐线紫外光谱。未遮挡光源按 Fν 分段常数近似，基准分界为 1800 Å，额外源截于 3000 Å。两段分开归一，扣除较短波段对 GALEX NUV 的贡献，使用非负分量。这里的额外分量仅描述剩余紫外流量。其真实谱线分布、红端延伸和变光均未知。
- λ 在 1300–11000 Å 取 3 Å 步长，光子计数率为收集面积乘以 Fν T(λ)/(hλ) 的波长积分。面积取 45238.93 cm²。主带采用 SVO 的 stsynphot 响应。SVO 尾端截取之外用 STScI 光学组件乘积补齐，并按平坦 Fν 积分归一，两个独立响应的积分相差不到 5%。SBC 计数孔径半径取 0.30″，UVIS 取 0.15″，按波长依赖的包围能量修正。没有外推未来灵敏度变化。
- F150LP 对 1800 Å 以红的紫外有响应。0.91 R⊕ 情景的额外近紫外能贡献约 2.0 计数/秒，远大于波长超过 4000 Å 的光学红漏。因此 GALEX FUV 接近全食不保证 F150LP 接近全食。基准 F150LP 和 F225W 在 4000 Å 以红的估算计数份额分别约 0.26% 和 0.91%。SBC 红漏和时间依赖灵敏度仍应独立校准，见 [ACS 观测建议 XI](https://hst-docs.stsci.edu/acsoam/phase-ii-program-development-and-design-issues/xi-sbc-and-bright-object-checking-time-dependent-sensitivity-red-leak-long-term-error-in-sbc-throughput-and-in-published-magnitudes)。
- [谱形敏感性](sensitivity.csv)只移动额外源两段的分界，保持白矮星谱形处理不变。将分界取 1750、1800 或 1850 Å 时，小半径解的 F150LP 深度中位数依次为 63%、74% 和 83%。1750 Å 处两 GALEX 通带重叠，分段近似不能严格保持两带归一。此项展示系统变化幅度，不代表额外观测或纠正后的后验。

## 表格

[rates.csv](rates.csv) 给出所有通带和假设的分位数。五张压缩样本表沿用原后验顺序，index 从零开始。native、inflated、uvfree 使用原始抽样半径。fixed_native、fixed_inflated 仅把 R₂ 设为 0.91 或 1.54 R⊕ 并重算 GM₂/R₂² 和白矮星通量，其余参数保持不变。这种逐行替换不是固定半径下的新后验。每个通带的列含义如下。

| 后缀 | 含义 |
|---|---|
| global、total | 单个目标的无限孔径、指定孔径净源计数率。未含天空和暗电流 |
| WD、primary、extra | 孔径内白矮星、主星、额外辐射的计数率 |
| depth | 白矮星全被遮挡时的流量损失份额 |
| red3、red4 | 超过 3000、4000 Å 的计数份额 |
| depth_s-3、depth_s3 | 将额外源带内 Fν 改为与波长的 −3 或 +3 次方成比例时的深度 |

## 仪器与曝光边界

[噪声参考表](noise_reference.csv) 是两种独立的示例时间预算。以食外流量估计光子、暗电流及电子读出误差，假定局部背景由大面积测量，不含跨轨道漂移、系统误差和物理变光。表中的轨道精度基于每个轨道各帧独立且处于同一亮度水平，不等同于模型判别精度。

- [ACS §8.2](https://hst-docs.stsci.edu/acsihb/chapter-8-overheads-and-orbit-time-determination/8-2-acs-exposure-overheads) 给出每圈导星 6.5 分钟、首帧 84 秒、其余同配置帧 36 秒。15 帧各 120 秒的 SBC ACCUM 总计 46.3 分钟，少于 16 帧缓存容量，假定地球遮挡期间完成转储。没有另计抖动或平行观测。[ETC 背景表](https://etc.stsci.edu/etcstatic/users_guide/1_ref_9_background.html) 的 F150LP 高背景为每平方角秒每秒 0.1317 计数，已含暗电流，圆孔内约 0.037 s⁻¹。SBC 无读出噪声。按 [ACS §4.5](https://hst-docs.stsci.edu/acsihb/chapter-4-detector-performance/4-5-sbc-operations-and-limitations)，仅无南大西洋异常区穿越的轨道可用。多于两圈应评估 SBC-LODARK 与探测器增温。
- [WFC3 §10.2](https://hst-docs.stsci.edu/wfc3ihb/chapter-10-overheads-and-orbit-time-determinations/10-2-observatory-overheads)、[§10.3](https://hst-docs.stsci.edu/wfc3ihb/chapter-10-overheads-and-orbit-time-determinations/10-3-instrument-overheads) 的导星与全帧开销作为保守参考。假定 UVIS2-C512C-SUB 使转储落在地球遮挡段。8 帧各 150 秒、首帧 156 秒、其余 126 秒、每帧额外 12 秒预留闪光操作，合计 45.4 分钟。取约 45 个像素、读噪 3.2 电子、含补光背景 20 电子/像素，见 [HST Primer](https://hst-docs.stsci.edu/hsp/the-hubble-space-telescope-primer-for-cycle-35/hst-primer-scientific-instruments-acs-wfc3-and-fgs)。两台相机不能同时指向同一目标。
- [ACS §7.2](https://hst-docs.stsci.edu/acsihb/chapter-7-observing-techniques/7-2-sbc-bright-object-protection) 的规则区分可预报食双星与不规则变化源。后者更保守的局部和全场上限分别是 20 计数/秒/像素及 80,000 计数/秒。样本内单目标食外全孔径预测约 10–11 计数/秒，未模拟耀斑或全场最亮状态。此处没有完成亮源安全审查。实际申请需对目标和全视场按最亮状态用 ETC 与 APT 的 BOT 核查，并以 Orbit Planner 核实开销与相位调度。

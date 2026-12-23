# 独立高精度 RV 复核

> GitHub 版使用已归算的 9,360 个仪器夜和 `fast.csv` 的短期变速诊断。离线复算只读这两项输入。若需从原始逐次测量开始，请先按下文获取两张匹配表并运行 `python spectra/short.py`，再重算仪器夜。

母样本覆盖及主统计始终使用原有 Gaia、APOGEE、LAMOST 视向速度。为了检验遗漏亚恒星伴星的可能性，另查了两个有公开逐次速度的历史快照。使用 HIP 与非歧义 HD 编号的对应关系，只接受形如 HD 加数字的名称，不作模糊交叉。因此，附加样本不完整。

- Butler 等（2017）LCES Keck/HIRES，VizieR J/AJ/153/208/table1。Keck 速度采用原表，不是 Tal-Or 后处理的新版本。
- Trifonov 等（2020）HARPS RVBank，VizieR J/A+A/636/A74/rvbank。选 SERVAL 的 DRVmlcnzp，要求 Flag=0。
- 在 HipDR4 根目录运行 python spectra/hires.py、python spectra/match.py、python spectra/query_harps.py、python spectra/match_harps.py 可重取两个调查的交集。无需联网即可在主样本处理后执行 python spectra/rvtest.py。程序需 freeprof、darkprof 两个本地扩展。
- 使用有正式误差且误差小于 20 m/s 的观测，按 floor(BJD−0.25) 和设备作逆方差加权，时间取相同权重的均值。采用 BJD 近似年时标。假定这两组差分 RV 已消去透视漂移，在统一模型中抵消重复校正。按 BJD 2453232 和 2457168 近似拆分 HIRES 和 HARPS 改造前后零点。每夜附加 5 m/s 误差底，用 15 m/s 复算检验。时标近似及设备划分适用于长周期诊断，不适用于做米每秒以下行星的定量测量。
- 进入拟合需要至少 8 个仪器夜、至少 3 年基线和单个仪器至少 5 个夜晚。附加速度和原有 AL、IAD、RV 一起做相同的单开普勒优化，不把补充样本和主统计简单相加。extra_pass 要求联合、扰动、轮廓、重采样、振幅相容性和污染检验通过，并且误差底增至 15 m/s 后周期变化小于 15%。部分已知行星和多重系统的拟合残差明显偏大。颜色、主星及短周期警告沿用主分支。按源查看高精度残差和活动指标后才能主张新发现。

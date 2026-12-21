# Gaia DR4 + Euclid + HST + CSST
研究对象为 Gaia DR4 1440788221583803008 及同批 166 个目标。数据截止 2026-12-19。
## 历史资料核查
以 ESA Hubble Science Archive 的 ivoa.obscore.s_region 为准。cover.py 按 12 个源分批检索，搜索半径为 3 角秒加 28 年自行位移，原点 J2017.5。14 个批次的结果均只有表头。主目标另用 14.4 角秒半径复核（hst0）。nearbyhst.csv 为 0.15 度内的指向中心，control.csv 为在附近 ACS/WFC 指向处执行同样足迹检索的阳性对照。此结果不排除缺失足迹、专有数据或将来新曝光。运行 cover.py 时从上层 upload/targets.csv 读取，压缩包内已附该表。
## 预测实验
在 joint 目录用 OPENBLAS_NUM_THREADS=1 python forecast.py 重现。输入 joint10、joint、joint100 为上一轮两轨道拟合 posterior，外轨道投影系数的高斯先验标准差依次为 10、30、100 mas。参考模型 joint 采用 35 mas 的 Euclid 每坐标误差。forecast.csv 是扣除视差、相对于 J2017.5 切平面原点及名义自行 (-180,-153) mas/yr 的坐标分位数，单位 mas，不是绝对坐标。
precision.csv 对每个情景做 500 次预报实验。抽取已有后验轨道，加独立同方差的二维高斯噪声，排除用作真值的样本后用似然重新加权。lnP_sd_ratio 和 lnM_sd_ratio 为更新前后自然对数标准差之比（更新后除以更新前）的中位数，1 减该值是缩减比例。ESS 是权重有效样本量，未校正链自相关。ESS 低时须重新拟合，尤其是多个高精度历元。忽略参考架协方差、颜色依赖光心、视差因子误差和动力学相互作用。质量采用 0.30 太阳质量内系统与无光外伴星的假设。2005.5 为反事实 HST 历元，其余为未来观测设计，不代表 CSST 排期、覆盖或已达到的精度。未加入任何真实 HST 或 CSST 位置。
## 下一步
先对 Gaia 全部加速度源直接交叉匹配 HST 足迹，避免仅从 Euclid 样本出发。选取多历元、未饱和对象，按实测曝光时间重建 Gaia 参考星位置并排除目标，拟合各仪器的几何畸变和局部参考架。对明亮目标使用短曝光和经验 PSF 注入恢复。CSST 以实际巡天排期和探测器标定为准。
https://hst.esac.esa.int/tap-server/tap/sync
https://arxiv.org/abs/2609.09631
https://doi.org/10.3389/fspas.2022.1002876

# TIC 63082902 的白矮星半径与自透镜

[中文研究报告](../../study.pdf) · [联合后验](results/intervals.csv) · [独立性检验](results/lens_only.csv) · [像素与孔径同窗比较](activity/paired.csv) · [采样诊断](results/diagnostics.csv)

This analysis shares one orbit, parallax and two stellar surface models between Gaia DR4 along-scan astrometry, multi-instrument velocities, XP spectra, infrared and UV photometry, TESS secondary eclipses and lensing pulses. The white dwarf mass and radius are not tied by an evolutionary mass–radius relation. The strongest remaining assumption is the origin of the far ultraviolet light. The primary mass prior also matters.

在主星质量先验和远紫外归属给定的条件下，主解给出白矮星质量 1.097 [1.060, 1.132] 个太阳质量，半径 0.910 [0.862, 0.961] 个地球半径。去掉前合相后半径变为 0.924 [0.876, 0.975]。遮挡面积减小能解释部分增亮，额外的有限源修正只有约 −1 ppm。脉冲本身的引力强度和遮挡面积退化，不能独立同时精测两者。

后续分析见 [HST 和天语的两年观测计划](observing/) 与 [逐次合相日历](observing/results/TIC63082902_Windows_2027_2028.csv)。

## 从哪里开始

在本目录运行。建议 Python 3.12、NumPy 2、SciPy 1.13 或以上。联合拟合要求 g++ 支持 C++17。复算脚本会写回同名结果，建议在工作副本中执行。

~~~sh
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python check.py
python sed/check.py
python activity/verify.py
~~~

以上三步不需要下载、编译或采样。重新生成数值核、抽样和检验可运行下列命令。

~~~sh
python lens/build.py
python lens/validate.py
python joint.py --workers 6 --n 5200 --reps 2
python summarize.py
python profiles.py
python scan.py
python interpret.py
python check.py
~~~

[联合似然](joint.py)沿用 [双目标数据目录](../) 的逐历元天测、速度、像素提取光变、时间改正和线性参数边缘化，并直接使用仓库内的 [SED 网格](sed/)。原始恒星表面通量与波段响应可单独重建。运行单个模型时可使用 python joint.py joint --workers 2，随后使用 python summarize.py joint。生成完整模型比较需跑全套。同一随机种子在不同 CPU、数学库下不会逐点相同。

要重复原始 TESS 像素投影，按[活动核验说明](activity/)获得 pair/pix3/raw 下的切片。解压上一轮配套数据包亦可。以下步骤使用 5 个含有效事件的扇区，另一个切片不含可用合相。完整验证还包括 [SED 复算](sed/README.md) 和 [有限源独立积分](lens/README.md)。

~~~sh
python activity/bridge.py --finite
python activity/bridge.py --draws results/native.csv.gz --finite
python activity/bridge.py --draws results/forecast.csv.gz --finite
python activity/paired.py
python activity/controls.py
python activity/eclipse.py
python activity/spots.py
python activity/verify.py
~~~

重新生成报告需安装 Noto Sans CJK 和 Noto Serif CJK 字体、WeasyPrint 与 PyMuPDF。运行 python observing/report_obs.py 可重建含最新观测规划的 study.pdf，单独生成物理分析请使用 python report.py --output mass_radius.pdf。加入 --appendix 可以包含上轮的单星补充页。报告记录本次冻结结果，部分数字和解释是作者判读，改变假设或数据后请核对正文。

## 物理模型

- 77 次 Gaia 沿扫描方向天测、33 次 Gaia RVS、18 次 APOGEE 和 NEID 速度共用同一开普勒轨道，采用一阶光行时改正。对位置、自行、各仪器速度零点和倾角镜像分支边缘化。光心半长轴为 a1 − βG a。视差是同时进入轨道和绝对能谱的采样参数。RV 质量函数、倾角与主星质量决定动力学伴星质量。
- [表面辐射模型](sed/)使用 CK04 及 Montréal 表。先除去白矮星冷却序列给定的发光面积，再按自由质量与半径计算的重力插值。两个波段通量比共同乘以 1 ± 0.05 的标定因子，作用于白矮星与 K 星通量之比。XP 分箱与 IR、紫外使用单独协方差。主解允许正的 NUV 额外项，半高斯尺度 150 µJy。扩展解可再加入尺度 15 µJy 的 FUV 项。这些项不指定辐射机制。
- [有限源核](lens/)对两幅像各自积分并施加不透明圆盘遮挡。主星表面取二次临边昏暗，后合相以均匀白矮星和主星两圆重叠面积计算。短时间段内采用合相点处的恒速直线弦及固定视向间距。距盘心大于约 1.5 个半径的微小翼可忽略。逐曝光按 2 或 9 个子点积分，用 51 个子点复核。[积分误差](results/integration.csv)来自 300 条联合样本。
- [光变窗口](../transit.py)沿用分扇区的白噪声、50 分钟指数相关项和局部直线，合并相邻短曝光至约 10 分钟。八次前合相和十一次次食进入主拟合。历史九次事件像素差分只作独立于拟合程序的核验，和孔径数据共享曝光。噪声超参数由窗外估计后固定。
- 先验包括主星质量 0.65 ± 0.055 个太阳质量、温度 4403 ± 130 K、固定 [Fe/H] = −0.081、E(B−V) 均匀 0–0.054、临边系数 0.48 ± 0.10 与 0.16 ± 0.10。白矮星半径在 0.003–0.024 个太阳半径、温度一般在 7000–25000 K 均匀，受大气网格覆盖限制。每组两套集合采样，每套 52 个游走者各 5200 步，丢弃前半段，每 5 步存档。诊断中的 max_split_proxy 用分块均值相对方差检查漂移，不能替代完整收敛诊断。

## 模型及指标

| 标识 | 与主解的差异 |
|---|---|
| joint | 标准解，结果文件名为 native |
| forecast | 留出全部前合相，不使用增亮似然，保留后合相及其他数据 |
| flex | 解析边缘化一个与脉冲同形、尺度 700 ppm 的高斯额外峰值 |
| weak、weak0 | 主星质量在 0.38–1.20 太阳质量上均匀，后者同时留出前合相 |
| strict | 禁止额外紫外辐射 |
| noUV | 忽略紫外测量 |
| spot | 冷斑温度为其余表面的 85%，过盘弦无暗斑。投影面积半高斯尺度 0.18，截断在 0.55 |
| red | 窗外推得的红噪声振幅加倍 |
| geometry | 去掉紫外，光学 SED 中固定微弱伴星分量，食深自由，半径只影响遮挡几何 |
| uvfree | 两段紫外均允许额外源 |
| inflated | 在 uvfree 上施加文献半径先验 1.54 ± 0.07 个地球半径，最低温度放至 6000 K。只作压力测试 |

[分位数](results/intervals.csv)用每组 2400 个抽稀样本。joint 和 forecast 均提供 2400 行，其余模型公开每四行中的一行。每条样本共用同一轨道与大气，应按整行传播。P、T、tc 以日计，后两项分别为次食和前合相中心的 BTJD。R1、R2 以太阳半径计，R_earth 为同一 R2 的地球半径值。peak_phys 是双星系统的物理峰值，peak_fit 与 peak_sigma 是在该形状上的条件自由拟合值和误差，peak_draw 为其高斯抽样。后两项不等于新增的一次独立观测。模板投影 D、H 满足振幅缩放 s 的对数似然增益 sD − s²H/2。

[scan.py](scan.py)从未用前合相的 1200 条样本出发，一次只改放大质量或不透明半径，平均的是似然而非对数似然。R_block 与 M_lens 用线性均匀先验，不能同时视为两条独立测量。[成对检验](activity/paired.csv)在同样的时刻和扇区权重下计算 49 像素差分与 5 像素孔径值，并将真实错相背景和物理预测相加。30,000 次重采样重复使用控制窗口。尾部比例是给定目标、星历、测量方式和噪声假设下的条件结果。

参考 [Motherway et al.](https://arxiv.org/abs/2601.14378)、[Jimenez Alba](https://doi.org/10.5281/zenodo.25403884) 和 [Agol 2003](https://arxiv.org/abs/astro-ph/0303457)。请同时引用各子目录列出的档案和模型数据来源。

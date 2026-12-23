# 五颗优先源的成像档案与 HIP 70253 的单历元点源

成像资料检索截止本次运行日 2026-12-23。表中数字是查询返回行数。同一观测可能同时出现原始帧、归档产品及重复版本。空表不能排除未分辨伴星。

## 复现

在本目录使用 Python 3.12、requests、numpy、scipy、astropy、matplotlib。脚本读取上两级目录的 parent.csv 和 results/priority_rv.csv。建议每次重新检索使用新的空缓存目录，保留旧表以便比较。下列命令覆盖本目录同名产物。

```sh
python search.py --cache cache
python auxiliary.py cache
python checks.py cache
python keck.py cache
python background.py cache
python field_check.py cache
```

- search.py 把 Gaia J2017.5 位置按自行推回 J2000。ESO 原始帧中心需在东西和南北各 ±2′ 内，Keck NIRC、NIRC2、OSIRIS 中心需在 2′ 内。MAST 的 HST、HLA 和 JWST 按中心各 ±7′ 检索，ESA HST 和 CADC 按天区足迹与 18″ 圆相交检索。archive_log.csv 记录 35 次 TAP 查询的服务、ADQL、状态、行数和响应摘要。单次最多 500 条，达到上限记为 TRUNCATED，服务失败记为 ERROR，失败时行数留空。footprint 文件保留非空查询的元数据。MAST 仅保存最近的中心。
- HIP 62350 周边 MAST 的 282 行最近中心距目标约 310″，对应 SN 2006tf 附近观测。ESA HST 足迹查询未返回目标处覆盖。CADC 命中的是 CFHT 或 Subaru 宽场图像。Gemini 原生接口在 HIP 62350 试查时返回 HTTP 403 并要求登录，详见 auxiliary.csv。CADC 检索中已包含 GEMINI 和 GSA，无法保证覆盖 Gemini 的全部观测。
- checks.py 在 USNO 的 WDS 和 INT4 精确坐标条目中检索 30″ 范围，并通过 TIC 8.2 按 HIP 号核对 ExoFOP。INT4 对 HIP 70253 有 2001.4958 年 550 nm 散斑观测，记录为小于 0.03″，未给出各角距离的亮度差上限。该未分辨记录无法排除很暗或很红的邻源。其余四颗没有匹配的 INT4 记录。WDS 和 ExoFOP 未提供这五颗的额外成像约束。
- Keck 数据来自 [KOA](https://koa.ipac.caltech.edu/)。keck_frames.csv 含全部 13 帧的原始 KOA ID、项目号和文件 SHA-256。脚本只在本地缓存下载原始数据。Keck Observatory Archive 由 W. M. Keck Observatory 和 NASA Exoplanet Science Institute 共同运营，获 NASA 资助。

## HIP 62350

2008-05-15 的两帧 Keck OSIRIS Kn3 原始积分视场光谱分别为 OS.20080515.18882.fits、OS.20080515.18963.fits，项目 2008A_U062OL。每帧 30 秒，空间采样 20 mas。目标名 HD 111069 和指向吻合，两帧相对偏置约 0.4″。项目研究星系，观测头中有工程快照标识，可能用于校准。KOA 当日的 OSIRIS 归约产品表查无对应记录。本次没有取得适配的整流矩阵。原始探测器平面上的交错光谱无法直接量取天空分离度或对比度，未将这两帧作为成像排除条件。

## HIP 70253

Keck NIRC2 窄场 L′ 涡旋日冕仪观测来自 2022A_U187，时间为 2022-02-12 UT。只找到这一个历元。keck.py 依据各帧曝光、偏移和像素分布识别参考星像及热背景。

1. 短曝光 n0651 减去 n0650 作为离轴参考星像。以 27 秒的 n0652 热背景宽峰估计涡旋中心，零基像素坐标为 (285.76, 241.98)。n0653 至 n0655 三帧短曝光单列，统计只用 n0656 至 n0660 五帧各 27 秒的图像。
2. 背景相减后以二维圆高斯加倾斜平面拟合点源。方位角由各帧 FITS CD 矩阵计算，从北向东为正。采用 [Service et al. 2016](https://www2.keck.hawaii.edu/inst/nirc2/astrometry/service16_newDistortion.pdf) 的 9.971 mas/像素。测光孔径半径 5 像素，局部天空环为 10 至 14 像素。五帧均值为 747.7 mas、174.72°、ΔL′ = 5.23 mag，帧间样本标准差分别为 3.4 mas、0.89° 和 0.032 mag。源和参考星像的半高宽约 7.1 和 7.2 像素。nirc2_measurements.csv 保存每帧读数。
3. 未校正畸变、真实星心偏差或通量损失。背景峰位置未必等于逐帧恒星中心。场旋仅 1.24°，残余斑点和仪器伪影仍需排查。敏感性分析可假设 30 mas、3°、0.4 mag 的系统误差尺度，这些值未经外标定。不能把单帧峰值与局部拟合残差比当作检出显著性，也不能把五帧视为独立历元。
4. nirc2_noise.csv 给出中位叠图上每个半径最多 120 个相互重叠孔径的 5 × 1.4826 × MAD 对比度，排除点源周围 18 像素。约 748 mas 处为 7.42 mag。未校正通量损失、小样本统计或误报率，只用于粗估背景起伏。nirc2_preview.fits 为平滑后的探测器裁切图，nirc2.png 给出近似天球方向和标尺。定量测量使用原始各帧。

## 固定背景源检验

Gaia DR3、DR4 的 10.8″ 邻域和 2MASS PSC 的 19.8″ 邻域均只返回主星。background.py 按线性自行把主星推至 2022.117，加上 Keck 偏移。以该坐标不动为假设，在 1999-03-14 的 2MASS J、H、Ks 底片中对应主星旁约 6.095″。忽略视差和轨道位移，仅用于约角秒分辨率的旧图。通过 [IRSA](https://irsa.ipac.caltech.edu/) 获取的原图 URL 和摘要见 background.csv。相对于同半径且避开目标方位 ±35° 的中位数，三波段残差为 +0.28、+0.58、−0.23 倍稳健离散度，定义为 1.4826 × MAD。

field_check.py 取 5′ 内 3 颗 11 < Ks < 13、2MASS 质量标志 AAA 的实测星像，扣除局部天空，按星等缩放，双线性重采样后将模板中心信号加到原图已有残差上。若假设 Ks = 12，目标位置预期信号为 9.9 至 10.6 倍稳健离散度。在同半径另 19 个方位，Ks 分别为 12、12.5、13 时，57 次试验中响应超过 5 倍稳健离散度的次数为 57、48、8。试验共用模板与图像，角度间存在相关性，且只测已知坐标的单点响应，不能给出盲搜完备率或严格置信限。较亮、静止的背景星假设受到削弱。很红、较暗或有自行的背景源仍可能存在，物理关联需另一个高分辨率历元验证。

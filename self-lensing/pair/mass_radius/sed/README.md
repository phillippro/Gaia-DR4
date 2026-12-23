# TIC 63082902 的双星能谱与通量比

本目录为联合拟合提供两颗星在同一距离和同一消光下的绝对通量。白矮星的质量和半径是独立输入。由这两个量计算表面重力，再查大气表。没有把冷却轨道规定的质量半径关系当作先验。

## 使用与复现

在本目录运行以下命令。运行第一个检查只需 NumPy 和仓库中的 surface.npz，无需下载原始光谱。其余命令用于独立重建表格，依赖 NumPy 2、SciPy、pandas、Astropy、extinction 和 requests。运行前将上一轮 TIC_Pair_Epoch_Pixels.zip 解压至 pair 以取得 uv3/raw，也可按[上轮说明](../../uv3/README.md)下载。额外的 6 份低温 CK04 模型和 G 通带响应由 fetch_extra.py 补齐，文件指纹见 extra.sha256。

~~~bash
python check.py
python fetch_extra.py
sha256sum -c extra.sha256
python make_grid.py
python profiles.py
python check.py
~~~

两个重建程序均可用 --raw 指定已有的 uv3/raw。make_grid.py 在输出表格所在目录同时写入 photometry.csv 和模型表。profiles.py 对已经归档的次食深度进行单独的条件分析，只有 make_grid.py 生成的 surface.npz 参与主采样。

在上一级 mass_radius 目录可直接导入以下接口。温度用 K，半径与质量用太阳单位，距离用 pc。重力为 cgs 对数。返回值依次为不带归一化常数的对数似然、白矮星占双星 TESS 流量的比例、FUV 与 NUV 总流量密度（µJy）、白矮星 log g 和 G 波段白矮星流量比例。TESS 和 G 比例介于 0 与 1 之间，不包含背景星。

~~~python
from sed import evaluate

log_like, beta_t, fuv, nuv, logg2, beta_g = evaluate(
    4350, 0.65, 11557, 0.00856, 1.08, 0.03, 138.16,
    feh=-0.081, m1=0.65, nuv_extra=110., return_g=True
)
~~~

- uv 可取 both、fuv、nuv、none，指定纳入似然的紫外数据。nuv_extra 与 fuv_extra 是观测端附加流量密度，单位 µJy，表示额外辐射或大气模型偏差，来源未定。只在紫外通带起作用。
- spot_area 为可见投影中的斑点覆盖率，spot_ratio 为斑点与无斑区温度之比。默认分别为 0 和 0.85。斑点与光球共用重力和金属丰度，使用两个温度的大气光谱按面积相加。该近似忽略斑点位置、寿命和光谱线的磁活动。
- return_flux=True 时只返回主星与白矮星各自的绝对通量密度数组，不含额外紫外项，单位 µJy，顺序见 sed.names。此诊断接口不应用范围截断的似然，须在有效网格内使用。
- 网格覆盖主星温度 3500–6250 K、[M/H] −0.5 至 +0.2、log g 3.5–5.0，白矮星温度 6000–30000 K、log g 7.4–9.4，E(B−V) 0–0.060。斑点温度至少为 3500 K。主采样可采用更窄的范围。

## 输入、近似和误差模型

使用 [Gaia DR4 XP](../../uv3/63082902_xp.csv) 的 425–1000 nm 范围，转换为每 Hz 流量密度后按波长分成 9 个宽箱平均。2MASS J、H、Ks 和 AllWISE W1、W2 共五个波段使用各自 Vega 零点。GALEX 使用匹配距离 2″ 内、双通带无伪影标记的最深曝光（MJD 54490.33，1687 秒），FUV 和 NUV 分别为 19.616 和 200.544 µJy。不同测光数据并非同时取得，另外两个较短 GALEX 历元只用于[变光诊断](../../uv3/63082902_galex_constancy.csv)。

[观测表](photometry.csv)中的 diag_sigma_uJy 包含原有误差和单波段系统误差下限。XP 各箱采用箱内逐点误差的均值，加 3.5% 模型误差。红外加入 4%，FUV 加入 15%，NUV 加入 7.5%，均按方差相加。再加入两项完全相关的 2.5% 归一化不确定度，第一项覆盖全部光学和红外数据，第二项只覆盖 XP。最终对角误差见 full_sigma_uJy。以上为对模型和非同时测光的不确定度假设，并非 Gaia 官方协方差。TESS 和 G 只提供预测的通量比，避免与 XP 及光变重复计数。

主星使用 [CK04 大气](https://ssb.stsci.edu/trds/grid/ck04models/)，在温度、金属丰度与表面重力上插值各通带对数通量。紫外光球模型不含色球层。白矮星采用 [Montréal 序列](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) 的纯氢大气表，先以每个格点的 G M/g 除去发光面积因子，再按温度和新的 log g 插值得到单位面积通量，最后乘入自由半径与距离的平方比。光学区由 SDSS u、Pan-STARRS grizy 及 2MASS J 在对数波长与对数流量平面作保形三次插值，积分 [TESS.Red](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=TESS/TESS.Red)。白矮星的 G 星等使用序列的 G3 列，主星和消光计算用 [Gaia DR3 G 响应](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=GAIA/GAIA3.G) 近似 DR4。消光采用 CCM89，R_V = 3.1，以幂律延伸至中红外。白矮星 FUV 与 NUV 消光系数分别为 8.06 和 7.95，见 [Bianchi 等](https://doi.org/10.3847/1538-4365/aa7053)。消光在 E(B−V) 两端的通带对数通量间插值。宽带大气重建无法解析谱线，强磁场、金属污染、混合大气和非热辐射均可能产生系统偏差。

## 纯氦敏感性检验

[条件比较](profiles.csv)固定主星 0.65 和白矮星 1.07 个太阳质量、距离 138.16 pc、[M/H] −0.081。取主星 4403 ± 130 K 作为软约束，E(B−V) 为 0–0.054。上轮全食深度 3613 ± 234 ppm 加入 5% 通带误差。使用三个初值，分别留出 FUV、NUV 或次食，也比较全部数据。此处固定质量且没有前合相信息，结果只作大气敏感性检验。

以 FUV、次食与光学红外数据拟合，纯氢和纯氦模型分别预测 NUV 为 75.1 和 70.8 µJy，均低于实测 200.5 µJy。半径分别为 0.925 和 0.986 个地球半径，两种最优解的消光均触及上界。缺失的近紫外流量按 [GALEX NUV](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=GALEX/GALEX.NUV) 的等效宽度和枢轴波长估算，未改正消光的表观光度约为 1.25–1.29 × 10³⁰ erg/s。此量用矩形通带近似，未对超额成分的光谱形状建模。留出次食的纯氦解触及半径 3 个地球半径上界，不宜当作独立测量。

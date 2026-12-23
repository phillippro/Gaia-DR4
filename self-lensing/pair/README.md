# TIC 63082902 和 TIC 52869343 的自透镜检验

[中文报告](../study.pdf) · [合相预报](results/conjunctions.csv) · [参数表](results/posterior.csv) · [像素诊断](pix3/results/localization.csv) · [注入结果](pix3/results/physical.csv) · [首轮搜索](../survey/)

A 为 TIC 63082902，B 为 TIC 52869343。两颗星都已有公开星历。本项目核验已有信号，检出率和错相检验均以目标和参考星历已知为条件。A 的质量、反向食与紫外过量共同支持大质量白矮星，但脉冲振幅与简单模型存在张力。B 的局部解约为 1.25 个太阳质量，点透镜与白矮星的同轨道遮挡差约 28 ppm，近邻也未完全排除。没有确认中子星。

The joint likelihood uses Gaia DR4 along-scan transits, multi-instrument velocities and TESS aperture fluxes extracted from all 14 available TESSCut series. Only windows with usable baselines enter the time-domain likelihood. Pixel injections and difference images, held-out photometry, ultraviolet fluxes and spectral checks are separate diagnostics. Reported probabilities are conditional on local ephemerides and model assumptions.

## TIC 63082902 的质量和半径

[联合分析与代码](mass_radius/) · [分位数](mass_radius/results/intervals.csv) · [遮挡与引力强度检验](mass_radius/results/lens_only.csv) · [同窗比较](mass_radius/activity/paired.csv)

报告前八页更新了 TIC 63082902 的物理解释。主解质量为 1.097 个太阳质量，半径为 0.910 个地球半径，依赖主星质量和远紫外辐射的归属。仅用脉冲约束遮挡半径时，得到的是条件性上限。下文保留原双目标分析及其输入。

## 核对与复算

在本目录运行，建议使用 Python 3.12、C++17 的 g++、NumPy 2 和 SciPy 1.13 或更新版本。拟合会在临时目录编译数值核。运行脚本会更新对应的输出表，复核存档时建议在工作副本中操作。

~~~sh
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python check.py
(cd uv3 && python check_results.py)
~~~

仓库含拟合输入、分析代码、缩减的后验和结果。随报告提供的 TIC_Pair_Epoch_Pixels.zip 可在本目录解压，用于离线重放像素、光谱和后验分析。运行 sha256sum -c SHA256SUMS 可核对 151 项文件。ZIP 包含 14 个 7×7 TESSCut FITS、107 份光谱与档案输入及 30 个抽稀的采样文件。也可分别按[天测与速度](astrometry/ASTROMETRY.md)、[像素](pix3/README_zh.md)和[光谱与紫外](uv3/README.md)的指引从公开数据源重新取得输入。保留归档版本有助于避免处理版本和新增扇区的差异。

~~~sh
# 由既有的像素文件重新提取。无缓存时改用 --snapshot
(cd pix3 && python pixels.py --offline)
# 比较后如需以新提取结果重拟合，可复制到 inputs
# cp pix3/lightcurves/A.csv.gz pix3/lightcurves/B.csv.gz inputs/
python transit.py
# 如已解压两套采样，可跳过 fit.py
NWORK=6 python fit.py
python summarize.py
python prediction.py
python validate.py
python activity.py
python observe.py
python calendar_cn.py Tianyu_Conjunctions_2027.csv
python check.py
~~~

~~~sh
# 与已发布的 1,600 行后验子样本配套使用
(
  cd pix3
  python localization.py --null 30000 --trials 4096
  python null_diag.py
  python centroid_check.py
  python plot.py
  python physical.py ../results
  python post_centroid.py ../results
)
~~~

光谱部分在 uv3 运行，详见其说明。报告渲染需要 WeasyPrint、PyMuPDF 及 Noto Sans CJK 字体。运行 python pair_report.py --output archive.pdf 可生成旧版双目标报告，加入 --appendix 可附上首轮的单目标补充页。脚本还原 2026 年 12 月 23 日的分析，部分数值、解释和图注已固化，变更筛选或历元后请同步更新。

## 模型及表格

- A0 和 B0 只使用天测与速度。A1、B1 允许主脉冲振幅自由变化，用于合相预报。A 的锚点为反向食，B 的解限定在公开星历第 −133 和 +41 圈各 ±0.12 日的局部范围。光变解要求发生相应盘面穿越。不得把该几何条件作为独立探测证据。
- A2、B2 使用含遮挡的白矮星模型，B3 使用点透镜。A4 仅加入反向食来预测前合相。red 和 white 对应加倍和移除相关噪声，raw 省略视差暂定改正，jd 对照地面 RV 表中原时间。15 组模型各运行两套独立初值、48 个游走者和 4,800 步，丢弃前半段，存档间隔为 6 步。
- [数值诊断](results/diagnostics.csv)记录采样效率、过盘概率及适用的模型比较。[参数表](results/posterior.csv)列出 2.5%、16%、50%、84% 和 97.5% 分位数。posterior_*.csv.gz 的各列应按整行抽样。astrometry_check.csv 是轨道中位参数下的回代检查，af_prediction.csv 使用独立的 Gaia AF 测光检验。
- [合相表](results/conjunctions.csv)的时刻为 UTC+8，BTJD 为 BJD_TDB 减去 2457000。mid025 和 mid975 给出中心的 95% 区间。start、end 是进出脉冲分位数再加两侧各 45 分钟基线。high 与 low 分别给出严格和宽松条件下的实际几何交集。月距仅供评估背景。冷湖坐标为近似值，未计地形、机械限位、天气和望远镜状态。

## 参考资料

参考 [Motherway et al.](https://arxiv.org/abs/2601.14378)、[Jimenez Alba](https://doi.org/10.5281/zenodo.25403884) 与 [Agol 2003](https://doi.org/10.1086/376833)。数据来自 ESA Gaia/DPAC、MAST、TESS、GALEX、NEID、SDSS/APOGEE、LAMOST 等，使用数据时请同时引用相应原始档案与论文。各子目录提供数据出处、假设和质量控制说明。

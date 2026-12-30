# 两颗自透镜候选体的复核与观测窗口

[中文报告](Gaia_SL_Followup_CN.pdf) · [UTC 与北京时间排班表](Gaia_SL_Followup_2027_2029.csv) · [上一轮全样本](../)

## 2027 年联合注入恢复

[六台址网络与复算](network/) · [2027 逐站预留时段](network/Gaia_SL_Network_2027.csv) · [两目标 RV 建议时刻](network/rv_schedule.csv) · [逐夜恢复率及假警率](network/recovery.csv)

每颗星各补六次有效 RV，计入天气、红噪声、各站零点和中断。按物理峰值注入且已穿盘时，TIC 119830871 最多 15 个合相机会，固定优先级全季重复检出率 55.5%。TIC 52869343 五次为 23.8%，忽略遮挡为 26.3%。均未达到 90%。仅在南天每次可重复增亮 0.7% 的对照情景下，三夜足够。详见中文报告第 1–5 页。

## 前期档案和单站分析

2026 年 12 月 30 日。两颗目标均未确认中子星自透镜。下列观测均为预报，没有获得望远镜时间。表内几何概率不含天气、设备状态、实际指向限制或观测中断。请在执行前更新轨道、闰秒和地球自转参数。

## TIC 52869343

[ASAS-SN 两套测光复核](ground/)显示预期相位偏亮。共享曝光时结果相近，振幅约为点透镜预期的 9–12 倍。按同日基线做差时样本不足。应优先检查约 0.7% 的增亮是否会重复，并记录目标质心、比较星、背景、气团质量与像宽。

- [南半球三站](south/southern.csv)以五分钟网格选最短的高覆盖时段。南非 Sutherland 在 2027 年 1 月 21 日 20:11 至次日 02:11 UTC 覆盖完整脉冲与双侧各半小时的条件概率为 95.19%。[功效表](south/power.csv)中 p_positive_if_full 以达到该覆盖条件为前提。
- [NGTS](ngts/visibility.csv)、[SPECULOOS-S](chile/SPECULOOS-South.csv)与 [TRAPPIST-S](chile/TRAPPIST-South.csv)按合相中心前后各 7 小时、每两分钟取样，选平均覆盖时长比例最高的连续区间。首选目标高度 ≥30°、太阳高度 ≤−15°。2027 年 2 月 24 日多半看不到完整下降段。2028 年 2 月 8 日适合测形状，2029 年 1 月 22 日更适合测双侧基线。[北站低高度试算](chile/low_alt.csv)仅作敏感性分析，TIC 52869343 在两北站均达不到 30°。
- [NGTS 公开场表](ngts_archive/)未覆盖两星。未取得目标的 NGTS、TRAPPIST 或 SPECULOOS 实测光变。[DENIS](ngts/magnitudes.csv)的 I = 12.465 ± 0.030 等仅供曝光设计参考。
- 使用 [B1](../../pair/results/posterior_B1.csv.gz) 的 1,600 条联合轨道，已限定穿盘。每条轨道传播其周期、参考时刻、持续时间与临边昏暗参数。峰值中位数 871 ppm。固定 7,000 ppm 峰值的对照脉冲也有临边昏暗，不能和地面稀疏测光的箱形系数等同。未针对每个滤镜重拟合临边昏暗。
- [NGTS 单晚](ngts/power.csv)以单台分钟白噪声 7,500 ppm 除以台数平方根。另两站各单独扫描 1,500、2,500、4,000 ppm。全部叠加时标 45 分钟、幅度 300 或 600 ppm 的相关噪声，NGTS 同场多台共用该分量。实际噪声需先用同一星场非合相夜校准。每晚以一分钟积分的预测平均模板，去除一次或二次趋势，用已知高斯协方差计算固定模板的单侧 1% 假警率功效。p_positive 包括局部覆盖的检出。[多晚组合](ngts/combined.csv)假定不同夜噪声独立，保持同一轨道样本的时间相关性，按白化后模板范数加权。未模拟天气、混光及多重试探。不同台站的结果没有合并成独立证据。
- 仪器与站址参考 [NGTS](https://arxiv.org/abs/1710.11100)、[多镜观测](https://arxiv.org/abs/2004.07589)、[SPECULOOS 网络](https://arxiv.org/abs/2506.08814)、[SSO 测光](https://arxiv.org/abs/2005.02423)、[TRAPPIST-S](https://www.eso.org/public/teles-instr/lasilla/trappist/)、[La Silla 台区](https://www.eso.org/sci/facilities/lasilla/site/aboutls.html)及 [LCO](https://lco.global/observatory/sites/)。

## TIC 119830871

[存档检索及 GALEX 像素复核](archives/)未得到新的独立 RV。近紫外两访均以邻星为主。用 131 次 Gaia 天测、56 次有效 RV 建立轨道后验，再按 TESS 五像素测光加权。穿盘概率 23.06%，对扇区选择与模型敏感。

- [冷湖 RV](rv/plans.csv)以 2027 年 5 月 1 日至 8 月 10 日北京时间各夜为候选。每 15 分钟设一个曝光中点，检查中点及前后 15 分钟高度 ≥35°、太阳高度 ≤−15°，中点距月 ≥30°。共 1,381 个时段。投影掉同一光谱仪的未知常数零点，在 P、tc、e cos ω、e sin ω 和 K 的后验协方差下用坐标交换选时，限制一晚一次。目标为第 347、350 周期的平均时间方差，robust_6 另加 0.55 倍丢失任意一次时的最大平均方差。未证明全局最优。
- [非线性模拟](rv/trials.csv)用 Gaia 后验的均值和协方差构造局部高斯先验，每方案各用 4,096 条 TESS 加权穿盘轨道和 4,096 条 Gaia 对照轨道。重新拟合未来速度，检查偏差、丢失观测、零点与活动影响。未重新搜索周期别名。没有实际获得新增 RV。
- [天语模拟](tianyu/)比较了固定时段与根据未来 RV 移动时段的覆盖和恢复。[北站窗口](north/)与[冷湖联合统计](north/joint.csv)均使用原星历。8 月 6 日与 9 月 7 日 UTC 晚在北站，8 月 17 日和 9 月 18 日北京时间晚在冷湖。跨站按轨道周期去重，比较同一条轨道在不同夜是否落在有双侧基线的时段。未将同一次合相的同步测光算作重复事件。

## 排班表与复算

表中 probability 是整段窗口覆盖脉冲和双侧各 30 分钟基线的比例。南天 B1 样本已限定穿盘，北天样本包括不穿盘轨道。统一的穿盘条件概率见 p_with_baseline_given_cross。p_center、p_complete_pulse 和 mean_covered 分别是含中心比例、完整脉冲比例及覆盖时长占比均值。center_UTC 是穿盘样本的预测中心中位数，dt025_min 到 dt975_min 是相对中位数的分位偏移，单位分钟。冷湖测光的 requested_minutes 是补测 RV 后建议的连续时长，概率仍按未补测的整晚计算。未模拟的项目留空。

用 Python 3.12、NumPy、pandas ≥2、SciPy、Astropy 和 requests，PDF 另需 WeasyPrint 与 Noto Sans CJK SC。离线可直接运行 python verify.py。完整复算在此目录的独立工作副本中执行。ASAS-SN、GALEX 与 NGTS 档案另见各子目录说明。报告正文包含本次快照的具体数值，更新数据后请同步校订。

```bash
export OPENBLAS_NUM_THREADS=1
python rv/draw.py /path/to/TIC119830871_Analysis.zip
python rv/design.py draws.csv.gz
python rv/validate.py draws.csv.gz
python tianyu/power.py draws.csv.gz
python tianyu/adaptive.py draws.csv.gz
python south/calendar_b1.py
python south/test_night.py
python ngts/brightness.py
python ngts/visibility.py
python ngts/power_ngts.py
python chile/evaluate.py
python chile/low_alt.py
python north/visibility.py draws.csv.gz
python north/joint.py draws.csv.gz
python schedule_table.py
python verify.py
python report.py
```

原始 [TIC 119830871 输入说明](../tic/)。分析包 SHA-256 为 d043dd053aee8ee9ab4991c6da1ecb73012ed097b5199add386ec31d122c92d5。B1 文件 SHA-256 为 cb91eb974edabe5cbff048797e8a8ee705b74dad0adf95c1e770445b5be94156。感谢 ESA / Gaia / DPAC、TESS / MAST、GALEX、CDS / VizieR、ASAS-SN 与 ESO 档案。

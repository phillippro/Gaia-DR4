# τ Ceti DR4 初步复核 · 2026-12-18
运行 python -W ignore check.py > results.txt （Python 3, numpy, pandas）。空值警告来自无匹配的参考星穿越。勿用浮点数储存标识符。
ESA Gaia Archive 数据归 ESA/Gaia/DPAC。数据端点 https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID=Gaia+DR4+2452378776434477184&FORMAT=csv
astro.csv 为上述结果，另两张测光表将 RETRIEVAL_TYPE 换为文件名去掉 .csv。refs 中以文件名为源编号。neighbors.csv 为 gaiadr4.gaia_source 在 (26.008309,-15.933324) 半径0.30度内 G 7–14、RUWE<1.2 的最亮15颗，取其中平面坐标距离最近六颗。参考文献 https://arxiv.org/abs/2612.03619
## 方法与限制
保留每次至少5个 AGIS 使用的有效 AF CCD。按扫描角投影位置、自行和视差，目标扣除近似透视加速度 (-0.01687,+0.00837) mas/yr²，使用观测 TCB，未做完整光行时修正。先对 CCD 普通最小二乘拟合，再以穿越残差中位数重拟合五参数。对照使用 centroid_pos_error_al 逆方差合并。未建模完整 CCD 协方差。邻星各自全时段拟合五参数后取相同视场20秒内的残差中位数。光变指测得的亮度变化，可能包含仪器误差。
transits.csv 的 time 为相对 J2017.5 的年，angle 弧度，r 和 weighted 是首次扣除模型后的中位数与加权残差（mas），ref 为邻星共同残差，nr 为匹配数。cv 列为预测误差（mas）。对每个目标穿越剔除前后7天重拟合，包括五参数。初始去趋势、邻星模板和协变量中心化使用全时段，属内部诊断。回归项分别单独加入。within 行比较扣除穿越均值后只拟合 CCD 固定偏置和另加 CCD 星等的预测误差，不能与穿越级误差直接比较。
results.txt 中 cv 六行依次为中位数、加权两组，每组依次基线、中心化G、中心化邻星。两列为 RMS、绝对误差中位数。offset test 分两组，分别为中位数和加权；列为周期、参数数（10含AL常数）、光心半长轴mas、视差mas、预测RMS mas。385.2天是文献给定的周期。年周期附近的无约束拟合高度退化，不宜物理解读。未作显著性、注入恢复或 Hipparcos/RV 联合拟合。不可据此推断行星质量。

# OpenOrbit v2.4 的筛选和相关误差

本次重建使用 [El-Badry 等 2026 的 OpenOrbit](https://arxiv.org/abs/2612.30798) 及其 [v2.4 发布目录](https://caltech.app.box.com/s/m90be6hpsjypknrwswkfvw2npiqfotc3)。直接运行需 numpy、scipy、pandas、pyarrow、requests 和 astropy。使用可写缓存目录，建议保留 1.5 GB 空间和至少 5.3 GB 网络流量。GAMS 的输入是该项目 NSS 步骤生成的 p_tr < 0.01 原始候选表，含 8,036 行。

```bash
export OO_STREAM="$PWD/cache"
python oo_download.py
python oo_screen.py cache_nss/bulk.csv
python oo_verify.py targets.csv
```

下载器按顺序校验 FITS 全文的 SHA-256、4,141,690 个单调递增的源编号和 3,670,350 个无标志解。缓存只保留命中 bh_search 或 bh_solid、质量函数大于 0.025 太阳质量或未消光校正的绝对 G 星等大于 9.5 的行。对质量函数大于 0.045、绝对 G 星等大于 9.5 或有 bh_search 标记的行保留相关系数。覆盖全部原始记录的扫描仅指星表筛选，未对全表下载光变。缓存中的 GAMS 匹配数受初筛影响。

- OO_BH 和 OO_BHOI 取发布包 OpenOrbit_BH_candidates.csv 中 45 个目标与主表的交集，包括未满足全部质量条件的补充样本，flag_bits 保留原值。采用该 CSV 的主星质量和主表天测解。个别系统还可取得独立的联合 RV 解。
- OO_GAMS 使用 GAMS 的 q_nss41_orbit_cuts、无 m1_flag_m 和 fraction_outside ≤ 0.5 的 4,072 个目标，再限 OpenOrbit 的 flag_bits 为 0。主星质量取 GAMS。双表重复源共享部分或全部观测，不构成独立确认。两表周期偏差见 period_frac_diff。
- OO_AMRF 为额外的探索样本。限校正视差 ≥ 0.5 mas、无轨道标志、无不可靠 G 测光标记、未标为 RV 双线、ipd_frac_multi_peak ≤ 2。取 OpenOrbit 中非负化的消光与色余，要求去消光后 2.5 ≤ M_G ≤ 11，BP−RP 离 [Pecaut & Mamajek 2013 的在线主序表](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt) 2022.04.16 版插值小于 0.25 mag。按 M_G 插值主星质量。要求 f < 2.5 太阳质量及 (f/M₁)^(1/3) × (1−2s) > 0.62。s 为光心半长轴、视差、周期的 2/3 权重及假定主星质量的 1/3 权重各项相对误差的平方和开方，主星质量的相对误差取 10%。这是排序用的经验阈值，不能严格排除发光伴星、三合星或轨道别名。
- 所有来源用暗伴星假设解出 f=M₂³/(M₁+M₂)²。由主星质量与 log g 推算半径，缺失时用 R₁=M₁^0.8 的近似。除列名中的 BH 样本外，kind 仅表示质量范围，1.2–1.44 太阳质量分列 WD/NS。主星参数和光度稀释存在系统误差。

oo_draw.py 在 P、e、φ、A、B、F、G 中取相关高斯抽样。这 7 个量的相关矩阵为 OpenOrbit FITS 头 CORRP05–11 的边际，oo_corr 是下三角 21 个大端 float32 的 Base64 编码。由 Thiele–Innes 常数还原倾角和近心点幅角，tₚ = t₀ + Pφ/(2π)，以 J2017.5 TCB 换算为 BTJD。外层需剔除无效轨道，对天测升交点的两种选择等权处理。oo_verify.py 用一阶数值传播对照原表 i、ω 与 tₚ 的形式误差。长周期及近圆系统的非高斯、多峰和主星参数误差未由这个形式协方差完整表示。proxy 是粗排量，不能作为信号显著性。

## 本次复验

OpenOrbit 全表哈希为 `c57891ee4b803721f54d1a0fa8320c663c01aaa30d0c72f3e0c9ec40a1b8ade8`。共缓存 2,580,479 行。匹配 4,001 个 GAMS 目标，3,942 个无标志，其中 10 个也落入 OpenOrbit 黑洞清单且按黑洞归类。黑洞清单中有 41 个存在于主表，BH 40、BHOI-128、132、134 在发布文件中标注为未入主表。加上代理筛选新增的 1,164 个目标，共得 5,137 组天测解。协方差的 7 维子矩阵全部正定。数值传播与原表给出的倾角误差相对偏差最大约 0.27%，5 例超过 0.1% 的系统偏心率均小于 0.004。浮点精度和近圆轨道的参数简并值得关注。周期、偏心率、近心点幅角、近心时刻的误差差异均低于 0.01%。

OpenOrbit 论文表 1 的标记值分别代表留一复拟不稳定（1）、多峰（2）、长周期后验问题（4）、扫描律（8）、视差信噪比低于周期相关阈值（16）、拟合 χ² 偏大（32）。黑洞名单中 34 个无标记，6 个为 16，1 个为 48。BH 38 的纯天测解带标记 16，另有论文表 3 中 35 条 RVS 光谱与天测联合约束的解。该解给出周期 1.312553±0.000009 天，黑洞质量 9.44 太阳质量。其质量和轨道优于单独使用 OpenOrbit 天测主表的近似。本表脚本保留纯天测解，对这一系统应做额外敏感性检验。

另可运行 `python oo_exoplanets.py targets.csv`。2026-12-23 对 [NASA 系外行星档案](https://exoplanetarchive.ipac.caltech.edu/) 中 6,488 行 pscomppars 和 8,183 行 TOI 进行 5 角秒内最近邻核验。未传播自行，未找到确认行星宿主的匹配。两条 TOI 均属于 OO_GAMS。TOI 6936.01 的行星解释标记 FP，周期 10.298566 天与本次天测 10.299065 天接近。TOI 254.01 标记 FA，周期相差很大。这些旗标只针对行星解释。没有行星匹配也不能验证暗伴星性质。

在保留 OpenOrbit 缓存的情况下，还可运行 `python oo_aliases.py targets.csv` 查看变星分类和次优周期。1,164 个探索样本中有 64 个 gap < 10，17 个次优周期距 P/2 或 2P 不足 2%。请对这些源优先复查周期别名。两项数字有重叠。

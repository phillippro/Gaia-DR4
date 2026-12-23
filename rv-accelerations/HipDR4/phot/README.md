# 主星质量、已有轨道与近等质量双星

> GitHub 版包含主星质量、筛选标记、颜色序列、目录交集和已有周期。可直接运行 `python qa.py` 和 `python priors.py`。从头运行 `hosts.py` 需先另行获取 `stars.csv` 和 `stellar.csv`。联合拟合使用随附的 `hosts.csv`。

本目录给出 10,307 个 Hipparcos 交集源的恒星参数、目录复核及光心污染检验。所用数据快照日期为 2026 年 12 月 23 日。表内的 Gaia DR4 `source_id` 需按 64 位整数或文本读入。导入电子表格时须预先指定文本列，以免长编号失真。每个来源的行数、每颗恒星的轨道条数和互异主星数应分别统计。

## 离线复算

在本目录运行以下命令。上级目录需有 `parent.csv`。依赖 Python 3、NumPy、pandas、pyarrow、requests。重新获取数据另需 SciPy 和 Astropy。

```bash
python hosts.py
python priors.py
python qa.py
```

- `stars.csv` 对应 Gaia DR4 的 `gaia_source`，包括 G、BP−RP、质量标志和 RV 摘要。部分源的主表天测字段缺失。基准视差及自行取自样本对应的 NSS 加速度记录。
- `stellar.csv` 合并 `ap_xp` 与 `ap_rvs`。FLAME 标志要保留四位字符串及前导零。
- `inputs/` 来自上次分析的 Hipparcos 2 颜色表及 NSS 交集，仅保留目标行。新版直接从 ESA 复核 NSS 二体及多轨道主表和补充表，见 `small/`。共复核 1,214 条主表记录及 25 条补充记录。对已分解双星表直接检索主次两个分量的编号，所得 563 对与按邻星表追查的结果一致。按源号、解类型、周期、周期误差和偏心率核对。
- `hosts.csv` 每源一行，给出质量、样本标志、双星与邻源警告。`priors.csv` 每个目录周期一行，保留多解、次级周期和重复报道。用 `kind != 'pulsation'` 去掉脉动分量。日数除以 365.25 得到儒略年。Gaia 辅助 RV 目录的非对称周期误差取两侧绝对值平均，仅供检索。
- `mass_check.csv` 为位置匹配到 NASA 目录的主星质量对照。每颗主星取行星记录中 `st_mass` 的中位数。86 颗通过 `clean_host`，质量相对差绝对值中位数为 4.56%，第 90 百分位为 14.21%。其中 73 颗的目录值落入所用敏感性范围。两边可能共享测量和恒星演化模型，不能看作独立校准。
- `qa.py` 另测试人造近等质量主序双星、相同光心轨道的单星测光、无适用重力及过大 RV 振幅四种情况。人造样例不计入实测结果。

轨道拟合完成后，可在项目根目录使用以下接口。同一源可有多个解，返回与输入同顺序、同索引的诊断量。

```python
from phot.twins import analyze
t = analyze(df)
```

`df` 必须有 `source_id`、`hip`、`a0` 和 `plx`（mas）、`P`（年）、`e`、`inc`（度）、`K` 和 `eK`（km/s）。也可运行 `python phot/twins.py fits.csv twin_scores.csv`。排查时联合检查 `clean_host`、`twin_scope` 和 `twin_possible`。范围外的目标无法靠此检验排除双星。

## 已有解与目录排除

| 标志 | 全部源数 | 与 clean_host 的交集 | 含义 |
|---|---:|---:|---|
| no_orbit | 8,849 | 1,036 | 沿用旧筛选，排除任意 OpenOrbit 行及 NSS 类型含 SB、食或轨道标识的源 |
| no_kepler | 8,851 | 1,036 | 排除有 NSS 轨道周期或任意 OpenOrbit 记录的源，保留仅脉动加趋势的两颗星 |
| no_prior_strict | 8,272 | 988 | 进一步排除 NSS 二体或多轨道表全部条目、已分解双星对、Gaia 系外行星候选、黑洞表、VIM、分解双星轨道和 Gaia 辅助 RV 轨道 |
| no_prior_known | 8,235 | 970 | 进一步排除 NASA 系外行星档案中位置或 HIP 匹配的系统 |

NSS 二体及多轨道表有 1,073 个源具备伴星轨道周期。OpenOrbit v2.4 有 579 个源，包括带警告的行。已对公开 FITS 表 4,141,690 行分 139 段完整扫描，匹配编号、周期、周期误差和警告标志均与前次交集相符。见 `openorbit.csv` 及 `openorbit.json`。两者重合 196 个。按 ESA §11.5.6.11，PulsationTrendSB1 的周期属于脉动，HIP 75961 与 37174 不能按完整光谱轨道处理。PulsationSB1 的第二个周期才是轨道周期。单纯 `nss_non_linear_spectro` 的趋势也不能充当完整轨道。

上述两个目录中有 260 个源至少报告过一条 5–50 年轨道，NSS 84 个，OpenOrbit 178 个。仍有 79 颗 `no_kepler` 星的 5–50 年周期能在 Gaia 外部 RV 约束或联合轨道表、NASA 目录中查到。两类目录各涉及 67 和 78 颗，有重叠。整个样本的全部对照表合计 354 颗有该周期范围的记录。目录周期可含混叠、多重系统内轨或外轨，均不能等同于此次恢复的完整轨道。未命中也不能据此声明发现。

NASA Exoplanet Archive 的 PSCompPars 查询包含 6,488 条行星记录。在两表有 HIP 编号的交集中，经验上 Gaia DR4 坐标按自行回推 2 年后与 NASA 坐标最相符。这是匹配所用的经验偏移，不假设 NASA 所有坐标具有统一历元。对全部记录作球面最近邻搜索并设 2″ 上限，实际最大距离 0.036″，258 行、171 颗星。HIP 编号另有 160 个主星系统命中。保守排除两种方法的并集 172 个，轨道对照表仅用位置匹配且有周期的 167 颗。双星系统中相同 HIP 可能对应不同分量，例如 HD 133131 A 与 B。DR3 与 DR4 的 source_id 也可能变化。

## 主星质量与质量筛选

1. 优先使用 Gaia DR4 FLAME 的 XP、其次 RVS 质量。优先层要求质量在 0.1–15 个太阳质量内，标志前两位为 00 且第三位为 0 或 1。此处是本分析选择的优先顺序。后备依次采用类主序星的 G 星等插值、其他有标志的 XP 或 RVS、GSP-Phot。23 颗缺失，不用统一的太阳质量填补。
2. 用 NSS 视差计算绝对 G 星等，以 Gaia 的 A_G 和 E(BP−RP) 校正。只采用 A_G 在 0–3、色余在 0–1.5 且比值 1.4–3 的记录，另接受两者分别小于 0.015、0.01 的非负极低消光记录。其他记录设零消光，并保留 `ext_valid` 和未校正量供检查。Hipparcos B−V 的近似改正为 E(BP−RP)/1.33。
3. `M1_lo`、`M1_hi` 为 XP、RVS、GSP、适用时的两种 CMD 质量及 FLAME 上下限的包络。类主序星至少覆盖 ±10%，其他至少 ±25%。各值为太阳质量，包络用于敏感性测试，不代表轨道或恒星质量的后验区间。跨模型相对差大于 25% 等情形触发 `mass_warn`。
4. `clean_host` 要求本征 BP−RP 在 0.38–3.65，主序带 G 残差 −0.45 至 +0.60 mag，优先重力 log g 至少 3.9，任一所用重力不能低于 3.8，视差信噪比大于 20，有可用消光或视差大于 10 mas，且未触发质量、测光近双星、双线或混叠警告。该选择偏向附近主序星，排除了大量演化星。
5. `twin_warn` 通过双星测光优于单星及未改正或改正后的过亮区间筛选，合计 1,494 颗。`spec_warn` 综合 NSS 与 Gaia SB2、双线比例、逐历元 SB2 和 APOGEE 标志，合计 713 颗。`blend_warn` 包括 IPD 多峰比例大于 2%、Gaia 混叠或邻源、已分解双星和不可靠 G 测光，共 796 颗。三组可重叠。附近有另一颗星不一定表示物理成对。另参阅 RV 目录的双线速度检验。

## 近等质量伴星模型

`eem_grid.csv` 取 Pecaut 与 Mamajek 主序星序列 2022.04.16 版的 44 个可用节点，包含质量、颜色、绝对星等与温度。以共同质量比 q 对两个分量分别在 G、BP、RP、B、V 上插值并相加通量，按合成 BP−RP 回查主星质量。测光评分以绝对 G 及有数据时的 B−V 残差平方和计算。G 散度是 0.21 mag、视差误差传播与 0.25 A_G 的平方和开根，B−V 的额外散度为 0.07 mag。合成颜色与消光近似、金属丰度和同龄性均会影响结果。

`twins.py` 将近等质量模型扩展到 401 个 q 值，0.8–1 之间靠近 1 加密。令 B = q/(1+q)，β 为伴星相应波段的通量占比，R = [M₁(1+q)]^(1/3)，则光心振幅组合量 z = (a₀/ϖ)/P^(2/3) 约为 R |B−β_G|。q = 1 且等亮时光心轨道抵消。采用 σ_z = sqrt[(0.2z)² + 0.001²] 作宽松相容性比较。它包含人为模型容差，未传播完整协方差。

主星半振幅按 2π × 4.74047 × R B × P^(−1/3) × sin i / sqrt(1−e²) 估计。读出时光谱线可能融合，允许有效测得半振幅在 0 到主星振幅之间变化，只有超出上界时按 eK 加罚。`twin_KRP` 将 B 替换为 |B−β_RP| 给出红光通量质心近似，不等于 RVS 的真实模板响应。无有效 eK 时仅作测光和天测比较，见 `twin_rv_used`。

`twin_score` 为近双星模型的最小总分，`twin_delta` 为总分减去单星测光分数，正号倾向单星。仅在 `twin_scope` 内，若总分 ≤9 且差值 ≤6，记 `twin_possible`。适用范围要求物理轨道参数、可用重力、接近主序带、足够的视差精度和消光信息或近距离。评分无自由度校正，不能转换为置信度。演化星、光比异常、低质量比、三体或活动信号仍可能产生误判。

## 重新获取公开数据

首次复核可直接使用随附快照。联网重取请在本目录的独立副本运行，保留上级目录的样本文件。原查询及原始响应摘要保存在 JSON 文件内。旧 `small/*.csv` 和批次缓存会被复用，刷新时请先在新副本中移出这些输出。NASA 为动态目录，重新查询的计数可变化。

```bash
python stars.py
python extra_full.py stellar
python extra_full.py multi
python nearby.py
python verify_pairs.py
python small.py
python nssdirect.py
python orbitextra.py
python known.py
python nall.py
python oo_verify.py
python hosts.py
python priors.py
python qa.py
```

`oo_verify.py` 按区间读取 OpenOrbit v2.4 FITS 的二进制表。全量联网复核约需 5.2 GB 流量，只在本地保存目标行与各段校验值。读取 FITS 头时文件长度警告来自只请求前 40,320 字节。完整数据按行块另行读取。API 清单与数据出处如下。

- [ESA Gaia DR4 / DPAC 数据说明](https://gea.esac.esa.int/archive/documentation/GDR4/) 与 [ESA TAP 查询](https://gea.esac.esa.int/tap-server/tap/sync)
- [Gaia DR4 FLAME 质量与标志](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu8par/sec_cu8par_apsis/ssec_cu8par_apsis_flame.html)
- [Gaia DR4 光谱模型](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_spectroSB1/ssec_cu4nss_spectroSB1_model.html)
- [Hipparcos 2](https://www.cosmos.esa.int/web/hipparcos/hipparcos-2) 和 [Pecaut & Mamajek 星表](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt)
- [El-Badry et al. 2026, OpenOrbit](https://arxiv.org/abs/2612.30798) 和 [v2.4 数据](https://caltech.box.com/s/m90be6hpsjypknrwswkfvw2npiqfotc3)
- [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/) 和 [TAP 接口](https://exoplanetarchive.ipac.caltech.edu/TAP/sync)

发表前请按各数据提供方指引致谢 ESA Gaia、DPAC 和各目录团队，并核实目标分量及原始发现文献。

## 文献冲突实例

`literature.csv` 是对个别目标的额外人工核查，未改变上述目录口径。HIP 106931（HD 205891）在 [日内瓦大学公开的伴星观测汇总](https://access.archive-ouverte.unige.ch/access/metadata/45ab44a3-cf3a-4f49-92a4-a5c0b579dece/download#page=87) 中已有 RV 线性趋势及直接成像记录。汇总列出周期下限 43 年，成像质量估计约 0.085 个太阳质量，引用 Montagnier (2008)。该值高于 80 倍木星质量。它不能直接取代动力学质量，也不能证明两种测量对应同一伴星。该系统需列入冲突检查，不宜声明发现新的褐矮星。其余目标未作穷尽文献排查。

# 实测候选与 Gaia DR4 NSS 的一致性检查

本目录仅使用 2,869 个真实天测源的 observed.csv 和 ESA 原始回执。查询与匹配结果不用于训练、校准或改变入选条件。项目主评估中的三种搜寻方法均不以 NSS 为真值。

## 复算

从项目根目录运行。第一行仅用 Python 标准库和归档回执。第二行在回执缺失时重新查询 [ESA Gaia Archive TAP](https://gea.esac.esa.int/tap-server/tap/sync)。若需完整重取，可在副本中先给 raw 目录改名，再执行第二行和第一行。

```bash
python -B hybrid/nsscheck/analyze.py
python -B hybrid/nsscheck/get.py --jobs 2
```

- raw/ 逐表保留六份 ADQL 与原始 CSV。查询覆盖外部天区的五组整数源号区间。主表及增补表分别查询 nss_two_body_orbit、nss_multiple_orbits、nss_acceleration_astro。查询上限为 100,001，单表最多返回 310 行。增补加速度和多轨道表的空回执含表头。manifest.csv 包含逐表原始 SHA-256 和入样数量。
- solutions.csv 按十进制 source_id 对应到 observed.csv，列出全部解，包括补表出现后不再计入的旧天测解。若同一源有天测增补解，沿用本项目既有口径，排除旧天测及加速度解，保留独立光谱解和食解。此批有两个旧 JerkColour 被替换。共返回 532 行，其中 433 行对应天测合格母星，涉及 405 个不同源。
- per_source.csv 的分母是全部 2,869 个源。summary.csv 统计去重后的源数。hy 与 oo 为各自入选。hy_only 包括仅混合方法入选的源。both 表示双方都入选，可再分为 both_agree 与 both_disagree。none 表示均未入选。hy_period 和 oo_period 只在对应方法入选后列出。
- core 为 Orbital、VIMO、AstroSpectroSB1 和 AstroSpectroSB2。ast_aux 为约束较差或备选的天测轨道，ast_any 包括两类。acceleration 记录加速度或更高阶运动，不能证明特定周期。spectro 只计独立的 SB1 和 SB2，eclipse 计 Eclipsing 系列，independent 是这两类的并集。AstroSpectro 复用天测信息，不计入独立周期。一个源可能有多种解，各类计数不可直接相加。
- 后缀 _5 和 _1 分别表示对该类任一可用周期满足 |P方法 / PNSS − 1| 严格小于 5% 或 1%。半周期及倍周期另列，不算吻合。_inrange_5 限于 10 至 4,000 天内的外部周期，供与候选周期图的范围对照。光谱周期可能属于另一个层级的伴星，周期不同不能直接判作误报。

## 小样本解释

| 实测源组 | 源数 | 有所查 NSS 记录 | 天测轨道含辅助解 | 加速度 | 核心解 | 独立光谱 | 食 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 仅混合方法 | 195 | 138 | 42 | 96 | 19 | 3 | 0 |
| 两法共同入选 | 203 | 195 | 178 | 17 | 167 | 14 | 0 |

仅混合方法入选者中，17/42 个天测周期吻合，限于核心解为 11/19。3 个 SB1 周期分别约为 7.93、14.95 和 23.83 天，均不支持混合方法给出的长周期。其余 57 个没有查询到 NSS 记录，不能认为已确认新双星。

共同入选者中，核心解与混合、OpenOrbit 的吻合数分别为 157 和 158。14 个独立 SB1 中有 8 个吻合混合解，9 个吻合 OpenOrbit。差异来自 1495252392627165440 的 4.02265 天短周期。若只计 10 至 4,000 天范围内的 12 个 SB1，两法都是 8 个吻合。目前独立光谱信息有限，不能由此推断总体准确率。

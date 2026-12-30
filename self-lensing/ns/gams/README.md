# GAMS 与 Gaia DR4 轨道复核

2026-12-30 通过 [GAMS](https://gams-triage.org/) 的 dr4-dev 版本和 [ESA Gaia Archive](https://gea.esac.esa.int/archive/) 对星表进行复核。主星和伴星质量以太阳质量计，伴星的光度假设会改变推断质量。质量区间内的源均为待核实对象。

## 样本完整性

[Shahaf 等（2026）附录 D](https://arxiv.org/abs/2612.15890) 的第 III 类要求 `p_tr < 0.01`。此指标衡量近双星能否解释观测，不代表透镜穿盘概率。实时查询返回 8,036 行。要求 `q_nss41_orbit_cuts` 成立、无主星质量标志 M，保留 4,091 行。再要求 `fraction_outside <= 0.5`，保留 4,072 行。校正后视差超过 0.5 mas 的有 4,070 行，其中周期小于 2,000 日的有 3,644 行，复现原论文表 D.1。

| 条件 | 1.2 ≤ M₂ < 1.44 | 1.44 ≤ M₂ ≤ 2.5 |
|---|---:|---:|
| 第 III 类 | 965 | 1,525 |
| 通过上述质量筛选 | 293 | 107 |
| 再应用距离与周期限制 | 205 | 75 |

暗伴星近似取 M₂ = M₁ × q_min。400 个通过质量筛选的源都包含在本项目 NSS 与 OpenOrbit 的并集中。仅 5864225926603613184 缺少 NSS 倾角误差，由 OpenOrbit 覆盖。经复查，845 个研究对象中有 106 个在该 GAMS 质量区间内未通过筛选，95 个未通过轨道质量要求，11 个带主星质量标志 M。对这些 OpenOrbit 解需额外复核。另 339 个没有落在此处的 GAMS 联合查询范围内。

## 文件与限制

- `gams_quality.csv` 提供 400 个源的 GAMS 轨道。原始周期用 TCB 日，近星点时刻为距 J2017.5 的 TCB 日，角度用度。r1 由主星质量和 log g 估算，r1_proxy 表示缺少重力加速度时采用 M₁ 的 0.8 次方。D1 表示保留距离和周期限制。nss、oo、secondary 表示该源在对应输入文件中有记录，允许各表质量不同。
- `gams_funnel.csv` 按首个未通过条件统计 2,490 行的去向。n_in_nss 和 n_in_oo 按源号匹配各输入全表。
- `esa_crosscheck.csv` 对 845 个唯一源按字符串源号核对主表和补遗表。各质量列仅在该表质量进入区间时填写。671 个源至少有一种 Gaia 双体轨道解，50 个有 SB1 或 AstroSpectroSB1。未命中 `vari_eclipsing_binary` 的源仍有可能存在食或混光。
- `rv_shape_audit.csv` 对有星表光谱轨道的纯天测解进行相位检查。时间为 BJD TDB − 2457000，以均匀网格计算两条名义 RV 曲线的相关系数。周期偏差小于 5% 且相关系数绝对值超过 0.95 时，正号提示保留天测近星点幅角，负号提示将其翻转 180°。48 个源中 26 个提示保留，20 个提示翻转，2 个不确定。这是基于星表参数的诊断，未纳入后验权重，不能替代真实逐历元 RV。m2_spec_fixed 由光谱质量函数给出，固定主星质量和天测倾角。不同解可能共享观测，禁止将同源多行视为独立证据。

## 复现

在本目录运行。需 Python、NumPy、pandas、SciPy、Astropy 和 curl。默认使用 `../../survey/inputs`，可用 `--inputs` 指定同一版本的 nss.csv、oo.csv、secondary.csv 所在目录。更新目录时请使用新缓存并核对源号。

```bash
python fetch.py
python audit.py
python cross.py
python rvcheck.py
python summarize.py
```

首次运行需要联网。原始 CSV 与 ADQL 会留在工作目录。跨版本比对应保留各自缓存。ESA 查询已有缓存时可使用 `python cross.py --offline`。

本分析使用 ESA Gaia 及 DPAC 处理的数据，见 [Gaia 致谢与许可](https://www.cosmos.esa.int/web/gaia-users/license)、[GAMS 引用说明](https://gams-triage.org/cite/) 和 [OpenOrbit](https://arxiv.org/abs/2612.30798)。

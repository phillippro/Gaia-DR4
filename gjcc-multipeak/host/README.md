# 真实场星的距离、主星质量和光心振幅

在 13 片天区内，以 Gaia DR4 的十进制整数 source_id 连接到 ESA `gaiadr4.ap_xp`，未用任何 NSS 判据、轨道线索或检测结果筛选主星。`tap/` 保留成功查询的 ADQL 和 CSV。同步服务饱和时，使用同一星表的异步 TAP。重复查询的记录逐字段相同。每个入样源都落入一次以上成功返回的请求。应按字符或 64 位整数读取源编号，按字符读取 region 和四位 flags_flame。

## 母样本与有效分母

6,691 个 G<16 的源中，6,616 个有 ap_xp 记录，另 75 个在完成的查询中没有对应行。两类的 tap_status 分别为 ap_xp 和 no_ap_xp。6,405 源有至少 30 次有效天测过境且时段跨度至少一年。限定到这些模板，6,367 个同时有 FLAME 主星质量和可用距离。另 6 个可从矮星序列粗略估算质量，单列为 dwarf_G。它们不属于 FLAME 主样本。其余 32 个缺少可靠的质量或距离。缺数据不计为伴星漏检。

| G 星等 | 可用天测模板 | FLAME 与距离 | 其中 preferred | 距离中位数 pc | 主星质量中位数 M☉ |
|---|---:|---:|---:|---:|---:|
| <12 | 413 | 410 | 338 | 467.88 | 1.256 |
| 12 至 <14 | 1,377 | 1,371 | 1,158 | 727.74 | 1.098 |
| 14 至 <15 | 1,672 | 1,671 | 1,115 | 1,004.12 | 1.016 |
| 15 至 <16 | 2,943 | 2,915 | 333 | 1,365.33 | 0.973 |

中位数以各行满足 FLAME 与距离条件的源为分母，计算于具体注入实验在模板间分配权重之前。各星等的距离、主星质量和采样也会发生变化，按星等分组的检出率同时包含这些影响。

## 数据字段与筛选条件

- `hosts.csv` 的 usable、valid、method 三列联合定义有效主样本。分别要求 True、True 和 FLAME。字典读入时 True / False 是文本。不要用 bool('False') 判断。
- `m1_msun` 为 FLAME 的 mass_flame，按主星质量解释，单位 M☉。`m16_msun` 与 `m84_msun` 是其 16% 与 84% 分位数。`flame_rel_halfwidth` 是两分位之差除以两倍的质量中位数。全体有效源的中位相对半宽约 4%。这些是模型拟合估计。未识别的多星、活动与消光错误都可能造成系统偏差。此列不用于识别正例。
- `distance_pc` 使用拟合视差减 tentative_parallax_bias 后的结果。当正视差信噪比 ≥5 时取 1,000 除以视差（mas）。无偏差字段时保留原视差并单列。其余使用正且低于 99,500 pc 的 distance_gspphot，避开模型距离上沿。仍无距离时保留空值。6,367 个主样本中依次有 5,922、42 和 403 个。偏差值仍属暂定标定，尤其应谨慎对待接近视差极限的目标。`parallax_mas` 是 1,000 除以采用的距离，用于注入角振幅。
- `M_G` 采用 G − 5 log₁₀(d/10 pc) − max(A_G,0)。FLAME 主样本均有消光记录。没有该字段时，模块将消光置零并作 ag_available=False 标记。
- `mass_quality` 为本研究定义的标记。FLAME 的 ABCD 中 A 等于 0 或 1，且 B 等于 0、相对半宽不超过 20% 时记为 preferred，其余保留有效值并记为 flame_caution。原始四位标记完整保留，C 可提示误差需警惕或低质量星年龄不可靠，不一概舍弃非零标记。单独的布尔列 `preferred` 另要求有偏差改正、视差信噪比 ≥10、有消光且通过 survey_quality_ok。这个严格子样本在暗星中的比例低，不能直接代表所有母星。`survey_quality_ok` 排除原始星表明确标记的天测或 G 测光不可靠源，并要求已知恒星分类分数时 ≥0.5。6,367 个主样本中，6,364 个通过此项，2,944 个同时通过严格标记。
- 仅在无 FLAME 质量时，若消光修正后主星绝对星等介于 0.515 和 14.72，颜色与单矮星轨迹相差 ≤0.30 mag，且已知 log g 时 ≥3.9，才允许用 dwarf_G 估计。质量相近的未分辨双星可能偏离单星轨迹，需单独分析。

## 伴星光度和光心运动

`hosts.flux_ratio(m2_msun,M_G)` 返回共同消光下的 G 波段通量比 F₂/F₁。采用 Mamajek 2022.04.16 的经验主序表，在 0.078–2.75 M☉ 范围内由 63 个样点建立绝对 G 星等与对数质量的分段线性关系。原序列中很小的非单调段予以相邻合并。低于 0.078 M☉ 时按 G 波段暗伴星近似，高于 2.75 M☉ 返回 NaN，不对大质量星外推。该阈值是注入设定，并非物理类别判据。原序列采用 Gaia DR2 光度系统，零点差异、金属丰度、年龄和消光色依赖未传播。不能由此直接断言真实伴星的亮暗或种类。

`a_photocentre` 根据开普勒第三定律，取 a_rel = [(M₁+M₂) (P/365.25)²]^(1/3) au。天测光心半长轴为 a_rel × ϖ × |M₂/(M₁+M₂) − (F₂/F₁)/(1+F₂/F₁)|，以 mas 计。质量光度比例相同时光心振幅消去。试验中若固定实测 G、误差和过境序列，则这一关系只调整运动振幅，未重建增加光度后触发的门控或窗口变化。

## 复核和复现

从项目根目录执行，Python 及 NumPy 即可离线重建。第一行重新检查查询覆盖、质量和距离、按星等统计以及模拟物理公式的极限情况。第二行需要 pyarrow，只在选择联网复查时执行。它下载 801032 的单个 ApXp 文件并与发布方 MD5 比较，校验已归档的 TAP 数值。该区 106 条记录中 101 个有限质量值均在 float32 精度内一致。第三行仅在缺少归档 TAP 结果时补取，若需完全独立重查，应在新目录中执行，避免覆盖归档。

```bash
python host/audit.py field
python host/verify_mirror.py field --download
python host/fill.py field --jobs 2 --batch 820
```

从标准星表重新产生 `dwarf_G.csv` 可执行 `python host/dwarf_calibration.py`。这将尝试下载原始表，也可在命令末尾传入本地表路径。若表有更新，应先确认版本，重作过程中不得混用不同版本。

## 依据

- [Gaia DR4 gaia_source，视差改正与 GSP-Phot 距离](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html)
- [Gaia DR4 ap_xp，FLAME 质量与分位区间](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrophysical_parameters/ssec_dm_ap_xp.html)
- [Gaia DR4 FLAME 质量标记](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu8par/sec_cu8par_apsis/ssec_cu8par_apsis_flame.html)
- [ESA TAP 归档](https://gea.esac.esa.int/archive/) 与 [Flatiron DR4 镜像](https://users.flatironinstitute.org/~gaia/)
- [Pecaut & Mamajek 2013, ApJS 208, 9](https://doi.org/10.1088/0067-0049/208/1/9)，[Mamajek 2022.04.16 更新版经验表](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt)。质量与 Gaia G 关系来自更新表。原始表 SHA-256 为 1de2edeec17bb3346e0e4e70b999de5ee29947df38474e64cddb7cfacc164b7f。

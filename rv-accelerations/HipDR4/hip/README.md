# Hipparcos 逐扫描天测

> GitHub 版保留拟合所需的参考方向、质量标记和校正后扫描列。这里的 `scans.parquet/` 是分片数据集。可直接运行 `python verify.py` 核对每颗星的扫描数。以下原始归算和额外列说明供重建完整 IAD 时使用，请在没有该分片目录的新副本运行。

本目录用 10,307 个互异 HIP 编号提取原始星表的沿扫描方向天测。清洗后共有 1,187,675 次测量，每源 20–369 次，中位数 109 次。这里的质量检验只判断 IAD 与原星表解是否自洽，不能衡量开普勒轨道的可信度。

## 复现

在本目录运行，使用 Python、numpy、pandas、pyarrow、requests。`../parent.csv` 应含整数列 `hip` 和 `source_id`，每个编号仅出现一次。64 位 Gaia 编号全程按整数读取。

```sh
python raw.py
python correct.py
python assemble.py
python allrefs.py
python verify.py
```

- `raw.py` 调用 `fetch_hip.py` 从 ESA 下载并检查 348,106,935 字节的归档，以同一版 Java 工具头部为参考，生成原始数值 `raw.parquet` 和 `headers.csv`。已具备这两个文件时，可跳过第一步。
- `correct.py` 校正序列错位，产生临时文件 `java.parquet`、`java_ref.csv`。原始 IAD 为 1,192,456 行，包括被拒绝记录。
- `assemble.py` 调用 `legacy.py` 下载或读取 12 份 ESA 1997 版 IAD 缓存，合并至最终 `scans.parquet` 和 `ref.parquet`。原始 1997 版记录另存于 `hip1_obs.txt`，每行前缀是 HIP 编号。`orig.sha256` 可核查此次使用的 HTML 缓存。
- `allrefs.py` 另由同一个 ZIP 生成全表 117,950 源 `hip2java.csv`，供参考架拟合选用独立校准星。若已有该表可跳过此步骤。为与参考架脚本兼容，列名 `e_ra_rad` 和 `e_de_rad` 保留历史命名，数值单位均为 mas。
- `verify.py` 离线检查最终两表，若存在原始数值文件，也核验逐行索引与残差重建。

## 测量和参考量

`ref.parquet` 逐源记录在 J1991.25 的参考方向 `ra,dec`（度）、`pmra,pmdec`（mas/yr）、`plx`（mas）及五个单参数形式误差。赤经方向位置误差和自行均含 cos δ。对 1997 版补充源，五参数取原始 IH 参考值，形式误差由该版 IAD 重拟合估计，其他辅助列仍保留 Hip2 诊断信息，使用时须看 `method`。`nc` 为分量数，`isol_n` 末位 1 表示随机解，末位 3 表示亮度变化诱发的光心运动（VIM）。

`scans.parquet` 使用以下定义。

| 字段 | 含义 |
| --- | --- |
| source_id, hip, iorb | Gaia DR4 编号、HIP 编号、卫星公转圈号 |
| row_geo, row_res | 各源 Java 原始几何列与残差列的零起算行号，1997 版填 −1 |
| t, pf | 相对 J1991.25 的年数、沿扫描视差因子 |
| s, c | 扫描方向在东、北切向基的投影，依次为 Hip2 的 CPSI 和 SPSI |
| res, sres, sig | 残差、原始或合并后标准误差、缩放后标准误差，均为 mas |
| y | 相对 Hip 参考方向的沿扫描观测量，单位 mas，尚未切换到 Gaia 参考方向，尚未施加参考架转动和透视改正 |

对 Java 版，令 μ、a、j 分别为自行、加速度、加速度变化率在 (s,c) 上的投影，未提供的高阶参数取零。重建式为

```
y = res + pf × plx + t × μ + (t² − 0.81) × a / 2 + (t³ − 1.69 t) × j / 6
```

仅保留 SRES 为正的行。以有效行数减去 5、7 或 9 个拟合参数得到自由度 ν，用星表 F2 反推误差缩放因子 `[1 − 2/(9ν) + F2 √(2/(9ν))]^(3/2)`。该修正使星表形式误差可复算。大 F2 或随机噪声较强的双星可能因此降低了权重，原始误差也保留在表中。将这些扫描用于轨道拟合时，勿再把该源的 Hip 参考五参数作为独立观测加权。

## 校验和局限

| method | 源数 | 扫描数 | 处理 |
| --- | ---: | ---: | --- |
| java_as_is | 9,733 | 1,121,705 | 无需重新配对 |
| java_partial | 549 | 63,950 | 对差 1–4 行的记录搜索几何列删除位置，最小化五参数 χ² 的梯度模 |
| java_htof | 13 | 1,567 | 按 htof 提供的几何列索引处理较多错位 |
| hip1_FN | 12 | 453 | 6 个 VIM，另 6 个无可靠错位索引，改取原始 1997 版 |

错位重排遵循 Brandt 等（2021）提出的经验方法。574 个源有 NRES 大于 NOB 的情况。保留前 NOB 对残差与误差，根据搜索或已知索引删除多余的几何行。四行错位的搜索将同圈多条记录的删除位置限定在圈末。这种重排有歧义，未保证唯一。

1997 版按轨道圈号合并 FAST 和 NDAC。去除小写标记，按 IA9 标准误差和 IA10 相关系数做广义最小二乘加权。用 IA6/IA3 或 IA7/IA4 中分母绝对值较大的一组近似测量时间。观测量由 IA8 加回原始 IH 的视差、自行及对应偏导得到。误差按五参数约化 χ² 的平方根缩放，因子下限取 1。这 12 个源与 Java 版存在参考架和归算差异，含 VIM 的目标还可能受光度变化污染。

`iad_ok` 标记有数据。`iad_strict` 要求采用 Java 版，拒绝数与头部一致，重拟合五个基本参数的最大偏差小于 0.12，最大形式误差差值小于 0.04，单位各为 mas 或 mas/yr。通过的 10,284 源实测最大值分别为 0.03981 和 0.01254 以内。其余 23 源含 12 个 1997 版和 11 个 Java 版，应在候选清单中单列复核。多星混光、光心抑制和随机解需要独立诊断。

## 来源

- ESA [Hipparcos-2](https://www.cosmos.esa.int/web/hipparcos/hipparcos-2)，van Leeuwen（2007）新归算的 Java 2014 版，由 Floor van Leeuwen、Daniel Michalik 于 2021 年提供 ASCII 导出。格式与致谢见 `README_ResRec_JavaTool_2014.txt`。
- ESA（1997）SP-1200，[IAD 查询示例](https://hipparcos-tools.cosmos.esa.int/cgi-bin/HIPcatalogueSearch.pl?hipiId=41201)。
- [Brandt 等（2021）HTOF §4](https://arxiv.org/abs/2109.06761)。`htof.csv` 是 [htof 1.1.5](https://pypi.org/project/htof/1.1.5/) 中未改动的 `htof/data/epoch_reject_shortlist.csv`。许可见 `htof-LICENSE.txt`。

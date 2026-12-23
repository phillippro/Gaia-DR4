# TIC 63082902 的既有紫外曝光

以 Gaia DR4 668547707285277440 为索引，采用 ICRS 坐标 117.99048135°, +18.12637642°，参考历元 2017.5。查询于 2026 年 12 月 23 日执行。结论以当时档案可见记录为限，包括公开的观测元数据。不能据此排除尚未入库、未索引或不公开的观测。

## 检索结果

| 档案 | 核查范围 | 结果 |
|---|---|---|
| HST | [ESA Hubble](https://hst.esac.esa.int/ehst/) 的点查询及半径 5″ 交叠查询，另核对 MAST HST 的 398 条邻近产品记录，含 91 个不同观测 ID | 两个 ESA 查询均为 0 行。最近的 MAST 视场边缘仍在 11.81′ 以外 |
| Swift UVOT | HEASARC [Swift 主表](https://heasarc.gsfc.nasa.gov/w3browse/swift/swiftmastr.html) 42 行，[UVOT 日志](https://heasarc.gsfc.nasa.gov/W3Browse/all/swiftuvlog.html) 182 行，另核对 MAST 187 条产品记录 | 最近的 UVOT 指向 00038713001，中心相距 24.18′。最近的 MAST 足迹边缘在 13.86′ 以外 |
| GALEX | [MAST](https://mast.stsci.edu/) 3,829 条邻近产品记录，含 29 个不同观测 ID | 8 个 ID 覆盖目标，其中 3 个为合成产品，余下 5 次独立访问，均含 FUV 和 NUV |

MAST 产品按天空矩形提取，再用实际圆形及多边形足迹核查。多边形在以目标为中心的球心投影上判定包含关系并求最近边缘。Swift 日志的位置另外用 [17′ × 17′ 视场](https://swift.gsfc.nasa.gov/proposals/tech_appd/swiftta_v17/node39.html) 的半对角线作宽松筛选。主星自行约 48.25 mas/年，5″ 空间容差充分覆盖任务时间内的漂移。UVOT 日志介绍页注明最近一次更新为 2026 年 12 月 19 日。空视场结果不构造流量上限。

[逐波段曝光表](exposures.csv) 保留 GALEX 单次访问中的十组曝光，obs_id 须按字符串读取。使用 00-visits 下的强度图 FITS 主头 EXPSTART 和 EXPEND，以 Unix 秒解释并与 OBS-DATE、TIME-OBS 和 MAST t_min 核对。UTC 开始和结束为整个曝光的日历区间，秒的小数位来自 FITS，不能视作绝对计时精度。实际积分 EXPTIME 会更短。例如 2006 年 2 月 14 日的 FUV 积分为 112 秒，起止时间跨越 117 秒。对相位重叠，采用完整区间给出保守判定，未将空隙当成额外的光子计数。这里不含太阳系质心改正，上层模型在和星历匹配时统一处理。

ra_deg、dec_deg 和 sep_deg 指向视场中心及其与目标的角距离。source_sep_arcsec 是按自行回推后与 [GALEX 单次源表的目标匹配](../../../uv3/63082902_galex_match.csv) 距离，五次均低于 0.55″。FUV 在 2006 年 2 月 14 日和 2009 年 1 月 1 日带有 [256 探测器热区标记](https://galex.stsci.edu/doc/CTM/wiki/Public_documentation/Appendix_A.1.html)，保留计时记录，精密测光应单独标示或剔除。每个波段各自的流量和误差为 µJy。两波段同时曝光只计作一次访问。

## 复算

本目录包含 [查询参数及行数](queries.csv)、经列裁剪的 TAP 快照和逐波段 FITS 主头字段。只需 NumPy、pandas、Astropy 及 requests。在线刷新会覆盖快照与结果表，建议在副本中操作。GALEX 如出现新访问，需先更新 [归档单次匹配](../../../uv3/galex.py)。

~~~sh
python archive.py
python archive.py --refresh
~~~

min_outside_arcmin 为离足迹边缘的最小有符号角距离。正值表示在视场外，负值表示进入视场，UVOT 日志使用外接圆。n_ids_within_5arcsec 按观测 ID 去重，并未将源表、浏览图、合成图等当成额外曝光。对 HST 或 Swift 出现新匹配时，在线程序会停止并提示核查具体产品，不会继续沿用此次的无覆盖判断。

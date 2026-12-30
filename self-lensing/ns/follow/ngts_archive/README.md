# NGTS 公开巡天档案覆盖核查

截至 2026 年 12 月 30 日，TIC 52869343 与 TIC 119830871 均在 NGTS DR1、DR2 已公布的所有巡天场之外。没有取得这两颗星的 NGTS 存档光变。不能由此判断后续巡天、专门跟踪或未公开数据是否包含它们。

[ESO 公开目录列表](https://www.eso.org/qi/catalog/list)中标为 NGTS 的两项为[源表 341](https://www.eso.org/qi/catalog/show/341)与[光变表 342](https://www.eso.org/qi/catalog/show/342)，均为第 2 版，未见第 3 版条目。ESO TAP 本次返回 HTTP 503，交互查询跳转到登录页，未能逐源提取。核查依据为实际下载的 [DR1 说明](https://www.eso.org/rm/api/v1/public/releaseDescriptions/122)和 [DR2 说明](https://www.eso.org/rm/api/v1/public/releaseDescriptions/154)中的观测场表。DR2 表 2 包含 72 个不同场，涵盖 DR1 的全部 24 个场。

| 目标 | 最近的 DR2 场 | 与名义中心角距 |
|---|---|---:|
| TIC 52869343 | NG0616−3345 | 6.78° |
| TIC 119830871 | NG2142+0826 | 32.48° |

从场名 NGhhmm±ddmm 读取近似中心并计算球面角距。单场 2.8° × 2.8°，中心至角点约 1.98°。为容纳场名精度和指向差异，将初筛半径放宽至 3°，两颗星仍无任何相邻场。未假定场名等同精确像素坐标，未试图用目录角距确定边缘目标的像素覆盖。MAST ObsCore 按 obs_collection 或 instrument_name 等于 NGTS 的补充查询未返回记录，主要判断仅依赖上述 ESO 场表。

使用 Python 3 与 Poppler 的 pdftotext。在本目录执行 python check.py 即可重新下载两份档案说明与 ESO 目录列表，核对版本并生成 coverage.csv 和 public_sources.csv。可设置 NGTS_CACHE 指定缓存位置。若 ESO 更新了列表，脚本将提示复核。原文档及受访问限制的内容均不随附。

Based on data obtained from the ESO Science Archive Facility with DOI [10.18727/archive/45](https://doi.org/10.18727/archive/45).

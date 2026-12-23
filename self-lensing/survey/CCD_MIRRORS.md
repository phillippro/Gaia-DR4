# Gaia DR4 CCD 测光的替代入口

ESA 发布的 [CCD 数据模型](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry_ccd.html) 给出每次过境的九个 AF 测量以及 12 项处理标记。代码按同一时标、AF 位掩码和误差系数处理多种序列化方式，保留 source_id 和 transit_id 整数精度。不同镜像来自同一 Gaia 观测，只能用于传输验证。不要重复计数。

## Gaia@AIP

[数据投递接口](https://gaia.aip.de/cms/services/data-delivery-service) 支持单次最多 1,000 个源。输入 CSV 仅要求一列 source_id。此脚本选择每组 600 个源，最多同时管理两组任务。先执行异步 TAP，再对该 TAP 结果按源请求 epoch_photometry_ccd，保留原始 VOTable。请将 .tap 与 .job 状态文件留在本机，避免公开临时任务地址。队列超时可原命令重试，保留缓存目录使脚本继续查询已有任务。

```bash
python aip_ccd.py requested.csv --root aip
python as_npz.py aip/*.vot --correction inputs/AdditionalErrorsGccd.csv --out aip_phot
```

## Flatiron 单源复核

[Flatiron](https://users.flatironinstitute.org/~gaia/) 提供镜像，批量传输应使用 Globus。以下脚本用于少数目标的独立复核。它要求 pyarrow、requests、pandas、numpy 和 astropy。稀疏读取另需 thriftpy2。先取带区域和扇区的官方校验清单，通过编号高位定位 HEALPix 分区，再按各文件的 source_id 范围二分。按列取 OffsetIndex 对应的数据页，在内存中复原只包含所需页的单列 Parquet，再交给 PyArrow 解码。对于缺页索引、格式变化等，可用 flat_ccd.py 取整个行组比对或回退。按页或行组读取均未校验整文件 MD5，若本地已有完整文件可核对清单。

```bash
python flat_sparse.py 1926359322647000448
python as_npz.py 1926359322647000448_sparse.parquet --correction inputs/AdditionalErrorsGccd.csv --out flat_phot
# 需要全行组复核时
python flat_ccd.py 1926359322647000448
```

BHOI-131 的 84 条原始记录已用完整行组与稀疏读取交叉核验，七列全部元素逐一相同。BH 38 与 BHOI-131 的 Gaia@AIP、Flatiron 及 ESA 原始测量独立读取后，按 transit_id 对齐，经过筛选的 91 与 83 次过境结果一致。镜像不能提供增量采样。

2026-12-23 的分组验证中，600 个源返回 55,126 次原始过境，547 个源返回 53,712 次原始过境。1,147 个源全部有数据。单独统计这次 AIP 请求，951,180 个有限 AF 通量中有 872,099 个通过质量和过境筛选，保留 103,657 次过境。部分源的其他镜像数据也已下载。请按源号合并，不将这里的数字与其他批次直接相加。输入表与本地数据目录均按同一套命令传入时可以运行 `python verify_ccd.py aip_phot flat_phot` 逐源比较两个目录中的公共过境。

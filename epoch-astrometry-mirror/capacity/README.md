# 全天容量估算的复核方法

2026 年 12 月 22 日。这里的抽样只用来估计磁盘和传输要求。工具不会从网络下载数据，也不会清理亮星任务的任何文件。

## 文件与口径

- ESA [Gaia DR4 表 18.19](https://gea.esac.esa.int/archive/documentation/GDR4/Catalogue_consolidation/chap_cu9cva/sec_cu9cva_ingestion/ssec_cu9cva_ingestion_counts.html) 给出压缩 Parquet 表的近似大小。逐历元天测共 129,625,750,708 行，约 62 TB。GaiaSource 约 586 GB。两表从零开始按约 62.6 TB 估算，未统计附加文件、重试和协议开销。全程使用十进制单位。
- [Flatiron 镜像](https://users.flatironinstitute.org/~gaia/) 的两个 MD5 清单随包提供，列出了各区全部文件。两个表的行有不同意义，天测表每行对应一次源过境，主表每行对应一个源。
- sample24.csv 每行是一个分层样本。按 NESTED HEALPix 起点顺序排列天区，区内按路径排序。将 211,290 份天测文件按序号近似等分为 24 组，第 i 组从 floor(i × 211290 / 24) 到 floor((i+1) × 211290 / 24) 之前，i 从 0 开始。每组用 Python random.Random(20261222) 依次调用 randrange 抽一份，再用 random.Random(702+i).choices 按行组大小抽一个行组。表内 stratum 从 1 开始，row_group 从 0 开始。通过 HTTP Range 读取 Parquet 文件元数据和所需列。源 ID 按整数精确匹配相同天区主表。该抽样只读取所需字节，不代表完成了源文件的 MD5 校验。
- rows 是抽中行组的全部过境数，finite 是匹配到有限平均 G 的过境数，faint 是严格大于 16 等的过境数。比例以全部过境为分母。每组的 faint / rows 按 files_in_stratum × full_rows 加权，得到约 93%。这里估算的是记录占比，不能用来代替独立源占比。24 个天区无法覆盖所有天区差异。
- encoding4.csv 记录实际写出的字节数。用试区 801032 第一个完整分片，加上 24 组中暗星占比较低、接近中间和较高的 121、90321、A0323 三个行组。完整试区中的这个分片经发布方 MD5 核对。其他三个行组补读全部列后分别压缩。original_group_bytes 是输入行组的字节跨度，在 801032 则是输入文件总大小。没有对未读的分片做完整性声明。
- 四组共 1,351,959 条暗星过境。PyArrow 27.0.0 使用 select_faint.py 中的分批写出方式，DuckDB 2.0.1 使用筛选后 COPY TO 并以 ZSTD 压缩。相同输入下，两种输出都通过了行数、源与过境联合键的唯一数、全列逐行散列的异或与总和检查。二者的文件编码与压缩大小不同。每种方法的总字节数除以总行数，再乘预计全天暗星过境总数得到估算值。软件版本、行组大小和天空区域均可能改变结果，文件大小只用于规划。
- 建议先跑数个不同密度的完整分区。记录每区暗星文件总字节数与 SUCCESS.json 的 transit_rows，再用合计字节数除以合计暗星行数，更新每行的空间估算。每 TB 为 10 的 12 次方字节，1 TiB 为 2 的 40 次方字节。机器已有数据、RAID 开销、其他任务和备份需独立预算。

## 在工具包根目录运行

80 TB 新版请使用下面前两个命令估时，试区验收改用 python dr4_mirror.py status --root "$ROOT"。第三个命令只适用于保留了旧版 reports 目录的数据。

```bash
python capacity.py --gbps 1 --eff 0.70
python capacity.py --MBps 35 --reuse-tb 12
python capacity.py --root "$DATA" --check-region 801032
```

第一个命令以分给暗星任务的带宽估计。第二个命令按可复用的原始文件和实测有效 MB/s 估计，速率按成功接收的数据量除以实际用时计算，无需再乘利用率。第三个命令读取已校验的本地天测和对应源索引，检查暗星源数与过境数，依赖 DuckDB。它只核对计数，原始文件的完整性仍由 gaia_dr4.py verify --export-sources 校验。

新版完成任一分区的 sync 即可按源号查询该区。以下为旧版的补充说明。代码中 check_region 的 SEMI JOIN 同样适用于日后提取所需源，将计数改成希望读取的列即可。若选择只保留独立的暗星表，原始区必须先在其他存储可靠归档并验收，工具不会自动删除分片。不要为节省空间删除运行中的任务文件。

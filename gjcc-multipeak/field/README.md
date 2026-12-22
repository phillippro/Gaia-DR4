# Gaia DR4 的 G<16 分区母样本

## 区域抽取与数据边界

这份文件夹用真实 Gaia DR4 的过境时间、扫描角、沿扫描方向视差因子和误差构建注入模板。星表来自 [Flatiron 公开镜像](https://users.flatironinstitute.org/~gaia/dr4/)，独立的交叉核验来自 [ESA Gaia Archive](https://gea.esac.esa.int/archive/)。数据归功于 ESA 的 Gaia 任务与 DPAC。请遵循 [Gaia 的致谢要求](https://www.cosmos.esa.int/web/gaia-users/credits)。

1. 在先前取得的 1,788 个区域清单中，按首字符 0 至 9、A、B 对应的 12 个 HEALPix 基区分层。候选区要求 GaiaSource 只有一个 Parquet 文件，排除既有试验区 801032。每个基区的区域名按字典序排列，用 Python 的 random.Random(261222) 依次各抽一个。额外加入 801032 作为第 13 个区域，序号为 0。areas.py 可离线核对所选区域、文件名和序号。
2. 每个区取完整的 GaiaSource 主表和第一个 EpochAstrometry 文件。后者按 source_id 非递减排序，每份约 62.5 万条过境记录。以该文件最小源号为下限，最大源号为不含上限，截取 GaiaSource 主表中的所有有限 G<16 记录。上边界不纳入，避免末尾跨文件源截断。不是按星等先排序再截取。筛选时未要求目标已知为单星、双星，亦未参考 NSS、OpenOrbit、RUWE、视差、质量、颜色、过境数或拟合结果。保留没有历元、无有效历元和缺测光谱字段的源。
3. 在每个上述 ID 范围内，按整数 source_id 与 EpochAstrometry 精确对应。对比的是同一 DR4 版本。该方法没有额外将其他不同编号的 winning_source_id 记录合并。对每个源用 gaiamock 1.1.0 公开的 reduce_epoch_astrometry 处理全部原始 CCD，G<6 时使用 gate-4 规则。折叠过境、拒绝混叠及多峰、检查 AGIS 使用标志与 CCD 标志、离群点裁剪、带权平均均由原程序执行。同一源重复 transit_id 至多保留一条。
4. 区域清单只选择某些大小的文件和每区开头的一个子片，抽样单位没有按星数或面积加权。每个子片的天区面积和星数也不同。因此该样本是分布在多个天区、以 G 截断的观测母样本，不能直接估计全天的发生率。各源的单星、双星属性未知。模拟负例不能用这些源的原始天测值直接充当。母样本、具有有效采样的源、物理注入需要的主星信息可用源、实际被抽作模板的源是不同层次。

## 实际获取与筛选

共 6,691 个 G<16 主表源。12 个在对应的分片中没有同编号历元。625,690 条原始过境中 530,346 条通过公开版过境质控。每源保留过境数的中位数为 74，有 188 个源保留数为零（包括上述 12 个）。最亮源 G 为 7.121，这次没有实际用到 G<6 的例外处理。

| 星等 | 母样本 | 至少 30 个有效过境且跨度至少一年 | 再要求原始视差与其误差之比至少为 5 |
| --- | ---: | ---: | ---: |
| G<10 | 62 | 60 | 56 |
| 10≤G<12 | 359 | 353 | 331 |
| 12≤G<14 | 1,440 | 1,377 | 1,275 |
| 14≤G<16 | 4,830 | 4,615 | 4,212 |
| 总计 | 6,691 | 6,405 | 5,874 |

## 随包内容

- files.csv 与 verified.csv 列出 26 个原始 Parquet 的相对路径、校验值和大小。draw_check.txt 存放本次使用的两个发布方清单的 SHA-256。完整大文件按需下载。区域名（含前导零或字母）须以字符串读取，源编号、过境编号均须按十进制字符串或 int64 读取。
- selection.csv 是全部 G<16 主表记录及辅助元数据，status.csv 为每个源的真实过境数、保留数、基线、误差尺度等。bin 取 0、1、2、3 依次表示 G<10、10≤G<12、12≤G<14、14≤G<16。前一个表的 random_index 是 Gaia 的原始随机索引，不是本项目设计的模型分数。
- SB.json.gz 的文件名沿用程序输入格式，目录内容为普通天区 Gaia 源。使用 Python 的 gzip.open(path, 'rt') 和 json.load 读取，以 source_id 的十进制字符串为键。每个条目提供 summary、metadata 和 epochs。t_ast_yr 是以 J2017.5 为零点的 TCB 儒略年，psi 是弧度，plx_factor 无量纲，ast_obs 是实测沿扫描位置，ast_err 是形式误差，单位均为 mas。手动拟合使用 ast_err 乘一次 summary.k，调用 fit_catalog_solution 时传未乘的 ast_err，由软件处理尺度。正式模拟只取其观测设计及噪声标度，无需将同一实测视差项加两次。
- regions.json 提供每区起止编号和文件记录数。quality.json 和 group_counts.csv 给出总体、按区、按星等分箱的原始计数。n_cadence 要求至少 30 个有效过境且首末跨度至少 1 年。n_pi5 是原始视差除以其误差至少为 5 的数量，n_good_pi5 为两者交集。这只是质量描述，最终质量/距离与注入条件另见主实验说明。无源的分区与星等交叉单元可能省略，计数视为零。
- mirror_crosscheck.csv 是选取一小组对象进行的独立数据通道复核，检查两边 source_id、transit_id 以及同版程序处理后的五列数值。checks/ 为对应的原始 ESA DataLink XML。此次 6 个抽查源的 489 个有效过境逐条核对，时刻、扫描角、视差因子、沿扫描位置和误差五列最大绝对差均为零。此处核对的是同一批原始观测在不同数据通道的一致性。

## 离线复核与重建

在本目录运行。前两行仅需标准库，第三行还需要 NumPy、astropy 和 gaiamock==1.1.0。若已缓存 XML，可使用缓存离线核对。检查几颗源的交叉数据不能保证整个 Gaia Archive 的所有记录都相同。

```bash
python -B areas.py
python -B audit.py
python -B verify_esa.py
```

如需重建原始 CCD 处理，建议把本目录脚本与清单复制到独立工作目录，需要至少 10 GB 临时空间、NumPy、PyArrow 和 gaiamock==1.1.0。原始大文件下载将按校验结果跳过已完成的文件。初次使用新版本数据时须先清空新工作副本的 parts 缓存并检查发布方清单是否变化。

```bash
python -B grab.py
python -B roster.py
python -B reduce.py
python -B audit.py --recheck-raw --write
```

更新时，audit.py 优先使用该目录的未压缩 SB.json。若要对比发布方 MD5 清单，请将 Astrometry/EpochAstrometry/_MD5SUM.txt 和 GaiaSource/_MD5SUM.txt 按原结构放在同一个目录下，将该目录作为参数传给 areas.py。数据处理见 [OpenOrbit 论文](https://arxiv.org/abs/2612.30798) 及 [gaiamock 代码](https://github.com/kareemelbadry/gaiamock)。

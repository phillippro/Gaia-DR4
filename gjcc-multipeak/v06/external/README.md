# GJCC 0.6 版独立盲测天区

本目录整理 12 个留出天区的 Gaia DR4 天测观测和主星参数。划分、恒星质量选择和过境质控均先于模型计分。这里没有使用任何伴星检出结果、候选峰分数、已知轨道或模拟真值。所有源号保留整数，区域字段使用字符串以保留前导零。

## 抽区和独立性

- 以 [Flatiron Gaia DR4 镜像](https://users.flatironinstitute.org/~gaia/dr4/) 的 GaiaSource 与 EpochAstrometry 校验清单为据，逐区统计 1,788 个区域的文件数，保存在 `field/all_regions.csv`。抽样范围仅含一个 GaiaSource 分片的区域。
- 从旧 9 个训练区、4 个校准区、0.4 和 0.5 的各 5 个测试区提取 23 个历史区域。排除与任一个历史区域共享同一一级 HEALPix 父区的候选。另从 `epoch/split.csv`、`newtest/selection.csv`、`rv/sample.csv` 提取 2,133 个独立源号，包括曾被抽入 RV 名单但未参与最终验证的源。根据源号编码，将含任一这些目标的整个分区排除。
- 将可用区域按 12 个 HEALPix 基区分层，每层按字符串排序，用 Python 的 `random.Random(271231)` 依次各抽取一个。基区 4 经前述排除后没有符合条件的区域，从其余可用且一级父区未重复的候选中补抽一个。12 片来自 11 个基区，彼此的一级父区均不同。抽样代码和清单位于 `field/areas.py` 及 `field/files.csv`。
- 新母样本与开发区、校准区、0.4 测试区、0.5 测试区的实际恒星最近角距分别为 12.871、11.588、12.607、6.215 度。12 片之间最近的两颗不同区母星相距 29.345 度。这里的距离依据实际母星位置，不能解读为区域边界距离。源号交集均为零。

## 样本构建

每片读取 GaiaSource、EpochAstrometry 和 ApXp 的首分片，各文件的 MD5 与镜像公布值逐一比较。36 份文件的路径、大小及核验记录保存在 `field/verified.csv`。为防止末尾跨分片截断，取首个过境源号至末源号之前的所有 G<16 主表源。按 gaiamock 1.1.0 的公开逐过境算法做质量筛选，保留测量不充分或完全没有过境的源在母样本中。未按照 RUWE、NSS 收录情况、轨道解或模板评分预筛。

| 区域 | G<16 | 天测合格 | 可注入 | G<12 | 12–14 | 14–15 | 15–16 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 02312 | 411 | 396 | 396 | 17 | 69 | 118 | 192 |
| 1230 | 1,142 | 1,087 | 1,085 | 57 | 230 | 297 | 501 |
| 2030 | 671 | 640 | 637 | 49 | 167 | 143 | 278 |
| 31211 | 338 | 324 | 324 | 21 | 64 | 77 | 162 |
| 53013 | 792 | 754 | 744 | 30 | 133 | 194 | 387 |
| 612 | 826 | 775 | 773 | 43 | 174 | 211 | 345 |
| 7021103 | 155 | 148 | 146 | 0 | 11 | 45 | 90 |
| 8132 | 764 | 719 | 719 | 66 | 165 | 187 | 301 |
| 90320 | 510 | 483 | 480 | 16 | 98 | 113 | 253 |
| A03021 | 157 | 148 | 147 | 1 | 21 | 46 | 79 |
| B2211 | 605 | 582 | 582 | 20 | 98 | 155 | 309 |
| 731013 | 195 | 188 | 188 | 2 | 24 | 64 | 98 |
| 全部 | 6,566 | 6,244 | 6,221 | 322 | 1,254 | 1,650 | 2,995 |

上表后三步的口径分别为母样本、至少 30 次合格过境且时间基线至少 1 年、再要求导出的物理量有效且有正 FLAME 质量。右四列只分解可注入宿主。物理注入以 `host/hosts.csv` 的 `g_bin` 为准。过境质控表 `field/status.csv` 内的 `bin` 沿用旧明亮样本的 10、12、14 等分界，不应与物理注入星等档混用。基区 7 中的 7021103 片没有 G<12 的可用宿主。各片母样本大小和星等构成不同，分层配额按全部天区合计，不能假设各片的注入数相同。

共 614,710 条原始观测，其中 506,046 次过境通过质量筛选。主星质量和距离来自星表估计，未将经验质量代理值纳入注入样本。距离方案与 0.5 版一致。在 6,221 颗可注入恒星中，5,745 颗采用偏置修正后的正视差，另 43 颗因偏置字段缺失而采用未修正正视差，均要求视差的信噪比至少为 5。其余 433 颗使用 GSP-Phot 距离。恒星参数确有测量误差，注入恢复率对这批输入条件成立。没有把全部 12 个分区的所有分片或整个 G<16 全天样本都纳入本组试验。

使用 [ESA Gaia Archive](https://gea.esac.esa.int/archive/) 的 14 份单独 ADQL 回执，逐个源号检查 ApXp 记录。6,566 个母样本中，6,490 个有匹配的 ApXp 行，6,466 个质量非空。记录是否存在、FLAME 标记及 32 位浮点物理量均与镜像一致。

## 离线复核

从主项目进入本目录运行。在包含旧区完整母样本和数据清单的工作副本可运行最后两条，离线复算源号隔离及最近角距。请正常开启 Python 断言。

```bash
cd v06/external
python -BS field/areas.py
python -BS field/audit.py
python -B host/from_mirror.py --out hosts_check.csv
cmp host/hosts.csv hosts_check.csv
python -B host/crosscheck.py
python -BS check.py
python -B skycheck.py
```

## 重新提取原始观测

建议在独立副本中使用随包的 `field/files.csv`。在本目录执行 `python -B extract.py --jobs 3 --release`。程序逐区域下载，同时校验原始文件，完成筛选后释放其本地临时分片。可在 `field/parts/` 中断点续跑。需要完全重提取时，使用没有该缓存的工作副本。若保留原始分片，去掉 `--release` 并准备 8 GB 以上可用空间。已保存原始分片时可以用 `python -BS field/audit.py --recheck-raw` 复核。

用 `python -B host/crosscheck.py --download --write` 可以核验 ApXp 与 ESA 回执，默认复用 `host/tap/` 内的响应。需要重新查询时，在副本中先将旧回执目录改名备份。若重新生成输入清单，可从镜像下载 GaiaSource、Astrometry/EpochAstrometry、Astrophysical_parameters/ApXp 三个子目录的 `_MD5SUM.txt`，按对应路径存于本地同一上级目录 M，核对 `field/md5_sources.json` 的指纹后，执行 `python -BS field/areas.py M M/Astrophysical_parameters/ApXp/_MD5SUM.txt`。压缩文件的字节指纹依赖 zlib 实现和版本。

观测数据来自 ESA 与 Gaia DPAC。公开使用时请遵循 [Gaia 数据致谢](https://www.cosmos.esa.int/web/gaia-users/credits) 及对应数据版本所列要求。过境预处理使用 [gaiamock](https://github.com/kareemelbadry/gaiamock)。

# GJCC 0.5 独立测试天区

此目录保留新五区的观测、抽样代码、下载清单、质量汇总、恒星参数与查询回执。选区、抽取主表、处理观测和取得恒星质量时没有使用待评估管线的入选结果、可靠性分数或周期真值。

## 天区及独立性

1. 候选来自 `field/all_regions.csv`。每个区域只允许含一个 GaiaSource 文件。排除旧 13 个开发区和 0.4 版的 5 个独立测试区，以及所有与之共享一级 HEALPix 父区（区域名的前两个字符）的区域。见 `field/exclude.txt`。
2. 在 HEALPix 基区 1、3、5、8、A 中，将候选按字符串排序。用 Python 的 `random.Random(271227)` 依次各抽一个。为隔离旧的亮星验证源，再用源号编码检查整片区域是否包含 `epoch/split.csv` 或 `newtest/selection.csv` 中的源。初抽的 1202 大区含有旧 SB1 验证源 889469138383147648，虽在实际首个历元分片之外，仍在任何模型评估前按同一随机序列补抽 101 替代。其余四区全部保留。代码见 `field/areas.py`，两张附加清单的源号见 `field/extra.csv`。
3. 新五区的整个区域与上述旧天区无前缀重叠。新五区所有母星同旧开发、0.4 版测试、早期亮星样本的源号交集均为零。实际母星与旧开发、0.4 版测试母星之间的最近球面角距分别为 12.790° 与 25.940°。角距针对实际样本，不能理解为区域边界距离。见 `check.py`、`skycheck.py`、`counts.json`、`separation.json`。

## 观测与恒星参数

各区的 GaiaSource 主表、EpochAstrometry 首分片和 ApXp 分片均取自 [Flatiron Gaia DR4 镜像](https://users.flatironinstitute.org/~gaia/dr4/)。15 个文件均通过发布方 MD5 校验。主星候选取完整历元分片源号范围内的所有 G<16 主表源，排除首分片最后一个源号以避免跨片截断。没有按 RUWE、轨道标志或 NSS 分类筛选。采用 gaiamock 1.1.0 的逐过境处理，依照来源标定误差。325,108 次过境中有 261,738 次通过质量控制。至少 30 次合格过境且跨度至少 1 年的源有 3,489 个。

| 天区 | G<16 主表 | 天测合格 | 可注入 | G<12 | 12–14 | 14–15 | 15–16 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 101 | 1,264 | 1,208 | 1,205 | 85 | 278 | 331 | 511 |
| 3223 | 628 | 598 | 595 | 32 | 121 | 149 | 293 |
| 5002 | 818 | 774 | 771 | 49 | 182 | 190 | 350 |
| 831 | 593 | 565 | 563 | 51 | 145 | 143 | 224 |
| A12033 | 353 | 344 | 344 | 9 | 45 | 92 | 198 |
| 合计 | 3,656 | 3,489 | 3,478 | 226 | 771 | 905 | 1,576 |

四个星等档按可注入宿主统计，左闭右开。物理注入使用 `host/hosts.csv` 的 g_bin，分界为 12、14、15。观测质控沿用旧表中 bin 的分界 10、12、14，两者不能互换。source_id 读为十进制字符串或 int64，region 和 flags_flame 读为字符串。

物理参数以镜像 ApXp 为准。另通过 [ESA Gaia Archive](https://gea.esac.esa.int/archive/) 按精确源号查询 gaiadr4.ap_xp，保存 7 组 ADQL 和回执，共 3,611 条记录，3,605 条含有限质量。对所有源，对照是否有回执、标志与各数值字段，结果一致。镜像整理表和 ESA 回执整理表按主星顺序输出后字节相同。使用正 FLAME 质量与有效距离，排除经验质量替代项。3,478 个可注入源中，偏置修正后视差信噪比至少为 5 的有 3,212 个，缺少偏置字段而用原视差的有 20 个，其余 246 个采用 GSP-Phot 距离。可注入样本包含 FLAME 不确定度较大的源。输入质量为星表估计值，不能当作精确的真实质量。样本覆盖局部天空及完整源号区间，无法直接代表整个 G<16 全天族群。

## 离线复核

从项目根目录进入本目录。前两项仅需 Python 标准库，`skycheck.py` 需要 NumPy 与 SciPy。避免关闭 Python 断言。与原版实验相同，`field/SB.json.gz` 已保留逐过境输入。常规复核或运行不需要重新下载原始分片。

```bash
cd multi/external
python -B field/audit.py
python -B check.py
python -B skycheck.py
python -B host/from_mirror.py --out hosts_check.csv
cmp host/hosts.csv hosts_check.csv
python -B host/audit.py field
cmp host/mirror.csv host/flame.csv
```

## 可选的原始重提取

请在独立工作副本内执行，预留 5 GB。默认重用随包的 ESA 回执。若希望在线重取 ESA 回执，在副本中先将 `host/tap` 改名备份。先运行下载，再逐区归并。若使用 `gather.py --release`，处理完每片后将删除该片的两份新下载数据，需以已记录的 `field/verified.csv` 为准并去掉 `--recheck-raw` 选项。命令从本目录执行。

```bash
python -B field/areas.py
python -B field/grab.py
python -B gather.py
python -B field/audit.py --recheck-raw --write
gzip -n -3 -c field/SB.json > field/SB.json.gz
python -B host/mirror.py
python -B host/from_mirror.py --rebuild
python -B host/audit.py field
python -B check.py
python -B skycheck.py
```

上游命名与指纹见 `field/files.csv`、`field/draw_check.txt`、`field/verified.csv` 与 `host/ap_md5.txt`。如需用完整校验清单重建 `field/files.csv`，可将含 GaiaSource/_MD5SUM.txt 和 Astrometry/EpochAstrometry/_MD5SUM.txt 的本地上层目录传给 `field/areas.py`。ApXp 完整清单 Astrophysical_parameters/ApXp/_MD5SUM.txt 本次下载的 SHA-256 为 0cc0c082200f64e982fecf1c9f10f10be1b44d7fe439a854ee3ce5676ca55715。未压缩 SB.json 的 SHA-256 为 b3de3b8b530a862dd4c46f37fa34e88bfc29e1ac4391157d5e01185de42d2122。跨平台复算可先比较未压缩内容，再检查压缩软件差异。

观测来源为 ESA Gaia 与 DPAC。使用数据时遵循 [Gaia 致谢要求](https://www.cosmos.esa.int/web/gaia-users/credits)。误差与预处理软件见 [gaiamock](https://github.com/kareemelbadry/gaiamock)。主序星光度关系等说明见项目顶层 host/README.md。

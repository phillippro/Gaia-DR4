# 外部盲测的五个新 Gaia DR4 天区

这里归档观测数据和选样依据。复核时无需重新下载原始 CCD 分片。样本构建只读取目录、逐过境数据和恒星参数，未读取任何管线的搜寻得分、轨道质量或误报数。

## 选择与数据链

1. 之前 13 个子区全数排除，见 field/exclude.txt。以 field/all_regions.csv 中仅含一个 GaiaSource 文件的区域为候选，按字符串升序排列。Python 的 random.Random(271223) 在 HEALPix 基区 0、2、4、6、9 中顺序各取一个，得到 03212、2212、4332、633、92120。区域名和四位 flags_flame 按字符串读取，源号为十进制文本或 int64。新旧区域不互为层级前缀。用 check.py 对比原有 field/selection.csv、epoch/split.csv 和 newtest/selection.csv，源号交集均为零。
2. 使用 [Flatiron Gaia DR4 镜像](https://users.flatironinstitute.org/~gaia/dr4/) 的每区 GaiaSource 与首个 EpochAstrometry 分片。对应的 10 个文件通过发布方 MD5 校验，文件名与摘要见 field/verified.csv。保留首个天测分片最小源号至最大源号的左闭右开区间内所有 G<16 主表源。排除末端源以避免跨片截断。没有按 RUWE、已有目录分类结果或任何方法的拟合是否成功筛选。
3. 按十进制整数 source_id 关联过境。使用 gaiamock 1.1.0 的 reduce_epoch_astrometry 合并 CCD 和应用观测质控。原始 311,436 次过境，保留 245,618 次。每颗星至少需 30 次有效过境且时间跨度至少 1 年。具体过境时刻、扫描角、视差因子、观测值、形式误差、误差缩放系数和元数据见 field/SB.json.gz。
4. 对所有 3,024 颗母星向 [ESA Gaia Archive](https://gea.esac.esa.int/archive/) 提交 gaiadr4.ap_xp 精确源号查询。host/tap 保存每次查询及返回结果。查询涵盖全部源，2,988 颗有返回记录，2,978 颗有有限质量。另下载五个通过 MD5 校验的 Flatiron ApXp 分片，逐字段复核。源号、质量标志和各数值字段在 float32 精度下相符，见 host/crosscheck.json。
5. 使用 FLAME 正质量和有效距离。优先取偏置修正后的正视差，信噪比至少为 5 时反演。无偏置字段时使用原视差。其余使用有效 GSP-Phot 距离。三类计数依次为 2,624、16、220。沿用原项目 host/hosts.py。主质量条件为 usable、valid 均为 True 且 method 为 FLAME。条件外的经验主序估计不进入物理注入。host/availability.json 的 eligible 同时包含经验主序项，正式分母以 counts.json 的 n_selected 为准。
6. 单个天区的面积、星数和扫描模式均不同。五个子区用于独立评估整个搜寻流程的转移性能，无法直接推导全天双星发生率或真实候选纯度。注入标签来自模拟，模板恒星是否存在真实伴星未知。

| 区域 | G<16 主表 | 天测合格 | 物理注入模板 | G<12 | 12–14 | 14–15 | 15–16 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 03212 | 314 | 298 | 295 | 7 | 50 | 79 | 159 |
| 2212 | 371 | 359 | 358 | 31 | 88 | 101 | 138 |
| 4332 | 838 | 788 | 787 | 44 | 170 | 197 | 376 |
| 633 | 920 | 863 | 860 | 63 | 224 | 216 | 357 |
| 92120 | 581 | 561 | 560 | 22 | 100 | 129 | 309 |
| 合计 | 3,024 | 2,869 | 2,860 | 167 | 632 | 722 | 1,339 |

field/selection.csv 与 field/status.csv 中 bin 仍采用原始观测质量汇总分界 10、12、14。物理注入、上表及主结果采用 host/hosts.csv 的 g_bin，分界为 12、14、15。各组左闭右开。

## 核查与复现

以下命令从项目根目录进入本文件所在目录后执行。前两行 Python 命令使用标准库，离线检查既有观测及重叠情况。校验时不要用 -O 禁用断言。

```bash
cd hybrid/external
python -B field/audit.py
python -B check.py
```

若需从原始观测重算，请按根目录指定版本安装依赖，并在独立工作副本中预留至少 5 GB。下列命令重用随包的 TAP 回执。如果需重新查询 ESA，请仅在独立副本中将现有 host/tap 改名备份再运行 gather.py。镜像重取是可选的一致性核对。GNU gzip 1.13 的 -n -3 用于重建相同的归档字节。不同平台可对照未压缩的 SB.json 的 SHA-256，值为 bb4e9236ad970226fc0fafc2058d0f301840c7bfe7b80354c3fb94f2300eeea6。

```bash
python -B field/areas.py
python -B field/grab.py
python -B gather.py
python -B field/audit.py --recheck-raw --write
python -B host/audit.py field
python -B host/mirror.py
gzip -n -3 -c field/SB.json > field/SB.json.gz
python -B check.py
```

项目归档包含源数据提取脚本、取样字段、精简观测与 ESA 查询回执。field/files.csv 由两个发布清单生成，清单的 SHA-256 见 field/draw_check.txt。若要从清单重新生成该表，可向 field/areas.py 传入包含 GaiaSource/_MD5SUM.txt 和 Astrometry/EpochAstrometry/_MD5SUM.txt 的本地目录。host/ap_md5.txt 是 ApXp 公布清单中对应五个原始文件的记录。

数据来自 ESA Gaia 任务及 DPAC。使用时请遵循 [Gaia 致谢要求](https://www.cosmos.esa.int/web/gaia-users/credits)。误差与处理程序见 [gaiamock](https://github.com/kareemelbadry/gaiamock)。主星估计和主序星光度关系的具体来源见项目根目录的 host/README.md。

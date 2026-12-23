# 既有双星与轨道文献索引

2026 年 12 月 23 日对 10,307 个目标执行外部星表核查。目录匹配按恒星或多星系统计数，同一系统可能含多个轨道和伴星。因此，命中后还需核对具体分量及周期，未命中也不能证明新发现。

| 检索目录 | 输入记录 | 严格匹配的源数 | 有 5–50 年周期的源数 |
| --- | ---: | ---: | ---: |
| SB9 | 4,079 个系统，5,099 条轨道 | 178 | 62 |
| ORB6 | 4,051 条轨道 | 124 | 37 |
| 两表去重 | | 282 | 91 |

另有 19 个源存在需核查的关联，其中 3 个也有其他严格匹配。保守筛查可用 `known_any | check_any` 标记这两组共 298 个源。已发表解包含旧解、不同分量、低等级和固定参数解，不能直接作为质量确认或等质量双星判据。

## 文件与方法

- `hip_hd.csv` 匹配 ESA Hipparcos 主表 I/239/hip_main。样本 HIP 全部命中，HD 非空 8,829 个，其中 9 个对应的 HD 在完整 Hipparcos 表中不唯一。保持为空的 1,478 个 HD 未作推断。`hip_mult` 为 H59，C 表示分量、G 加速度、O 轨道、V 光变相关位置变化、X 随机解。`hip_proxy` 与 CCDM 可用于排查邻星。688 个 C 标记不都代表等质量系统。
- `known.csv` 附加逐源标记。`sb9`、`orb6` 和 `known_any` 表示至少一条严格匹配。`*_5_50` 同时要求其中至少一个文献周期落入闭区间，1 年按 365.25 天。`sb9_two_K` 表示至少一条严格记录给出正 K2，涉及 56 源，包含可能固定的参数。`*_check`、`check_any` 对应待核查记录。
- `hits.csv` 每条匹配占一行，`catalog_id` 分别为 SB9 Seq 或 ORB6 WDS。`record` 是 VizieR recno 或原始文本行号，`pair` 是分量说明或发现者代号，`ref` 是文献码。SB9 的 K1、K2 单位为 km/s。ORB6 以 `a_unit` 识别半长轴单位，a 为角秒，m 为毫角秒。两表的 `grade` 含义不同，ORB6 中 1 为最优、5 表示未确定、9 为天测双星，SB9 中 5 为最优。
- 以 DR4 的 J2017.5 位置和自行线性外推至 J2000，对比星表方向。`secure_id` 要求角距小于 5″，且 HIP 一致，或星表缺 HIP 并且 HD 唯一且一致。其余同编号记录和 10″ 内邻星保留待查，`sep_as` 是角距（角秒）。大角距的同编号记录可能是其他分量或编号冲突。`hd_mismatch` 提醒 HD 不同，可能指向另一分量。HIP 42173（HD 72946）在 ORB6 有 16 年条目，坐标偏离 8.653″，列入待查。HIP 43491 和 37480 在 SB9 有 0.1″ 内位置对应，并有同号 Gaia DR3 别名，因缺 HIP、HD 佐证而只标记待查。DR3 与 DR4 编号相同没有作为独立匹配条件。

## 复现与来源

在本目录执行 `python make.py`。需要上一级 `parent.csv` 和 Python 的 requests、numpy、pandas、scipy。脚本保留 Gaia 64 位整数编号，按需下载公开星表。输入表移除空行及注释后的 SHA-256 在 `tables.sha256`。外部表会更新，核验摘要不一致时会提示。

- ESA（1997），[Hipparcos 主表 I/239](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I/239/hip_main)。
- Pourbaix 等（2004），[SB9，VizieR B/sb9 的 main、alias、orbits](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=B/sb9)。[SB9 官网](https://sb9.astro.ulb.ac.be/) 说明 2025 年 6 月 24 日起由 [SBX](https://astro.ulb.ac.be/sbx) 接替。本次使用 VizieR 提供的 SB9 快照，未取得 SBX 的完整新增记录。
- USNO，Hartkopf、Mason 与 Worley，[ORB6](https://crf.usno.navy.mil/data_products/WDS/orb6/orb6.html) 页首日期为 2026 年 12 月 10 日。按[定宽字段说明](https://crf.usno.navy.mil/data_products/WDS/orb6/orb6format.txt)解析主表的周期单位、分量、等级和文献码。

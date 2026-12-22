# Gaia DR4 逐历元天测镜像 · 80 TB 方案

**交大节点请从[一键试跑说明](SJTU.md)开始。** PDF 第 1–4 页是操作步骤，第 5–6 页是容量和工期，第 7 页是验收和恢复，第 8–9 页是实时监控与自动告警，第 10–11 页是网页部署和全天图，第 12–13 页是逐源查询、读图和下载，第 14–16 页是在线天测分析与验证，第 17–20 页是星表对照与偏差分析。建议单独解压到新目录。已经运行的亮星任务无需改动。

[中文操作指南](Gaia_DR4_Faint_Epoch_CN.pdf) · [主程序](dr4_mirror.py) · [试区验证记录](mirror_validation.json)

## 学生网页查询

[查星与下载指南](QUERY.md) · [坐标候选表](cone_preview.png) · [网页服务](sjtu_web.py) · [查询实现](sjtu_query.py)

管理员使用原镜像的 `ROOT`，执行 `bash run_sjtu.sh --web --query`。在服务器另一个私人终端执行 `bash run_sjtu.sh --web --query --link`，向获准组员提供独立查询口令。原监控口令没有下载权限。新旧分区索引均可使用，不必重启下载。

学生通过 SSH 隧道访问，输入 DR4 `source_id` 或赤经、赤纬，在已建索引的天区查看沿扫描位置时序，按 CCD 或过境中位数显示，保存 Parquet、CCD CSV 和 PNG。下图使用 801032 区真实原片。

[![DR4 逐源天测查询](query_preview.png)](QUERY.md)

## 在线天测分析

[操作与方法](ANALYSIS.md) · [拟合代码](astrometry.py) · [216 个真实目标](validation_801032.csv) · [暗星主表核对](comparison_801032.csv) · [时间留出与模拟记录](checks_801032.json)

用新版查询服务打开目标，点“在线分析 ↓”和“运行分析”。页面给出五参数解、离群过境、残差时序、天测投影和标量 Lomb–Scargle 周期图、初步光心轨道及后段预测。可下载结果 JSON、两张表格 CSV 和两张矢量图 SVG。已有索引可直接使用。升级时请用完整目录重启网页，保留原下载任务。

801032 已就绪时可点“加载 NSS 示例”。下图以 DR4 4655804854508423296 的 71 次可用过境初拟，周期 55.7175 天。轨道仅用于初筛，不能凭峰高或拟合收敛确认伴星。无镜像时也能按[说明](ANALYSIS.md)用随包真实数据执行离线检查。

[![网页分析示例](analysis_preview.png)](ANALYSIS.md)

## 自动对照 Gaia DR4 NSS 与 OpenOrbit v2.4

[星表更新和使用说明](CATALOGS.md) · [197 源逐项对照](orbit_comparison_197.csv) · [统计与分位数](orbit_metrics.csv) · [偏差图](orbit_precision.png)

在查询页运行分析后，点“星表对照 ↓”可看本次解和星表参数，下载带符号差值。已打包 801032 试区星表。其他已建索引天区由管理员执行 `bash run_sjtu.sh --catalog --root "$ROOT" --all-indexed` 获取本地快照。星表缓存按区更新，不会修改原片和索引。只需要试区时无需同步全天。

[![网页星表对照](orbit_preview.png)](CATALOGS.md)

## 一键试跑与全天启动

在可访问接收集合的节点上，按照 [SJTU.md](SJTU.md) 配置 `BRIGHT`、`ROOT`、`DST` 和 `DPATH`，并用 `bash run_sjtu.sh --login-only` 完成首次登录。下载完整工具包或更新整个目录，避免混用新旧脚本。

| 目的 | 命令 |
|---|---|
| 运行 74 项离线检查 | `bash run_sjtu.sh --offline` |
| 仅实测一个天区 | `bash run_sjtu.sh` |
| 通过后直接开始全天同步 | `bash run_sjtu.sh --start-all` |
| 查看本次验收单 | `cat "$ROOT/sjtu-preflight.json"` |

[启动器](run_sjtu.sh) 自动准备独立 Python 环境。[验收程序](sjtu_preflight.py) 优先试跑 801032，按可复用亮星天测原片和实际缺口自动选区。实传后从 Globus 任务核对字节数和耗时，使用一颗平均 G > 16 的源比对索引查询和独立扫描。没有原片可复用、没有实传、校验或查询失败时均不启动全天下载。同一接收端在 24 小时内可复核原试区回执。全天另有容量检查，实际配额请在接收节点确认。直接调用 Python 时先激活虚拟环境，启动器默认环境为 `.venv-sjtu`。

## 下载进度和自动提醒

新版一键流程默认每 30 秒更新 `$ROOT/monitor/progress.json`，显示已核验原片、累计实传、亮星复用、平均速度、磁盘可用量和北京时间预计完成时间。[监控与邮件设置](MONITOR.md) 说明统计口径、告警去重及恢复方式。

- 查看一次进度用 `bash run_sjtu.sh --monitor --once`。
- 旧版任务正在运行时，在另一目录使用 [sjtu_monitor.py](sjtu_monitor.py)，执行 `python3 sjtu_monitor.py --root "$ROOT" --interval 30`，无需重启下载。
- 授权失效或任务失败会在终端和 `$ROOT/monitor/alerts.jsonl` 留下告警。新版 Globus 任务请求失败和停用时的原生通知。要在提交前登录失败时也收到个人邮件，请先按说明设置 DR4_ALERT_TO 和邮件服务，再用 `bash run_sjtu.sh --monitor --test-alert` 确认收件。

## HEALPix 网页监控

在传输节点另开终端，沿用下载作业的 `ROOT`，运行 `bash run_sjtu.sh --web`。按[网页接入指南](WEB.md)建立 SSH 隧道并获取只读查看口令。已有任务可直接接入，无需再次启动全天下载。

网页每 10 秒刷新，支持缩放和定位 1,788 个天区，可切换下载、复用、MD5 和索引图层。下方显示最近 1、6 或 24 小时的速度曲线、卷使用量与预计完成时间。以下截图采用演示数据。

[![HEALPix 全天监控演示](dashboard_demo.png)](WEB.md)

## 获取工具

- [下载完整工具包](https://github.com/phillippro/Gaia-DR4/raw/refs/heads/main/epoch-astrometry-mirror/Gaia_DR4_Faint.zip)。解压后进入 `Gaia_DR4_Faint/`，内含两张表的 MD5 清单、离线样例和旧版兼容工具。
- 如果已经克隆仓库，进入 `epoch-astrometry-mirror/` 即可运行本页命令。为避免重复存储大清单，直接从 Git 目录运行时，首次 `init` 会获取并校验两张表的 MD5 清单。无法从服务器访问清单时可将完整 ZIP 解压到新目录运行。
- 只读盘点从 `plan` 开始。先核对本地亮星目录和新存储卷，确认可复用的分片数量，再提交传输任务。请把本地镜像和查询结果放在 Git 仓库外。

## 1. 手工诊断与只读盘点

下列命令供逐步排错。使用上面的一键流程时，无需先用 HTTPS 补齐 801032，否则该区没有可测速的缺口。

Linux，推荐 Python 3.11 或 3.12。脚本使用 POSIX 文件锁、同文件系统原子移动、SQLite 以及查询结果目录上的硬链接。建议先在实际共享文件系统上跑试区。

```bash
sha256sum --quiet -c SHA256SUMS.txt
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python test_dr4_mirror.py
export BRIGHT=/data/gaia_dr4_bright
export ROOT=/data/gaia_dr4_mirror
mkdir -p "$ROOT"
df -h "$BRIGHT" "$ROOT"
python dr4_mirror.py init --root "$ROOT"
python dr4_mirror.py plan --root "$ROOT" --regions 801032 --bright "$BRIGHT"
cat "$ROOT/plan.json"
```

只有单文件时，安装 `python -m pip install 'numpy>=1.26,<3' 'pyarrow>=17' 'requests>=2.32,<3' 'globus-cli>=3.45,<4'`，执行 init 获取并核验清单。离线测试需要 ZIP 内的样本。直接使用脚本时只需相应的 Python 依赖，无需运行旧版下载器。

默认在候选目录递归读取 Parquet、PQ 和 PARQ 文件，不跟随软链接子目录。文件可以改名或复制到别处，MD5 必须与两份发布清单之一匹配。只存了 G<16 的表、重新编码的分片、FITS、CSV、DataLink 单星文件等不能填充原始分片。未命中不代表文件损坏，请继续保留亮星产品。计划报告中，bright / raw / incoming 分别为外部原件、镜像原件、已收完整待移入的原件。missing 和 bad 需补缺，busy 暂缓。bright_audit.csv 中的 outside_selection 是其他天区原件。

首次检查需读取候选文件内容，可能持续数小时至数天。多次运行会缓存已验证文件的路径、设备、inode、长度和纳秒级修改时间及状态变更时间。定期用 --rehash 复查。仅当可确保原名未变时才适合加 --named-only，否则可能漏掉改名原件。--bright 可重复，后续沿用之前登记的根目录。盘点若发现挂载异常、意外零命中或大量缺失，请先确认实际目录。

## 2. 单区补齐和查询

```bash
python dr4_mirror.py sync --root "$ROOT" --regions 801032 --via https
python dr4_mirror.py status --root "$ROOT"
python dr4_mirror.py locate --root "$ROOT" --ids 4655607114211172096
python dr4_mirror.py query --root "$ROOT" --ids 4655596290893910272 4655607114211172096 --faint-only --out two_stars.parquet
```

预计 168 行、37 列。重复执行前请换用新的输出文件名。默认 sync 使用 local，不访问网络。--via https 仅支持一个试区。--via globus 用于批量传输。全部复用时，即使指定了网络方式，也不会提交下载任务。脚本不自动移除亮星数据，不会为全天创建第二份逐历元表。

```python
import os
from dr4_mirror import locate, lookup

root = os.environ["ROOT"]
ids = ["4655596290893910272", "4655607114211172096"]
print(locate(root, ids))
table = lookup(root, ids, columns=["obs_time_tcb", "centroid_pos_al"],
               faint_only=True)
print(table.num_rows)
```

支持十进制字符串、整数和整数列表。--ids-file 接受空白符或逗号分隔的数字，可有 # 注释，无标题。请勿用电子表格改写源号。相同源号在一次请求中只读一次。无法找到天区、源号不在已验收分片或开启 --faint-only 后任一目标不满足平均 G>16 时，整批报错，防止静默漏源。--columns 用逗号分隔，自动带上 source_id、transit_id。返回结果按这两列排序并校验唯一性，需要按观测时间排序时请使用对应时间字段。单批结果在内存中组合，大清单请分批。

## 3. 全天同步

先检查接收端配额和 80 TB 规划。请在 tmux 或长时作业中按 [SJTU.md](SJTU.md) 运行以下命令。此命令自动执行单区实传和交叉核对，只有通过后才会盘点全天并开始补缺。

```bash
bash run_sjtu.sh --start-all --batch 4 --reserve-gb 1000 >> "$ROOT/sjtu.log" 2>&1
```

`dr4_mirror.py` 的底层 sync 不执行一键验收。仅使用 probe 也无法检查数据写入和实际吞吐量。

一键流程的 --reserve-gb 默认保留 1,000 GB。底层 sync 单独调用时默认保留 10 GB。另按每个缺失文件 0.5 GB 和 0.5 GB 临时空间做粗略估算，显式复制的外部原件另按真实大小计入。它无法识别集群用户配额，也不保证单个文件一定小于 0.5 GB。规划时按 80 TB 可用空间留余量。区域文件与索引目录必须保持相同挂载位置。

## 4. 故障恢复

- 中断后重新设置环境变量并重跑原命令。不要移除 .mirror、incoming 目录。Globus 提交前保存 submission ID 和批次哈希，之后保存 task ID，重试时优先恢复同一任务。若失败需按日志检查权限和存储，再重新运行。传输已完成的文件按 MD5 复核，失败任务中的未完成文件可能整份重传。HTTPS 使用 .part 和 Range，服务器不支持时重新下载该文件。
- 活跃亮星文件默认等待 1,800 秒，可用 --busy-seconds 调节。一个天区存在活跃原件时，本轮不会给该区提交下载。已排队但尚未开始的外部任务无法自动获知。并行作业尽量分开天区。正在盘点时新出现或改名的文件在后续重新盘点时发现。
- 若亮星盘将下线，先执行 `python dr4_mirror.py sync --root "$ROOT" --all --via local --copy-reused`。它只处理文件齐备的区。确认状态无暂缓、plan 中该范围不再依赖 bright，再移除登记。新盘要能容纳复制的全部文件。保持原盘在线直至迁移验收。
- `--reset-bright` 仅清除登记列表，和新的 --bright 选项一起使用。新的根目录需要与镜像目录分开。已发布索引的路径将在下一次成功 sync 时更新。在此之前不应移动原件。
- `status` 以已发布的 SQLite 索引为准。每个分区包含 files 文件表、phot 平均星等表、spans 连续行段表、metadata 汇总。每行段记录源号、文件号、行组、组内起点和长度。建索引不展开 CCD 数据，读取时只解压必要的行组及列。status 检查文件状态，强制 MD5 复核和重建可用 `sync --via local --rehash --rebuild` 并提供 --root 和区域范围。
- 正常退出为 0。退出 3 表示 sync 有暂缓分区或 status 有路径失效，1 表示程序或传输错误，2 为命令行参数错误，130 为人工中断。plan 即使发现缺口也可正常退出。status 只检查已建分区，全天验收应核对 totals.ready 为 1788，totals.md5_verified_files 为 214103，stale 为空且 pending 为 false。

## 测试与文件

pilot_801032 存放离线测试使用的真实样例，完整试区验收记录随 ZIP 提供。mirror_validation.json 存放本版单区补缺、逐源对照和计时结果。下载器原有五项离线单元测试涵盖改名原件、忙碌文件、重新运行、跨组查询、陈旧索引、HTTP 续传、模拟 Globus 丢失提交回执及真实样例验证。另有十一项试跑与启动测试，涵盖授权失败、传输异常、切换天区、容量不足和中断恢复。另有十六项监控测试，覆盖去重、估时、权限失效、邮件和异常恢复。Globus 端点登录、实际速度及收件需在接收端验证。

capacity.py 及 capacity 子目录用于容量和带宽估算。ZIP 内的 gaia_dr4.py、select_faint.py、check_pilot.py 保留供上一版流程使用。不要把旧工具指向本版 ROOT。

数据来自 ESA Gaia DR4 和 Flatiron Institute。使用数据发表成果时，请按 [ESA 致谢说明](https://www.cosmos.esa.int/web/gaia-users/credits) 和 [Flatiron 镜像说明](https://users.flatironinstitute.org/~gaia/) 引用。


This work has made use of data from the European Space Agency (ESA) mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC). The validation sample was obtained from the Gaia DR4 mirror hosted by the Flatiron Institute, a division of the Simons Foundation. See the [Gaia data licence](https://www.cosmos.esa.int/web/gaia-users/license) and [Gaia credits](https://www.cosmos.esa.int/web/gaia-users/credits).

# 在交大传输节点上试跑，再启动全天镜像

已有的亮星下载任务可以继续。使用能同时看到亮星目录、新存储卷和 Globus 接收集合的 Linux 节点。只需在首次部署时配置路径和登录。**选区、补缺、测速、索引、独立核对和全天启动由同一条命令完成。**

## 1　首次部署

下载 [Gaia_DR4_Faint.zip](https://github.com/phillippro/Gaia-DR4/raw/refs/heads/main/epoch-astrometry-mirror/Gaia_DR4_Faint.zip) 到独立工作目录并解压。已有仓库时，更新到最新版后进入 `epoch-astrometry-mirror/` 即可。勿混用旧版 Python 文件。ZIP 附两份固定清单，Git 版首次运行需访问 Flatiron HTTPS 取得清单。**试区数据文件只走 Globus**。

```bash
unzip Gaia_DR4_Faint.zip
cd Gaia_DR4_Faint
bash run_sjtu.sh --offline
bash run_sjtu.sh --login-only
```

启动器先校验包内文件，首次在当前工具目录创建 `.venv-sjtu` 并安装依赖。建议 Python 3.11 或 3.12，需 venv、pip 和 sha256sum。离线测试只模拟传输，首次安装依赖可能需要访问软件源。已配置环境的节点可在激活后设置 `export SJTU_PYTHON="$(command -v python)"` 并保证 `globus` 在 PATH。此时不另装依赖。首次登录在自己的浏览器授权，把一次性授权码粘回本机终端。不要把授权码、令牌或凭据写进脚本、代码仓库和日志。

### 仅需填好四个值

在 tmux 或长时作业的 Bash 中设置。以下为示例，路径和集合 UUID 以接收端管理员提供的为准。

```bash
export BRIGHT=/data/gaia_dr4_bright
export ROOT=/data/gaia_dr4_mirror
export DST="替换成交大接收集合的UUID"
export DPATH="/替换为集合内与ROOT的incoming子目录对应的绝对路径"
mkdir -p "$ROOT"
df -h "$BRIGHT" "$ROOT"
```

- `BRIGHT` 为已有亮星目录，只读。原片可改名。只保留亮星行的派生表不能抵扣原片。额外目录可重复使用 `--bright`，命令行提供时请把所有根目录都写上。既有登记保留在 `$ROOT/.mirror/bright-roots.json`。
- `ROOT` 是已挂载、可写、独立的镜像目录。和亮星目录不能嵌套。确认数据卷确实在线，检查文件系统容量和项目配额。80 TB 是规划的可用容量。新盘的 incoming、raw 和 index 必须在同一文件系统。勿将数据目录设在 Git 仓库内。
- `DST` 是 **接收集合** UUID。Flatiron 源集合 `c2743934-0a89-4dd3-bba6-b96909d941b1` 已内置。源集合如果使用其他根路径，设置 `DR4_SOURCE_ROOT` 指向同时含 Astrometry 和 GaiaSource 的绝对目录。
- `DPATH` 使用 **集合内路径**。例如集合将本机 /data 导出为 /，而 ROOT 是 /data/gaia_dr4_mirror，则填 /gaia_dr4_mirror/incoming。脚本创建 incoming，并用唯一标记核对映射。需有读取、列目录和写入权限。

## 2　一条命令运行

新版启动器自动开启监控。**需要个人邮件时，先配置再启动。** [监控和告警说明](MONITOR.md) 包含 sendmail 与 SMTP 两种配置、试发命令和异常恢复步骤。

**希望通过后直接开始全天补缺**，请在长时作业中运行以下命令。默认每批 4 区，给磁盘保留 1,000 GB。保持传输节点和接收集合在线。

```bash
bash run_sjtu.sh --start-all >> "$ROOT/sjtu.log" 2>&1
```

**希望先看实测结果**，可先运行下面两行。试跑会真实下载一个天区内缺失的原片，默认不启动全天任务。以后再执行上一条命令即可。

```bash
bash run_sjtu.sh
cat "$ROOT/sjtu-preflight.json"
```

可选参数可组合。例如 `bash run_sjtu.sh --start-all --region 801032 --min-mbps 50 --batch 2` 要求该天区至少有一份可复用的亮星天测原片和一份实际缺口，且有效速率不低于 50 Mbit/s。**50 仅是举例**。未设置门槛时必须有成功的非零实传。小文件受排队和建连影响，测速结果不能直接代表全天稳态吞吐量。

## 3　怎样算通过

| 检查 | 必须满足的条件 |
|---|---|
| 身份与权限 | Globus 当前身份有效，源端两表可列，目的端看到唯一标记，并且试区数据成功写入本机 |
| 选区与复用 | 优先尝试 DR4 分区 801032，NESTED order 5、NSIDE 32、像素号 8270。自动模式可另选一个部分齐备的区域。至少一份天测原片来自亮星目录，按 MD5 核对并直接登记原路径。忙碌、全齐和零命中的区域不用于新测速 |
| 实传 | 只请求缺失或校验不符的分片。核对任务 ID、源和目的集合、SUCCEEDED、实际字节数、文件数及落地 MD5。跳过文件和零字节不能通过。有效速率以实际字节除以请求至完成耗时，含排队和服务端校验 |
| 逐源查询 | 对一颗主表 G > 16 的源做全列索引查询，并独立扫描试区原始分片。比对平均 G、source_id、transit_id、obs_time_tcb 和 centroid_pos_al，含 CCD 数组。原片改变、漏行、重复过境都会阻止上线 |
| 全天启动 | 必须给出 `--start-all`。重新盘点两张表，核对试区原件和接收映射。估算剩余原片量为 62.586 TB 减已核验字节数，至少留出估算余量的 110% 加预留量。从零起约需 69.85 TB 空闲。每批还会检查磁盘，脚本无法检测所有集群配额 |

自动选区先按标准文件名排序，再用 MD5 确认。遇到改名文件或无法靠名称定位时，可能需要完整只读盘点，首次耗时较长。已验证原件按文件身份、大小和时间戳缓存。一次试跑只提交一个天区。801032 共 19 个原片，约 5.00 GB。其他天区大小不同。若所有天区都完整，查看 `dr4_mirror.py status`，无需为了测速删除数据。

## 4　监控和恢复

[只读网页](WEB.md)可直接接入已有镜像。另开终端，设置相同的 ROOT 并执行 `bash run_sjtu.sh --web`，按说明用 SSH 隧道和查看口令连接。中文 PDF 第 10–11 页含图例与连接示例。若要同时开放[逐源查询与下载](QUERY.md)，使用 `bash run_sjtu.sh --web --query`，按第 12–13 页设置独立查询口令。第 14–16 页介绍[在线拟合与验证](ANALYSIS.md)。第 17–20 页介绍[NSS 和 OpenOrbit 缓存及轨道对照](CATALOGS.md)。升级后请先执行 `bash run_sjtu.sh --offline` 检查新依赖与示例。

内置监控每 30 秒更新一次，启动前可设置 `DR4_MONITOR_SECONDS`。授权失效、任务失败、容量不足等异常写入 `$ROOT/monitor/alerts.jsonl`。在另一窗口设置同一 ROOT，运行以下命令查看实时统计。

```bash
bash run_sjtu.sh --monitor --once
cat "$ROOT/monitor/progress.json"
```

旧版正在传输时，不需要重新运行 --start-all。在新版工具目录下运行 `python3 sjtu_monitor.py --root "$ROOT" --interval 30` 接入。请保留原 CLI 登录环境。详见 [MONITOR.md](MONITOR.md)。

```bash
tail -n 40 "$ROOT/sjtu.log"
cat "$ROOT/sjtu-preflight.json"
.venv-sjtu/bin/python dr4_mirror.py status --root "$ROOT"
```

若使用已有环境，最后一行改用该环境的 python。详细盘点在 `sjtu-bright.csv`，全天计划在 `plan.json`、`plan.csv` 和 `bright_audit.csv`。验收单保存在 ROOT，每次覆盖，可自行归档。不要公开上传含个人路径和任务 ID 的运行日志。

| 报告字段 | 如何解读 |
|---|---|
| `stage` / `failed_at` | 当前阶段或上次失败步骤。授权失败先登录，根据 Globus 提示完成集合额外授权，检查路径映射和写权限 |
| `pilot_passed` / `bulk_started` | 试区通过、进入全天同步是两个独立状态。后者为 true 也需查最终状态 |
| `bright_epoch_files` / `bright_epoch_bytes` | 实际复用的外部天测分片数和字节数 |
| `transfer` / `reused_receipt` | 任务 ID、实传字节、时长、MB/s 和 Mbit/s。复核既有回执时保留原测量值 |
| `query` | 十进制字符串源号、平均 G、过境条数、列数和索引读取毫秒数。耗时不含直接扫描 |
| `bulk_complete` | 仅当 1,788 个区和 214,103 个文件验收齐全、无失效索引且无未结任务时成立 |

- 中断后保留 `.mirror` 和 `incoming`，用相同选项重新运行，不要并行启动两个镜像程序。试区轮询默认 120 分钟，可用 `--timeout-min` 修改。超时退出不会取消 Globus 任务。任务号在 `.mirror/pending.json` 或验收单中，查看时运行 `globus task show 任务号`。
- 默认复核最近 24 小时内同源、同目的的试区回执，重新检查身份、远端任务、原件和查询。若有未结的已准入全天批次，恢复时要求对应的原试区回执，可跨过 24 小时。试跑模式不续交全天批次。其他程序产生的未结批次请用原命令恢复。
- 如需新测速，在没有未结任务时用 `--fresh`，去掉已齐全的 `--region`。亮星目录没有可复用天测原片时会停止。请核对挂载、原始下载目录及产品格式，不要把筛选表改名冒充原片。
- 退出码 0 表示所选模式成功，1 表示检查或传输错误，2 表示参数问题，3 表示全天仍有暂缓或失效分区，130 表示人工中断。失败时先排除原因再重跑。脚本不会删除亮星任务，也不能获知其他下载器尚未开始的队列。
- 本地回归用真实 801032 分片和模拟 Globus 回执。18 个天测原片来自测试亮星目录，补齐 1 个主表文件后，源 4655596290893910272 的 81 行、37 列可查询，指定核对字段与直接扫描一致。实际交大权限、速度和复用比例由现场验收单给出。

参考 [Globus Transfer CLI](https://docs.globus.org/cli/reference/transfer/) · [Globus 任务字段](https://docs.globus.org/api/transfer/task/) · [Flatiron Gaia](https://users.flatironinstitute.org/~gaia/) · [完整中文指南](Gaia_DR4_Faint_Epoch_CN.pdf)


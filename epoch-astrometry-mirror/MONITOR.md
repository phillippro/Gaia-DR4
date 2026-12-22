# Gaia DR4 下载监控与自动告警

监控脚本不会提交、重启或取消下载，也不修改原始分片、下载器的锁或任务回执。使用与下载作业相同的 Linux 用户、Globus 配置和 `ROOT`。请在同一接收卷上检查结果。

需要查看全天分区和下载曲线时，请在另一窗口运行 `bash run_sjtu.sh --web`，按[网页接入指南](WEB.md)连接。网页独立于监控与邮件进程。

## 一分钟上手

**新版一键流程**自动启动监控。按 [SJTU.md](SJTU.md) 设置好四个参数并登录后，若需要个人邮箱提醒，请先按下文配置并试发。下列启动命令只运行一次，监控随作业退出，退出前再更新一次。

```bash
export DR4_MONITOR_SECONDS=30
bash run_sjtu.sh --start-all >> "$ROOT/sjtu.log" 2>&1
```

在另一个终端用相同的 ROOT 查看情况。只想看进度时无需再次运行下载器。

```bash
bash run_sjtu.sh --monitor --once
cat "$ROOT/monitor/progress.json"
tail -n 30 "$ROOT/sjtu.log"
```

**旧版作业已经在跑**，把新版解压到另一目录，保留原进程和数据目录。在已有 Globus CLI 的环境中单独启动下面的监控。脚本只需要 Python 3.10+ 标准库，读取旧版目录时通过 CLI 获取未结任务的实时计数。也可从新版工具目录运行 `bash run_sjtu.sh --monitor --interval 30`。

```bash
export ROOT=/data/gaia_dr4_mirror
python3 -u sjtu_monitor.py --root "$ROOT" --interval 30
```

建议在 tmux 的独立窗口运行。Ctrl+C 只停止这个独立监控进程。使用一键流程时请勿在下载窗口按 Ctrl+C。需要在下载器退出后继续跟踪未结任务，也可用独立模式。通常只需保留一个常驻监控。

| 入口或文件 | 用途 |
|---|---|
| `bash run_sjtu.sh --monitor --once --local` | 仅查看本地快照，不调用 Globus，不写文件，不发送通知 |
| `bash run_sjtu.sh --monitor --json` | 一次性读取 JSON，可供脚本解析。默认查询 Globus |
| `bash run_sjtu.sh --monitor --interval 60` | 每 60 秒持续刷新，5–3,600 秒可选。新旧任务均可用 |
| `$ROOT/monitor/speed.sqlite` | 速度计数历史，保留 7 天，供网页绘图 |
| `$ROOT/monitor/progress.json` | 最新快照，原子替换。先看 observed_at，确认采样时间 |
| `$ROOT/monitor/alerts.jsonl` | 有告警时创建，每行一个事件。mail 字段记录发信状态 |
| `$ROOT/monitor/alarm-state.json` | 同一异常去重状态。修复后再次出现会重新提醒 |
| `$ROOT/sjtu-preflight.json` | 试区验收单、全天流程阶段、失败步骤和最终验收状态 |

新流程读取下载器每次轮询保存的计数，不额外发 Globus 请求。独立模式有任务时每轮查询 task show，任务空档最多每 5 分钟检查一次 Transfer 授权。加 `--local` 仅用本机记录，不主动查询远端，旧版实时字节可能缺失。进度文件的刷新时间与任务计数采样时间可能不同，后者见 `globus.observed_at`。

## 进度和速度的口径

| 字段 | 计算方法 |
|---|---|
| `globus.transferred_bytes` | 本 ROOT 保留的 Globus 回执累计实传量，按任务 ID 去重，**包含**活动任务与失败任务已经传输的字节。重试可产生额外流量。历史 HTTPS 流量不在此列 |
| `globus.active_bytes` | 其中尚未结束的任务已经传输的字节。不可再加回累计值 |
| `inventory.raw_bytes` | 镜像 raw 内已核验原片，包括旧下载和已迁入的本地副本 |
| `inventory.reused_bytes` | 已确认可以直接引用的亮星目录原片。仅保留 G<16 行的派生表不能计入 |
| `inventory.verified_bytes` | raw、亮星复用和 incoming 内已验收的分片之和。按区合并最近盘点与索引，避免重复。正在传输的字节不直接算成通过 MD5 的原片 |
| `globus.avg_Bps` | 有有效计时的各任务字节之和除以对应时长之和，含排队。优先用服务端请求和完成时间，旧回执可用本地时间近似。没有有效时间时显示待采样 |
| `free_bytes` / `reserve_bytes` | ROOT 文件系统对当前进程可用的字节及全天预留量，不能替代项目配额检查 |
| `eta_cn` | 全天盘点后，以约 62.586 TB 减已核验字节。首批使用任务均速，出现新增的已验收本地分片后，优先采用本轮新增量除以全程耗时，含校验、索引和等待。时间为北京时间 UTC+8 |

天区和分片的大小不同，百分比按分片数计算。即时实传可领先于验收进度。监控不反复重读数十 TB 的原始文件，索引和清单只在变化时重新读取。外部原片移动或损坏时仍需用下载器的 status 和 MD5 复核。试跑、没有有效样本、发生异常或剩余量不足以估计时，不显示预计完工时间。只有 `stage=bulk_complete`、1,788 个天区和 214,103 个分片通过验收才标为完成。

## 自动提醒

新版提交的 Globus 任务请求 **failed 和 inactive** 两类原生邮件，是否收到取决于 Globus 账户及邮件投递情况。若 CLI 登录在任务提交前已失效，Globus 还没有任务可通知。监控器会在终端及告警文件中记录，推荐另行设置以下个人邮箱通知。未设置收件地址时，不会向任意邮箱转发本地告警。

**方式 A　节点已配置 sendmail**

```bash
export DR4_ALERT_TO='替换为本人收件邮箱'
bash run_sjtu.sh --monitor --test-alert
```

**方式 B　使用单位允许的 SMTP 隐式 TLS 服务**

请用邮件服务方提供的主机、发件账号和专用授权码。默认端口 465，仅支持 SMTP over TLS。文件放在个人目录、仓库和共享盘之外，文件内容只包含一行授权码。以下命令在 Bash 中执行。

```bash
export DR4_ALERT_TO='替换为本人收件邮箱'
export DR4_SMTP_HOST='替换为邮件服务器主机名'
export DR4_SMTP_PORT=465
export DR4_SMTP_USER='替换为发件邮箱'
export DR4_SMTP_PASSWORD_FILE="$HOME/.config/gaia-dr4/smtp.pass"
mkdir -p "$HOME/.config/gaia-dr4"
(umask 077; read -rs -p 'SMTP 授权码 ' key && printf '%s\n' "$key" > "$DR4_SMTP_PASSWORD_FILE")
chmod 600 "$DR4_SMTP_PASSWORD_FILE"
bash run_sjtu.sh --monitor --test-alert
```

确认收件后，在**同一终端**启动下载或独立监控。已经运行的进程不会继承新设置的变量。不要把口令、令牌或带路径的运行日志上传到 GitHub。测试命令会向指定地址提交一封测试邮件。邮件服务接受不保证最终送达。个人通知仅含异常类型、时间、阶段、任务号和建议操作。

同一任务的同类异常只提醒一次，恢复后再发生会重新告警。邮件提交失败时写入 failed，持续监控期间若问题仍在，间隔至少 5 分钟重试。程序已退出时不会后台重试。检测到错误可先读以下记录。

```bash
tail -n 5 "$ROOT/monitor/alerts.jsonl"
cat "$ROOT/sjtu-preflight.json"
```

| 告警 | 建议操作 |
|---|---|
| AUTH | 用 `bash run_sjtu.sh --login-only` 重新登录，按提示恢复集合授权。检查原任务是否仍在运行 |
| ACCESS / INACTIVE | 核对集合权限、映射、接收端在线状态和任务暂停原因 |
| TRANSFER | 在已登录的环境用 `globus task show 任务号` 和 `globus task event-list 任务号` 查看详情。保留 .mirror 及 incoming，修复后重跑原命令 |
| POLL | 监控查询失败。检查 Globus CLI、网络和登录状态。不要据此取消原任务 |
| DISK | 核对挂载点、可用空间和用户配额。释放或扩容后恢复 |
| STOPPED | 查看 failed_at、下载日志及未验收天区，不手工删除 pending.json |

[Globus 任务字段](https://docs.globus.org/api/transfer/task/) · [原生邮件选项](https://docs.globus.org/cli/reference/transfer/) · [试区与恢复](SJTU.md) · [中文 PDF 第 8–9 页](Gaia_DR4_Faint_Epoch_CN.pdf)


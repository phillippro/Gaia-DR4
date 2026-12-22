#!/usr/bin/env python3
"""Monitor a Gaia DR4 mirror without modifying its transfers. Linux, stdlib only."""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import fcntl
import json
import os
import re
import shutil
import smtplib
import sqlite3
import ssl
import subprocess
import sys
import tempfile
import threading
import time
from collections import Counter, defaultdict
from contextlib import closing, contextmanager
from email.message import EmailMessage
from pathlib import Path

SKY_BYTES = 62_586_000_000_000
FILES = 214103
REGIONS = 1788
CN = dt.timezone(dt.timedelta(hours=8))
UUID = re.compile(r"[\da-fA-F]{8}(?:-[\da-fA-F]{4}){3}-[\da-fA-F]{12}")
TERMINAL = {"FAILED", "CANCELED", "CANCELLED", "EXPIRED"}
ACTIONS = {
    "AUTH": "Globus 授权无效或凭据过期。重新登录并按提示补齐集合授权，检查原任务后重跑原命令。",
    "ACCESS": "Globus 访问被拒绝。检查接收目录、集合权限及账户映射。",
    "INACTIVE": "Globus 任务已暂停或无法继续。检查任务详情及集合状态。",
    "TRANSFER": "Globus 传输失败或被取消。检查任务事件，保留 .mirror 和 incoming 后恢复。",
    "POLL": "无法读取 Globus 状态。检查 CLI、网络和服务可用性。",
    "DISK": "磁盘容量检查未通过或可用空间低于预留量。请检查挂载与配额。",
    "STOPPED": "下载程序异常退出或有未验收分区。请查看 sjtu.log 和验收报告。",
    "TEST": "告警通道测试，无需处理下载任务。",
}


def local_time(t):
    return dt.datetime.fromtimestamp(t, CN).isoformat(timespec="seconds")


def epoch(value):
    if not value:
        return 0.0
    return dt.datetime.fromisoformat(str(value).replace("Z", "+00:00")).timestamp()


def read(p):
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return {}


def atomic(p, obj):
    with tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", dir=p.parent, delete=False
    ) as out:
        tmp = Path(out.name)
        try:
            json.dump(obj, out, ensure_ascii=False, indent=2, allow_nan=False)
            out.write("\n")
            out.flush()
            os.replace(tmp, p)
        finally:
            tmp.unlink(missing_ok=True)


def cli(*args):
    # Never forward command output, usernames or credentials to an alert.
    try:
        proc = subprocess.run(
            ["globus", *args, "--format", "json"],
            stdin=subprocess.DEVNULL,
            text=True,
            capture_output=True,
            timeout=15,
            check=False,
        )
        if proc.returncode:
            auth = proc.returncode == 4 or re.search(
                r"MissingLogin|ConsentRequired|invalid_grant|AuthenticationFailed|token expired",
                proc.stderr,
                re.I,
            )
            return {}, "AUTH" if auth else "POLL"
        return json.loads(proc.stdout), None
    except (OSError, ValueError, subprocess.TimeoutExpired):
        return {}, "POLL"


def task_issue(job):
    status = job.get("status")
    if status in TERMINAL:
        return "TRANSFER"
    if status == "SUCCEEDED":
        return None
    nice = str(job.get("nice_status") or "").lower().replace("_", " ")
    if str(job.get("nice_status_expires_in")) == "0" or any(
        x in nice
        for x in (
            "expired",
            "creds",
            "authenticat",
            "consent",
            "login required",
            "reauth",
        )
    ):
        return "AUTH"
    if "permission denied" in nice or "access denied" in nice:
        return "ACCESS"
    if status == "INACTIVE" or job.get("is_paused"):
        return "INACTIVE"
    return None


def plan_rows(path):
    inventory = defaultdict(Counter)
    with path.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            c = inventory[row["region"]]
            c["expected"] += 1
            kind = row["action"]
            c[kind + "_files"] += 1
            if kind in ("raw", "bright", "incoming"):
                c[kind] += int(row["bytes"])
                c["files"] += 1
    return dict(inventory)


def index_rows(path):
    # Published indexes are immutable. Only the small file table is read.
    data = Counter()
    with closing(
        sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)
    ) as db:
        for file, sig in db.execute("SELECT path,sig FROM files"):
            kind = (
                "raw"
                if Path(file).is_relative_to(path.parent.parent / "raw")
                else "bright"
            )
            data[kind + "_files"] += 1
            data[kind] += int(sig.split(":")[2])
            data["files"] += 1
    return data


class Monitor:
    def __init__(self, root, live=True):
        self.root = Path(root).expanduser().resolve()
        self.live = live
        self.sample_interval = 30
        self.cache = {}
        self.next_probe = 0
        self.probe_error = None

    def load(self, path, reader):
        stat = path.stat()
        key = (stat.st_ino, stat.st_size, stat.st_mtime_ns)
        if path not in self.cache or self.cache[path][0] != key:
            self.cache[path] = (key, reader(path))
        return stat.st_mtime_ns, self.cache[path][1]

    def inventory(self, report):
        try:
            cutoff, base = self.load(self.root / "plan.csv", plan_rows)
        except FileNotFoundError:
            cutoff, base = 0, {}
        known = base.copy()
        trial = report.get("pilot_inventory")
        region = report.get("tile", {}).get("region")
        if trial and region and epoch(report.get("started_utc")) >= cutoff / 1e9:
            known[region] = Counter({k: v[1] for k, v in trial.items()})
            known[region]["files"] = sum(v[0] for v in trial.values())
            known[region].update({k + "_files": v[0] for k, v in trial.items()})
        self.indexed = set()
        self.batch = read(self.root / ".mirror" / "batch-phase.json")
        if self.batch.get("at_ns", 0) < max(
            cutoff, epoch(report.get("started_utc")) * 1e9
        ):
            self.batch = {}
        for r, stats in self.batch.get("regions", {}).items():
            known[r] = Counter(stats)
        ready = 0
        for p in (self.root / "index").glob("*.sqlite"):
            try:
                modified, counts = self.load(p, index_rows)
            except FileNotFoundError:
                continue
            # A newer scan may invalidate an earlier index. Never add both.
            if p.stem in base and modified < cutoff:
                old = base[p.stem]
                if old["files"] != old["expected"] or old["files"] != counts["files"]:
                    continue
            else:
                known[p.stem] = counts
            ready += 1
            self.indexed.add(p.stem)
        self.regions = known
        sums = Counter()
        for c in known.values():
            sums.update(c)
        return dict(
            raw_bytes=sums["raw"],
            incoming_verified_bytes=sums["incoming"],
            reused_bytes=sums["bright"],
            verified_bytes=sum(sums[k] for k in ("raw", "bright", "incoming")),
            verified_files=sums["files"],
            indexed_regions=ready,
            planned_files=sum(c["expected"] for c in base.values()),
            plan_local_bytes=sum(c["raw"] + c["incoming"] for c in base.values()),
            plan_mtime=cutoff / 1e9,
        )

    def transfers(self, now, report):
        folder = self.root / ".mirror"
        pending = read(folder / "pending.json")
        tid = pending.get("task_id")
        jobs = {}
        for path in folder.glob("*.json"):
            if not UUID.fullmatch(path.stem):
                continue
            try:
                _, job = self.load(path, read)
            except FileNotFoundError:
                continue
            if job.get("task_id") == path.stem:
                jobs[path.stem] = job
        issue = None
        if tid and UUID.fullmatch(tid) and tid not in jobs:
            if self.live:
                live, issue = cli("task", "show", tid)
                if not issue and (
                    not isinstance(live, dict) or live.get("task_id") != tid
                ):
                    issue = "POLL"
                if not issue:
                    pending.update(live)
                    pending["observed_utc"] = local_time(now)
                    self.probe_error = None
            jobs[tid] = pending
        elif self.live and report.get("stage") not in ("bulk_complete", "pilot_passed"):
            if now >= self.next_probe:
                _, self.probe_error = cli("task", "list", "--limit", "1")
                self.next_probe = now + 300
            issue = self.probe_error
        # The pilot receipt is also stored under its task UUID. Read each ID once.
        pilot = report.get("transfer", {})
        prev_id = pilot.get("task_id")
        if prev_id in jobs:
            row = jobs[prev_id].copy()
            # Older pilot receipts predate persistence of precise task timestamps.
            for key in ("request_time", "completion_time"):
                if not row.get(key):
                    row[key] = pilot.get(key)
            jobs[prev_id] = row
        total = timed = active = 0
        seconds = 0.0
        current_rate = None
        latest = max(
            jobs.values(),
            key=lambda j: epoch(j.get("finished_utc") or j.get("created_utc")),
            default={},
        )
        for key, job in jobs.items():
            n = max(0, int(job.get("bytes_transferred") or 0))
            total += n
            start = epoch(job.get("request_time") or job.get("created_utc"))
            end = epoch(
                job.get("completion_time")
                or job.get("finished_utc")
                or job.get("observed_utc")
            )
            if start and end > start:
                timed += n
                seconds += end - start
            if key == tid and job.get("status") not in TERMINAL | {"SUCCEEDED"}:
                active = n
                if start and end > start:
                    current_rate = n / (end - start)
        current = jobs.get(tid, {}) if tid else latest
        if tid or (
            report.get("stage")
            not in ("authorization", "pilot_passed", "bulk_complete")
            and epoch(current.get("finished_utc")) >= epoch(report.get("started_utc"))
        ):
            issue = "AUTH" if issue == "AUTH" else task_issue(current) or issue
        code = report.get("globus_exit_code")
        if code == 4:
            issue = "AUTH"
        elif code and not issue:
            issue = "POLL"
        elif not issue and report.get("failed_at") == "authorization":
            issue = "ACCESS"
        return dict(
            task_id=current.get("task_id"),
            status=current.get("status"),
            task_count=len(jobs),
            transferred_bytes=total,
            active_bytes=active,
            timed_bytes=timed,
            timed_seconds=seconds,
            avg_Bps=(timed / seconds if seconds else None),
            task_Bps=current_rate,
            observed_at=current.get("observed_utc"),
        ), issue

    def snapshot(self, now=None):
        now = time.time() if now is None else now
        report = read(self.root / "sjtu-preflight.json")
        inv = self.inventory(report)
        tr, issue = self.transfers(now, report)
        free = shutil.disk_usage(self.root).free
        stage = report.get("stage", "waiting")
        complete = (
            stage == "bulk_complete"
            and inv["verified_files"] == FILES
            and inv["indexed_regions"] == REGIONS
        )
        reserve = int(report.get("bulk_plan", {}).get("reserve_gb", 0) * 10**9)
        if not issue and (
            report.get("failed_at") == "capacity"
            or (stage == "bulk_sync" and free < reserve)
            or report.get("disk_error")
        ):
            issue = "DISK"
        if not issue and stage in ("failed", "interrupted", "bulk_incomplete"):
            issue = "STOPPED"
        # A byte estimate is not an acceptance criterion. Never infer completion
        # solely from the rounded catalogue size.
        left = None
        eta = duration = effective = None
        if inv["planned_files"] == FILES or complete:
            left = max(0, SKY_BYTES - inv["verified_bytes"])
            if inv["verified_files"] >= FILES:
                left = 0
            elif left == 0:
                left = None
        start = epoch(report.get("bulk_started_utc"))
        gain = (
            inv["raw_bytes"] + inv["incoming_verified_bytes"] - inv["plan_local_bytes"]
        )
        if gain > 0 and 0 < start < now and inv["plan_mtime"] <= start + 1:
            effective = gain / (now - start)
        basis = "verified" if effective else "tasks"
        rate = effective or tr["avg_Bps"]
        if (
            left
            and rate
            and rate > 0
            and not issue
            and stage == "bulk_sync"
            and not (tr["status"] in TERMINAL)
        ):
            duration = left / rate
            if duration < 100 * 365.25 * 86400:
                eta = local_time(now + duration)
        return dict(
            observed_at=local_time(now),
            sample_interval=self.sample_interval,
            stage=stage,
            failed_at=report.get("failed_at"),
            run=report.get("started_utc"),
            alert=issue,
            inventory=inv,
            globus=tr,
            free_bytes=free,
            reserve_bytes=reserve,
            remaining_estimate_bytes=left,
            effective_Bps=effective,
            eta_basis=basis if eta else None,
            eta_cn=eta,
            remaining_seconds=duration,
            complete=complete,
        )


def amount(n):
    if n is None:
        return "待盘点"
    for unit, scale in (("TB", 1e12), ("GB", 1e9), ("MB", 1e6), ("kB", 1e3)):
        if n >= scale:
            return f"{n / scale:.3f} {unit}"
    return f"{n} B"


def speed(n):
    return "待采样" if n is None else f"{n / 1e6:.2f} MB/s ({n * 8 / 1e6:.2f} Mbit/s)"


def render(s):
    inv = s["inventory"]
    tr = s["globus"]
    finish = s["eta_cn"] or ("已验收" if s["complete"] else "暂不估算")
    if s["eta_cn"]:
        finish += (
            f"（约 {s['remaining_seconds'] / 86400:.2f} 天，"
            + ("含本地处理" if s["eta_basis"] == "verified" else "按传输均速")
            + "）"
        )
    lines = [
        f"{s['observed_at']}  Gaia DR4  {s['stage']}  天区索引 {inv['indexed_regions']}/{REGIONS}",
        f"  已核验 {inv['verified_files']:,}/{FILES:,} 片 ({100 * inv['verified_files'] / FILES:.3f}%)  共 {amount(inv['verified_bytes'])}  |  本地 {amount(inv['raw_bytes'])}  亮星复用 {amount(inv['reused_bytes'])}  接收区已核验 {amount(inv['incoming_verified_bytes'])}",
        f"  Globus 累计实传 {amount(tr['transferred_bytes'])}  含活动任务 {amount(tr['active_bytes'])}  |  平均 {speed(tr['avg_Bps'])}",
        f"  磁盘可用 {amount(s['free_bytes'])}  预留 {amount(s['reserve_bytes'])}  估计待补 {amount(s['remaining_estimate_bytes'])}  |  预计完成（北京时间）{finish}",
    ]
    if tr["task_id"]:
        lines.append(
            f"  任务 {tr['task_id']}  {tr['status'] or '等待回执'}"
            + (
                f"  本批平均 {speed(tr['task_Bps'])}"
                if tr["task_Bps"] is not None
                else ""
            )
        )
    if s["alert"]:
        lines.append(f"  ⚠ {s['alert']}  {ACTIONS[s['alert']]}")
    return "\n".join(lines)


def send_mail(to, subject, body):
    if not re.fullmatch(r"[a-zA-Z0-9._+%-]+@[a-zA-Z0-9.-]+", to):
        raise ValueError("Invalid DR4_ALERT_TO")
    msg = EmailMessage()
    msg["To"] = to
    msg["Subject"] = subject
    msg.set_content(body)
    host = os.getenv("DR4_SMTP_HOST")
    if host:
        user = os.environ["DR4_SMTP_USER"]
        f = Path(os.environ["DR4_SMTP_PASSWORD_FILE"]).expanduser()
        if not f.is_file() or f.stat().st_mode & 0o077:
            raise PermissionError("Restrict the SMTP secret file to its owner")
        msg["From"] = user
        with smtplib.SMTP_SSL(
            host,
            int(os.getenv("DR4_SMTP_PORT", "465")),
            timeout=10,
            context=ssl.create_default_context(),
        ) as smtp:
            smtp.login(user, f.read_text().rstrip("\r\n"))
            smtp.send_message(msg)
    else:
        cmd = shutil.which("sendmail") or "/usr/sbin/sendmail"
        subprocess.run(
            [cmd, "-i", "-t"],
            input=msg.as_bytes(),
            capture_output=True,
            check=True,
            timeout=12,
        )


def alarm(folder, s):
    # Persist incident state under a separate lock shared by attached monitors.
    # Only send short, fixed messages, never CLI stderr, destination paths or credentials.
    code = s["alert"]
    statefile = folder / "alarm-state.json"
    prev = read(statefile)
    if not code:
        if prev:
            atomic(statefile, {})
        return
    tid = s["globus"].get("task_id") or ""
    key = [code, tid, s.get("run")]
    now = time.time()
    to = os.getenv("DR4_ALERT_TO", "").strip()
    same = prev.get("key") == key
    if same and (
        not to
        or prev.get("sent")
        or (prev.get("configured") and now - prev.get("attempt", 0) < 300)
    ):
        return
    event = dict(
        time=s["observed_at"],
        code=code,
        task_id=tid,
        stage=s["stage"],
        message=ACTIONS[code],
    )
    if not same:
        print(
            "\a[Gaia DR4 告警]", code, ACTIONS[code], tid, flush=True, file=sys.stderr
        )
    sent = False
    if to:
        try:
            send_mail(
                to,
                f"[Gaia DR4] {code}",
                f"{s['observed_at']}\n{ACTIONS[code]}\n阶段 {s['stage']}\nGlobus 任务 {tid or '待提交'}",
            )
            sent = True
        except Exception as exc:
            print(
                f"[告警邮件未发出] {type(exc).__name__}，请检查邮件配置。",
                file=sys.stderr,
                flush=True,
            )
    event["mail"] = "accepted" if sent else ("failed" if to else "not_configured")
    with (folder / "alerts.jsonl").open("a", encoding="utf-8") as f:
        f.write(json.dumps(event, ensure_ascii=False) + "\n")
    atomic(statefile, dict(key=key, attempt=now, sent=sent, configured=bool(to)))


def record_sample(folder, s):
    """Keep one total counter per sampling instant, up to seven days."""
    t = int(epoch(s["observed_at"]))
    with closing(sqlite3.connect(folder / "speed.sqlite", timeout=2)) as db:
        db.execute(
            "CREATE TABLE IF NOT EXISTS samples(t INTEGER PRIMARY KEY, run TEXT, n INTEGER, avg REAL, fault INTEGER)"
        )
        tr = s["globus"]
        db.execute(
            "INSERT OR REPLACE INTO samples VALUES (?,?,?,?,?)",
            (
                t,
                s.get("run"),
                tr["transferred_bytes"],
                tr["avg_Bps"],
                int(bool(s["alert"])),
            ),
        )
        db.execute("DELETE FROM samples WHERE t<?", (t - 7 * 86400,))
        db.commit()


def publish(root, s):
    folder = root / "monitor"
    if folder.is_symlink():
        raise ValueError("Refusing to write through a symlink")
    folder.mkdir(mode=0o700, exist_ok=True)
    with (folder / "lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        path = folder / "progress.json"
        if str(read(path).get("observed_at", "")) > s["observed_at"]:
            return
        atomic(path, s)
        alarm(folder, s)
        try:
            record_sample(folder, s)
        except sqlite3.Error as exc:
            print("速度历史写入失败", type(exc).__name__, file=sys.stderr)


def tick(monitor, *, once=False, as_json=False):
    s = monitor.snapshot()
    print(
        json.dumps(s, ensure_ascii=False, allow_nan=False) if as_json else render(s),
        file=sys.stdout if once else sys.stderr,
        flush=True,
    )
    if not once:
        publish(monitor.root, s)
    return s


def interval(value):
    n = int(value)
    if not 5 <= n <= 3600:
        raise ValueError("监控间隔须为 5 至 3600 秒")
    return n


@contextmanager
def follow(root):
    """Auto mode reads the downloader's atomic task snapshots, without extra CLI calls."""
    monitor = Monitor(root, live=False)
    delay = interval(os.getenv("DR4_MONITOR_SECONDS", "30"))
    monitor.sample_interval = delay
    stop = threading.Event()

    def safe_tick():
        try:
            tick(monitor)
        except Exception as exc:
            print(
                f"[监控异常] {type(exc).__name__}，请检查监控目录和磁盘。下载任务保持独立。",
                file=sys.stderr,
                flush=True,
            )

    def loop():
        while not stop.is_set():
            safe_tick()
            stop.wait(delay)

    th = threading.Thread(target=loop, name="gaia-progress", daemon=True)
    th.start()
    try:
        yield
    finally:
        stop.set()
        th.join()
        safe_tick()


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--root", default=os.getenv("ROOT"), help="same directory as the downloader"
    )
    p.add_argument(
        "--interval", type=interval, default=os.getenv("DR4_MONITOR_SECONDS", "30")
    )
    p.add_argument("--local", action="store_true", help="do not query the Globus CLI")
    p.add_argument(
        "--once", action="store_true", help="read-only snapshot, no alert delivery"
    )
    p.add_argument(
        "--json", action="store_true", help="machine-readable single snapshot"
    )
    p.add_argument(
        "--test-alert", action="store_true", help="send a test message to DR4_ALERT_TO"
    )
    a = p.parse_args(argv)
    if a.test_alert:
        if a.once or a.json or a.local:
            p.error("--test-alert cannot be combined with snapshot or local options")
        if not os.getenv("DR4_ALERT_TO"):
            p.error("请先设置 DR4_ALERT_TO")
        try:
            send_mail(os.environ["DR4_ALERT_TO"], "[Gaia DR4] TEST", ACTIONS["TEST"])
        except Exception as exc:
            print("测试邮件提交失败", type(exc).__name__, file=sys.stderr)
            return 1
        print("测试邮件已交给邮件服务，请检查收件箱。")
        return 0
    if not a.root or not Path(a.root).expanduser().is_dir():
        p.error("请设置 ROOT 或 --root，指向已挂载的镜像目录")
    monitor = Monitor(a.root, live=not a.local)
    monitor.sample_interval = a.interval
    once = a.once or a.json
    while True:
        try:
            s = tick(monitor, once=once, as_json=a.json)
            if once or s["complete"]:
                return 0
        except (OSError, ValueError, sqlite3.Error, KeyError) as exc:
            print("监控读取异常", type(exc).__name__, file=sys.stderr)
            if once:
                return 1
        time.sleep(a.interval)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        sys.exit(130)

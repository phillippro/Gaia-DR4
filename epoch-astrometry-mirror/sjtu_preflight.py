#!/usr/bin/env python3
"""Globus pilot and fail-closed launch of the Gaia DR4 epoch mirror (Linux).

Run in the same directory as dr4_mirror.py. No passwords, tokens or endpoint
defaults are stored in this source. See SJTU.md for setup and recovery.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import errno
import fcntl
import io
import json
import math
import os
import shutil
import sqlite3
import sys
import time
from contextlib import ExitStack, closing, redirect_stdout
from pathlib import Path

import pyarrow.compute as pc
import pyarrow.parquet as pq

import dr4_mirror as m
from dr4_mirror import log, require

PREFERRED = "801032"
PREFERRED_ID = 4655596290893910272
REPORT = "sjtu-preflight.json"
MAX_AGE = 24 * 3600
TOTAL_ESTIMATE = 62_586_000_000_000


def options(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    for arg, var in [("root", "ROOT"), ("dest-id", "DST"), ("dest-path", "DPATH")]:
        value = os.getenv(var)
        p.add_argument("--" + arg, default=value, required=not value, help=f"or ${var}")
    p.add_argument(
        "--bright",
        action="append",
        type=Path,
        help="existing read-only bright directory, repeatable, or $BRIGHT",
    )
    p.add_argument("--source-root", default=os.getenv("DR4_SOURCE_ROOT"))
    p.add_argument("--region", help="one exact DR4 region, default auto")
    p.add_argument(
        "--start-all",
        action="store_true",
        help="launch bulk sync only after all checks pass",
    )
    p.add_argument(
        "--fresh",
        action="store_true",
        help="require a new transfer instead of a recent pilot",
    )
    p.add_argument(
        "--min-mbps",
        type=float,
        default=0,
        help="minimum Globus task rate in decimal Mbit/s",
    )
    p.add_argument("--batch", type=int, default=4)
    p.add_argument(
        "--reserve-gb",
        type=float,
        default=1000,
        help="free-space floor for bulk sync (decimal GB)",
    )
    p.add_argument(
        "--poll", type=int, default=15, help="Globus polling interval in seconds"
    )
    p.add_argument(
        "--timeout-min",
        type=int,
        default=120,
        help="pilot polling timeout, task remains resumable",
    )
    p.add_argument("--busy-seconds", type=int, default=1800)
    p.add_argument(
        "--watch", action="store_true", help="write progress and alert on errors"
    )
    a = p.parse_args(argv)
    if not a.bright and os.getenv("BRIGHT"):
        a.bright = [Path(os.environ["BRIGHT"])]
    if not a.bright or not all(
        str(x).strip() for x in [a.root, a.dest_id, a.dest_path]
    ):
        p.error("Set ROOT, BRIGHT, DST, DPATH or the corresponding options")
    if not (
        1 <= a.batch <= 16
        and 5 <= a.poll <= 600
        and a.timeout_min > 0
        and a.busy_seconds >= 0
        and 0 <= a.reserve_gb < 1e7
        and math.isfinite(a.min_mbps)
        and a.min_mbps >= 0
    ):
        p.error("Check batch, poll, timeout, busy interval, reserve and minimum speed")
    if a.region:
        a.region = a.region.removeprefix("region=").upper()
        m.region_info(a.region)
    a.root = Path(a.root).expanduser().resolve()
    a.rehash = a.rebuild = a.named_only = a.copy_reused = a.reset_bright = False
    a.via = "globus"
    return a


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def fail_walk(exc):
    raise exc


def first_choice(groups, bright, root):
    # Names rank candidates only. Acceptance always requires the published MD5.
    names = {
        name
        for folder in bright
        for _, _, files in os.walk(folder, onerror=fail_walk)
        for name in files
        if name.endswith(".parquet")
    }
    scores = []
    for r, rows in groups.items():
        known = [e for e in rows if Path(e.rel).name in names]
        if not any(e.rel.startswith(m.TABLES[0] + "/") for e in known):
            continue
        n = sum(
            Path(e.rel).name not in names
            and not any((root / k / e.rel).is_file() for k in ("raw", "incoming"))
            for e in rows
        )
        if n:
            scores.append((r != PREFERRED, len(rows), n, r))
    return min(scores)[-1] if scores else None


def audit(a, groups, bright, cache, region=None, *, bulk=False):
    entries = groups[region] if region else [e for row in groups.values() for e in row]
    scan = m.Scan(a.root, entries, a, cache)
    # Skip canonical names for unrelated tiles on the quick pass. Renamed
    # candidates are still hashed. The bulk plan always scans all names.
    skip = set()
    if region:
        skip = {
            e.rel.rsplit("/", 1)[-1]
            for r, rows in groups.items()
            if r != region
            for e in rows
        }
        skip.difference_update(scan.byname)
    path = a.root / ("bright_audit.csv" if bulk else "sjtu-bright.csv")
    log("只读核验亮星文件和镜像", region or "全部候选区", len(entries))
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="", encoding="utf8") as f:
        writer = csv.writer(f)
        writer.writerow(["candidate", "status", "matched_or_expected_path", "md5"])
        scan.run(bright, writer, skip_names=skip)
    os.replace(tmp, path)
    return scan


def inspect_tile(scan, rows):
    reused = [
        e
        for e in rows
        if scan.state(e) == "bright" and e.rel.startswith(m.TABLES[0] + "/")
    ]
    need = [e for e in rows if scan.state(e) in ("missing", "bad")]
    busy = any(scan.state(e) == "busy" for e in rows)
    return reused, need, busy


def choose(a, groups, bright, cache, receipt):
    r = (
        receipt["pilot"]["region"]
        if receipt
        else a.region or first_choice(groups, bright, a.root)
    )
    scan = audit(a, groups, bright, cache, r)
    if r and not (receipt or a.region):
        reused, need, busy = inspect_tile(scan, groups[r])
        if busy or not reused or not need:
            r = None
            scan = audit(a, groups, bright, cache)
    if not r:
        # This includes renamed originals, e.g. files copied from another server.
        scores = []
        for key, rows in groups.items():
            reused, need, busy = inspect_tile(scan, rows)
            if reused and need and not busy:
                scores.append((key != PREFERRED, len(rows), len(need), key))
        require(
            scores,
            "未找到同时有亮星天测原片和缺口的空闲天区。检查挂载、sjtu-bright.csv 和正在写入的文件。仅筛选后的亮星子表无法复用。",
        )
        r = min(scores)[-1]
    rows = groups[r]
    for e in rows:
        scan.refresh(e, bright)
    reused, need, busy = inspect_tile(scan, rows)
    require(not busy, f"{r} 有正在写入的文件，请稍后重跑")
    require(reused, f"{r} 无可复用的原始亮星天测分片，停止。检查目录或改用自动选区。")
    if receipt:
        require(not need, "之前试区已缺失或损坏。检查原件后加 --fresh 重新测速。")
    else:
        require(need, f"{r} 已齐全，无法实传测速。去掉 --region 以自动另选天区。")
    return r, scan, reused, need


def check_endpoints(a):
    require(m.globus("whoami", "--format", "text").strip(), "Globus 没有返回登录身份")
    src = m.find_root(a.source_root)
    dest = m.dest_for(a.root, a)
    return src, dest


def matching(job, src, dest):
    return (
        job.get("source") == m.COLLECTION + ":" + src and job.get("destination") == dest
    )


def prior_job(a, groups, src, dest):
    config = a.root / ".mirror"
    pending = config / "pending.json"
    resume = None
    if pending.exists():
        old = read(pending)
        require(matching(old, src, dest), "有未结任务，请恢复原接收端和源路径")
        if old.get("pilot"):
            require(
                not a.region or old["pilot"]["region"] == a.region, "请先恢复原试区任务"
            )
            log("继续之前的试区任务")
            return m.wait_job(a.root, pending, a.poll, timeout=a.timeout_min * 60)
        require(
            a.start_all,
            "存在未结批量任务。请以原全天命令恢复，试跑模式不会提交该任务。",
        )
        resume = old.get("approved_pilot")
        require(resume and not a.fresh, "请以原命令继续未结任务，不要指定 --fresh")
        # Only a matching, previously approved run may recover an open bulk batch.
    saved = config / "pilot-transfer.json"
    if saved.is_file() and not a.fresh:
        job = read(saved)
        r = job["pilot"]["region"]
        elapsed = (
            time.time() - dt.datetime.fromisoformat(job["finished_utc"]).timestamp()
        )
        if resume:
            require(
                resume == job["task_id"] and (not a.region or a.region == r),
                "未结批次与验收记录不一致",
            )
        if (
            0 <= elapsed
            and (elapsed <= MAX_AGE or resume)
            and r in groups
            and (not a.region or a.region == r)
            and matching(job, src, dest)
        ):
            log("重新核对试区回执，不重复下载", job["task_id"])
            return job
    require(
        not pending.exists(),
        "旧批次仍待恢复且无近期试区回执，请用 SJTU.md 的批次恢复步骤。",
    )
    return None


def speed(job, src, dest, rows, scan):
    tid = job["task_id"]
    task = m.gjson("task", "show", tid)
    require(
        matching(job, src, dest)
        and task["task_id"] == tid
        and task["status"] == "SUCCEEDED"
        and task["source_endpoint_id"] == m.COLLECTION
        and task["destination_endpoint_id"] == dest.split(":")[0]
        and task.get("type") == "TRANSFER",
        "Globus 任务状态、类型或集合不符",
    )
    names = job["pilot"]["files"]
    byrel = {e.rel: e for e in rows}
    require(
        names and len(set(names)) == len(names) and set(names) <= byrel.keys(),
        "试区传输清单不匹配",
    )
    size = 0
    for rel in names:
        require(
            scan.state(byrel[rel]) in ("raw", "incoming"), "试区实传文件不在接收卷上"
        )
        path, sig, _ = scan.found[rel]
        require(m.stamp(path) == sig, "接收文件发生变化")
        size += path.stat().st_size
    n = int(task["bytes_transferred"])
    require(
        n > 0
        and n == size
        and int(task["files_transferred"]) == len(names)
        and not int(task.get("files_skipped") or 0)
        and not int(task.get("subtasks_skipped_errors") or 0),
        "Globus 实传字节数或文件数与本地验收不符，不能用跳过的文件测速。请核查任务。",
    )

    def stamp(s):
        x = dt.datetime.fromisoformat(s.replace("Z", "+00:00"))
        require(x.tzinfo is not None, "Globus 时间缺少时区")
        return x.timestamp()

    seconds = stamp(task["completion_time"]) - stamp(task["request_time"])
    require(math.isfinite(seconds) and seconds > 0, "无法核算真实任务时长")
    rate = 8 * n / seconds / 1e6
    log(
        f"Globus {tid}  {n} B / {seconds:.3f} s = {rate / 8:.3f} MB/s ({rate:.3f} Mbit/s)"
    )
    return dict(
        task_id=tid,
        transferred_bytes=n,
        files=len(names),
        seconds=seconds,
        request_time=task["request_time"],
        completion_time=task["completion_time"],
        MB_per_s=rate / 8,
        Mbit_per_s=rate,
        globus_effective_bytes_per_second=task.get("effective_bytes_per_second"),
    )


def verify_query(root, r, rows, scan):
    """Read the target with the public index API and independently scan raw columns."""
    with closing(m.db_read(m.dbpath(root, r))) as db:
        row = db.execute(
            """SELECT p.sid,p.g FROM phot AS p WHERE p.g>16 AND p.sid=?
                     AND EXISTS(SELECT 1 FROM spans WHERE sid=p.sid)""",
            (PREFERRED_ID,),
        ).fetchone()
        if not row:
            row = db.execute("""SELECT p.sid,p.g FROM phot AS p WHERE p.g>16
                         AND EXISTS(SELECT 1 FROM spans WHERE sid=p.sid) ORDER BY p.sid LIMIT 1""").fetchone()
        require(row, "试区没有可确认 G>16 的逐历元源")
        sid, g = row
    tic = time.perf_counter()
    result = m.lookup(root, str(sid), faint_only=True)
    ms = (time.perf_counter() - tic) * 1000
    require(
        result.num_rows > 0 and set(result["source_id"].to_pylist()) == {sid},
        "查询返回了错误的源",
    )
    fields = ["source_id", "transit_id", "obs_time_tcb", "centroid_pos_al"]
    require(set(fields) <= set(result.column_names), "缺少逐历元天测列")
    direct = []
    mags = []
    for e in rows:
        path, sig, _ = scan.found[e.rel]
        epoch = e.rel.startswith(m.TABLES[0] + "/")
        with pq.ParquetFile(path) as pf:
            cols = fields if epoch else ["source_id", "phot_g_mean_mag"]
            for batch in pf.iter_batches(columns=cols, batch_size=65536):
                keep = pc.equal(batch.column("source_id"), sid)
                if pc.any(keep).as_py():
                    hit = batch.filter(keep)
                    if epoch:
                        direct.extend(hit.to_pylist())
                    else:
                        mags.extend(hit.column("phot_g_mean_mag").to_pylist())
        require(m.stamp(path) == sig, "直接读取时原件发生变化")
    direct.sort(key=lambda x: x["transit_id"])
    require(
        len(mags) == 1 and mags[0] == g and math.isfinite(g) and g > 16,
        "原始 GaiaSource 与索引星等不符",
    )
    require(
        json.dumps(direct, sort_keys=True)
        == json.dumps(result.select(fields).to_pylist(), sort_keys=True),
        "逐历元行与直接扫描不一致",
    )
    log(f"逐源核对通过 {sid}  G={g:.4f}  {len(direct)} 行  {ms:.1f} ms")
    return dict(
        source_id=str(sid),
        phot_g_mean_mag=g,
        transit_rows=len(direct),
        returned_columns=result.num_columns,
        lookup_ms=ms,
        compared_fields=fields,
    )


def run_pilot(a, groups, bright, cache, src, dest, report):
    job = prior_job(a, groups, src, dest)
    replay = bool(job)
    report["stage"] = "select"
    m.dump(a.root / REPORT, report)
    r, scan, reused, need = choose(a, groups, bright, cache, job)
    rows = groups[r]
    report.update(
        tile=m.region_info(r),
        files=len(rows),
        bright_epoch_files=len(reused),
        bright_epoch_bytes=sum(scan.found[e.rel][0].stat().st_size for e in reused),
        pilot_inventory={
            k: [
                sum(scan.state(e) == k for e in rows),
                sum(
                    int(scan.found[e.rel][1].split(":")[2])
                    for e in rows
                    if scan.state(e) == k
                ),
            ]
            for k in ("raw", "incoming", "bright")
        },
        missing_now=len(need),
        reused_receipt=replay,
        stage="pilot_transfer",
    )
    log("试区", r, "亮星天测复用", len(reused), "缺口", len(need), "总片数", len(rows))
    m.dump(a.root / REPORT, report)
    if not job:
        # Keep the same per-file allowance as the bulk engine, but no TB-scale
        # reserve for a one-region test. Production reserve is checked separately.
        minimum = 500_000_000 * (len(need) + 1)
        require(
            shutil.disk_usage(a.root).free >= minimum,
            f"试区可用空间估算至少 {minimum / 1e9:.1f} GB",
        )
        for e in need:
            p = m.safe_path(a.root, "incoming/" + e.rel)
            require(not Path(str(p) + ".part").is_symlink(), "临时路径异常")
            p.parent.mkdir(exist_ok=True, parents=True)
        m.note_batch(a.root, scan, rows, "transfer", r)
        job = m.submit(
            a.root,
            need,
            src,
            dest,
            a.poll,
            pilot={"region": r, "files": [e.rel for e in need]},
            timeout=a.timeout_min * 60,
        )
    report.update(task_id=job["task_id"], stage="md5")
    m.dump(a.root / REPORT, report)
    m.note_batch(a.root, scan, rows, "verify", r)
    # Read back the received files AND external inputs, bypassing the hash cache.
    for e in rows:
        if e in need:
            path = m.safe_path(a.root, "incoming/" + e.rel)
            scan.inspect(path, "incoming", e)
            require(scan.state(e) == "incoming", "接收文件 MD5 不匹配 " + e.rel)
        p, sig, _ = scan.found[e.rel]
        require(m.stable_hash(p) == (e.md5, sig), "MD5 或文件状态变化 " + e.rel)
    report.update(md5_verified=len(rows), stage="speed")
    report["transfer"] = speed(job, src, dest, rows, scan)
    report["stage"] = "index_and_query"
    m.dump(a.root / REPORT, report)
    m.note_batch(a.root, scan, rows, "index", r)
    meta = m.publish_region(a.root, r, rows, scan, a)
    m.note_batch(a.root, scan, [], "idle")
    require(
        meta["md5_verified_files"] == len(rows) and meta["g_gt_16"] > 0,
        "试区索引不完整",
    )
    with closing(m.db_read(m.dbpath(a.root, r))) as db:
        indexed = dict(db.execute("SELECT rel,path FROM files"))
    for e in reused:
        path, sig, kind = scan.found[e.rel]
        require(
            kind == "bright"
            and indexed.get(e.rel) == str(path)
            and m.stamp(path) == sig
            and any(path.is_relative_to(b) for b in bright),
            "亮星原片未直接用于索引",
        )
    report["query"] = verify_query(a.root, r, rows, scan)
    report["stage"] = "speed_threshold"
    require(report["transfer"]["Mbit_per_s"] >= a.min_mbps, "实测吞吐量低于设定阈值")
    report.update(pilot_passed=True, stage="pilot_passed", checked_utc=m.utc())
    m.dump(a.root / REPORT, report)
    log("试区通过", r, "验收单", a.root / REPORT)
    return r, {e.rel: scan.found[e.rel][:2] for e in rows}


def bulk(a, groups, bright, cache, src, dest, report, pilot):
    r, files = pilot
    report["stage"] = "bulk_inventory"
    m.dump(a.root / REPORT, report)
    pending = a.root / ".mirror" / "pending.json"
    if pending.exists():
        old = read(pending)
        require(not old.get("pilot") and matching(old, src, dest), "待续传任务不匹配")
        require(
            old.get("approved_pilot") == report["task_id"],
            "未结任务不属于本次验收，请按原命令恢复",
        )
        if not old.get("task_id"):
            nfiles = len(pending.with_suffix(".txt").read_text().splitlines())
            require(
                shutil.disk_usage(a.root).free
                >= a.reserve_gb * 1e9 + 500_000_000 * (nfiles + 1),
                "恢复上一批次的可用空间不足",
            )
        m.wait_job(a.root, pending, a.poll)
    scan = audit(a, groups, bright, cache, bulk=True)
    info = m.record_plan(a.root, scan, list(scan.expected.values()))
    require(
        info["files"] == sum(n for _, n in m.PIN.values()), "全天清单存在重复或缺失"
    )
    for e in groups[r]:
        require(
            scan.found.get(e.rel, ())[:2] == files[e.rel]
            and m.stamp(files[e.rel][0]) == files[e.rel][1],
            "盘点期间试区发生变化",
        )
    report["stage"] = "capacity"
    remaining = (
        max(0, TOTAL_ESTIMATE - info["verified_bytes"])
        if info["need"] + info["defer"]
        else 0
    )
    free = shutil.disk_usage(a.root).free
    required = math.ceil(remaining * 1.10 + a.reserve_gb * 1e9)
    report["bulk_plan"] = dict(
        files=info["files"],
        need=info["need"],
        busy=info["defer"],
        verified_bytes=info["verified_bytes"],
        estimated_remaining_bytes=remaining,
        required_free_bytes=required,
        free_bytes=free,
        reserve_gb=a.reserve_gb,
        batch=a.batch,
    )
    require(
        free >= required,
        f"可用 {free / 1e12:.3f} TB，小于估算需求 {required / 1e12:.3f} TB",
    )
    require(check_endpoints(a) == (src, dest), "盘点后集合映射发生变化")
    report.update(stage="bulk_sync", bulk_started=True, bulk_started_utc=m.utc())
    m.dump(a.root / REPORT, report)
    log("全天检查通过，开始分批补缺", info["need"], "个文件")
    a.approved_pilot = report["task_id"]
    code = m.execute(a.root, groups, sorted(groups), bright, scan, a)
    report["stage"] = "bulk_verify"
    m.dump(a.root / REPORT, report)
    buf = io.StringIO()
    with redirect_stdout(buf):
        st = m.status(a.root)
    status = json.loads(buf.getvalue())
    report["bulk_status"] = status
    if (
        code
        or st
        or status["pending"]
        or status["stale"]
        or status["totals"].get("ready") != len(groups)
        or status["totals"].get("md5_verified_files") != info["files"]
    ):
        report["stage"] = "bulk_incomplete"
        log("部分分区未通过验收，请处理后重跑")
        return 3
    report["stage"] = "bulk_complete"
    return 0


def run(a):
    root = a.root
    require(root != Path("/") and root.is_dir(), "请预先创建并核对 ROOT 挂载目录")
    for p in a.bright:
        p = p.expanduser().resolve()
        require(
            p.is_dir() and not p.is_relative_to(root) and not root.is_relative_to(p),
            "BRIGHT 必须存在并与 ROOT 分开",
        )
    for sub in [".mirror", "index", "incoming", "raw", REPORT]:
        m.safe_path(root, sub)
    config = root / ".mirror"
    config.mkdir(exist_ok=True)
    for sub in ["incoming", "raw", "index"]:
        (root / sub).mkdir(exist_ok=True)
        require(
            (root / sub).stat().st_dev == root.stat().st_dev,
            "incoming、raw、index 请使用同一文件系统",
        )
    with (config / "lock").open("a+") as lock, ExitStack() as stack:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        report = dict(
            started_utc=m.utc(),
            pilot_passed=False,
            bulk_requested=a.start_all,
            bulk_started=False,
            min_mbps=a.min_mbps,
            stage="authorization",
        )
        m.dump(root / REPORT, report)
        try:
            if a.watch:
                from sjtu_monitor import follow

                stack.enter_context(follow(root))
            src, dest = check_endpoints(a)
            report.update(authorization=True, stage="manifests")
            groups = m.manifests(root, True)
            require(
                not a.region or a.region in groups,
                "未知试区，请使用清单中的 region 编码",
            )
            bright = m.locations(root, a)
            with closing(sqlite3.connect(config / "cache.sqlite")) as cache:
                pilot = run_pilot(a, groups, bright, cache, src, dest, report)
                if not a.start_all:
                    log("仅验收，不启动全天任务。加 --start-all 可复核本次验收并启动。")
                    return 0
                return bulk(a, groups, bright, cache, src, dest, report, pilot)
        except BaseException as exc:
            if (
                (isinstance(exc, OSError) and exc.errno in (errno.ENOSPC, errno.EDQUOT))
                or "Paused before batch" in str(exc)
                or "可用空间" in str(exc)
            ):
                report["disk_error"] = True
            if isinstance(exc, m.GlobusError):
                report["globus_exit_code"] = exc.code
            pending = config / "pending.json"
            if pending.exists():
                try:
                    report["pending_task_id"] = read(pending).get("task_id")
                except (OSError, ValueError):
                    pass
            report.update(
                failed_at=report["stage"],
                stage="interrupted" if isinstance(exc, KeyboardInterrupt) else "failed",
                error_type=type(exc).__name__,
            )
            raise
        finally:
            report["finished_utc"] = m.utc()
            m.dump(root / REPORT, report)


def main(argv=None):
    try:
        return run(options(argv))
    except KeyboardInterrupt:
        log("中断。Globus 任务可能仍在执行，重跑原命令恢复。")
        return 130
    except Exception as exc:
        log(f"停止 [{type(exc).__name__}] {exc}")
        log(
            "请检查 Globus 登录与集合授权、路径、磁盘及 sjtu-preflight.json。未自动转用 HTTPS。"
        )
        return 1


if __name__ == "__main__":
    sys.exit(main())

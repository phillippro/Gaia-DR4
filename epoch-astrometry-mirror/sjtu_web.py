#!/usr/bin/env python3
"""Loopback-only, read-only dashboard for the Gaia DR4 epoch mirror, Python 3.10+."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import re
import secrets
import shutil
import sqlite3
import sys
import threading
import time
from collections import Counter, deque
from contextlib import closing
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import sjtu_monitor as mon

HERE = Path(__file__).resolve().parent
ASSETS = {
    "/": ("index.html", "text/html; charset=utf-8"),
    "/app.js": ("app.js", "text/javascript; charset=utf-8"),
    "/style.css": ("style.css", "text/css; charset=utf-8"),
    "/fit.js": ("fit.js", "text/javascript; charset=utf-8"),
    "/fit.css": ("fit.css", "text/css; charset=utf-8"),
    "/query.js": ("query.js", "text/javascript; charset=utf-8"),
    "/query.css": ("query.css", "text/css; charset=utf-8"),
    "/sky.json": ("sky.json", "application/json"),
}
STAGES = {
    "authorization",
    "manifests",
    "select",
    "pilot_transfer",
    "md5",
    "speed",
    "speed_threshold",
    "index_and_query",
    "pilot_passed",
    "bulk_inventory",
    "capacity",
    "bulk_sync",
    "bulk_verify",
    "bulk_complete",
    "bulk_incomplete",
    "failed",
    "interrupted",
    "waiting",
}


def regions():
    with (HERE / "manifests/regions.csv").open() as f:
        result = {
            row["region"]: int(row["epoch_files"]) + int(row["gaia_source_files"])
            for row in csv.DictReader(f)
        }
    if len(result) != mon.REGIONS or sum(result.values()) != mon.FILES:
        raise ValueError("Invalid region manifest")
    return result


REGIONS = regions()


def history(rows):
    """Task counters -> interval MB/s, with nulls for a gap, reset or new run."""
    out = []
    previous = None
    for row in rows:
        t, run, n, avg, bad = row
        rate = None
        if previous:
            old, r, m, _, fault = previous
            if not (bad or fault) and r == run and n >= m and 0 < t - old <= 180:
                rate = round((n - m) / (t - old) / 1e6, 4)
        out.append(
            [int(t), rate, round(avg / 1e6, 4) if avg is not None and not bad else None]
        )
        previous = row
    return out


def read_history(root, now):
    p = root / "monitor" / "speed.sqlite"
    if not p.is_file():
        return []
    with closing(sqlite3.connect(p.as_uri() + "?mode=ro", uri=True, timeout=2)) as db:
        return db.execute(
            "SELECT t,run,n,avg,fault FROM samples WHERE t>=? ORDER BY t",
            (now - 86400 - 180,),
        ).fetchall()


def pending_regions(root):
    p = root / ".mirror" / "pending.json"
    job = mon.read(p)
    if not job:
        return set()
    paths = (job.get("pilot") or {}).get("files", [])
    if not paths and p.with_suffix(".txt").is_file():
        paths = p.with_suffix(".txt").read_text().splitlines()
    return {
        m[1] for name in paths if (m := re.search(r"/region=([0-9AB][0-3]+)/", name))
    }


def tile_state(monitor, report, alert):
    batch = monitor.batch
    focus = batch.get("focus")
    phase = batch.get("phase")
    active = pending_regions(monitor.root)
    building = {p.stem for p in (monitor.root / "index").glob("*.building")}
    stage = report.get("stage")
    pilot = report.get("tile", {}).get("region")
    stopped = stage in ("interrupted", "failed", "bulk_incomplete")
    suspect = {s[0] for s in report.get("bulk_status", {}).get("stale", []) if s}
    result = {}
    for r, total in REGIONS.items():
        c = monitor.regions.get(r, Counter())
        raw = c["raw_files"] + c["incoming_files"]
        reuse = c["bright_files"]
        files = c["files"]
        indexed = r in monitor.indexed and files == total and r not in suspect
        state = "pending" if r in monitor.regions else "unknown"
        if files:
            state = "reused" if reuse and not raw else "partial"
        if c["busy_files"]:
            state = "busy"
        if c["bad_files"]:
            state = "repair"
        if files == total:
            state = "checked"
        if r in batch.get("regions", {}):
            if phase == "transfer" and files < total:
                state = "transfer"
            if phase == "verify" and (files < total or r == focus):
                state = "verify"
        if r == pilot and stage == "md5":
            state = "verify"
        if r in active and files < total:
            state = "transfer"
        if r in building or (phase == "index" and r == focus):
            indexed = False
            state = "index"
        if indexed:
            state = "ready"
        if r in suspect or (
            not indexed
            and state in ("transfer", "verify", "index")
            and (stopped or alert in ("AUTH", "ACCESS", "TRANSFER", "INACTIVE"))
        ):
            state = "error"
        result[r] = [
            state,
            raw,
            reuse,
            files,
            c["raw"] + c["incoming"],
            c["bright"],
            int(indexed),
        ]
    return result


class Source:
    def __init__(self, root, period):
        self.mon = mon.Monitor(root, live=False)
        self.root = self.mon.root
        self.memory = deque(maxlen=18000)
        self.period = period

    def sample(self):
        now = int(time.time())
        report = mon.read(self.root / "sjtu-preflight.json")
        s = self.mon.snapshot(now)
        recent = mon.read(self.root / "monitor" / "progress.json")
        if recent.get("run") != s["run"]:
            recent = {}
        age = now - int(mon.epoch(recent.get("observed_at"))) if recent else None
        horizon = max(180, 3 * int(recent.get("sample_interval", 30)))
        tr = s["globus"]
        # An independent monitor can poll pre-upgrade jobs lacking saved counters.
        if recent and 0 <= age < horizon and recent.get("stage") == s["stage"]:
            remote = recent["globus"]
            if (
                remote.get("task_id") == tr["task_id"]
                and remote["transferred_bytes"] >= tr["transferred_bytes"]
            ):
                tr = remote
                if not s["alert"]:
                    s["alert"] = recent.get("alert")
                if not s["eta_cn"] and not s["alert"]:
                    s["eta_cn"] = recent.get("eta_cn")
        busy = s["stage"] in {
            "bulk_sync",
            "pilot_transfer",
            "md5",
            "index_and_query",
            "bulk_inventory",
            "bulk_verify",
        }
        stale = bool(busy and (age is None or not 0 <= age < horizon))
        disk = shutil.disk_usage(self.root)
        tiles = tile_state(self.mon, report, s["alert"])
        try:
            rows = read_history(self.root, now)
        except sqlite3.Error:
            # The time series is optional. A locked DB must not blank the sky.
            rows = []
        if recent and 0 <= age < horizon:
            t = int(mon.epoch(recent["observed_at"]))
            if not self.memory or self.memory[-1][0] < t:
                self.memory.append(
                    (
                        t,
                        s["run"],
                        tr["transferred_bytes"],
                        tr["avg_Bps"],
                        bool(s["alert"]),
                    )
                )
        cutoff = max(now - 86400, rows[-1][0] + 1 if rows else 0)
        rows.extend(r for r in self.memory if r[0] >= cutoff)
        inv = s["inventory"]
        return dict(
            demo=False,
            ts=now,
            interval=self.period,
            age=age,
            stale=stale,
            stage=s["stage"] if s["stage"] in STAGES else "waiting",
            alert=s["alert"] if s["alert"] in mon.ACTIONS else None,
            verified=inv["verified_files"],
            indexed=sum(t[6] for t in tiles.values()),
            transferred=tr["transferred_bytes"],
            reused=inv["reused_bytes"],
            verifiedBytes=inv["verified_bytes"],
            avg=tr["avg_Bps"],
            eta=None if stale or s["alert"] else s["eta_cn"],
            complete=s["complete"],
            remaining=s["remaining_estimate_bytes"],
            disk=[disk.total, disk.used, disk.free, s["reserve_bytes"]],
            tiles=tiles,
            series=history(rows),
        )


class Demo:
    """Synthetic example. Never opens a mirror, invokes Globus, or sends email."""

    def __init__(self, period):
        self.period = period

    def sample(self):
        now = int(time.time())
        tiles = {}
        for i, (r, n) in enumerate(REGIONS.items()):
            p = int(r[0], 16)
            rank = (p + int(r[1:], 4) / (4 ** (len(r) - 1))) / 12
            state = "ready" if rank < 0.533 else "pending"
            b = n // 3 if i % 7 == 0 else (n // 8 if i % 4 == 0 else 0)
            if state == "pending" and i % 9 < 2:
                state = "reused"
                b = max(1, n // 2)
            ix = int(state == "ready")
            if not ix and state != "reused":
                b = 0
            if r == "801032" or 0.533 <= rank < 0.538:
                state = "transfer"
            if r == "801032":
                b = 6
            if 0.538 <= rank < 0.542:
                state = "verify"
            if 0.542 <= rank < 0.551:
                state = "index"
            if 0.80 < rank < 0.807:
                state = "busy"
            a = (
                n - b
                if state in ("ready", "index")
                else n // 3
                if state == "verify"
                else 0
            )
            tiles[r] = [state, a, b, a + b, a * 290000000, b * 290000000, ix]
        vals = list(tiles.values())
        by = sum(x[4] for x in vals)
        reused = sum(x[5] for x in vals)
        left = mon.SKY_BYTES - by - reused
        t = now // 30 * 30

        def rate(k):
            return round(
                89
                + 14 * math.cos(k / 900)
                + 9 * math.sin(k / 213)
                + 6 * math.cos(k / 83)
                + 4 * math.sin(k / 13),
                1,
            )

        return dict(
            demo=True,
            ts=now,
            interval=self.period,
            age=0,
            stale=False,
            stage="bulk_sync",
            alert=None,
            verified=sum(x[3] for x in vals),
            indexed=sum(x[6] for x in vals),
            transferred=by + 15700000000,
            reused=reused,
            verifiedBytes=by + reused,
            avg=88400000,
            eta=mon.local_time(t + left / 78e6),
            complete=False,
            remaining=left,
            disk=[80 * 10**12, by + 8 * 10**12, 72 * 10**12 - by, 10**12],
            tiles=tiles,
            series=[[k, rate(k), 88.4] for k in range(t - 86400, t + 1, 30)],
        )


def encode(data):
    return json.dumps(
        data, allow_nan=False, ensure_ascii=False, separators=(",", ":")
    ).encode()


class Feed:
    # One shared snapshot regardless of how many tabs are open.
    def __init__(self, source):
        self.source = source
        self.payload = None
        self.ready = frozenset()
        self.stop = threading.Event()

    def refresh(self):
        try:
            status = self.source.sample()
            self.ready = frozenset(
                r for r, v in status["tiles"].items() if v[6] and v[0] == "ready"
            )
            data = encode(status)
            self.payload = (data, gzip.compress(data, compresslevel=2))
        except Exception as e:
            self.payload = None
            print("面板采样失败", type(e).__name__, file=sys.stderr, flush=True)

    def loop(self):
        while not self.stop.is_set():
            self.refresh()
            self.stop.wait(self.source.period)


def get_key(path):
    path = path.expanduser()
    path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    if not path.exists():
        try:
            with open(path, "x", opener=lambda p, flags: os.open(p, flags, 0o600)) as f:
                f.write(secrets.token_urlsafe(32) + "\n")
        except FileExistsError:
            pass
    if path.is_symlink() or not path.is_file() or path.stat().st_mode & 0o077:
        raise PermissionError("查看口令文件需为普通文件，权限设为 600")
    key = path.read_text().strip()
    if not re.fullmatch(r"[-_a-zA-Z0-9]{32,128}", key):
        raise ValueError("查看口令格式无效")
    return key


def make_server(port, feed, key, query_key=None):
    archive = None
    if query_key:
        if not key or key == query_key or not isinstance(feed.source, Source):
            raise ValueError("查询服务要求单独的查询口令与真实镜像")
        import sjtu_query

        archive = sjtu_query.Archive(feed.source.root)
    files = {}
    for path, (filename, mime) in ASSETS.items():
        raw = (HERE / "web" / filename).read_bytes()
        files[path] = ((raw, gzip.compress(raw, compresslevel=4)), mime)

    class Handler(BaseHTTPRequestHandler):
        server_version = "DR4Viewer"
        sys_version = ""

        def setup(self):
            super().setup()
            self.connection.settimeout(12)

        def log_message(self, *args):
            pass

        def reply(
            self,
            code,
            body=b"",
            mime="text/plain; charset=utf-8",
            compressed=False,
            filename=None,
            can_query=False,
        ):
            self.send_response(code)
            self.send_header("Content-Type", mime)
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.send_header(
                "Content-Security-Policy",
                "default-src 'self'; style-src 'self' 'unsafe-inline'; object-src 'none'; frame-ancestors 'none'; base-uri 'none'; form-action 'none'",
            )
            if can_query:
                self.send_header("X-DR4-Query", "1")
            if filename:
                self.send_header(
                    "Content-Disposition", f'attachment; filename="{filename}"'
                )
            if compressed:
                self.send_header("Content-Encoding", "gzip")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            host = self.headers.get("Host", "")
            if (
                not re.fullmatch(r"(?:localhost|127\.0\.0\.1)(?::\d{1,5})?", host)
                or self.headers.get("Origin", "http://" + host) != "http://" + host
            ):
                return self.reply(403)
            zip_ok = "gzip" in self.headers.get("Accept-Encoding", "")
            route, _, query = self.path.partition("?")
            if self.path == "/api/status" or route in (
                "/api/cone",
                "/api/epochs",
                "/api/analyze",
            ):
                auth = self.headers.get("Authorization", "").encode()
                can_query = bool(
                    query_key
                    and secrets.compare_digest(auth, ("Bearer " + query_key).encode())
                )
                if (
                    key
                    and not can_query
                    and not secrets.compare_digest(auth, ("Bearer " + key).encode())
                ):
                    return self.reply(401)
                if self.path == "/api/status":
                    payload = feed.payload
                    if payload is None:
                        return self.reply(503)
                    return self.reply(
                        200,
                        payload[int(zip_ok)],
                        "application/json",
                        zip_ok,
                        can_query=can_query,
                    )
                if not can_query or archive is None:
                    return self.reply(403)
                if feed.payload is None:
                    return self.reply(503)
                try:
                    res = archive.request(route, query, feed.ready)
                    if isinstance(res, dict):
                        raw = encode(res)
                        if zip_ok:
                            raw = gzip.compress(raw, compresslevel=2)
                except sjtu_query.Problem as exc:
                    return self.reply(
                        exc.code, encode({"error": str(exc)}), "application/json"
                    )
                except Exception as exc:
                    print("查询失败", type(exc).__name__, file=sys.stderr, flush=True)
                    return self.reply(
                        500,
                        encode({"error": "查询失败，请检查索引及服务日志。"}),
                        "application/json",
                    )
                if isinstance(res, dict):
                    return self.reply(200, raw, "application/json", zip_ok)
                raw, mime, filename = res
                return self.reply(200, raw, mime, filename=filename)
            if self.path not in files:
                return self.reply(404)
            item, mime = files[self.path]
            self.reply(200, item[int(zip_ok)], mime, zip_ok)

    return ThreadingHTTPServer(("127.0.0.1", port), Handler)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", default=os.getenv("ROOT"))
    p.add_argument("--port", type=int, default=8765)
    p.add_argument("--interval", type=mon.interval, default=10)
    p.add_argument(
        "--key-file", type=Path, default=Path("~/.config/gaia-dr4/viewer.key")
    )
    p.add_argument(
        "--query",
        action="store_true",
        help="Enable student access with a separate query key, or print its link with --link",
    )
    p.add_argument(
        "--query-key-file", type=Path, default=Path("~/.config/gaia-dr4/query.key")
    )
    group = p.add_mutually_exclusive_group()
    group.add_argument(
        "--demo",
        action="store_true",
        help="only simulated data, no mirror or credentials",
    )
    group.add_argument(
        "--link",
        action="store_true",
        help="print the private viewer link in a trusted terminal",
    )
    a = p.parse_args(argv)
    if not 1024 <= a.port < 65536:
        p.error("端口应为 1024 至 65535")
    url = f"http://127.0.0.1:{a.port}/"
    if a.query and a.demo:
        p.error("演示模式没有镜像访问权限。")
    key = None if a.demo else get_key(a.key_file)
    qkey = get_key(a.query_key_file) if a.query else None
    if qkey and qkey == key:
        p.error("查询与监控需使用不同口令。")
    if a.link:
        print(url + "#" + (qkey or key))
        return 0
    if not a.demo and (not a.root or not Path(a.root).expanduser().is_dir()):
        p.error("请指定已有的 ROOT 目录")
    feed = Feed(Demo(a.interval) if a.demo else Source(a.root, a.interval))
    with make_server(a.port, feed, key, qkey) as server:
        print(
            "演示数据" if a.demo else "只读监控与逐源查询" if a.query else "只读监控",
            url,
            "Ctrl+C 停止网页服务",
            flush=True,
        )
        t = threading.Thread(target=feed.loop, daemon=True)
        t.start()
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
        finally:
            feed.stop.set()
            t.join(timeout=3)
    return 0


if __name__ == "__main__":
    sys.exit(main())

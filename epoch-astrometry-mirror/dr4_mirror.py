#!/usr/bin/env python3
"""Gaia DR4: read-only reuse, verified incremental transfer and indexed epoch retrieval.
Linux, Python >=3.10. Requires numpy, pyarrow and requests. Globus CLI only for bulk transfer.
The PDF and pinned manifests are also included in Gaia_DR4_Faint.zip.
The program never filters raw rows at ingestion. Each tile has an atomic, independent index."""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import fcntl
import hashlib
import json
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import time
import uuid
from collections import Counter, defaultdict
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import requests

COLLECTION = "c2743934-0a89-4dd3-bba6-b96909d941b1"
BASE = "https://users.flatironinstitute.org/~gaia/dr4/"
TABLES = ("Astrometry/EpochAstrometry", "GaiaSource")
AGENT = "GaiaDR4-Mirror/2.0"
MIB = 1048576


def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def log(*parts):
    print(utc(), *parts, flush=True, file=sys.stderr)


def atomic(path, body):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".tmp")
    part.write_text(body, encoding="utf-8")
    os.replace(part, path)


def dump(path, obj):
    atomic(path, json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def digest(path, kind="md5"):
    h = hashlib.new(kind, usedforsecurity=False)
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(4 * MIB), b""):
            h.update(block)
    return h.hexdigest()


@dataclass(frozen=True)
class Entry:
    region: str
    rel: str
    md5: str


def read_manifest(file, table, wanted=None):
    seen = set()
    for i, line in enumerate(Path(file).read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        m = re.fullmatch(
            r"([a-fA-F0-9]{32})\s+\*?(?:\./)?(data/region=([0-9AB][0123]{2,6})/[a-zA-Z0-9_./-]+\.parquet)",
            line.strip(),
        )
        if not m or ".." in m[2] or "//" in m[2]:
            raise ValueError(f"Unexpected manifest record: {file}, line {i}")
        if wanted is not None and m[3] not in wanted:
            continue
        if m[2] in seen:
            raise ValueError(f"Duplicate manifest path {m[2]}")
        seen.add(m[2])
        yield Entry(m[3], table + "/" + m[2], m[1].lower())


def good(path, entry):
    return path.is_file() and digest(path) == entry.md5


def get_file(entry, path, attempts=6):
    """One public HTTPS object. Preserve partial data on interruption, never append a 200."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if good(path, entry):
        log("MD5 OK, skip", path.name)
        return
    partial = path.with_name(path.name + ".part")
    for attempt in range(1, attempts + 1):
        offset = partial.stat().st_size if partial.exists() else 0
        if offset and good(partial, entry):
            os.replace(partial, path)
            return
        headers = {"Accept-Encoding": "identity", "User-Agent": AGENT}
        if offset:
            headers["Range"] = f"bytes={offset}-"
        try:
            log("GET", path.name, "start", offset, "try", attempt)
            with requests.get(
                BASE + entry.rel, headers=headers, stream=True, timeout=(30, 150)
            ) as r:
                if r.status_code == 416 and offset:
                    partial.unlink()
                    raise IOError("Invalid partial length, restarting")
                r.raise_for_status()
                if r.headers.get("Content-Encoding", "identity") != "identity":
                    raise IOError("Encoded HTTP response")
                if r.status_code == 206:
                    m = re.fullmatch(
                        r"bytes (\d+)-(\d+)/(\d+)", r.headers.get("Content-Range", "")
                    )
                    if not m or int(m[1]) != offset or int(m[2]) >= int(m[3]):
                        raise IOError("Unexpected Content-Range")
                    total = int(m[3])
                    mode = "ab"
                elif r.status_code == 200:
                    total = int(r.headers.get("Content-Length", 0))
                    mode = "wb"
                else:
                    raise IOError(f"Unexpected HTTP {r.status_code}")
                with open(partial, mode) as out:
                    for block in r.iter_content(MIB):
                        out.write(block)
                    out.flush()
                    os.fsync(out.fileno())
            if total and partial.stat().st_size != total:
                raise IOError("Incomplete object")
            if not good(partial, entry):
                partial.unlink()
                raise IOError("MD5 mismatch, restarting file")
            os.replace(partial, path)
            log("MD5 OK", path.name, path.stat().st_size)
            return
        except (requests.RequestException, OSError) as e:
            log("retryable error", e)
            if isinstance(e, requests.HTTPError) and e.response.status_code in (
                400,
                401,
                403,
                404,
            ):
                raise
            if attempt == attempts:
                raise
            time.sleep(min(60, 2**attempt))


def region_info(r):
    # DR4 uses a hexadecimal base face, then base-4 digits (NESTED).
    if not re.fullmatch(r"[0-9AB][0-3]{2,6}", r):
        raise ValueError(
            f"Invalid DR4 region {r!r}. Use the actual tile string, including leading zeroes."
        )
    order = len(r) - 1
    pixel = int(r[0], 16) * 4**order + int(r[1:], 4)
    shift = 59 - 2 * order
    return dict(
        region=r,
        order=order,
        nside=2**order,
        nested_pixel=pixel,
        source_id_min=str(pixel << shift),
        source_id_stop=str((pixel + 1) << shift),
    )


class GlobusError(RuntimeError):
    def __init__(self, code, message):
        super().__init__(message)
        self.code = code


def globus(*args):
    cmd = ["globus", *args]
    res = subprocess.run(
        cmd, capture_output=True, text=True, stdin=subprocess.DEVNULL, timeout=240
    )
    if res.returncode:
        raise GlobusError(
            res.returncode,
            f"Globus CLI ({' '.join(cmd[:3])}) failed: {res.stderr.strip()} {res.stdout.strip()}",
        )
    return res.stdout.strip()


def gjson(*args):
    return json.loads(globus(*args, "--format", "json"))


def find_root(source_root):
    # No transfer is submitted unless the table roots have been seen at the chosen location.
    if source_root and not source_root.startswith("/"):
        raise ValueError("--source-root must be an absolute Globus path")

    def listing(path):
        response = gjson("ls", COLLECTION + ":" + path)
        data = response["DATA"] if isinstance(response, dict) else response
        return {row["name"].strip("/") for row in data}

    base = (source_root or "/").rstrip("/") + "/"
    names = listing(base)
    if not source_root and not {"GaiaSource", "Astrometry"} <= names:
        for name in ("dr4", "gdr4", "GaiaDR4", "Gaia", "Gaia_DR4"):
            if name in names:
                cand = "/" + name + "/"
                sub = listing(cand)
                if {"GaiaSource", "Astrometry"} <= sub:
                    base, names = cand, sub
                    break
    if not {"GaiaSource", "Astrometry"} <= names or "EpochAstrometry" not in listing(
        base + "Astrometry/"
    ):
        raise ValueError(
            "Set --source-root to the common parent of Astrometry and GaiaSource. Inspect with globus ls."
        )
    log("Globus root confirmed", COLLECTION + ":" + base)
    return base


def wait_job(root, state, poll, *, timeout=None):
    started = time.monotonic()
    job = json.loads(state.read_text())
    if not job.get("task_id"):
        # Persist a submission ID BEFORE sending so a lost acknowledgement cannot start a duplicate.
        batch = state.with_suffix(".txt")
        if digest(batch, "sha256") != job["sha256"]:
            raise RuntimeError(
                "Pending batch changed. Inspect the saved state before continuing."
            )
        res = gjson(
            "transfer",
            job["source"],
            job["destination"],
            "--batch",
            str(batch),
            "--submission-id",
            job["submission_id"],
            "--sync-level",
            "checksum",
            "--verify-checksum",
            "--notify",
            "failed,inactive",
            "--label",
            job["label"],
        )
        job["task_id"] = str(uuid.UUID(res["task_id"]))
        dump(state, job)
    tid = job["task_id"]
    last = ""
    while True:
        task = gjson("task", "show", tid)
        status = task["status"]
        # Persist only task counters and timestamps, never CLI credentials or event text.
        job.update(
            {
                key: task.get(key)
                for key in (
                    "status",
                    "nice_status",
                    "nice_status_expires_in",
                    "is_paused",
                    "bytes_transferred",
                    "request_time",
                    "completion_time",
                    "files_transferred",
                    "total_estimated_bytes",
                )
            }
        )
        job["observed_utc"] = utc()
        if status not in ("SUCCEEDED", "FAILED", "CANCELED", "CANCELLED"):
            dump(state, job)
        detail = f"{tid} {status} {task.get('nice_status', '')} bytes={task.get('bytes_transferred', '?')}"
        if last != detail:
            log(detail)
            last = detail
        if status in ("SUCCEEDED", "FAILED", "CANCELED", "CANCELLED"):
            job.update(
                status=status,
                finished_utc=utc(),
                bytes_transferred=task.get("bytes_transferred"),
                files_skipped=task.get("files_skipped"),
            )
            if job.get("pilot") and status == "SUCCEEDED":
                # Keep the receipt across a crash between transfer and indexing.
                dump(state.parent / "pilot-transfer.json", job)
            dump(state, job)
            history = state.parent / (tid + ".json")
            os.replace(state, history)
            if status != "SUCCEEDED":
                raise RuntimeError(
                    f"Inspect globus task show {tid} and rerun to retry missing/corrupt files"
                )
            return job
        if status != "ACTIVE":
            raise RuntimeError(
                f"Task {tid}: {status}. Inspect globus task show before resuming."
            )
        if timeout is not None and time.monotonic() - started >= timeout:
            raise TimeoutError(
                f"Globus task {tid} still active. Rerun to resume, do not resubmit."
            )
        time.sleep(poll)


def submit(
    root, entries, src, dest, poll, *, pilot=None, timeout=None, approved_pilot=None
):
    state = root / ".mirror" / "pending.json"
    if state.exists():
        raise RuntimeError("Unresolved previous submission")
    batch = state.with_suffix(".txt")
    atomic(batch, "".join(f"{e.rel} {e.rel}\n" for e in entries))
    sid = globus("task", "generate-submission-id", "--format", "text")
    if not re.fullmatch(r"[0-9a-zA-Z_-]+", sid):
        raise ValueError("Invalid submission id")
    dump(
        state,
        dict(
            source=COLLECTION + ":" + src,
            destination=dest,
            label="GaiaDR4-" + entries[0].region + "-" + entries[-1].region,
            submission_id=sid,
            pilot=pilot,
            approved_pilot=approved_pilot,
            sha256=digest(batch, "sha256"),
            created_utc=utc(),
        ),
    )
    return wait_job(root, state, poll, timeout=timeout)


# Manifest fingerprints verified with the 2026-12 Flatiron copy. No guessed filenames.
PIN = {
    TABLES[0]: (
        "d0ff29fc68f991255d2c62c7ba3ab9380c197c153a949359cb361a0935546bb9",
        211290,
    ),
    TABLES[1]: (
        "e11269a14d9a318470d04a06c09e20aebbb2288561639a87021fe81f1ce26011",
        2813,
    ),
}
VERSION = 2


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def manifests(root, load_web=False):
    groups = defaultdict(list)
    for table, (sha, nfiles) in PIN.items():
        rel = table + "/_MD5SUM.txt"
        bundled = Path(__file__).resolve().parent / "manifests" / rel
        src = bundled if bundled.is_file() else root / ".mirror" / "manifests" / rel
        if not src.is_file():
            require(load_web, "Use the ZIP with manifests or run init first")
            log("Fetching only the MD5 manifest:", rel)
            with requests.get(BASE + rel, timeout=(30, 150)) as resp:
                resp.raise_for_status()
                require(
                    hashlib.sha256(resp.content).hexdigest() == sha,
                    "Release fingerprint changed: " + table,
                )
                src.parent.mkdir(parents=True, exist_ok=True)
                tmp = src.with_suffix(".tmp")
                tmp.write_bytes(resp.content)
                os.replace(tmp, src)
        require(digest(src, "sha256") == sha, "Manifest mismatch: " + str(src))
        regs = set()
        n = 0
        for item in read_manifest(src, table):
            groups[item.region].append(item)
            regs.add(item.region)
            n += 1
        require(n == nfiles and len(regs) == 1788, "Incomplete manifest " + table)
    require(len(groups) == 1788, "Mismatched tile lists")
    return groups


def select(groups, a):
    if a.all:
        return sorted(groups)
    lines = a.regions or []
    if a.region_file:
        lines = a.region_file.read_text().splitlines()
    regs = list(
        dict.fromkeys(
            tok.removeprefix("region=").upper()
            for l in lines
            for tok in l.split("#", 1)[0].replace(",", " ").split()
        )
    )
    require(regs, "No regions selected")
    unknown = set(regs) - groups.keys()
    require(
        not unknown, "Unknown tile (keep leading zeros): " + ",".join(sorted(unknown))
    )
    return regs


def stamp(p):
    st = p.stat()
    return ":".join(
        map(str, (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns))
    )


def stable_hash(p):
    before = stamp(p)
    checksum = digest(p)
    if before != stamp(p):
        raise BlockingIOError(f"Changed while reading: {p}")
    return checksum, before


def safe_path(directory, rel):
    """Do not write through links inside the managed archive."""
    p = directory / rel
    require(p.resolve() == p, f"Unexpected symlink or non-canonical path: {p}")
    return p


def db_read(p):
    # Immutable: writers publish a new inode atomically and never update live indexes.
    return sqlite3.connect(p.as_uri() + "?mode=ro&immutable=1", uri=True)


def locations(root, a):
    old = root / ".mirror" / "bright-roots.json"
    prev = json.loads(old.read_text()) if old.exists() and not a.reset_bright else []
    paths = list(
        dict.fromkeys(
            [Path(k) for k in prev] + [k.expanduser().resolve() for k in a.bright]
        )
    )
    for p in paths:
        require(
            p.is_dir() and os.access(p, os.R_OK | os.X_OK),
            "Check bright mount: " + str(p),
        )
        require(
            not root.is_relative_to(p) and not p.is_relative_to(root),
            "Keep --root and --bright disjoint",
        )
    dump(old, [str(x) for x in paths])
    return paths


class Scan:
    def __init__(self, root, entries, a, cache):
        self.root = root
        self.a = a
        self.cache = cache
        self.expected = {e.md5: e for e in entries}
        self.byname = {e.rel.rsplit("/", 1)[1]: e for e in entries}
        self.found = {}
        self.active = set()
        self.suspect = set()
        self.counts = Counter()
        self.other = {}
        self.named = defaultdict(list)
        cache.execute(
            "CREATE TABLE IF NOT EXISTS hashes(path TEXT PRIMARY KEY, sig TEXT, md5 TEXT)"
        )
        self.writes = 0

    def identify(self, p):
        sig = stamp(p)
        if not self.a.rehash:
            hit = self.cache.execute(
                "SELECT md5 FROM hashes WHERE path=? AND sig=?", (str(p), sig)
            ).fetchone()
            if hit:
                return hit[0], sig
        value, sig = stable_hash(p)
        self.cache.execute(
            "INSERT OR REPLACE INTO hashes VALUES (?,?,?)", (str(p), sig, value)
        )
        self.writes += 1
        if self.writes % 100 == 0:
            self.cache.commit()
            log("New hashes", self.writes)
        return value, sig

    def inspect(self, p, kind, nominal=None):
        p = p.resolve()
        try:
            val, sig = self.identify(p)
            e = self.expected.get(val)
            if e and (kind == "bright" or e == nominal):
                self.found.setdefault(e.rel, (p, sig, kind))
                return "verified_" + kind, e.rel, val
            if nominal:
                self.suspect.add(nominal.rel)
                if (
                    kind == "bright"
                    and time.time() - p.stat().st_mtime < self.a.busy_seconds
                ):
                    self.active.add(nominal.rel)
            if kind == "bright" and val in self.other:
                return "outside_selection", self.other[val], val
            return "not_original", nominal.rel if nominal else "", val
        except (BlockingIOError, FileNotFoundError):
            if nominal:
                self.active.add(nominal.rel)
            return "changing", nominal.rel if nominal else "", ""

    def run(self, bright, report, *, skip_names=()):
        # All checks are read-only. Follow ordinary file links, not directory trees of symlinks.
        for e in self.expected.values():
            for sub in ("raw", "incoming"):
                p = safe_path(self.root, sub + "/" + e.rel)
                if p.is_file():
                    self.inspect(p, sub, e)
                    if e.rel in self.found:
                        break

        def fail(exc):
            raise exc

        for folder in bright:
            for d, dirs, files in os.walk(folder, onerror=fail, followlinks=False):
                for name in files:
                    p = Path(d) / name
                    key = re.sub(
                        r"(?i)\.(part|partial|tmp|download|crdownload)(\..*)?$",
                        "",
                        name,
                    )
                    if key in skip_names:
                        continue
                    nominal = self.byname.get(key)
                    if key != name:
                        if nominal:
                            try:
                                recent = (
                                    time.time() - p.stat().st_mtime
                                    < self.a.busy_seconds
                                )
                            except FileNotFoundError:
                                recent = True
                            if recent:
                                self.active.add(nominal.rel)
                            report.writerow(
                                [
                                    str(p),
                                    "active_partial" if recent else "old_partial",
                                    nominal.rel,
                                    "",
                                ]
                            )
                        continue
                    if not name.lower().endswith((".parquet", ".pq", ".parq")):
                        if name.lower().endswith(
                            (
                                ".fit",
                                ".fits",
                                ".fits.gz",
                                ".csv",
                                ".csv.gz",
                                ".xml",
                                ".vot",
                                ".h5",
                                ".hdf5",
                                ".zip",
                            )
                        ):
                            self.counts["other_format"] += 1
                        continue
                    if not p.is_file():
                        continue
                    if not nominal and self.a.named_only:
                        continue
                    if nominal:
                        self.named[nominal.rel].append(p)
                    status, match, md5 = self.inspect(p, "bright", nominal)
                    self.counts[status] += 1
                    report.writerow([str(p), status, match, md5])
        self.cache.commit()
        log("Bright audit", dict(self.counts), "new checksums", self.writes)

    def state(self, e):
        if e.rel in self.found:
            return self.found[e.rel][2]
        if e.rel in self.active:
            return "busy"
        if e.rel in self.suspect:
            return "bad"
        return "missing"

    def refresh(self, e, bright):
        # Recheck known locations immediately before a transfer, including new standard paths.
        old = self.found.get(e.rel)
        if old:
            try:
                if stamp(old[0]) == old[1]:
                    return
            except FileNotFoundError:
                pass
            self.found.pop(e.rel)
        for p in [self.root / "raw" / e.rel, self.root / "incoming" / e.rel]:
            if p.is_file():
                self.inspect(p, p.relative_to(self.root).parts[0], e)
                if self.found.get(e.rel):
                    return
        for p in dict.fromkeys(
            [
                *self.named.get(e.rel, []),
                *(b / e.rel for b in bright),
                *(b / Path(e.rel).name for b in bright),
            ]
        ):
            if p.is_file():
                self.inspect(p, "bright", e)
            for suf in [".part", ".partial", ".tmp", ".download"]:
                tmp = Path(str(p) + suf)
                if (
                    tmp.is_file()
                    and time.time() - tmp.stat().st_mtime < self.a.busy_seconds
                ):
                    self.active.add(e.rel)
            if self.found.get(e.rel):
                return

    def promote(self, e):
        p, sig, kind = self.found[e.rel]
        require(stamp(p) == sig, "Source changed after verification: " + str(p))
        if kind == "raw" or (kind == "bright" and not self.a.copy_reused):
            return
        target = safe_path(self.root, "raw/" + e.rel)
        target.parent.mkdir(parents=True, exist_ok=True)
        if kind == "bright":
            tmp = target.with_suffix(".copying")
            require(not tmp.is_symlink(), "Unexpected local symlink")
            shutil.copyfile(p, tmp)
            require(stamp(p) == sig and good(tmp, e), "Local copy verification failed")
            p = tmp
        if target.exists():
            # Never overwrite a damaged raw file or change an external file.
            if good(target, e):
                self.found[e.rel] = (target, stamp(target), "raw")
                return
            backup = target.with_name(target.name + ".bad." + uuid.uuid4().hex)
            os.replace(target, backup)
            log("Preserved previous local object", backup)
        os.replace(p, target)
        require(
            target.stat().st_size == int(sig.split(":")[2]), "Promotion size mismatch"
        )
        newsig = stamp(target)
        self.cache.execute(
            "INSERT OR REPLACE INTO hashes VALUES (?,?,?)", (str(target), newsig, e.md5)
        )
        self.found[e.rel] = (target, newsig, "raw")


# Per-region databases. Only columns needed for lookup are read during indexing.
# Each maximal run is kept separately, including repeat IDs across files/row groups.
def dbpath(root, r):
    return root / "index" / (r + ".sqlite")


def load_meta(db):
    row = db.execute("SELECT payload FROM metadata").fetchone()
    require(row, "Incomplete index")
    meta = json.loads(row[0])
    require(meta["version"] == VERSION, "Rebuild the index with sync --rebuild")
    return meta


def file_rows(entries, found):
    for k, e in enumerate(entries):
        p, sig, kind = found[e.rel]
        require(stamp(p) == sig, f"File has changed: {p}")
        yield k, e.rel, str(p), sig, e.md5


def build(root, r, entries, found, rebuild=False):
    final = dbpath(root, r)
    final.parent.mkdir(parents=True, exist_ok=True)
    files = list(file_rows(entries, found))
    fingerprint = hashlib.sha256(
        json.dumps(files, separators=(",", ":")).encode()
    ).hexdigest()
    if not rebuild and final.is_file():
        try:
            with closing(db_read(final)) as db:
                meta = load_meta(db)
                if meta["fingerprint"] == fingerprint:
                    log("Index unchanged", r)
                    return meta
        except (sqlite3.DatabaseError, ValueError):
            log("Rebuilding unreadable index", r)
    tmp = final.with_suffix(".building")
    if tmp.exists():
        tmp.unlink()
    lo, hi = [int(region_info(r)[k]) for k in ["source_id_min", "source_id_stop"]]
    nr = 0
    ns = 0
    with closing(sqlite3.connect(tmp)) as db:
        db.executescript("""
        PRAGMA journal_mode=DELETE;
        PRAGMA synchronous=NORMAL;
        PRAGMA cache_size=-98304;
        CREATE TABLE files(fid INTEGER PRIMARY KEY,rel TEXT UNIQUE,path TEXT,sig TEXT,md5 TEXT);
        CREATE TABLE phot(sid INTEGER PRIMARY KEY,g REAL);
        CREATE TABLE spans(sid INTEGER,fid INTEGER,rg INTEGER,atrow INTEGER,n INTEGER,
                  PRIMARY KEY(sid,fid,rg,atrow)) WITHOUT ROWID;
        CREATE TABLE metadata(payload TEXT);
        """)
        db.executemany("INSERT INTO files VALUES(?,?,?,?,?)", files)
        for k, rel, path, sig, md in files:
            isepoch = rel.startswith(TABLES[0] + "/")
            with pq.ParquetFile(path) as pf:
                require(
                    pf.schema_arrow.field("source_id").type == pa.int64(),
                    "Non-int64 source_id",
                )
                if isepoch:
                    require("transit_id" in pf.schema_arrow.names, "Missing transit_id")
                for j in range(pf.num_row_groups):
                    v = pf.read_row_group(
                        j,
                        columns=["source_id"]
                        if isepoch
                        else ["source_id", "phot_g_mean_mag"],
                        use_threads=False,
                    )
                    if v.num_rows == 0:
                        continue
                    require(v["source_id"].null_count == 0, "Null source_id")
                    x = v["source_id"].to_numpy()
                    require(x.min() >= lo and x.max() < hi, "Wrong region: " + path)
                    if isepoch:
                        cuts = np.r_[0, np.flatnonzero(x[1:] != x[:-1]) + 1, len(x)]
                        db.executemany(
                            "INSERT INTO spans VALUES (?,?,?,?,?)",
                            (
                                (int(x[start]), k, j, int(start), int(stop - start))
                                for start, stop in zip(cuts[:-1], cuts[1:])
                            ),
                        )
                        nr += len(x)
                    else:
                        g = v["phot_g_mean_mag"].to_numpy()
                        db.executemany(
                            "INSERT INTO phot VALUES (?,?)",
                            (
                                (int(i), float(m) if np.isfinite(m) else None)
                                for i, m in zip(x, g)
                            ),
                        )
                        ns += len(x)
            if k % 25 == 0:
                db.commit()
        require(nr > 0 and ns > 0, "Empty or incomplete tables")
        result = db.execute("""SELECT count(*),sum(n),count(g),
            count(*) filter(where g>16), coalesce(sum(n) filter(where g>16),0),
            count(*) filter(where g=16),count(*) filter(where phot.sid is null)
            FROM (SELECT sid,sum(n) AS n FROM spans GROUP BY sid) x
            LEFT JOIN phot ON x.sid=phot.sid""").fetchone()
        require(result[1] == nr, "Transit total mismatch")
        meta = dict(
            zip(
                [
                    "epoch_sources",
                    "transit_rows",
                    "finite_g",
                    "g_gt_16",
                    "g_gt_16_transit_rows",
                    "g_eq_16",
                    "unmatched",
                ],
                result,
            )
        )
        meta.update(
            region=r,
            version=VERSION,
            created_utc=utc(),
            fingerprint=fingerprint,
            gaia_source_rows=ns,
            md5_verified_files=len(files),
            raw_bytes=sum(int(f[3].split(":")[2]) for f in files),
            unknown_g=result[0] - result[2],
        )
        require(
            list(file_rows(entries, found)) == files, "Inputs changed during indexing"
        )
        db.execute("INSERT INTO metadata VALUES (?)", (json.dumps(meta),))
        db.commit()
        require(
            db.execute("PRAGMA quick_check").fetchone() == ("ok",),
            "SQLite integrity check failed",
        )
    os.replace(tmp, final)
    log("Indexed", r, "sources", result[0], "G>16", result[3], "transits", nr)
    return meta


def tile_for(root, source_id):
    # Lookup never loads the full 214,103-file manifest.
    for order in range(2, 7):
        pix = source_id >> (59 - 2 * order)
        r = format(pix >> (2 * order), "X") + np.base_repr(
            pix % (4**order), base=4
        ).zfill(order)
        if dbpath(root, r).is_file():
            return r
    raise LookupError(
        f"{source_id}: tile has no published index; check region coverage"
    )


def parse_id(i):
    require(
        type(i) is int or isinstance(i, (np.integer, str)),
        "source_id must be an integer or decimal string",
    )
    s = str(i).strip()
    require(
        re.fullmatch("[0-9]{1,19}", s) and 0 < int(s) < 12 * (1 << 59),
        "Invalid exact Gaia DR4 source_id: " + s,
    )
    return int(s)


def locate(root, ids, faint_only=False):
    root = Path(root).expanduser().resolve()
    tiles = defaultdict(list)
    if isinstance(ids, (int, np.integer, str)):
        ids = [ids]
    for sid in dict.fromkeys(map(parse_id, ids)):
        tiles[tile_for(root, sid)].append(sid)
    require(tiles, "Empty target list")
    hits = []
    for r, tids in tiles.items():
        with closing(db_read(dbpath(root, r))) as db:
            require(load_meta(db)["region"] == r, "Wrong regional index")
            for file, signature in db.execute(
                "SELECT path,sig FROM files WHERE rel LIKE 'GaiaSource/%'"
            ):
                require(
                    stamp(Path(file)) == signature,
                    "GaiaSource changed, rerun sync: " + file,
                )
            checked = set()
            for sid in tids:
                spans = db.execute(
                    """SELECT f.path,f.sig,s.rg,s.atrow,s.n,p.g
                  FROM spans s JOIN files f USING(fid) LEFT JOIN phot p ON s.sid=p.sid
                  WHERE s.sid=? ORDER BY s.fid,s.rg,s.atrow""",
                    (sid,),
                ).fetchall()
                if not spans:
                    raise LookupError(f"{sid}: no epoch rows in verified tile {r}")
                for p, sig, j, at, n, g in spans:
                    if faint_only and (g is None or g <= 16):
                        raise LookupError(f"{sid}: not confirmed G>16, mean G={g}")
                    if p not in checked:
                        require(
                            stamp(Path(p)) == sig,
                            "Stale path or changed file, rerun sync: " + p,
                        )
                        checked.add(p)
                    hits.append(
                        dict(
                            source_id=str(sid),
                            region=r,
                            phot_g_mean_mag=g,
                            path=p,
                            signature=sig,
                            row_group=j,
                            offset=at,
                            rows=n,
                        )
                    )
    return hits


def read_hits(hits, columns=None):
    required = ["source_id", "transit_id"]
    cols = None if columns is None else list(dict.fromkeys(required + list(columns)))
    groups = defaultdict(list)
    for h in hits:
        groups[(h["path"], h["row_group"], h["signature"])].append(h)
    chunks = []
    for (p, j, sig), spans in groups.items():
        spans.sort(key=lambda s: s["offset"])
        offset = 0
        k = 0
        with pq.ParquetFile(p) as pf:
            if cols:
                require(
                    set(cols) <= set(pf.schema_arrow.names),
                    "Unknown columns: " + str(set(cols) - set(pf.schema_arrow.names)),
                )
            for b in pf.iter_batches(
                batch_size=8192, row_groups=[j], columns=cols, use_threads=False
            ):
                stop = offset + b.num_rows
                keep = []
                while k < len(spans) and spans[k]["offset"] < stop:
                    s = spans[k]
                    a = s["offset"]
                    z = a + s["rows"]
                    start = max(a, offset) - offset
                    end = min(z, stop) - offset
                    require(
                        start < end
                        and np.all(
                            b.column("source_id").slice(start, end - start).to_numpy()
                            == int(s["source_id"])
                        ),
                        "Index range mismatch; run sync --rehash --rebuild",
                    )
                    keep.extend(range(start, end))
                    if z > stop:
                        break
                    k += 1
                if keep:
                    chunks.append(b.take(pa.array(keep, type=pa.int32())))
                offset = stop
                if k == len(spans):
                    break
        require(
            k == len(spans) and stamp(Path(p)) == sig,
            "Short group or changed file: " + p,
        )
    t = pa.Table.from_batches(chunks)
    require(t.num_rows == sum(h["rows"] for h in hits), "Missing epoch rows")
    pairs = set(zip(t["source_id"].to_pylist(), t["transit_id"].to_pylist()))
    require(
        len(pairs) == t.num_rows and not any(b is None for _, b in pairs),
        "Duplicate or null transit_id",
    )
    return t.sort_by([("source_id", "ascending"), ("transit_id", "ascending")])


def lookup(root, ids, columns=None, faint_only=False):
    """Return a PyArrow table; missing IDs and stale indexes raise, never silently truncate."""
    return read_hits(locate(root, ids, faint_only), columns)


def query_cli(a):
    ids = list(a.ids or [])
    if a.ids_file:
        ids.extend(
            y
            for x in a.ids_file.read_text().splitlines()
            for y in x.split("#", 1)[0].replace(",", " ").split()
        )
    started = time.monotonic()
    hits = locate(a.root, ids, a.faint_only)
    if a.action == "locate":
        print(json.dumps(hits, ensure_ascii=False, indent=2))
        return
    cols = [s.strip() for s in a.columns.split(",") if s.strip()] if a.columns else None
    out = a.out.expanduser().absolute()
    require(not out.exists() and not out.is_symlink(), "Output exists: " + str(out))
    for parent in ["raw", "index", "incoming", ".mirror"]:
        require(
            not out.resolve().is_relative_to(a.root / parent),
            "Write results outside archive internals",
        )
    old = a.root / ".mirror" / "bright-roots.json"
    if old.exists():
        for p in json.loads(old.read_text()):
            require(
                not out.resolve().is_relative_to(p),
                "Do not write to the bright archive",
            )
    table = read_hits(hits, cols)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        prefix=".extract-", dir=out.parent, delete=False
    ) as f:
        tmp = Path(f.name)
    try:
        pq.write_table(table, tmp, compression="zstd", use_dictionary=["source_id"])
        require(pq.ParquetFile(tmp).metadata.num_rows == table.num_rows, "Short output")
        os.link(tmp, out)  # Publish exclusively, even if two processes race.
    finally:
        tmp.unlink(missing_ok=True)
    print(
        json.dumps(
            dict(
                path=str(out),
                sources=len(set(h["source_id"] for h in hits)),
                rows=table.num_rows,
                row_groups=len(set((h["path"], h["row_group"]) for h in hits)),
                seconds=round(time.monotonic() - started, 4),
            )
        )
    )


def marker(root):
    p = root / ".mirror" / "marker"
    if not p.exists():
        atomic(p, "DR4_" + uuid.uuid4().hex + ".txt")
    name = p.read_text().strip()
    require(re.fullmatch(r"DR4_[a-f0-9]{32}\.txt", name), "Bad identity marker")
    f = safe_path(root, "incoming/" + name)
    f.parent.mkdir(parents=True, exist_ok=True)
    if not f.exists():
        atomic(f, name + "\n")
    return name


def dest_for(root, a):
    require(
        a.dest_id and a.dest_path and a.dest_path.startswith("/"),
        "Set --dest-id and --dest-path to the collection path of ROOT/incoming",
    )
    uid = str(uuid.UUID(a.dest_id))
    require(uid != COLLECTION, "Cannot write to the source collection")
    require(
        ".." not in a.dest_path.split("/") and "\n" not in a.dest_path,
        "Bad destination",
    )
    dest = uid + ":" + a.dest_path.rstrip("/") + "/"
    name = marker(root)
    # Query the exact marker (not the first page of an arbitrarily large directory).
    data = gjson("ls", dest, "--filter", "=" + name)
    rows = data.get("DATA", []) if isinstance(data, dict) else data
    require(
        any(x["name"].rstrip("/").split("/")[-1] == name for x in rows),
        "Destination not mapped to ROOT/incoming: " + name,
    )
    return dest


def record_plan(root, scan, entries):
    p = root / "plan.csv"
    temp = p.with_suffix(".tmp")
    totals = Counter()
    sizes = Counter()
    with temp.open("w", newline="", encoding="utf8") as f:
        out = csv.writer(f)
        out.writerow(
            [
                "region",
                "action",
                "relative_path",
                "expected_md5",
                "verified_path",
                "bytes",
            ]
        )
        for e in entries:
            typ = scan.state(e)
            totals[typ] += 1
            saved = scan.found.get(e.rel)
            size = int(saved[1].split(":")[2]) if saved else 0
            sizes[typ] += size
            out.writerow(
                [e.region, typ, e.rel, e.md5, str(saved[0]) if saved else "", size]
            )
    os.replace(temp, p)
    info = dict(
        as_of=utc(),
        counts=dict(totals),
        verified_bytes_by_location=dict(sizes),
        verified_bytes=sum(sizes.values()),
        candidate_counts=dict(scan.counts),
        files=len(entries),
        need=totals["missing"] + totals["bad"],
        defer=totals["busy"],
    )
    if len(entries) == 214103:
        info["remaining_tb_estimate"] = (
            round(max(0, 62.586 - sum(sizes.values()) / 1e12), 4)
            if info["need"] + info["defer"]
            else 0
        )
    dump(root / "plan.json", info)
    log("Pre-transfer plan", json.dumps(info))
    return info


def space(root, batch, scan, a):
    # Admission estimate, not a claim about quota or exact per-file size.
    to_copy = sum(
        int(scan.found[e.rel][1].split(":")[2])
        for e in batch
        if a.copy_reused and scan.state(e) == "bright"
    )
    n = sum(scan.state(e) in ("missing", "bad") for e in batch)
    need = a.reserve_gb * 10**9 + n * 500_000_000 + to_copy + 500_000_000
    free = shutil.disk_usage(root).free
    require(
        free >= need,
        f"Paused before batch, free {free / 1e9:.2f} GB, estimate with reserve {need / 1e9:.2f} GB",
    )


def note_batch(root, scan, entries, phase, focus=None):
    """Publish counts only. A dashboard write must not interrupt a transfer."""
    counts = defaultdict(Counter)
    for e in entries:
        kind = scan.state(e)
        bucket = counts[e.region]
        bucket["expected"] += 1
        bucket[kind + "_files"] += 1
        if kind in ("bright", "raw", "incoming"):
            bucket["files"] += 1
            bucket[kind] += int(scan.found[e.rel][1].split(":")[2])
    try:
        dump(
            root / ".mirror" / "batch-phase.json",
            dict(phase=phase, focus=focus, regions=counts, at_ns=time.time_ns()),
        )
    except OSError as exc:
        log("Dashboard snapshot unavailable", type(exc).__name__)


def publish_region(root, r, entries, scan, a):
    for e in entries:
        if scan.state(e) not in ("raw", "bright", "incoming"):
            raise ValueError(f"Unverified {e.rel}")
        scan.promote(e)
    scan.cache.commit()
    meta = build(root, r, entries, scan.found, a.rebuild)
    meta.update(index_bytes=dbpath(root, r).stat().st_size)
    dump(root / "index" / (r + ".json"), meta)
    return meta


def execute(root, groups, regs, bright, scan, a):
    src = dest = None
    count = Counter()
    manifest = root / ".mirror" / "events.jsonl"

    def event(**data):
        with manifest.open("a", encoding="utf8") as f:
            f.write(json.dumps(dict(utc=utc(), **data)) + "\n")

    for i in range(0, len(regs), a.batch):
        batch = regs[i : i + a.batch]
        chosen = []
        todo = []
        for r in batch:
            for e in groups[r]:
                scan.refresh(e, bright)
            wait = [e for e in groups[r] if scan.state(e) == "busy"]
            needed = [e for e in groups[r] if scan.state(e) in ("missing", "bad")]
            if wait or (a.via == "local" and needed):
                log(
                    "Deferred",
                    r,
                    "active",
                    len(wait),
                    "missing or damaged",
                    len(needed),
                )
                count["deferred"] += 1
                event(region=r, state="deferred", busy=len(wait), need=len(needed))
                continue
            chosen.append(r)
            todo.extend(needed)
        if not chosen:
            continue
        entries = [e for r in chosen for e in groups[r]]
        space(root, entries, scan, a)
        if todo:
            log("Requested files", len(todo), "for regions", chosen)
            for e in todo:
                q = safe_path(root, "incoming/" + e.rel)
                require(
                    not q.is_symlink() and not Path(str(q) + ".part").is_symlink(),
                    "Unsafe stage file",
                )
                q.parent.mkdir(parents=True, exist_ok=True)
            note_batch(root, scan, entries, "transfer")
            event(state="request", via=a.via, files=[e.rel for e in todo])
            if a.via == "globus":
                if dest is None:
                    dest = dest_for(root, a)
                if src is None:
                    src = find_root(a.source_root)
                submit(
                    root,
                    todo,
                    src,
                    dest,
                    a.poll,
                    approved_pilot=getattr(a, "approved_pilot", None),
                )
            elif a.via == "https":
                for e in todo:
                    get_file(e, root / "incoming" / e.rel)
            else:
                raise RuntimeError("Unexpected missing files in local mode")
            last_check = 0
            for e in todo:
                if time.monotonic() - last_check >= 3:
                    note_batch(root, scan, entries, "verify", e.region)
                    last_check = time.monotonic()
                st = scan.inspect(root / "incoming" / e.rel, "incoming", e)
                require(
                    scan.state(e) == "incoming", f"Failed staged MD5: {e.rel} {st[0]}"
                )
            count["requested"] += len(todo)
        for r in chosen:
            note_batch(root, scan, entries, "index", r)
            meta = publish_region(root, r, groups[r], scan, a)
            count["indexed"] += 1
            count["transits"] += meta["transit_rows"]
            event(
                region=r,
                state="ready",
                **{k: meta[k] for k in ("fingerprint", "transit_rows", "g_gt_16")},
            )
    note_batch(root, scan, [], "idle")
    count["requested"] += 0
    count["deferred"] += 0
    print(json.dumps(dict(count), ensure_ascii=False))
    return 3 if count["deferred"] else 0


def status(root):
    total = Counter()
    failed = []
    for p in sorted((root / "index").glob("*.sqlite")):
        try:
            with closing(db_read(p)) as db:
                m = load_meta(db)
                require(m["region"] == p.stem, "Wrong tile")
                for path, sig in db.execute("select path,sig from files"):
                    require(stamp(Path(path)) == sig, "Changed file: " + path)
                total.update(
                    {
                        k: m[k]
                        for k in [
                            "epoch_sources",
                            "transit_rows",
                            "g_gt_16",
                            "g_gt_16_transit_rows",
                            "raw_bytes",
                            "md5_verified_files",
                        ]
                    }
                )
                total.update(ready=1, index_bytes=p.stat().st_size)
        except (ValueError, sqlite3.Error, OSError) as exc:
            failed.append([p.stem, str(exc)])
    print(
        json.dumps(
            dict(
                totals=dict(total),
                stale=failed,
                pending=(root / ".mirror" / "pending.json").exists(),
                free_bytes=shutil.disk_usage(root).free,
            ),
            indent=2,
        )
    )
    return 3 if failed else 0


def command(a):
    root = a.root.expanduser().resolve()
    a.root = root
    if a.action in ("query", "locate"):
        return query_cli(a)
    if a.action == "status":
        return status(root)
    config = root / ".mirror"
    for name in [".mirror", "incoming", "raw", "index"]:
        safe_path(root, name)
    if a.action in ("plan", "sync"):
        for b in a.bright:
            p = b.expanduser().resolve()
            require(
                p.is_dir()
                and not root.is_relative_to(p)
                and not p.is_relative_to(root),
                "--bright must be an existing directory disjoint from --root",
            )
    config.mkdir(parents=True, exist_ok=True)
    with (config / "lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if a.action == "probe":
            log("Source", find_root(a.source_root))
            log("Verified destination", dest_for(root, a))
            return
        if a.action == "init":
            groups = manifests(root, True)
            print(
                "regions",
                len(groups),
                "files",
                sum(map(len, groups.values())),
                "marker",
                marker(root),
            )
            return
        require(a.busy_seconds >= 0, "Invalid busy interval")
        pending = config / "pending.json"
        if pending.is_file():
            require(
                a.action == "sync" and a.via == "globus",
                "Resume the pending Globus job with the same command",
            )
            require(
                json.loads(pending.read_text())["destination"] == dest_for(root, a),
                "Resume with the original destination",
            )
            wait_job(root, pending, a.poll)
        groups = manifests(root)
        regs = select(groups, a)
        if a.action == "sync":
            require(
                1 <= a.batch <= 16 and a.poll >= 5 and 0 <= a.reserve_gb < 1e7,
                "Invalid batch, poll or reserve",
            )
            require(
                a.via != "https" or len(regs) == 1,
                "HTTPS is limited to one pilot tile. Use Globus for bulk.",
            )
        bright = locations(root, a)
        entries = [e for r in regs for e in groups[r]]
        with closing(sqlite3.connect(config / "cache.sqlite")) as cache:
            scan = Scan(root, entries, a, cache)
            if len(regs) < len(groups):
                scan.other = {
                    e.md5: e.rel
                    for rows in groups.values()
                    for e in rows
                    if e.md5 not in scan.expected
                }
            log(
                "Checking",
                len(entries),
                "required files and bright roots:",
                [str(p) for p in bright],
            )
            csvtmp = root / "bright_audit.tmp"
            with csvtmp.open("w", encoding="utf8", newline="") as f:
                w = csv.writer(f)
                w.writerow(["candidate", "status", "matched_or_expected_path", "md5"])
                scan.run(bright, w)
            os.replace(csvtmp, root / "bright_audit.csv")
            info = record_plan(root, scan, entries)
            if a.action == "plan":
                print(json.dumps(info, indent=2))
                return
            return execute(root, groups, regs, bright, scan, a)


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    subs = p.add_subparsers(dest="action", required=True)
    for name, title in [
        ("init", "verify pinned manifests and create destination marker"),
        ("plan", "read-only candidate audit and missing list; no transfers"),
        ("sync", "verify, optionally transfer, then build or reuse regional indexes"),
        ("probe", "test collection paths, no transfer"),
        ("status", "check published index paths without hashing files"),
        ("locate", "find all spans for one or more source IDs"),
        ("query", "export matching epoch rows to a new Parquet file"),
    ]:
        s = subs.add_parser(name, help=title, description=title)
        s.add_argument(
            "--root",
            type=Path,
            required=True,
            help="dedicated managed directory, separate from bright inputs",
        )
        if name in ["plan", "sync"]:
            sel = s.add_mutually_exclusive_group(required=True)
            sel.add_argument("--regions", nargs="+")
            sel.add_argument("--region-file", type=Path)
            sel.add_argument("--all", action="store_true")
            s.add_argument(
                "--bright",
                type=Path,
                action="append",
                default=[],
                help="read-only search tree, repeatable; roots remembered",
            )
            s.add_argument(
                "--reset-bright",
                action="store_true",
                help="replace remembered scan roots with current --bright values",
            )
            s.add_argument(
                "--rehash",
                action="store_true",
                help="force fresh MD5 instead of stat cache",
            )
            s.add_argument(
                "--named-only",
                action="store_true",
                help="only inspect canonical filenames (misses renamed files)",
            )
            s.add_argument(
                "--busy-seconds",
                type=int,
                default=1800,
                help="defer recently written, unmatched canonical files and partials",
            )
        if name == "sync":
            s.add_argument(
                "--via",
                choices=["local", "https", "globus"],
                default="local",
                help="default is strictly offline",
            )
            s.add_argument(
                "--copy-reused",
                action="store_true",
                help="copy verified external files into raw, instead of referencing them",
            )
            s.add_argument("--rebuild", action="store_true")
            s.add_argument(
                "--reserve-gb",
                type=float,
                default=10,
                help="decimal GB to leave free, plus estimated batch size",
            )
            s.add_argument(
                "--batch", type=int, default=2, help="regions per Globus job (1..16)"
            )
            s.add_argument("--poll", type=int, default=60)
        if name in ["probe", "sync"]:
            s.add_argument("--source-root", help="override source collection base")
            s.add_argument("--dest-id", help="destination collection UUID")
            s.add_argument(
                "--dest-path", help="collection path pointing at ROOT/incoming"
            )
        if name in ["query", "locate"]:
            ids = s.add_mutually_exclusive_group(required=True)
            ids.add_argument(
                "--ids", nargs="+", help="one or several exact decimal IDs"
            )
            ids.add_argument(
                "--ids-file",
                type=Path,
                help="IDs separated by commas, spaces or newlines",
            )
            s.add_argument(
                "--faint-only",
                action="store_true",
                help="reject entire query unless all IDs have finite mean G > 16",
            )
        if name == "query":
            s.add_argument("--out", type=Path, required=True)
            s.add_argument(
                "--columns",
                help="comma-separated projection; source_id,transit_id always included",
            )
    return p


def main():
    try:
        return command(parser().parse_args()) or 0
    except KeyboardInterrupt:
        log("Interrupted; rerun the same command. A Globus task may still be active.")
        return 130
    except Exception as e:
        log(f"ERROR [{type(e).__name__}] {e}")
        return 1


if __name__ == "__main__":
    sys.exit(main())

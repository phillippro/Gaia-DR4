"""Bounded read-only queries on the published DR4 SQLite/Parquet mirror."""

import csv
import io
import json
import math
import re
import sqlite3
import threading
from contextlib import closing
from functools import lru_cache
from pathlib import Path
from urllib.parse import parse_qsl

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

import astrometry as astro
import dr4_mirror as mirror
import orbit_catalog as catalog

# Upper bounds in degrees, rounded up from healpy.max_pixrad at each NSIDE.
CAP = {4: 14.573, 8: 7.473, 16: 3.783, 32: 1.903, 64: 0.955}
DAY_NS = 86400 * 10**9
MAX_RADIUS = 60
MAX_HITS = 50
MAX_ROWS = 5000
CSV_FIELDS = (
    "source_id",
    "transit_id",
    "ccd_index",
    "obs_time_tcb_ns",
    "tcb_days_since_j2010",
    "centroid_pos_al_mas",
    "centroid_pos_error_al_mas",
    "used_by_agis_al",
    "scan_pos_angle_deg",
    "parallax_factor_al",
    "ccd_proc_flags",
    "transit_proc_flags",
    "blended",
    "multipeak",
    "agis_source_excess_noise_mas",
    "ra0_deg",
    "dec0_deg",
    "obs_time_bary_corr_ns",
)


class Problem(Exception):
    def __init__(self, code, message):
        super().__init__(message)
        self.code = code


def number(s):
    if not isinstance(s, str) or not re.fullmatch(
        r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)", s.strip()
    ):
        raise Problem(400, "请输入有限的十进制数。")
    v = float(s)
    if not math.isfinite(v):
        raise Problem(400, "数值无效。")
    return v


def angle(s, ra=False):
    s = s.strip().replace("−", "-")
    if ":" in s or len(s.split()) > 1:
        parts = re.split(r"\s*:\s*|\s+", s)
        if (
            len(parts) != 3
            or not re.fullmatch("[+-]?[0-9]{1,2}", parts[0])
            or not re.fullmatch("[0-9]{1,2}", parts[1])
            or not re.fullmatch("[0-9]{1,2}(?:[.][0-9]+)?", parts[2])
        ):
            raise Problem(400, "六十进制请用 hh:mm:ss.ss 或 ±dd:mm:ss.ss。")
        a, b, c = map(number, parts)
        if not (0 <= b < 60 and 0 <= c < 60):
            raise Problem(400, "分和秒须小于 60。")
        v = (
            (-1 if s.startswith("-") else 1)
            * (abs(a) + b / 60 + c / 3600)
            * (15 if ra else 1)
        )
    else:
        v = number(s)
    if not (0 <= v < 360 if ra else -90 <= v <= 90):
        raise Problem(400, "赤经范围为 [0,360) 度，赤纬范围为 [-90,90] 度。")
    return v


def separation(a, d, ra, dec):
    """Great-circle distance in arcsec, stable at 0/360 degrees and the poles."""
    delta = np.radians((a - ra + 180) % 360 - 180)
    x = (
        np.sin(np.radians(d - dec) / 2) ** 2
        + np.cos(np.radians(d)) * math.cos(math.radians(dec)) * np.sin(delta / 2) ** 2
    )
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(x, 0, 1)))) * 3600


def bounds(ra, dec, radius):
    radius = radius / 3600 + 1e-10
    if abs(dec) + radius >= 90:
        return dec - radius, dec + radius, [(0, 360)]
    hw = math.degrees(
        math.asin(min(1, math.sin(math.radians(radius)) / math.cos(math.radians(dec))))
    )
    return (
        dec - radius,
        dec + radius,
        [(ra - hw + k, ra + hw + k) for k in (-360, 0, 360)],
    )


@lru_cache(maxsize=4096)
def boxes(path, signature):
    """Cache only footer min/max, never data. Unknown statistics never reject a group."""
    with pq.ParquetFile(path) as pf:
        names = pf.schema.names
        cols = [names.index(k) for k in ("ra0", "dec0")]

        def span(group, i):
            stat = group.column(i).statistics
            if (
                stat
                and stat.has_min_max
                and math.isfinite(stat.min)
                and math.isfinite(stat.max)
            ):
                return (stat.min, stat.max)
            return (-math.inf, math.inf)

        return tuple(
            tuple(span(pf.metadata.row_group(j), i) for i in cols)
            for j in range(pf.num_row_groups)
        )


def candidates(path, sig, ra, dec, radius, found):
    lo, hi, ranges = bounds(ra, dec, radius)
    groups = [
        j
        for j, ((l, h), (b, t)) in enumerate(boxes(path, sig))
        if t >= lo and b <= hi and any(h >= u and l <= v for u, v in ranges)
    ]
    if not groups:
        return
    with pq.ParquetFile(path) as pf:
        for batch in pf.iter_batches(
            batch_size=65536,
            row_groups=groups,
            columns=["source_id", "ra0", "dec0"],
            use_threads=False,
        ):
            sid, a, d = [
                batch.column(k).to_numpy(zero_copy_only=False)
                for k in ("source_id", "ra0", "dec0")
            ]
            mask = (d >= lo) & (d <= hi) & np.isfinite(a)
            if not mask.any():
                continue
            # Reference coordinates are constant across the transits of a DR4 ID.
            ids, idx = np.unique(sid[mask], return_index=True)
            x, y = a[mask][idx], d[mask][idx]
            dist = separation(x, y, ra, dec)
            for k in np.flatnonzero(dist <= radius + 1e-8):
                found[int(ids[k])] = (float(dist[k]), float(x[k]), float(y[k]))


def finite(x):
    return x if x is not None and math.isfinite(x) else None


def flatten(table):
    """One row per CCD slot, including empty observations for CSV."""
    result = []
    for row in table.to_pylist():
        times = row.get("obs_time_tcb") or []
        if len(times) > 32:
            raise Problem(409, "CCD 数组长度异常，请检查数据版本。")
        for i, t in enumerate(times):

            def value(name):
                arr = row.get(name) or []
                return finite(arr[i]) if i < len(arr) else None

            result.append(
                (
                    str(row["source_id"]),
                    str(row["transit_id"]),
                    i,
                    str(t) if t is not None else None,
                    t / DAY_NS if t is not None else None,
                    value("centroid_pos_al"),
                    value("centroid_pos_error_al"),
                    value("used_by_agis_al"),
                    value("scan_pos_angle"),
                    finite(row.get("parallax_factor_al")),
                    value("ccd_proc_flags"),
                    row.get("transit_proc_flags"),
                    row.get("blended"),
                    row.get("multipeak"),
                    finite(row.get("agis_source_excess_noise")),
                    finite(row.get("ra0")),
                    finite(row.get("dec0")),
                    finite(row.get("obs_time_bary_corr")),
                )
            )
    return result


def result_for(table, sid, r, g, fmt):
    name = "GaiaDR4_" + sid
    if fmt == "parquet":
        buf = pa.BufferOutputStream()
        pq.write_table(table, buf, compression="zstd")
        return (
            buf.getvalue().to_pybytes(),
            "application/vnd.apache.parquet",
            name + ".parquet",
        )
    rows = flatten(table)
    if fmt == "csv":
        buf = io.StringIO(newline="")
        out = csv.writer(buf)
        out.writerow(CSV_FIELDS)
        out.writerows(rows)
        return buf.getvalue().encode(), "text/csv; charset=utf-8", name + "_ccd.csv"
    points = [
        [s[4], s[5], s[6], s[7], s[1], s[2], s[8], s[10], s[3]]
        for s in rows
        if s[4] is not None and s[5] is not None
    ]
    points.sort(key=lambda x: x[0])
    return dict(
        source_id=sid,
        region=r,
        ra=finite(table["ra0"][0].as_py()),
        dec=finite(table["dec0"][0].as_py()),
        g=finite(g),
        transits=table.num_rows,
        slots=len(rows),
        points=points,
        columns=table.num_columns,
    )


class Archive:
    def __init__(self, root):
        self.root = Path(root).resolve()
        geo = json.loads((Path(__file__).parent / "web/sky.json").read_text())
        self.centres = {r: (v[1], v[2], CAP[2 ** (len(r) - 1)]) for r, v in geo.items()}
        self.names = list(geo)
        self.coords = np.array(list(self.centres.values())).T
        self.slots = threading.BoundedSemaphore(2)
        self.fitting = threading.BoundedSemaphore(1)

    def nearby(self, ra, dec, radius):
        a, d, cap = self.coords
        # Include neighbours. Allow another 5 arcmin for ID/position offsets.
        return [
            self.names[i]
            for i in np.flatnonzero(
                separation(a, d, ra, dec) <= cap * 3600 + 300 + radius
            )
        ]

    def cone(self, params, ready):
        a = angle(params["ra"], True)
        d = angle(params["dec"])
        rad = number(params["radius"])
        if not 0.01 <= rad <= MAX_RADIUS:
            raise Problem(400, "搜索半径须为 0.01 至 60 角秒。")
        hits = []
        missing = []
        failed = []
        done = []
        count = 0
        for r in self.nearby(a, d, rad):
            if r not in ready:
                missing.append(r)
                continue
            try:
                with closing(mirror.db_read(mirror.dbpath(self.root, r))) as db:
                    if mirror.load_meta(db)["region"] != r:
                        raise ValueError
                    local = {}
                    for rel, path, sig in db.execute("SELECT rel,path,sig FROM files"):
                        p = Path(path)
                        if mirror.stamp(p) != sig:
                            raise ValueError
                        if rel.startswith(mirror.TABLES[0] + "/"):
                            candidates(path, sig, a, d, rad, local)
                            if mirror.stamp(p) != sig:
                                raise ValueError
                    part = []
                    for sid, (sep, x, y) in sorted(
                        local.items(), key=lambda o: (o[1][0], o[0])
                    )[:MAX_HITS]:
                        n, g = db.execute(
                            "SELECT sum(n),(SELECT g FROM phot WHERE sid=?) FROM spans WHERE sid=?",
                            (sid, sid),
                        ).fetchone()
                        if not n:
                            raise ValueError
                        part.append(
                            dict(
                                source_id=str(sid),
                                sep=sep,
                                ra=x,
                                dec=y,
                                g=finite(g),
                                region=r,
                                transits=n,
                            )
                        )
                    count += len(local)
                    hits.extend(part)
                    done.append(r)
            except (OSError, ValueError, sqlite3.Error, pa.ArrowException, KeyError):
                failed.append(r)
        hits.sort(key=lambda v: (v["sep"], v["source_id"]))
        return dict(
            ra=a,
            dec=d,
            radius=rad,
            hits=hits[:MAX_HITS],
            count=count,
            missing=missing,
            failed=failed,
            scanned=done,
        )

    def epochs(self, params, ready, options=None, predict=False):
        fmt = params.get("format", "json")
        if fmt not in {"json", "parquet", "csv"}:
            raise Problem(400, "不支持此格式。")
        try:
            sid = mirror.parse_id(params["source_id"])
        except ValueError:
            raise Problem(
                400, "请输入完整的十进制 DR4 source_id，请勿使用科学计数法。"
            ) from None
        try:
            r = mirror.tile_for(self.root, sid)
            if r not in ready:
                raise Problem(409, "本区尚未通过索引检查，请在全天图查看进度。")
            spans = mirror.locate(self.root, [sid])
            if sum(h["rows"] for h in spans) > MAX_ROWS:
                raise Problem(413, "超过网页单源上限，请使用命令行查询。")
            if options is not None:
                if sum(h["rows"] for h in spans) > 1500:
                    raise Problem(413, "超过在线拟合的 1500 次过境上限。")
                t = mirror.read_hits(spans, columns=astro.COLS)
                series = astro.collapse(t, options)
                result = astro.analyze(series, options)
                if predict and result["orbit"]:
                    result["holdout"] = astro.predictive_check(series, options)
                result["catalogs"] = catalog.compare(self.root, r, sid, result["orbit"])
                result["region"] = r
                return result
            t = mirror.read_hits(spans)
            result = result_for(t, str(sid), r, spans[0]["phot_g_mean_mag"], fmt)
            if fmt == "json":
                result["catalogs"] = catalog.compare(self.root, r, sid, None)
            return result
        except LookupError as exc:
            if "no epoch rows" in str(exc):
                raise Problem(
                    404, "已索引天区内无此源的过境记录，请核对 DR4 编号。"
                ) from None
            raise Problem(404, "该源所在天区尚无已发布索引。") from None

    def request(self, route, query, ready):
        if len(query) > 256:
            raise Problem(400, "参数过长。")
        try:
            items = parse_qsl(
                query, keep_blank_values=True, strict_parsing=True, max_num_fields=9
            )
        except ValueError:
            raise Problem(400, "参数格式错误。") from None
        params = dict(items)
        if len(params) != len(items) or not (
            route == "/api/cone"
            and params.keys() == {"ra", "dec", "radius"}
            or route == "/api/epochs"
            and params.keys() in ({"source_id"}, {"source_id", "format"})
            or route == "/api/analyze"
            and "source_id" in params
            and set(params) <= {"source_id", "predict", *astro.settings({})}
        ):
            raise Problem(400, "缺少必要参数或含有不支持的参数。")
        if not self.slots.acquire(blocking=False):
            raise Problem(429, "查询繁忙，请稍后重试。")
        try:
            if route == "/api/analyze":
                predict = params.pop("predict", "0")
                if predict not in ("0", "1"):
                    raise Problem(400, "留出检验选项无效。")
                options = astro.settings(
                    {k: v for k, v in params.items() if k != "source_id"}
                )
                if not self.fitting.acquire(blocking=False):
                    raise Problem(429, "另一位用户正在拟合，请稍后重试。")
                try:
                    return self.epochs(params, ready, options, predict == "1")
                finally:
                    self.fitting.release()
            return (
                self.cone(params, ready)
                if route == "/api/cone"
                else self.epochs(params, ready)
            )
        except astro.FitError as exc:
            raise Problem(422, str(exc)) from None
        except (np.linalg.LinAlgError, FloatingPointError):
            raise Problem(422, "数值求解失败，请核对选点或调整周期范围。") from None
        except (OSError, ValueError, sqlite3.Error, pa.ArrowException, KeyError):
            raise Problem(409, "原片或索引已变化，请检查挂载并重新验收。") from None
        finally:
            self.slots.release()

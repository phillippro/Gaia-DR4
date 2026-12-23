"""Fallback for individual targets via Flatiron HTTP ranges. Use Globus for bulk."""

import argparse
import io
import tempfile
from pathlib import Path

import numpy as np
import pyarrow.compute as pc
import pyarrow.parquet as pq
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

BASE = "https://users.flatironinstitute.org/~gaia/dr4/Photometry/EpochPhotometryCcd/"


def session():
    s = requests.Session()
    s.mount(
        "https://",
        HTTPAdapter(
            max_retries=Retry(
                total=2, backoff_factor=0.6, status_forcelist=[429, 502, 503, 504]
            )
        ),
    )
    return s


def lookup(source, path):
    reg = format(source >> 59, "X") + np.base_repr((source >> 35) % (1 << 24), 4).zfill(
        12
    )
    if not path.exists():
        raw = session().get(BASE + "_MD5SUM.txt", timeout=60)
        raw.raise_for_status()
        path.write_bytes(raw.content)
    rows = [
        line.split()[-1].removeprefix("./")
        for line in path.read_text().splitlines()
        if reg.startswith(line.split("region=")[1].split("/")[0])
    ]
    if not rows:
        raise KeyError(reg)
    return sorted(rows)


def getrange(sess, link, brange):
    with sess.get(
        BASE + link,
        headers={"Range": "bytes=" + brange, "Accept-Encoding": "identity"},
        timeout=90,
        stream=True,
    ) as r:
        if r.status_code != 206:
            raise RuntimeError([r.status_code, link])
        cr = r.headers["Content-Range"]
        s, n = cr.split("/")
        lo, hi = map(int, s.split()[-1].split("-"))
        if brange.startswith("-"):
            if lo != max(0, int(n) + int(brange)) or hi != int(n) - 1:
                raise OSError(cr)
        elif s.split()[-1] != brange:
            raise OSError(cr)
        b = r.content
        if len(b) != hi - lo + 1:
            raise OSError("short read")
        return b, int(n)


def extract(source, path):
    sess = session()
    files = lookup(source, path)
    l, h = 0, len(files) - 1
    while l <= h:
        j = (l + h) // 2
        link = files[j]
        tail, size = getrange(sess, link, "-65536")
        m = pq.read_metadata(io.BytesIO(tail))
        groups = [m.row_group(k).column(1) for k in range(m.num_row_groups)]
        if any(
            g.path_in_schema != "source_id" or not g.statistics.has_min_max
            for g in groups
        ):
            raise OSError("unexpected schema")
        low, high = (
            min(g.statistics.min for g in groups),
            max(g.statistics.max for g in groups),
        )
        print(source, link, low, high, flush=True)
        if source < low:
            h = j - 1
        elif source > high:
            l = j + 1
        else:
            hits = [
                k
                for k, g in enumerate(groups)
                if g.statistics.min <= source <= g.statistics.max
            ]
            if not hits:
                break
            with tempfile.TemporaryFile() as f:
                f.write(b"PAR1")
                f.seek(size - len(tail))
                f.write(tail)
                for k in hits:
                    group = m.row_group(k)
                    cols = [group.column(i) for i in range(group.num_columns)]
                    start = min(
                        c.dictionary_page_offset or c.data_page_offset for c in cols
                    )
                    stop = max(
                        (c.dictionary_page_offset or c.data_page_offset)
                        + c.total_compressed_size
                        for c in cols
                    )
                    for begin in range(start, stop, 16 * 1024**2):
                        chunk, _ = getrange(
                            sess, link, f"{begin}-{min(stop, begin + 16 * 1024**2) - 1}"
                        )
                        f.seek(begin)
                        f.write(chunk)
                f.seek(0)
                table = pq.ParquetFile(f).read_row_groups(hits)
                result = table.filter(pc.equal(table["source_id"], source))
            if result.num_rows == 0:
                raise KeyError(source)
            print(source, result.num_rows, result.column_names, flush=True)
            return result
    raise KeyError(source)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("source_id", type=int)
    p.add_argument("--manifest", type=Path, default=Path("flat_ccd_md5.txt"))
    args = p.parse_args()
    pq.write_table(
        extract(args.source_id, args.manifest), str(args.source_id) + ".parquet"
    )

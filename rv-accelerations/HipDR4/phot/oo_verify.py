"""Audit v2.4 catalogue in row blocks, retain just matching rows and checksums."""

import requests, numpy as np, pandas as pd, io, time, hashlib, json
from pathlib import Path
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor

prefix = "https://caltech.app.box.com/index.php?rm=box_download_shared_file&shared_name=m90be6hpsjypknrwswkfvw2npiqfotc3&file_id=f_"
url = prefix + "2663043674393"
offset = 40320
stride = 1259
n = 4141690


def get(url, a, b):
    r = requests.get(
        url,
        headers={"Range": f"bytes={a}-{b}", "Accept-Encoding": "identity"},
        timeout=90,
        stream=True,
    )
    if r.status_code != 206:
        r.close()
        raise ValueError(r.status_code)
    d = r.content
    if len(d) != 1 + b - a:
        raise ValueError(len(d))
    return d, r.url


def header():
    d, link = get(url, 0, offset - 1)
    f = fits.open(io.BytesIO(d), ignore_missing_end=True)
    fmt = f[1].columns.dtype.newbyteorder(">")
    assert fmt.itemsize == stride and f[1].header["NAXIS2"] == n
    print(fmt.names[:20], flush=True)
    return fmt, link


def main():
    cache = Path("oo_cache")
    cache.mkdir(exist_ok=True)
    p = pd.read_csv("../parent.csv")
    pids = np.sort(p.source_id.to_numpy())
    fields = ["source_id", "period_days", "sigma_period_days", "eccentricity", "flag_bits"]
    step = 30000
    for _ in range(4):
        try:
            fmt, link = header()
            break
        except Exception as e:
            print(type(e).__name__, flush=True)
            time.sleep(3)
    else:
        raise ValueError("missing FITS header")

    def run(i):
        f = cache / (str(i) + ".csv")
        if f.exists() and f.with_suffix(".json").exists():
            return pd.read_csv(f)
        j = min(i + step, n)
        for attempt in range(4):
            try:
                started = time.time()
                d, _ = get(
                    link if attempt < 2 else url, offset + stride * i, offset + stride * j - 1
                )
                a = np.frombuffer(d, dtype=fmt, count=j - i)
                ids = a["source_id"].astype(np.int64)
                assert np.all(np.diff(ids) > 0)
                k = np.flatnonzero(np.isin(ids, pids))
                cut = pd.DataFrame(
                    {v: a[v][k].astype(a[v].dtype.newbyteorder("=")) for v in fields}
                )
                cut["row_zero_based"] = i + k
                cut.to_csv(f, index=False)
                f.with_suffix(".json").write_text(
                    json.dumps(
                        {
                            "start": i,
                            "end": j,
                            "id1": int(ids[0]),
                            "id2": int(ids[-1]),
                            "matched": len(k),
                            "sha256": hashlib.sha256(d).hexdigest(),
                        }
                    )
                )
                print(i, len(cut), round(time.time() - started, 1), flush=True)
                return cut
            except Exception as e:
                print(
                    i, type(e).__name__, e.args[0] if isinstance(e, ValueError) else "", flush=True
                )
                time.sleep(3 + attempt)
        return None

    order = range(0, n, step)
    with ThreadPoolExecutor(2) as t:
        cuts = list(t.map(run, order))
    assert all(d is not None for d in cuts)
    logs = [json.loads((cache / (str(i) + ".json")).read_text()) for i in order]
    assert all(a["id2"] < b["id1"] for a, b in zip(logs, logs[1:]))
    x = pd.concat([d for d in cuts if len(d)], ignore_index=True)
    assert x.source_id.is_unique
    x.to_csv("openorbit.csv", index=False)
    Path("openorbit.json").write_text(
        json.dumps(dict(url=url, n=n, m=len(x), blocks=logs), indent=2)
    )
    print(len(x), len(p[p.oo_period_d.notna()]), flush=True)
    assert set(x.source_id) == set(p[p.oo_period_d.notna()].source_id)
    y = x.merge(p, on="source_id")
    print("Max rel period diff", abs(y.period_days / y.oo_period_d - 1).max())
    assert np.allclose(y.period_days, y.oo_period_d) and y.flag_bits.eq(y.oo_flags).all()


if __name__ == "__main__":
    main()

"""MAST Pan-STARRS DR2 detections in a 0.25 degree radius, +/-7 days."""

from common import *
import requests, io
from concurrent.futures import ThreadPoolExecutor


def check(row, radius=0.25):
    mjd = row.tutc + jd0 - 2400000.5
    url = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv"
    p = dict(
        ra=row.ra,
        dec=row.dec,
        radius=radius,
        **{
            "obsTime.gte": mjd - 7,
            "obsTime.lte": mjd + 7,
            "pagesize": 5000,
            "columns": "[objID,detectID,obsTime,ra,dec,filterID,psfFlux]",
        },
    )
    path = O / "catalogs" / f"{row.tid}_detections.txt"
    query = requests.Request("GET", url, params=p).prepare().url
    try:
        r = requests.get(url, params=p, timeout=48)
        r.raise_for_status()
        if not r.text.strip():
            n = 0
        else:
            a = pd.read_csv(io.StringIO(r.text), dtype=str)
            assert (abs(a.obsTime.astype(float) - mjd) <= 7.0001).all()
            n = len(a)
        path.write_bytes(r.content)
        return [row.source_id, query, "ok", n]
    except Exception as e:
        return [row.source_id, query, str(e)[:90], -1]


if __name__ == "__main__":
    tasks = list(sel[(sel.visit == 1) & (sel.dec > -30.1)].itertuples())
    if "--retry" in sys.argv:
        out = pd.read_csv(O / "ps1_detections.csv").values.tolist()
    else:
        with ThreadPoolExecutor(3) as pool:
            out = list(pool.map(check, tasks))
    for row in tasks:
        if not any(s == row.source_id and count >= 0 for s, _, _, count in out):
            out.append(check(row, 0.05))
    df = pd.DataFrame(out, columns="source_id url status rows".split())
    print(df[["source_id", "status", "rows"]])
    df.to_csv(O / "ps1_detections.csv", index=False)

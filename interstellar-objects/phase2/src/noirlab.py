"""Search the NOIRLab SIA index for contemporaneous calibrated exposures."""

from common import *
import requests, io
from concurrent.futures import ThreadPoolExecutor
from astropy.io.votable import parse_single_table


def field(row):
    url = "https://datalab.noirlab.edu/sia/calibrated_all"
    params = dict(
        POS=f"{row.ra:.7f},{row.dec:.7f}", SIZE="0.8,0.8", INTERSECT="OVERLAPS"
    )
    try:
        req = requests.get(url, params=params, timeout=100)
        req.raise_for_status()
        a = parse_single_table(io.BytesIO(req.content)).to_table().to_pandas()
        print(row.source_id, a.shape, list(a.columns)[:25], flush=True)
        if len(a):
            print(str(a.iloc[0].to_dict())[:560], flush=True)
            a.to_csv(C / "p2" / f"sia{row.source_id}.csv.gz", index=False)
        return [row.source_id, req.url, len(a), "ok"]
    except Exception as e:
        return [
            row.source_id,
            requests.Request("GET", url, params=params).prepare().url,
            -1,
            str(e)[:150],
        ]


if __name__ == "__main__":
    (C / "p2").mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        v = pd.DataFrame(
            list(pool.map(field, sel[sel.visit == 1].itertuples())),
            columns=["sid", "url", "count", "status"],
        )
        print(v)
        v.to_csv(O / "sia_search.csv", index=False)

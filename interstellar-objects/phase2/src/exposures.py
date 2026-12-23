"""Condense SIA returns with timestamp and product metadata, retaining all local CCD URLs."""

from common import *


def select():
    out = []
    counts = []
    for row in sel[sel.visit == 1].itertuples():
        path = C / "p2" / f"sia{row.source_id}.csv.gz"
        if not path.exists():
            continue
        a = pd.read_csv(path, low_memory=False)
        good = a[(a.prodtype == "image") & a.date_obs.notna()].copy()
        t = pd.to_datetime(good.date_obs, format="mixed", utc=True, errors="coerce")
        good["dt_days"] = (
            t - pd.Timestamp(row.utc, tz="UTC")
        ).dt.total_seconds() / 86400
        good["sid"] = row.source_id
        v = good[good.dt_days.abs() <= 7]
        out.append(v)
        counts.append(
            [
                row.source_id,
                row.utc,
                len(a),
                t.count(),
                len(good) - t.count(),
                t.min(),
                t.max(),
                good.dt_days.abs().min(),
                len(v),
                v.obs_id.nunique(),
            ]
        )
    x = pd.concat(out).sort_values("date_obs")
    x.to_csv(O / "sia_local.csv.gz", index=False)
    z = pd.DataFrame(
        counts,
        columns="sid ref_utc products timed_images invalid_dates first last min_days nearby_products nearby_obs".split(),
    )
    z.to_csv(O / "sia_coverage.csv", index=False)
    print(z.to_string(index=False))
    print(x.groupby(["obs_id", "proctype"]).size())


if __name__ == "__main__":
    select()

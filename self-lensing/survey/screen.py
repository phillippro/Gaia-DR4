"""Geometry and control selection. Repeats are alternate measurements of the same source."""

import multiprocessing as mp

from orbit import *


def targets():
    a, b, c = [
        pd.read_csv(base / "inputs" / (tag + ".csv"))
        for tag in ("nss", "secondary", "oo")
    ]
    a["origin"] = "NSS"
    b["origin"] = "SB1"
    c["origin"] = "OO"
    d = pd.concat([a, b, c], ignore_index=True)
    assert d.source_id.dtype == "int64"
    d["also"] = d.source_id.duplicated(keep=False)
    d["alternate"] = d.source_id.duplicated()
    d["control"] = d.source_id.isin([C5, C6])
    return d


def one(row):
    n = 8192
    x = samples(row, n)
    h = x[:, 2] < 1
    if h.sum() >= 2 and h.sum() < 180:
        n = 32768
        x = samples(row, n)
        h = x[:, 2] < 1
    if row.source_id == TIC and row.origin == "NSS":
        n = 30000
        x = samples(row, n)
        h = x[:, 2] < 1
    pos = h & (x[:, 4] > 0)
    q = x[pos]
    v = len(q)
    dur = np.median(duration(q)) * 24 if v else np.nan
    pk = np.median(q[:, 4] * (0.5 + 0.5 * np.sqrt(1 - q[:, 2] ** 2))) if v else np.nan
    valid = len(x)
    # Keep timing uncertainty on the primary branch separate from the alternate node.
    dt = q[q[:, 7] == 0]
    if len(dt) > 4:
        k = np.round((936.875 - np.median(dt[:, 1])) / row.P)
        ref = np.median(dt[:, 1]) + row.P * k
        t = dt[:, 1] + np.round((ref - dt[:, 1]) / dt[:, 0]) * dt[:, 0]
        qq = np.quantile(t, [0.16, 0.50, 0.84])
    else:
        qq = np.full(3, np.nan)
    return {
        "source_id": row.source_id,
        "origin": row.origin,
        "label": row.label,
        "kind": row.kind,
        "alternate": row.alternate,
        "also": row.also,
        "control": row.control,
        "g": row.g,
        "rv": row.rv,
        "m1": row.m1,
        "m2": row.m2,
        "r1": row.r1,
        "P": row.P,
        "i": row.i,
        "si": row.si,
        "n_draw": n,
        "n_valid": valid,
        "n_cross": int(h.sum()),
        "p_cross": h.sum() / valid if valid else np.nan,
        "p_plus": v / valid if valid else np.nan,
        "peak_ppm": pk,
        "duration_h": dur,
        "re_over_r": np.median(q[:, 6]) if v else np.nan,
        "tc16": qq[0],
        "tc50": qq[1],
        "tc84": qq[2],
        "timing_h": (qq[2] - qq[0]) * 12,
    }


if __name__ == "__main__":
    d = targets()
    from types import SimpleNamespace

    with mp.Pool(5) as pool:
        r = pd.DataFrame(
            pool.map(
                one, [SimpleNamespace(**r) for r in d.to_dict("records")], chunksize=32
            )
        )
    r.to_csv(base / "results/geometry.csv", index=False, float_format="%.9g")
    print(
        r.groupby("origin")[
            ["source_id", "n_draw", "n_valid", "p_cross", "p_plus"]
        ].agg(
            {
                "source_id": "size",
                "n_draw": "sum",
                "n_valid": "sum",
                "p_cross": "sum",
                "p_plus": "sum",
            }
        )
    )
    print(
        r.query("not alternate")
        .groupby(["origin", "kind"])
        .agg(
            n=("source_id", "size"),
            n_cross=("p_cross", "sum"),
            n_plus=("p_plus", "sum"),
        )
    )
    print(r[r.p_plus > 0.0001].groupby("origin").size())

"""Reduce each DR4 FoV transit to a single AL observation and its gate mix."""

import numpy as np, pandas as pd
from pathlib import Path
import io


def arr(a):
    return np.array(
        [
            (
                [
                    float({"true": 1, "false": 0, "null": np.nan}.get(k.strip(), k))
                    for k in v.strip("()[]").split(",")
                ]
                if isinstance(v, str)
                else [np.nan] * 10
            )
            for v in a
        ]
    )[:, 1:]


def reduce(a):
    sid = int(a.source_id.iloc[0])
    assert a.source_id.nunique() == 1
    t = arr(a.obs_time_tcb) / 8.64e13
    psi = np.radians(arr(a.scan_pos_angle))
    g = arr(a.gates)
    y = arr(a.centroid_pos_al)
    p = a.parallax_factor_al.to_numpy()[:, None] + 0 * t
    good = (
        (arr(a.used_by_agis_al) == 1)
        & np.isfinite(t + psi + y + p + g)
        & (abs(y) < 1e6)
    )
    l = np.sin(psi)
    m = np.cos(psi)
    x = (t - 2739.375) / 365.25
    A = np.stack([l, m, x * l, x * m, p], axis=-1)
    b = np.linalg.lstsq(A[good], y[good], rcond=None)[0]
    r = y - A @ b
    rows = []
    for j in np.flatnonzero(good.sum(1) >= 3):
        k = good[j]
        i = np.flatnonzero(k)[k.sum() // 2]
        gates, counts = np.unique(g[j, k], return_counts=True)
        # Symmetric trimmed mean on the residuals, retaining identical weights for gate fractions.
        ix = np.flatnonzero(k)
        ix = ix[np.argsort(r[j, k])]
        keep = ix[1:-1] if len(ix) >= 5 else ix
        frac = np.bincount(g[j, keep].astype(int), minlength=13) / len(keep)
        rows.append(
            [
                sid,
                int(a.transit_id.iloc[j]),
                a.ra0.iloc[j],
                a.dec0.iloc[j],
                t[j, i],
                t[j, i] + a.obs_time_bary_corr.iloc[j] / 8.64e13,
                psi[j, i],
                p[j, i],
                np.mean(r[j, keep]) + A[j, i] @ b,
                int(gates[counts.argmax()]),
                k.sum(),
                len(gates),
                *frac,
            ]
        )
    return rows


def members(f):
    data = f.read_bytes()
    if data.startswith(b"solution_id") and data.endswith(b"\n"):
        yield data


if __name__ == "__main__":
    ids = set(pd.read_csv("targets.csv").source_id)
    rows = []
    seen = set()
    for path in ["raw"]:
        for f in sorted(Path(path).glob("*.csv")):
            for data in members(f):
                a = pd.read_csv(io.BytesIO(data))
                sid = a.source_id.iloc[0]
                if sid in seen or sid not in ids:
                    continue
                seen.add(sid)
                rows.extend(reduce(a))
    v = pd.DataFrame(
        rows,
        columns="source_id transit_id ra dec t tb psi pf y gate nccd ngate".split()
        + ["g" + str(i) for i in range(13)],
    ).sort_values(["source_id", "t"])
    v.to_csv("visits.csv.gz", index=False)
    print(
        "sources",
        len(seen),
        "missing",
        len(ids - seen),
        "transits",
        len(v),
        "mixed",
        sum(v.ngate > 1),
    )
    print(v.groupby("source_id").size().describe())
    print(v.gate.value_counts())

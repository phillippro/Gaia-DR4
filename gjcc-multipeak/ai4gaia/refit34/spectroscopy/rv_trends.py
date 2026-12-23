"""Independent RVS-only diagnostic. Student-t(4) robust slopes and leave-season-out stability."""

import numpy as np
import pandas as pd


def line(x, y, err):
    # Independent errors with a conservative illustrative 0.5 km/s floor.
    e2 = err**2 + 0.5**2
    design = np.column_stack((np.ones(len(y)), x))
    beta = np.array([np.median(y), 0.0])
    for _ in range(100):
        sq = (y - design @ beta) ** 2 / e2
        w = 5 / (4 + sq) / e2
        normal = (design.T * w) @ design
        new = np.linalg.solve(normal, (design.T * w) @ y)
        if np.max(np.abs(new - beta)) < 1e-9:
            break
        beta = new
    null = np.median(y)
    for _ in range(100):
        w = 5 / (4 + (y - null) ** 2 / e2) / e2
        new = w @ y / w.sum()
        if abs(new - null) < 1e-9:
            break
        null = new
    two_dlogl = (
        5
        * np.log((4 + (y - null) ** 2 / e2) / (4 + (y - design @ beta) ** 2 / e2)).sum()
    )
    return beta[1], two_dlogl


def calculate(table):
    rows = []
    for sid, group in table[table.instrument == "GaiaRVS"].groupby("source_id"):
        x = (group.tcb_jd.to_numpy() - 2457388.5) / 365.25
        y = group.rv_kms.to_numpy()
        err = group.err_kms.to_numpy()
        slope, stat = line(x, y, err)
        year = np.floor(x)
        held = []
        for u in np.unique(year):
            keep = year != u
            if keep.sum() >= 3 and np.ptp(x[keep]) > 0.5:
                held.append(line(x[keep], y[keep], err[keep])[0])
        rows.append(
            dict(
                source_id=sid,
                n=len(y),
                span_yr=np.ptp(x),
                median_error_kms=np.median(err),
                slope_kms_yr=slope,
                two_dlogl=stat,
                years_deleted=len(held),
                min_deleted_slope=min(held, default=np.nan),
                max_deleted_slope=max(held, default=np.nan),
            )
        )
    return pd.DataFrame(rows).sort_values("two_dlogl", ascending=False)


if __name__ == "__main__":
    vals = calculate(pd.read_csv("rv_epochs.csv"))
    vals.to_csv("rv_trends.csv", index=False)
    print(vals.head(6).to_string(index=False))

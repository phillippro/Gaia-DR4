"""Test contemporaneous field residuals at each of the two targets' RV epochs."""

import pandas as pd, numpy as np
from rv_trends import line


def match(region, sid):
    a = pd.read_parquet(f"control/{region}.parquet")
    peers = pd.read_csv(f"control/{region}_fit.csv")
    control = a[a.source_id.isin(peers.source_id)].sort_values("obs_time_rv").copy()
    control["resid"] = control.radial_velocity - control.groupby(
        "source_id"
    ).radial_velocity.transform("median")
    target = a[a.source_id == sid].sort_values("obs_time_rv").copy()
    x = control.obs_time_rv.to_numpy()
    tau = target.obs_time_rv.to_numpy()
    r = control.resid.to_numpy()
    rows = []
    for t in tau:
        l, h = x.searchsorted([t - 0.02, t + 0.02])
        k = r[l:h]
        rows.append((len(k), np.median(k) if len(k) else np.nan))
    target[["n", "ensemble"]] = np.array(rows)
    target = target[target.n >= 5]
    if len(target) < 8:
        return
    slope, score = line(
        (target.obs_time_rv.to_numpy() - 2191.0) / 365.25,
        target.radial_velocity.to_numpy() - target.ensemble.to_numpy(),
        target.radial_velocity_error.to_numpy(),
    )
    raw = line(
        (target.obs_time_rv.to_numpy() - 2191.0) / 365.25,
        target.radial_velocity.to_numpy(),
        target.radial_velocity_error.to_numpy(),
    )[0]
    return dict(
        region=region,
        source_id=sid,
        n=len(target),
        median_peers=target.n.median(),
        original_slope=raw,
        adjusted_slope=slope,
        adjusted_2dlogl=score,
    )


if __name__ == "__main__":
    out = pd.DataFrame(
        [match("31211", 1956818887114347904), match("612", 3675257498632709248)]
    )
    print(out.to_string(index=False))
    out.to_csv("localcheck.csv", index=False)

"""Compare the two leading slopes against Gaia stars from the same region and row group."""

import numpy as np
import pandas as pd

from rv_trends import line


def assess(region, sid):
    stars = pd.read_parquet(f"control/{region}.parquet")
    stars = stars.loc[
        np.isfinite(
            stars.obs_time_rv + stars.radial_velocity + stars.radial_velocity_error
        )
        & (stars.radial_velocity_error > 0)
    ]
    h = stars.groupby("source_id").agg(
        n=("obs_time_rv", "size"),
        lo=("obs_time_rv", "min"),
        hi=("obs_time_rv", "max"),
        e=("radial_velocity_error", "median"),
    )
    target = h.loc[sid]
    # Exclude all pilot targets. Compare within a factor of two in median epoch error and count.
    mask = (
        ~h.index.isin(pd.read_csv("rv_hosts.csv").source_id)
        & h.n.between(target.n / 2, target.n * 2)
        & (h.hi - h.lo >= 4 * 365.25)
        & h.e.between(target.e / 2, target.e * 2)
    )
    m = h[mask]

    def diag(g):
        return line(
            (g.obs_time_rv.to_numpy() - 2191.0) / 365.25,
            g.radial_velocity.to_numpy(),
            g.radial_velocity_error.to_numpy(),
        )

    slope, stat = diag(stars[stars.source_id == sid])
    print(region, len(m), slope, stat, flush=True)
    results = []
    for oid, g in stars[stars.source_id.isin(m.index)].groupby("source_id"):
        b, l = diag(g)
        results.append((oid, b, l))
    f = (
        pd.DataFrame(results, columns=["source_id", "slope", "two_dlogl"])
        .set_index("source_id")
        .join(m)
    )
    f.to_csv(f"control/{region}_fit.csv")
    return dict(
        region=region,
        source_id=sid,
        target_slope=slope,
        target_2dlogl=stat,
        n=len(f),
        median_slope=f.slope.median(),
        p16=f.slope.quantile(0.16),
        p84=f.slope.quantile(0.84),
        n_ge=(f.slope >= slope).sum(),
        n_abs_ge=(f.slope.abs() >= abs(slope)).sum(),
        n_2dlogl_ge=(f.two_dlogl >= stat).sum(),
        n_joint_abs_ge=((f.slope.abs() >= abs(slope)) & (f.two_dlogl >= stat)).sum(),
    )


if __name__ == "__main__":
    vals = pd.DataFrame(
        [assess("31211", 1956818887114347904), assess("612", 3675257498632709248)]
    )
    print(vals.to_string(index=False))
    vals.to_csv("rv_controls.csv", index=False)

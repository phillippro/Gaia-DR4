from cdn import *
import numpy as np, pandas as pd, pyarrow.parquet as pq

d = base / "data"
R = base / "results"
if __name__ == "__main__":
    f = pd.read_parquet(d / "ccd.parquet").sort_values(["source_id", "epoch"])
    print(
        len(f),
        f.source_id.nunique(),
        f.transit_id.nunique(),
        f.observation_id.nunique(),
    )
    print(pd.crosstab(f.astrometric_outcome_ccd, f.astrometric_outcome_transit))
    print(f.groupby("source_id").transit_id.nunique().value_counts())
    print(f.groupby("transit_id").g_mag.nunique().value_counts())
    print(
        f[
            [
                "epoch",
                "epoch_utc",
                "ra_error_random",
                "dec_error_random",
                "ra_dec_correlation_random",
                "g_mag",
            ]
        ].describe()
    )
    a = f.query("astrometric_outcome_ccd==1 and astrometric_outcome_transit==1").copy()
    print(
        "good",
        len(a),
        a.source_id.nunique(),
        a.transit_id.nunique(),
        a.groupby("source_id").transit_id.nunique().value_counts(),
    )
    print(a.groupby("source_id").epoch.agg(lambda v: np.ptp(v)).describe())
    b = (
        pd.read_csv(d / "bundles.csv")
        if (d / "bundles.csv").exists() and "--refresh" not in sys.argv
        else pd.read_parquet(get(urls("b")[0]), filters=[("type", "=", 5)])
    ).sort_values(["number_mp", "epoch"])
    print(b.groupby("number_mp").size().value_counts(), b.head().T)
    b.to_csv(d / "bundles.csv", index=False)
    tr = (
        f.groupby(["source_id", "transit_id"], as_index=False)
        .agg(
            {
                **{
                    k: "first"
                    for k in [
                        "g_mag",
                        "g_flux",
                        "g_flux_error",
                        "bp_mag",
                        "rp_mag",
                        "bp_flux",
                        "bp_flux_error",
                        "rp_flux",
                        "rp_flux_error",
                        "fov",
                        "astrometric_outcome_transit",
                    ]
                },
                "epoch": "mean",
                "epoch_utc": "mean",
                "observation_id": "size",
            }
        )
        .rename(columns={"observation_id": "n_ccd"})
    )
    tr["n_good"] = (
        tr.transit_id.map(a.groupby("transit_id").size()).fillna(0).astype(int)
    )
    tr = tr.merge(
        b[["transit_id", "number_mp", "approx_g_mag"]],
        on="transit_id",
        how="left",
        validate="1:1",
    )
    print(
        tr.count(),
        tr.groupby("source_id").number_mp.nunique().value_counts(),
        tr.groupby("number_mp").source_id.nunique().value_counts(),
    )
    mp = tr.dropna(subset=["number_mp"]).drop_duplicates(["source_id", "number_mp"])
    b = b.merge(mp[["source_id", "number_mp"]], on="number_mp", how="inner")
    print(
        "link",
        len(b),
        b.source_id.nunique(),
        b.groupby("source_id").size().value_counts(),
    )
    tr.to_csv(d / "transits.csv", index=False)
    b.to_csv(d / "linked.csv", index=False)

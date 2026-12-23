"""Overlap of each GALEX detector timeline with both TESS eclipse solutions."""

import pandas as pd, numpy as np
from windows import base, models, out, bjd, samples, utc, geo, stamp, timezone


def run():
    a = pd.read_csv(base / "archive/exposures.csv", dtype={"obs_id": str})
    t = bjd(a[["start_mjd_utc", "end_mjd_utc"]].to_numpy())
    rows = []
    for tag in ["native", "inflated", "uvfree"]:
        df = pd.read_csv(models / (tag + ".csv.gz"))
        cycles = np.rint((t.mean(1) - df.occ.median()) / df.P.median()).astype(int)
        cen, half, core = samples(df, cycles, True)
        mid = utc(np.quantile(cen, [0.025, 0.50, 0.975], axis=1), geo)
        for i, item in enumerate(a.itertuples()):
            diff = 24 * (t[i].mean() - cen[i])
            gap = 24 * np.maximum(cen[i] - half - t[i, 1], t[i, 0] - cen[i] - half)
            assert np.all(np.abs(diff) < 12 * df.P.values)
            q = np.quantile(diff, [0.025, 0.50, 0.975])
            rows.append(
                dict(
                    mission=item.mission,
                    band=item.band,
                    obs_id=item.obs_id,
                    field=item.field,
                    start_utc=item.start_utc,
                    end_utc=item.end_utc,
                    exptime_s=item.exptime_s,
                    artifact=item.artifact,
                    model=tag,
                    nearest_cycle=cycles[i],
                    next_to_mid_utc=stamp(mid[1, i], timezone.utc, True),
                    mid025_utc=stamp(mid[0, i], timezone.utc),
                    mid975_utc=stamp(mid[2, i], timezone.utc),
                    dt025_h=q[0],
                    dt50_h=q[1],
                    dt975_h=q[2],
                    nearest_edge_h=np.median(gap),
                    nearest_edge025_h=np.quantile(gap, 0.025),
                    closest_draw_h=gap.min(),
                    draws=len(df),
                    overlap=int(np.sum(gap <= 0)),
                    flux_uJy=item.flux_ujy,
                    fluxerr_uJy=item.fluxerr_ujy,
                )
            )
    d = pd.DataFrame(rows)
    d.to_csv(out / "archive_phase.csv", index=False, float_format="%.8f")
    print(
        d[(d.band == "FUV") & (d.model == "native")][
            [
                "start_utc",
                "next_to_mid_utc",
                "dt025_h",
                "dt50_h",
                "dt975_h",
                "nearest_edge025_h",
                "overlap",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(
        d.groupby("model")[
            ["nearest_edge_h", "nearest_edge025_h", "closest_draw_h", "overlap"]
        ].min()
    )


if __name__ == "__main__":
    run()

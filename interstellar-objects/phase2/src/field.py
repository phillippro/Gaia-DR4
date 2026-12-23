"""Check repeated detections and look for alternative second positions at the chain epochs."""

from common import *
from scipy.spatial import cKDTree
from robust import project, M


def match():
    data = pd.read_csv(O / "gaia_field.csv.gz")
    wins = pd.read_csv(O / "gaia_windows.csv")
    slopes = pd.read_csv(R / "slopes.csv").set_index("tid")
    ccd = pd.read_parquet(B / "data" / "ccd.parquet")
    cats = pd.read_csv(O / "catalogs.csv", dtype={"objid": str})
    out = []
    pairs = []
    dots = []
    ctrl = []
    for s in sel.itertuples():
        w = wins.query('source_id==@s.source_id and kind=="chain"').index[s.visit - 1]
        a = data[data.ref_tid == s.tid]
        others = a[a.win != w]
        q = others[others.sep < 0.5]
        record = dict(
            source_id=s.source_id,
            visit=s.visit,
            tid=s.tid,
            other_windows=others.win.nunique(),
            other_repeats=q.win.nunique(),
            other_min=others.sep.min(),
            other_chain=q[q.win < 17].win.nunique(),
            repeat_g=q.approx_g.median(),
        )
        for key in ("DR3", "PS1", "SM"):
            c = cats[(cats.tid == s.tid) & (cats.catalog == key)]
            record[key] = c.sep.iloc[0] if len(c) else np.nan
            record[key + "_count"] = c.n_close.iloc[0] if len(c) else np.nan
        out.append(record)
        for vv in a[a.sep < 1.6].itertuples():
            dots.append(
                [
                    s.source_id,
                    s.visit,
                    s.tid,
                    vv.win,
                    vv.transit_id,
                    vv.ra_low_precision,
                    vv.dec_low_precision,
                    vv.approx_g,
                    vv.sep,
                    vv.win == w,
                ]
            )
        # Same-position and local shifted controls, excluding the anchor window.
        tree = cKDTree(
            vec(others.ra_low_precision.values, others.dec_low_precision.values)
        )
        for radius in (0, 4, 7, 10):
            for j in range(24 if radius else 1):
                th = np.pi * j / 12
                uu = vec(
                    s.ra + radius * np.cos(th) / (3600 * np.cos(np.radians(s.dec))),
                    s.dec + radius * np.sin(th) / 3600,
                )
                d = tree.query(uu)[0] * 206264.806
                ctrl.append([s.tid, radius, j, d, int(d < 0.5)])
        r = slopes.loc[s.tid]
        if r.n < 3:
            continue
        y = ccd[
            (ccd.transit_id == s.tid) & (ccd.astrometric_outcome_ccd == 1)
        ].sort_values("epoch")
        direction = project(y)[-1]
        for u in sel[(sel.source_id == s.source_id) & (sel.tid != s.tid)].itertuples():
            k = wins.query('source_id==@s.source_id and kind=="chain"').index[
                u.visit - 1
            ]
            # Same +/-300" neighbourhood about the anchor in both visits.
            v = a[
                (a.win == k)
                & (a.sep >= 1)
                & (np.abs(a.approx_g - s.approx_g_mag) < 1.2)
            ].copy()
            if not len(v):
                continue
            dt = (u.epoch - s.epoch) * 86400
            U = vec(v.ra_low_precision.values, v.dec_low_precision.values)
            dv = (U - vec(s.ra, s.dec)) * M / dt
            sig = np.sqrt(((r.hi - r.lo) / 3.92) ** 2 + 0.25**2 + 2 * (150 / dt) ** 2)
            z = np.abs(dv @ direction - r.slope) / sig
            b = a[a.win == w]
            dist = (
                cKDTree(
                    vec(b.ra_low_precision.values, b.dec_low_precision.values)
                ).query(U)[0]
                * 206264.806
            )
            for i, rr in enumerate(v.itertuples()):
                if z[i] <= 3:
                    pairs.append(
                        [
                            s.source_id,
                            s.visit,
                            s.tid,
                            u.visit,
                            rr.transit_id,
                            rr.ra_low_precision,
                            rr.dec_low_precision,
                            rr.approx_g,
                            rr.sep,
                            z[i],
                            dist[i],
                            rr.transit_id == u.tid,
                            record["other_repeats"],
                        ]
                    )
    out = pd.DataFrame(out)
    out.to_csv(R / "field.csv", index=False)
    f = pd.DataFrame(
        dots,
        columns="source_id visit tid win transit_id ra dec approx_g sep original_window".split(),
    )
    f.to_csv(R / "near.csv", index=False)
    c = pd.DataFrame(ctrl, columns="tid radius direction distance hit".split())
    c.to_csv(R / "field_controls.csv", index=False)
    print(
        out[
            [
                "source_id",
                "visit",
                "other_windows",
                "other_repeats",
                "other_chain",
                "DR3",
                "PS1",
                "SM",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(c.groupby("radius").hit.agg(["size", "sum"]))
    v = pd.DataFrame(
        pairs,
        columns="sid visit tid other_visit alt_tid ra dec G sep z_al recurrence_as original anchor_repeats".split(),
    )
    v.to_csv(R / "alternatives.csv", index=False)
    print("pairs", len(v))
    print(
        v[(v.recurrence_as > 0.5) & (v.anchor_repeats == 0)]
        .groupby(["sid", "visit"])
        .size()
    )


if __name__ == "__main__":
    match()

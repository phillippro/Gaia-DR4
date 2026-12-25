"""Independent field evidence from native GJCC 0.5 and 0.6 outcomes."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from audit import INPUT, OUTPUT, PILOT, write, require, band, groups, GROUPS, MJ
from prepare import P_EDGES, M_EDGES


def combined():
    v = pd.read_csv(PILOT, dtype={"region": str})
    v["cohort"] = "0.6"

    def interval_width(value, edges):
        return np.diff(np.log(edges))[np.searchsorted(edges, value, side="right") - 1]

    v["area"] = interval_width(v.days, P_EDGES) * interval_width(v.mass_mj, M_EDGES) / v.n_geom
    q = pd.read_csv(INPUT / "validation_draws.csv.gz")
    h = pd.read_csv(INPUT / "validation_hosts.csv.gz", dtype={"region": str})
    t = q[q.true_mj.ge(5) & q.true_mj.lt(20)].merge(h, on="source_id", validate="many_to_one")
    t = t.rename(columns={"true_days": "days", "true_mj": "mass_mj", "m1_msun": "host_msun"})
    t["cohort"] = "0.5"
    require(
        not t.source_id.isin(v.source_id).any() and not t.region.isin(v.region).any(),
        "Overlapping fields",
    )
    for short, label in [("syn", "synthetic"), ("emp", "empirical")]:
        t[label + "_det"] = t[short]
        t[label + "_control"] = t["ctrl_" + short]
        t[label + "_hit"] = ((t["days_" + short] / t.days - 1).abs() <= 0.05).astype(int)
    cols = (
        "cohort source_id region host_msun days mass_mj area synthetic_control empirical_control "
        "synthetic_det empirical_det synthetic_hit empirical_hit"
    ).split()
    x = pd.concat([t[cols], v[cols]], ignore_index=True)
    require(len(x) == 13463 and x.region.nunique() == 17, "Unexpected trial list")
    x["group"] = groups(x.host_msun)
    x["band"] = band(x.days, x.host_msun, x.mass_mj)
    outer = 2.7 * x.host_msun * 10 ** 0.225
    x["full"] = 365.25 * np.sqrt(outer ** 3 / (x.host_msun + x.mass_mj / MJ)) <= 4000.0
    return x


def compute(out):
    x = combined()
    rows = []
    summaries = []
    for noise in ["synthetic", "empirical"]:
        x["det"] = x[noise + "_det"].astype(bool)
        x["control"] = x[noise + "_control"].astype(bool)
        x["good"] = x.det & x[noise + "_hit"].gt(0)
        for cohort in ["0.5", "0.6", "both"]:
            z = x if cohort == "both" else x[x.cohort.eq(cohort)]
            for g in ["all", *GROUPS]:
                q = z if g == "all" else z[z.group.eq(g)]
                for b in ["all", "inner", "centre", "outer", "outer_full"]:
                    w = (
                        q
                        if b == "all"
                        else (
                            q[q.band.eq("outer") & q.full] if b == "outer_full" else q[q.band.eq(b)]
                        )
                    )
                    if not len(w):
                        continue
                    r = dict(
                        noise=noise,
                        cohort=cohort,
                        group=g,
                        band=b,
                        stars=w.source_id.nunique(),
                        regions=w.region.nunique(),
                        trials=len(w),
                        detected=int(w.det.sum()),
                        within5=int(w.good.sum()),
                        control=int(w.control.sum()),
                        stars_with_hit=w.loc[w.good, "source_id"].nunique(),
                        raw_rate=w.good.mean(),
                        weighted_rate=np.average(w.good, weights=w.area),
                    )
                    by = w.assign(hit=w.good * w.area).groupby("region")[["hit", "area"]].sum()
                    without = (by.hit.sum() - by.hit) / (by.area.sum() - by.area)
                    r.update(omit_min=without.min(), omit_max=without.max())
                    rows.append(r)
            # Paired means address how often any host contributes. This
            # compares the means within each band on hosts that saw both.
            for g in GROUPS:
                q = z[z.group.eq(g) & z.band.isin(["centre", "outer"])]
                pair = q.groupby(["region", "source_id", "band"]).good.mean().unstack().dropna()
                if not len(pair):
                    continue
                diff = (pair.centre - pair.outer).groupby(level=0).agg(["sum", "size"])
                omit = (diff["sum"].sum() - diff["sum"]) / (diff["size"].sum() - diff["size"])
                summaries.append(
                    dict(
                        noise=noise,
                        cohort=cohort,
                        group=g,
                        stars=len(pair),
                        regions=len(diff),
                        mean_centre=pair.centre.mean(),
                        mean_outer=pair.outer.mean(),
                        difference=(pair.centre - pair.outer).mean(),
                        omit_min=omit.min(),
                        omit_max=omit.max(),
                    )
                )
    write(rows, "native_fields", out)
    write(summaries, "paired_fields", out)
    print(
        pd.DataFrame(rows)
        .query("cohort=='both' and noise=='empirical' and band in ('centre','outer','outer_full')")
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    compute(p.parse_args().out)

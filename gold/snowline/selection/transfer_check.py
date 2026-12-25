"""Assess a nearby schedule against measured DR4 schedules, then validate the real GJCC replay."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from audit import OUTPUT, PILOT, GROUPS, BANDS, checked, frame, calibration, write, require


def candidates(out):
    h = frame().query("design=='target'").set_index("star")
    q = frame(proxy=True).query("design=='target'").set_index("star")
    require(np.array_equal(h.source_id, q.source_id), "Wrong proxy match")
    d = h[
        [
            "source_id",
            "group",
            "sky",
            "host_msun",
            "distance_pc",
            "g",
            "color",
            "n",
            "median_sigma_mas",
            "sensitivity",
        ]
    ].copy()
    for col in ["g", "color", "n", "median_sigma_mas", "sensitivity"]:
        d["proxy_" + col] = q[col]
    d["schedule_id"] = q.donor_id
    d["separation"] = q.separation_deg
    write(d.reset_index(), "proxy_inputs", out)
    p = checked("target", proxy=True)
    a = checked("target")
    a = a[a.noise == "synthetic"].reset_index(drop=True)
    calibration(p)
    for col in [
        "source_id",
        "star",
        "block",
        "trial",
        "injected",
        "true_days",
        "true_mj",
        "true_e",
        "area",
    ]:
        require(np.array_equal(a[col], p[col], equal_nan=True), "Trial mismatch " + col)
    for response in [a, p]:
        response["selected_p5"] = response.selected & response.hit5
        response["central"] = response.selected & response.fit_band.eq("centre")
    rows = []
    for key in ("all", *GROUPS):
        mask = (a.group == key) if key != "all" else np.ones(len(a), bool)
        for label, cut in [
            ("control", ~a.injected),
            ("all", a.injected),
            ("main", a.true_mass),
            ("centre", a.true_mass & a.true_band.eq("centre")),
            ("outer", a.true_mass & a.true_band.eq("outer")),
        ]:
            ind = mask & cut
            values = a.area[ind].to_numpy()
            info = dict(
                group=key,
                band=label,
                trials=ind.sum(),
                stars=a.star[ind].nunique(),
                donors=p.donor_id[ind].nunique(),
            )
            for k in ["admitted", "hit5", "selected", "selected_p5", "central"]:
                measured = a[k][ind].to_numpy()
                proxy = p[k][ind].to_numpy()
                info.update(
                    {
                        k + "_actual": int(measured.sum()),
                        k + "_proxy": int(proxy.sum()),
                        k + "_both": int((measured & proxy).sum()),
                        k + "_actual_rate": np.average(measured, weights=values),
                        k + "_proxy_rate": np.average(proxy, weights=values),
                    }
                )
            rows.append(info)
    write(rows, "target_schedule_comparison", out)
    print(
        pd.DataFrame(rows).query("group=='all'")[
            ["band", "trials", "selected_actual", "selected_proxy", "selected_both"]
        ]
    )


def pilot(out, folder=None, partial=False):
    a = checked(
        "matched_replay", partial=partial, **({} if folder is None else {"directory": folder})
    )
    calibration(a)
    r = pd.read_csv(PILOT, dtype={"region": str}).rename(columns={"j": "trial"})
    rows = []
    mismatch = []
    for label, x in a.groupby("noise"):
        s = x[x.injected].merge(
            r, on=["source_id", "trial"], suffixes=("", "_ref"), validate="one_to_one"
        )
        require(
            len(s) == x.injected.sum()
            and np.allclose(s.true_days, s.days)
            and np.allclose(s.true_mj, s.mass_mj)
            and np.allclose(s.true_e, s.e)
            and s.region.eq(s.region_ref).all(),
            "Unmatched GJCC geometry",
        )
        s["ref"] = s[label + "_det"].eq(1)
        s["ref_p5"] = s.ref & s[label + "_hit"].gt(0)
        s["ref_negative"] = s[label + "_control"].eq(1)
        s["negative"] = x.loc[~x.injected, "admitted"].to_numpy()
        s["negative_selected"] = x.loc[~x.injected, "selected"].to_numpy()
        s["selected_hit"] = s.selected & s.hit5
        s["disagree"] = s.ref.ne(s.admitted)
        s["p5_disagree"] = s.ref_p5.ne(s.hit5)
        s["control_disagree"] = s.negative.ne(s.ref_negative)
        mm = s[s.disagree | s.p5_disagree | s.control_disagree].copy()
        mismatch.append(
            mm[
                [
                    "source_id",
                    "trial",
                    "noise",
                    "true_days",
                    "period_days",
                    "true_mj",
                    "fit_mj",
                    "status",
                    "bits",
                    "negative",
                    "ref_negative",
                    "ref",
                    "admitted",
                    "ref_p5",
                    "hit5",
                ]
            ]
        )
        for key in ("all", *GROUPS):
            v = s if key == "all" else s[s.group == key]
            for b in ("all", *BANDS):
                z = v if b == "all" else v[v.true_band.eq(b)]
                if not len(z):
                    continue
                row = dict(noise=label, group=key, band=b, n=len(z), stars=z.star.nunique())
                for k in [
                    "admitted",
                    "ref",
                    "disagree",
                    "ref_p5",
                    "hit5",
                    "p5_disagree",
                    "negative",
                    "ref_negative",
                    "control_disagree",
                    "negative_selected",
                    "zero",
                    "flag4",
                    "selected",
                    "selected_hit",
                ]:
                    row[k] = int(z[k].sum())
                row["same_band"] = int((z.selected & (z.fit_band == z.true_band)).sum())
                rows.append(row)
    write(rows, "matched_replay", out)
    write(pd.concat(mismatch, ignore_index=True), "replay_differences", out)
    print(pd.DataFrame(rows).query("group=='all' and band=='all'").to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--only", choices=["target", "pilot", "all"], default="all")
    a = p.parse_args()
    if a.only != "pilot":
        candidates(a.out)
    if a.only != "target":
        pilot(a.out)

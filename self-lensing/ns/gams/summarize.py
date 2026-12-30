"""Provide a compact audit trail for the full GAMS query and ESA checks."""

from pathlib import Path
import argparse
import pandas as pd
from audit import read


def run(path):
    g = read("gams_mass_window.csv")
    g["m2_ge_144"] = g.m2.ge(1.44)
    g["status"] = "included"
    g.loc[(g.fraction_outside > 0.5) | g.fraction_outside.isna(), "status"] = (
        "m1_limits"
    )
    g.loc[g.m1_flag_m, "status"] = "flag_M"
    g.loc[~g.q_nss41_orbit_cuts, "status"] = "orbit_quality"
    assert (g.status.eq("included") == g.qc).all()
    g[g.qc].sort_values("source_id").to_csv(
        "gams_quality.csv", index=False, float_format="%.12g"
    )
    g.groupby(["status", "D1", "m2_ge_144"], as_index=False).agg(
        n=("source_id", "size"), n_in_nss=("nss", "sum"), n_in_oo=("oo", "sum")
    ).to_csv("gams_funnel.csv", index=False)
    joined = []
    for stem in ["nss", "oo", "secondary"]:
        d = read(Path(path) / (stem + ".csv"))
        joined.append(
            d.loc[d.m2.between(1.2, 2.5), ["source_id", "m2"]]
            .set_index("source_id")
            .rename(columns={"m2": "m2_" + stem})
        )
    full = pd.concat(joined, axis=1)
    full = full.join(g.set_index("source_id")[["status", "D1"]]).sort_index()
    full["status"] = full.status.fillna("outside_gams_mass_query")
    for task in ["main", "supp", "eb"]:
        d = read("esa_" + task + ".csv")
        if task == "eb":
            full["eb_match"] = full.index.isin(d.source_id)
        else:
            full["esa_" + task] = d.groupby("source_id")["solution_type"].agg(
                lambda a: "|".join(sorted(a))
            )
    full.to_csv("esa_crosscheck.csv", float_format="%.12g")
    print(full.status.value_counts())
    print(
        "ESA unique",
        full[["esa_main", "esa_supp"]].notna().any(axis=1).sum(),
        "EB",
        full.eb_match.sum(),
    )
    print(
        "Spec n:",
        (full.esa_main.fillna("") + "|" + full.esa_supp.fillna(""))
        .str.contains("SB")
        .sum(),
    )
    print(
        "Stars with i err missing",
        g[g.qc & g.inclination_error.isnull()].source_id.tolist(),
    )
    print(
        "OO mass-selected and rejected GAMS statuses",
        full[full.m2_oo.notna()].status.value_counts(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--inputs", default="../../survey/inputs")
    run(p.parse_args().inputs)

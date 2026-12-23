"""Count distinct systems; alternate orbital fits raise the search multiplicity."""

import numpy as np
import pandas as pd

from orbit import C6, TIC, base

R = base / "results"
A = 668547707285277440
B = 5583084926455785728


def main():
    geo = pd.read_csv(R / "geometry.csv")
    s = pd.read_csv(R / "search.csv")
    g = geo[~geo.alternate].copy()
    assert len(g) == 5807 and len(geo) == 9763
    x = s[s.origin.isin(["SB1", "NSS", "OO"])].copy()
    assert len(x) == (geo.p_plus > 0).sum()
    assert x.source_id.nunique() == 1161 and (x.n_af > 0).all()
    # Each actually tested orbit solution, including both catalogues, is one family member.
    n = int((x.n_temp > 0).sum())
    x["p_family"] = (x.fap_rep * n).clip(upper=1)
    x["stat_pass"] = (x.z_rep >= 6) & (x.p_family <= 0.01)
    x["inverse_stronger"] = x.z_neg >= x.z
    x["scale_ok"] = x.fit_factor.between(0.25, 4)
    x["pass_phot"] = x.stat_pass & ~x.inverse_stronger & x.scale_ok
    x["known"] = np.select(
        [x.source_id == A, x.source_id == B, x.source_id == C6],
        ["TIC 63082902", "TIC 52869343", "SLB6"],
        "",
    )
    x = x.merge(
        pd.read_csv(base / "inputs/secondary_fluxes.csv")[
            ["source_id", "fluxratio_lower"]
        ],
        on="source_id",
        how="left",
        validate="m:1",
    )
    x["luminous_alert"] = x.fluxratio_lower > 0.02
    x["inspect"] = x.pass_phot & ~x.luminous_alert
    x.sort_values(
        ["p_family", "fap_rep", "z_rep"], ascending=[True, True, False]
    ).to_csv(R / "vetting.csv", index=False, float_format="%.9g")
    # For incidence counts, one source is enough, even if more than one model has support.
    for col in [
        "n_g",
        "n_t",
        "n_hit",
        "n_temp",
        "n_inj",
        "n_rep_temp",
        "stat_pass",
        "pass_phot",
        "inspect",
    ]:
        x["has_" + col] = x[col].fillna(0) > 0
    union = x.groupby("source_id", sort=False)[
        [k for k in x if k.startswith("has_")]
        + ["n_visits", "n_af", "n_sectors", "n_cadences", "n_bins"]
    ].max()
    c = g.merge(union, on="source_id", how="left", validate="1:1")
    c["published"] = np.select(
        [c.source_id == A, c.source_id == B, c.source_id == C6],
        ["TIC 63082902", "TIC 52869343", "SLB6"],
        "",
    )
    c["in_phot"] = c.n_visits.notna()
    c["in_tess"] = c.n_sectors > 0
    c.to_csv(R / "catalogue.csv", index=False, float_format="%.9g")
    u = c.groupby("kind")[
        ["in_phot", "in_tess"] + [k for k in c if k.startswith("has_")]
    ].sum()
    u.insert(0, "parent", c.groupby("kind").size())
    u.to_csv(R / "counts.csv")
    print(
        "families",
        n,
        "n_unique_tests",
        x.loc[x.n_temp > 0, "source_id"].nunique(),
        "n_unique_rep",
        x.loc[x.n_rep_temp > 0, "source_id"].nunique(),
    )
    print(u.to_string())
    print(u.sum().to_dict())
    print("phot", union.sum().to_dict())
    print(
        "preliminary",
        x.query("stat_pass")[
            [
                "source_id",
                "origin",
                "p_family",
                "fap_rep",
                "z",
                "z_neg",
                "fit_factor",
                "luminous_alert",
                "inspect",
            ]
        ]
        .round(6)
        .to_string(index=False),
    )
    print(
        "real injections",
        x[
            [
                "n_inj",
                "rec_phys",
                "rec_twice",
                "rec_half",
                "rec_null",
                "repeat_phys",
                "repeat_twice",
                "repeat_half",
                "repeat_null",
                "n_null",
            ]
        ]
        .sum()
        .to_dict(),
    )
    print(
        "notable",
        x[
            (
                x.source_id.isin(
                    [A, B, C6, TIC, 6081751760764752640, 4477619404565816448]
                )
            )
        ][
            [
                "source_id",
                "origin",
                "p_g",
                "p_t",
                "z",
                "z_neg",
                "fap",
                "z_rep",
                "fap_rep",
                "rec_phys",
                "repeat_phys",
                "z_gaia",
                "z_tess",
                "fit_factor",
            ]
        ]
        .round(5)
        .to_string(index=False),
    )
    print(
        "G positives",
        x.query("g_z>3 and g_prob>0.01")[
            ["source_id", "origin", "g_z", "g_prob", "z_rep"]
        ].to_string(index=False),
    )
    print(
        "single",
        x[(x.z >= 5) & (x.z > x.z_neg) & (x.scale_ok) & (x.fap <= 0.01)]
        .sort_values("fap")[
            ["source_id", "origin", "z", "fap", "n_events", "z_neg", "fit_factor"]
        ]
        .head(15)
        .to_string(index=False),
    )
    print("unique z above 6", x[x.z_rep >= 6].source_id.nunique())
    q = x[~x.control & ~x.alternate]
    print(
        "primary noncontrol",
        q[
            [
                "n_inj",
                "n_inj_rep",
                "rec_half",
                "rec_phys",
                "rec_twice",
                "rec_null",
                "repeat_phys",
                "repeat_twice",
                "repeat_null",
            ]
        ]
        .sum()
        .to_dict(),
    )
    print(
        "standalone g potential",
        x.loc[(x.n_g > 0) & (x.n_t == 0), "source_id"].nunique(),
    )
    print("all geom (inc. alt)", geo.n_draw.sum(), geo.n_valid.sum())


if __name__ == "__main__":
    main()

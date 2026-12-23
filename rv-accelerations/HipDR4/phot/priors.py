"""Construct a long list of previously published periods for control tests.
Catalogue solutions, epochs, harmonics and companions are not deduplicated.
"""

from hosts import prior_file, read_small
import numpy as np
import pandas as pd


def main():
    p = pd.read_csv(prior_file("parent.csv")).set_index("source_id")
    h = pd.read_csv("hosts.csv").set_index("source_id")
    out = []

    def expand(r, name, k, err=None, e=None, title=None, label="orbital", comp=1):
        y = r[r[k].gt(0)].copy()
        f = pd.DataFrame(
            dict(
                source_id=y.source_id,
                catalog=name,
                component=comp,
                solution_type=y[title] if title else name,
                kind=label,
                period_d=y[k],
                period_err_d=y[err] if err else np.nan,
                e=y[e] if e else np.nan,
            )
        )
        if comp == 1 and name.startswith("nss_"):
            f.loc[f.solution_type.str.startswith("Pulsation"), "kind"] = "pulsation"
        out.append(f)

    for kind in ["nss_two_body_orbit", "nss_multiple_orbits"]:
        for suf in ["", "_supp"]:
            key = kind + suf
            d = read_small(key)
            expand(d, key, "period", "period_error", "eccentricity", "solution_type")
            if "period2" in d:
                expand(d, key, "period2", "period2_error", "eccentricity2", "solution_type", comp=2)
    expand(p.reset_index(), "OpenOrbit_v2.4", "oo_period_d", "oo_eP_d")
    for name in [
        "rv_constrained_single_systems",
        "rv_constrained_multiple_systems",
        "rv_combined_orbital_solutions",
    ]:
        d = read_small(name)
        t = "solution_type" if "solution_type" in d else None
        for ix, s in enumerate([""] if "period" in d else ["1", "2"]):
            a = "period" + s
            d["err"] = (d[a + "_error_p"].abs() + d[a + "_error_m"].abs()) / 2
            expand(d, name, a, "err", "eccentricity" + s, t, comp=ix + 1)
    d = read_small("resolved_pair_orbit")
    for sid in ["source_id", "source_id_secondary"]:
        y = d[d[sid].isin(p.index)].copy()
        y["source_id"] = y[sid]
        expand(y, "resolved_pair_orbit", "period", e="eccentricity")
    # HIP can point to a companion in a resolved multiple: positional pairs only.
    expand(
        pd.read_csv("known_positional.csv"),
        "NASA_PSCompPars",
        "pl_orbper",
        title="pl_name",
        label="planet",
    )
    y = pd.concat(out, ignore_index=True)
    assert y.source_id.dtype == "int64" and y.source_id.isin(p.index).all()
    y.insert(1, "hip", p.loc[y.source_id, "hip"].to_numpy())
    y["P_yr"] = y.period_d / 365.25
    y.sort_values(["source_id", "catalog", "P_yr"]).to_csv("priors.csv", index=False)
    is_nss = y.catalog.str.startswith("nss_") & y.kind.eq("orbital")
    assert h.nss_kepler.eq(h.index.isin(y[is_nss].source_id)).all()
    assert h.openorbit.eq(h.index.isin(y[y.catalog == "OpenOrbit_v2.4"].source_id)).all()
    print(y.groupby(["catalog", "kind"]).source_id.agg(["size", "nunique"]))
    print("host count with at least one catalogue orbital period in [5,50] yr")
    a = y[y.P_yr.between(5, 50) & y.kind.ne("pulsation")]
    print(a.groupby("catalog").source_id.nunique(), a.source_id.nunique())


if __name__ == "__main__":
    main()

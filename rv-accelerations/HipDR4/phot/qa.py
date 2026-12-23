"""Offline audit, companion-light checks and host mass consistency."""

from pathlib import Path
import pandas as pd, numpy as np
from hosts import read_small, eem, mags, prior_file
from twins import _score


def test_twins():
    seq = eem()
    # 1 + 0.995 solar masses at 20 pc. Compare with an artificial single star
    # at the same distance whose photocentre has an identical fitted orbit.
    f1 = 10 ** (-0.4 * mags(1.0, seq))
    f2 = 10 ** (-0.4 * mags(0.995, seq))
    q = 0.995
    z = abs(q / (1 + q) - f2[0] / (f1[0] + f2[0])) * (1 + q) ** (1 / 3)
    g, b, r, vb, v = -2.5 * np.log10(np.c_[f1 + f2, f1, f1 + f2, f1 + f2])
    h = pd.DataFrame(
        dict(
            hip=[1, 2, 3, 4],
            MG=g,
            C0=b - r,
            bv0=vb - v,
            sigma_bv=0.07,
            sigma_cmd=0.21,
            plx_cmd=50.0,
            plx_snr=1000.0,
            dwarf=True,
            high_g=True,
            spec_gravity_warn=[False, False, True, False],
            ext_valid=True,
        ),
        index=[13, 14, 15, 16],
    )
    df = pd.DataFrame(
        dict(
            hip=[1, 2, 3, 4],
            source_id=[13, 14, 15, 16],
            P=10.0,
            e=0.18,
            inc=65.0,
            a0=50.0 * z * 10 ** (2 / 3),
            plx=50.0,
            K=[0.06, 0.06, 0.06, 40.0],
            eK=0.02,
        )
    )
    t = _score(df, h)
    assert t.twin_scope.tolist() == [True, True, False, True]
    assert t.twin_possible.tolist() == [True, False, False, False]
    assert abs(t.twin_q.iloc[0] - q) < 0.002
    print("Physical twin test, single, invalid gravity, impossible RV: pass")


def main():
    test_twins()
    p = pd.read_csv(prior_file("parent.csv")).set_index("source_id")
    h = pd.read_csv("hosts.csv").set_index("source_id")
    assert p.index.equals(h.index) and p.hip.equals(h.hip) and p.index.is_unique
    for suf, name in [("", "nspec2"), ("_supp", "orbits_supp")]:
        a = pd.read_parquet(prior_file(name + ".parquet"))
        a = a[a.source_id.isin(p.index)]
        b = pd.concat(
            [read_small("nss_" + g + suf) for g in ["two_body_orbit", "multiple_orbits"]],
            ignore_index=True,
        )
        keys = ["source_id", "solution_type", "period"]
        a = a.sort_values(keys)
        b = b.sort_values(keys)
        assert np.array_equal(a[keys[:2]].values, b[keys[:2]].values)
        for key in ["period", "period_error", "eccentricity"]:
            assert np.allclose(a[key], b[key], equal_nan=True), key
        print(name, "verified rows", len(a))
    if Path("resolved_direct.csv").exists():
        pairs = lambda u: set(zip(u.source_id, u.source_id_secondary))
        first = pairs(pd.read_csv("resolved.csv"))
        second = pairs(pd.read_csv("resolved_direct.csv"))
        assert first == second
        print("Gaia resolved pair component columns both verified", len(second))
    if Path("openorbit.csv").exists():
        o = pd.read_csv("openorbit.csv").set_index("source_id")
        assert o.index.is_unique and h.openorbit.eq(h.index.isin(o.index)).all()
        assert np.allclose(o.period_days, p.loc[o.index].oo_period_d)
        assert np.allclose(o.sigma_period_days, p.loc[o.index].oo_eP_d, equal_nan=True)
        assert np.allclose(o.flag_bits, p.loc[o.index].oo_flags)
        print("OpenOrbit verified rows", len(o))
    position = pd.read_csv("known_positional.csv")
    a = position.groupby("source_id").agg(
        st_mass=("st_mass", "median"),
        max_sep_as=("sep2_as", "max"),
        planet_rows=("pl_name", "size"),
    )
    z = a.join(h[["hip", "M1", "M1_lo", "M1_hi", "M1_origin", "dwarf", "clean_host", "no_kepler"]])
    z = z[z.st_mass.gt(0) & z.M1.gt(0)].copy()
    z["rel"] = z.M1 / z.st_mass - 1
    z["inside"] = z.st_mass.between(z.M1_lo, z.M1_hi)
    z.to_csv("mass_check.csv")
    for k, m in [("all", z.hip.gt(0)), ("dwarf", z.dwarf), ("clean_host", z.clean_host)]:
        x = z[m]
        print(
            k,
            len(x),
            "median signed diff",
            round(x.rel.median(), 5),
            "median / P90 abs diff",
            np.round(x.rel.abs().quantile([0.5, 0.9]).to_numpy(), 4),
            "inside envelope",
            x.inside.sum(),
        )
    for flag in ["no_orbit", "no_kepler", "no_prior_strict", "no_prior_known"]:
        print(flag, h[flag].sum(), "with clean_host", (h[flag] & h.clean_host).sum())


if __name__ == "__main__":
    main()

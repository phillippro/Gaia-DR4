"""Uses the GAMS DR4-dev Table D.1 cuts, with a parallel relaxed audit."""

from pathlib import Path
import pandas as pd
import numpy as np


def read(name):
    return pd.read_csv(name, dtype={"source_id": str})


def catalog(path="../../survey/inputs"):
    p = Path(path)
    allrows = read("triage.csv")
    assert (
        len(allrows) == int(read("counts.csv").iat[0, 0]) == allrows.source_id.nunique()
    )
    assert allrows.p_tr.lt(0.01).all()
    allrows["m2"] = allrows.m1 * allrows.q_min
    allrows["m2gate"] = allrows.m2.between(1.2, 2.5)
    assert sum(allrows.m2gate) == int(read("masses.csv").iat[0, 0])
    allrows["qc"] = (
        allrows.q_nss41_orbit_cuts
        & ~allrows.m1_flag_m
        & (allrows.fraction_outside <= 0.5)
    )
    allrows["within2kpc"] = allrows.parallax_corrected > 0.5
    allrows["D1"] = allrows.qc & allrows.within2kpc & (allrows.period < 2000)
    allrows["bh"] = allrows.source_id.isin(read("bh.csv").source_id)
    for key in ["nss", "oo", "secondary"]:
        roster = read(p / f"{key}.csv")
        allrows[key] = allrows.source_id.isin(roster.source_id)
    print(
        "Rows, quality after M flag, complete QC, QC and d<2kpc, Table D.1, Table D.1 and M2 >=.9:",
        len(allrows),
        sum(allrows.q_nss41_orbit_cuts & ~allrows.m1_flag_m),
        sum(allrows.qc),
        sum(allrows.qc & allrows.within2kpc),
        sum(allrows.D1),
        sum(allrows.D1 & (allrows.m2 >= 0.9)),
    )
    s = allrows[allrows.m2gate].copy()
    print("1.2-2.5 Msun")
    print(s.groupby(["qc", "D1", "bh", "nss", "oo", "secondary"]).size().to_string())
    print(
        "QC but absent from repo NSS",
        s[s.qc & ~s.nss][["source_id", "period", "inclination", "m2", "bh"]].to_string(
            index=False
        ),
    )
    print(
        "Rows by qc and D.1",
        s.groupby(["qc", "D1"])
        .agg(n=("source_id", "size"), m144=("m2", lambda t: (t >= 1.44).sum()))
        .to_string(),
    )
    nss = read(p / "nss.csv")
    nss = nss[nss.m2.between(1.2, 2.5)]
    print("Diff", len(set(nss.source_id) - set(s[s.qc].source_id)))
    same = s.merge(nss, on="source_id")
    print(
        "Max difference P(TDB) and m2",
        (same.P - same.period * (1 - 1.550519768e-8)).abs().max(),
        (same.m2_x - same.m2_y).abs().max(),
    )
    s["r1"] = np.sqrt(s.m1 * 10 ** (4.438 - s.logg_gspphot)).fillna(s.m1**0.8)
    s["r1_proxy"] = s.logg_gspphot.isna()
    cols = "source_id ra dec phot_g_mean_mag m1 m1_lower m1_upper m2 q_min sigma_q_min r1 r1_proxy logg_gspphot teff_gspphot nss_solution_type bit_index period eccentricity inclination arg_periastron t_periastron period_error eccentricity_error inclination_error arg_periastron_error t_periastron_error parallax_corrected significance goodness_of_fit p_tr q_nss41_orbit_cuts m1_flag_m fraction_outside qc within2kpc D1 bh nss oo secondary".split()
    s[cols].sort_values("source_id").to_csv("gams_mass_window.csv", index=False)
    return s


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--inputs", default="../../survey/inputs")
    catalog(p.parse_args().inputs)

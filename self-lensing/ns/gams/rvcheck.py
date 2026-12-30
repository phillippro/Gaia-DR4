"""Compare the two astrometric node signs with DR4 catalog spectroscopic phases.

The reported correlation is a deterministic shape diagnostic from nominal orbital
solutions on a uniform grid. It is NOT an RV fit, a posterior or a p value.
AstroSpectroSB1 and duplicate SB1s can contain the same data, count each star once.
"""

import numpy as np
import pandas as pd
from pathlib import Path
from astropy.time import Time
from scipy.optimize import brentq
import argparse


def rv_shape(t, p, e, w, tp):
    m = (2 * np.pi / p * (t - tp) + np.pi) % (2 * np.pi) - np.pi
    w = np.radians(w)
    E = m + 0.85 * e * np.sign(np.sin(m))
    for _ in range(25):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    assert abs(E - e * np.sin(E) - m).max() < 1e-6
    return (
        (np.cos(E) - e) * np.cos(w) - np.sqrt(1 - e * e) * np.sin(E) * np.sin(w)
    ) / (1 - e * np.cos(E)) + e * np.cos(w)


def read(p):
    return pd.read_csv(p, dtype={"source_id": str})


def run(path):
    inputs = []
    for stem in ["nss", "oo", "secondary"]:
        inp = read(Path(path) / (stem + ".csv"))
        inp["origin"] = stem
        inputs.append(inp[inp.m2.between(1.2, 2.5)])
    targets = pd.concat(inputs)
    tables = pd.concat(
        [read("esa_" + stem + ".csv").assign(table=stem) for stem in ["main", "supp"]]
    )
    matched = tables[tables.solution_type.isin(["SB1", "AstroSpectroSB1"])].merge(
        targets[targets.rv == 0], on="source_id"
    )
    matched["P_spec_TDB"] = matched.period * (1 - 1.550519768e-8)
    matched["tp_spec_BTJD"] = (
        Time(
            2457936.875 + matched.t_periastron.to_numpy(), format="jd", scale="tcb"
        ).tdb.jd
        - 2457000
    )
    matched["period_diff_frac"] = abs(matched.P_spec_TDB / matched.P - 1)
    ts = np.linspace(-100, 1900, 16384)
    matched["RV_shape_r"] = [
        np.corrcoef(
            rv_shape(ts, r.P, r.e, r.w, r.tp),
            rv_shape(
                ts, r.P_spec_TDB, r.eccentricity, r.arg_periastron, r.tp_spec_BTJD
            ),
        )[0, 1]
        for r in matched.itertuples()
    ]
    matched["branch_hint"] = np.where(
        (matched.period_diff_frac < 0.05) & (matched.RV_shape_r.abs() > 0.95),
        np.where(matched.RV_shape_r < 0, "flip", "keep"),
        "unclear",
    )
    matched["fm_spec"] = (
        1.03615e-7
        * (1 - matched.eccentricity**2) ** 1.5
        * matched.semi_amplitude_primary**3
        * matched.P_spec_TDB
    )
    matched["m2_spec_fixed"] = [
        brentq(
            lambda x: x**3 * np.sin(np.radians(r.i)) ** 3 / (x + r.m1) ** 2 - r.fm_spec,
            0.001,
            500,
        )
        for r in matched.itertuples()
    ]
    cols = "source_id origin table solution_type P P_spec_TDB period_diff_frac RV_shape_r branch_hint i m1 m2 m2_spec_fixed fm_spec semi_amplitude_primary semi_amplitude_primary_error significance gof".split()
    matched[cols].sort_values(["source_id", "origin"]).to_csv(
        "rv_shape_audit.csv", index=False
    )
    print(matched.groupby("branch_hint").source_id.nunique())
    print(matched[cols[:13]].sort_values("P").head(24).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--inputs", default="../../survey/inputs")
    run(p.parse_args().inputs)

"""Put the experiments on the same loss function and compare all ten targets."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from five_model import HD, ADDED, OUT, HERE
from posterior import write

TARGETS = {
    26161: "updated",
    33636: "updated",
    68988: "updated",
    **{k: ("gaps" if k == 72659 else "joint") for k in HD + ADDED},
}


def stack(first, out, name):
    return pd.concat([pd.read_table(d / (name + ".tsv")) for d in [first, out]], ignore_index=True)


def build(first, out):
    rows = []
    z = stack(first, out, "sensitivity")
    d = stack(first, out, "visits")
    v = stack(first, out, "visits_validation")
    s = stack(first, out, "seasons")
    for hd, tag in TARGETS.items():

        def match(x):
            a = x[(x.hd == hd) & (x["mode"] == tag)]
            return a if "coherent" not in a else a[a.coherent == 0]

        orbit = match(z).query("variant=='reference'").iloc[0]
        season = match(s).iloc[0]
        a = match(d)
        q = match(v)
        for r in a[a.pair < 5].itertuples():
            check = q.loc[(q.pair == r.pair) & (q.per_visit == r.per_visit), "validation_gain"]
            if len(check) < 2:
                raise ValueError("Need repeat fits")
            np.testing.assert_allclose(orbit.sd_e, r.prior_sd, rtol=1.0e-7)
            seasonal = r.pair == 4 and r.per_visit == 6
            rows.append(
                dict(
                    hd=hd,
                    mode=tag,
                    years=r.years,
                    noise=r.per_visit,
                    jd1=r.jd1,
                    jd2=r.jd2,
                    period=orbit.period_yr_p50,
                    mj=orbit.mj_p50,
                    au=orbit.au_p50,
                    wide=orbit.in_both,
                    eccentricity=orbit.e_p50,
                    start=r.prior_sd,
                    after=r.rms_sd,
                    absolute=r.absolute_sd_gain,
                    gain=r.fractional_sd_gain,
                    delta=r.delta50,
                    split_min=check.min(),
                    split_max=check.max(),
                    season_min=season.fractional_sd_gain_min if seasonal else np.nan,
                    season_max=season.fractional_sd_gain_max if seasonal else np.nan,
                )
            )
    a = pd.DataFrame(rows)
    if len(a) != 150:
        raise ValueError("Check combined target list")
    for key in ["absolute", "gain"]:
        a["rank_" + key] = (
            a.groupby(["years", "noise"])[key].rank(ascending=False, method="min").astype(int)
        )
    a = a.sort_values(["noise", "years", "rank_absolute"])
    write(a, "priorities", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--first", type=Path, default=HERE.parent / "results")
    build(**vars(p.parse_args()))

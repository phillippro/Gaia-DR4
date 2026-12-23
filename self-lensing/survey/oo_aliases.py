"""Tabulate OpenOrbit variability and runner-up periods for a screening CSV."""

import sys

import numpy as np
import pandas as pd

from oo_download import work

x = pd.read_csv(sys.argv[1])
k = [
    "source_id",
    "phot_variable_best_class",
    "reduced_chi2_orbit",
    "n_epochs",
    "rv_nb_transits",
    "runner_up_period",
    "gap",
    "sigma_a0_mas",
    "a0_mas",
]
rows = []
for fn in sorted(work.glob("oo_*.pq")):
    q = pd.read_parquet(fn, columns=k)
    rows.append(q[q.source_id.isin(x.source_id)])
z = pd.concat(rows)
z.phot_variable_best_class = z.phot_variable_best_class.str.decode("ascii").str.strip()
z["a0_sn"] = z.a0_mas / z.sigma_a0_mas
a = x[["source_id", "label", "kind", "P", "e", "m2", "proxy"]].merge(
    z.drop(columns=["a0_mas", "sigma_a0_mas"])
)
a["near_half_twice"] = (
    np.minimum(
        abs(a.runner_up_period / a.P - 0.5) * 2, abs(a.runner_up_period / a.P - 2) / 2
    )
    < 0.02
)
a.to_csv("oo_aliases.csv", index=False)
for j in [a.query('label=="OO_AMRF"'), a.query('label=="OO_GAMS"'), a[a.kind == "BH"]]:
    print(
        len(j),
        j.phot_variable_best_class.value_counts().head(11),
        sum(j.gap < 10),
        sum(j.near_half_twice),
    )
print(a[a.label != "OO_GAMS"].head(12).to_string(index=False))

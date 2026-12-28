"""Optional: collect survey schedules without planet labels from the project."""
from pathlib import Path
import pandas as pd
import sys

S = Path(sys.argv[1])


def read(name):
    return pd.read_table(S / name, dtype={"name": str})


s = read("rv_feasibility/inputs/stars.tsv")[["name", "visits", "span_yr"]]
w = read("postdoc/worklists/joint.tsv")[["name", "n_gaia", "gaia_span_d"]]
q = read("postdoc/worklists/pilot27.tsv")
s = s.merge(w, how="left", on="name", validate="1:1")
s["pilot27"] = s.name.isin(q.name)
assert len(s) == 719 and s.n_gaia.notna().sum() == 490 and s.pilot27.sum() == 27
s.to_csv("data/schedules.csv", index=False)


# Read IDs as text explicitly; an NA elsewhere in a TSV can otherwise force floats.
t = pd.read_table(S / "rv_feasibility/results/targets.tsv", dtype=str)[
    ["name", "dr4_source_id", "match"]
]
t = t[t.name.isin(pd.read_csv("results/main_CLS52.csv", dtype={"name": str}).name)]
t.to_csv("data/cls_dr4.csv", index=False)

"""Check tables from the full frozen-input run without requiring the input ZIP."""

import sys
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(sys.argv[1] if len(sys.argv) > 1 else "results")


def read(name):
    return pd.read_csv(root / (name + ".csv"))


v = read("visits").query("run=='refit'").set_index("band")
assert list(v.n) == [141, 136, 136] and (v.transit_id == 46850765025081041).all()
assert (v.p_hit_TESS <= v.p_any_TESS).all() and (v.p_hit <= v.p_any).all()
assert (v.p_multiple < 0.002).all() and v.empirical_upper_rank.min() > 0.05
np.testing.assert_allclose(v.delta_ppm, [-732, -774, 2567], atol=1)
s = read("orbits").query("run=='refit'").set_index("field")
assert s.refit_IS_ESS.min() > 10000 and ((s.p16 < s.p50) & (s.p50 < s.p84)).all()
assert abs(s.loc["P", "p50"] - 10.67108) < 0.0001
t = read("tess_radius").query("run=='refit'").set_index("lens_Rsun")
assert t.BF_point_over_radius.between(0.95, 1.02).all()
assert 0.70 < t.loc[0, "cross_before"] < 0.78 and 0.18 < t.loc[0, "cross_after"] < 0.30
loo = read("leave_one_out").query("run=='refit'").set_index("removed_sector")
assert loo.p_any_G.idxmax() == 56 and (loo.p_any_G <= loo.p_cross).all()
i = read("g_injection")
assert (i.n_controls == 29).all() and i.rate_if_hit.between(0.15, 0.40).all()
c = read("cycles").set_index("cycle")
n = read("nights")
assert len(c) == 69 and c.index.is_unique and (n.hours > 1).all()
for col in ["p_full", "p_full_TESS"]:
    np.testing.assert_allclose(
        n.groupby("cycle")[col].sum().reindex(c.index, fill_value=0), c[col], atol=1e-7
    )
for key in ["start", "end"]:
    offset = pd.to_datetime(n[key + "_CST"]) - pd.to_datetime(n[key + "_UTC"])
    assert (offset == pd.Timedelta(hours=8)).all()
for table in [read("campaign"), read("triplets")]:
    for sufx, limit in [
        ("", t.loc[0, "cross_before"]),
        ("_TESS", t.loc[0, "cross_after"]),
    ]:
        p1, p2 = table["p_ge1" + sufx], table["p_ge2" + sufx]
        assert (p1 >= p2).all() and (p1 <= limit + 1e-6).all()
print("Verified TIC 119830871 tables")

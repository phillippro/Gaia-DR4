"""Check the 2026-12-30 science tables offline without downloading the image products."""

from pathlib import Path
import numpy as np
import pandas as pd

base = Path(__file__).resolve().parent


def read(stem):
    return pd.read_csv(base / (stem + ".csv"))


t = read("tests").set_index(["sample", "test"])
m = read("comparison").set_index(["sample", "test"])
v = read("scale").set_index(["sample", "group", "model"])
p = read("phase")
for label, count, n50, pos, ncycles, rank in [
    ("direct", 10815, 83, 19, 22, 1),
    ("sub_ref", 12032, 97, 17, 24, 2),
]:
    r = t.loc[label, "cycle"]
    assert (r.n, r.n50) == (count, n50)
    q = p[p["sample"] == label].set_index("index")
    assert len(q) == 800 and q.index.is_unique
    assert (q.score >= q.loc[0, "score"]).sum() == rank
    np.testing.assert_allclose(
        q.loc[0, ["score", "A_ppm", "even", "odd"]].to_numpy(dtype=float),
        [
            r.score,
            r.A_ppm,
            t.loc[(label, "even"), "score"],
            t.loc[(label, "odd"), "score"],
        ],
        atol=1e-6,
    )
    assert (q.loc[0, "cycles"], q.loc[0, "n_positive"]) == (ncycles, pos)
    c = read("cycles").query("sample==@label")
    assert (
        c.n50_all.sum() == n50
        and c.A_ppm.count() == ncycles
        and (c.A_ppm > 0).sum() == pos
    )
    assert c.same_group_day_both.sum() == 3
    assert m.loc[(label, "same_day_high_coverage"), "n"] == 18
    for model, field in [("point", "point_ppm"), ("physical", "physical_ppm")]:
        np.testing.assert_allclose(
            v.loc[(label, "cycle", model), "mean"], r[field], atol=1e-6
        )
        assert (
            v.loc[(label, "cycle", model), "q975"]
            < v.loc[(label, "cycle", "data_bootstrap"), "q025"]
        )
assert abs(v.loc[("direct", "grp", "physical"), "q50"] - 793.989044) < 0.0001
assert abs(t.loc[("direct", "global"), "A_ppm"] - 8980.755028) < 0.0001
assert m.loc[("matched", "y"), "n"] == 10716
assert (
    abs(
        m.loc[("matched", "y"), "A_ppm"]
        - m.loc[("matched", "sub"), "A_ppm"]
        - m.loc[("matched", "diff"), "A_ppm"]
    )
    < 0.001
)
print("Verified B1 direct, sub_ref, matched, bootstrap, phase and sign diagnostics")

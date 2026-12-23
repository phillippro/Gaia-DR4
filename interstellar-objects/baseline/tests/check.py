"""Regression checks against the bundled DR4 download. Run from the unpacked project root."""

import sys
from pathlib import Path
import pandas as pd
import numpy as np
import pyarrow.parquet as pq

base = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(base / "src"))
D = base / "data"
R = base / "results"
a = pd.read_parquet(D / "ccd.parquet")
s = pd.read_csv(D / "unidentified.csv").set_index("source_id")
assert len(a) == a.observation_id.nunique() == 20909
assert (s.n_observations == a.groupby("source_id").size().reindex(s.index)).all()
assert a.transit_id.nunique() == 3670 and len(s) == 1957
t = pd.read_csv(D / "transits.csv")
assert t[["g_mag", "bp_mag", "rp_mag"]].count().tolist() == [2072, 317, 692]
assert t[t.g_mag.notna()].source_id.nunique() == 1218
assert (a.groupby("transit_id").g_mag.nunique() <= 1).all()
u = pd.read_csv(D / "linked.csv")
assert u.transit_id.nunique() == 4509 and set(t.transit_id) <= set(u.transit_id)
assert (
    u.groupby("number_mp").source_id.nunique().max()
    == u.groupby("source_id").number_mp.nunique().max()
    == 1
)
assert u.groupby("source_id").size().clip(
    upper=4
).value_counts().sort_index().tolist() == [1592, 289, 76]
q = pd.read_csv(R / "screening.csv").set_index("source_id")
assert set(q.index) == set(s.index) and q.n_af.sum() == 13023 and len(q) == 1957
assert np.isfinite(q[["Ppos12", "Ppos25", "Ppos40"]]).all().all()
assert (q.dof <= 0).sum() == 365 and (q.chi2 < 3 * q.dof).sum() == 549
v = q[(q.chi2 < 3 * q.dof) & (q.dchi_bound > 9)]
assert v.groupby("n_sm").size().tolist() == [16, 24] and (v.n_fixed > 0).sum() == 40
assert v.n_fixed.sum() == 85 and v.n_revisit.sum() == 9
ctrl = pd.read_csv(R / "star_controls.csv")
assert ctrl.groupby("offset_arcsec").matched.sum().tolist() == [59, 10, 6, 5]
m = pd.read_csv(R / "ground_test.csv")
assert len(m) == 5618 and m.source_id.nunique() == 378
assert m[m.reduced < 3].groupby("cat").size().to_dict() == {
    "CmtObs": 16,
    "UnnObs": 6,
    "itf": 2,
}
j = pd.read_csv(R / "joint.csv")
assert (j.status > 0).all()
g = j.query("n_ground>0")
assert len(g) == 8 and (g.E2hi < 0).all()
c = pd.read_csv(R / "offset_controls.csv.gz")
assert len(c) == 22472 and (c.chi2_dof < 3).sum() == 11
assert c.query('cat=="itf"').chi2_dof.min() > 3
h = pd.read_csv(R / "coverage.csv")
assert h.groupby("name").size().tolist() == [14, 32] and h.groupby(
    "name"
).bracket.sum().tolist() == [11, 24]
assert (
    h.n.sum() == 1953412 == pq.ParquetFile(D / "af_windows.parquet").metadata.num_rows
)
assert h.within1.sum() == 0 and h.within5.sum() == 4
i = pd.read_csv(R / "actual_scan.csv")
assert i.used.sum() == 40782 and len(i) == 35
f = pd.read_csv(R / "nearest_af.csv")
assert set(f[f.sep < 5].transit_id) <= set(pd.read_csv(R / "recurrence.csv").transit_id)
assert len(pd.read_csv(R / "ztf_points.csv").query('status=="ok" and sep>5')) == 16
print(
    "PASS: all source IDs, CCD counts, photometry, linkage, orbit flags, backgrounds, joint fits, offsets, logs and scanning times."
)
if "--fit" in sys.argv:
    import fit

    fit.init()
    for sid in (-4163570574, -4164961275, -4167726639, -4163210692):
        test = fit.fit(sid, fine=True)
        for col in ("Ppos25", "chi2", "dchi_bound", "rho50"):
            np.testing.assert_allclose(test[col], q.loc[sid, col], rtol=1e-5, atol=1e-5)
        print(sid, "PASS fit", round(test["chi2"], 4))

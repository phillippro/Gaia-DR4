"""Check the held-out Gaia transit colours on the published TESS-conditioned orbit."""

from ground import *

sys.path.insert(0, str(BASE.parent))
from colour import multicolour

d = pd.read_parquet(BASE.parent / "cache/epoch_photometry.parquet")
row = next(targets().query("source_id==@TIC5").itertuples())
x, label = orbits(row)
a, c = multicolour(d[d.source_id == TIC5], x)
a["p_g_given_B1"] = a.G_hits / len(x)
a["transit_id"] = "id" + a.transit_id.astype(str)
a.to_csv(BASE / "B1_gaia.csv", index=False, float_format="%.10g")
print(a.to_string(index=False))

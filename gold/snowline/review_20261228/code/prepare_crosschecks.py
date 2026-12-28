"""Other diagnostic samples. Optional: local project paths as command-line arguments."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys

d = Path("data")
S = Path(sys.argv[1]) / "selection"
Z = Path(sys.argv[2]) / "inputs"
g = pd.read_parquet(S / "inputs/volume/catalogue.parquet")
m = pd.read_csv(S / "inputs/dwarf_G.csv").sort_values("m_msun")
mg = g.phot_g_mean_mag + 5 * np.log10(g.parallax / 100)
g["M"] = np.interp(mg, m.M_G_monotone.to_numpy()[::-1], m.m_msun.to_numpy()[::-1])
g["c"] = g.bp_rp - np.interp(g.M, m.m_msun, m.bp_rp)
g = g[g.M.between(0.6, 1.4) & g.c.abs().le(0.15)].copy()
g["in_mass"] = g.M <= 1.2
g["in_color"] = g.c.abs() <= 0.1
o = pd.read_table(S / "results/volume_detections.tsv", dtype={"source_id": str})
g["source_id"] = g.source_id.astype(str)
assert g.source_id.is_unique and o.source_id.is_unique and len(g) == 339385 and len(o) == 448
g["candidate"] = g.source_id.isin(o.source_id)
w = g.groupby(["in_mass", "in_color", "candidate"]).size().reset_index(name="N")
w.to_csv(d / "gaia_cells.csv", index=False)
a = g[g.candidate][["source_id", "M", "c", "in_mass", "in_color"]].merge(
    o[["source_id", "days", "group"]], how="outer", validate="1:1"
)
assert len(a) == 448 and a.M.notna().all()
a.to_csv(d / "gaia_448.csv", index=False)
targets = "HD156279 HD145675 HD164604 HD92788 HD12661 HD169830 HD183263 HD28185 HD134987 HD114783 HD154857 HD73267 HD30177 HD75898 HD66428".split()
z = pd.read_table(Z / "hosts.tsv", dtype={"source_id": str})
assert len(z) == 70 and z.host.is_unique
z = z[["host", "source_id", "Mstar_A1", "census_status", "in_parent", "extra_if_filled"]].copy()
z["wide15"] = z.host.isin(targets)
z["in_OO448"] = z.source_id.isin(a.source_id)
assert z.wide15.sum() == 15 and ((z.in_parent == 1) == z.source_id.isin(g.source_id)).all()
z.to_csv(d / "zhang_hosts.csv", index=False)
orb = pd.read_table(Z / "orbits.tsv")
orb[orb.host == "HD156279"].to_csv(d / "hd156279.csv", index=False)
print(w)
print(z[z.wide15].groupby(["census_status", "extra_if_filled"]).size())
print("Gaia OpenOrbit sample overlap with wide 15", z[z.in_OO448 & z.wide15].host.tolist())

"""Public-data invariants and tolerance checks for the numerical tables."""
import os
from pathlib import Path
import pandas as pd
import numpy as np

base = Path(__file__).resolve().parents[1]
def table(name):
    return pd.read_csv(Path(os.environ.get("SNOWLINE_OUT",base/"results"))/(name+".csv"), dtype={"name": str, "source_id": str})

stars = table("membership_719")
assert stars.name.is_unique and len(stars) == 719
assert int((stars.in505 & stars.in342).sum()) == 324
q = table("widths").iloc[[0, 2, 5]]
assert q.counts.tolist() == ["2/2/3", "2/5/2", "6/7/8"]
assert np.allclose(q.gap, [-.358, 1.442, -.11], atol=.001)
assert np.all((q.lo < 0) & (q.hi > 0))
u = table("supp16")
assert set(u.loc[(u.y.abs() < .10) & (u.y.abs() >= .075), "name"]) == {"50554","66428","74156"}
v = table("main_CLS52")
assert len(v)==52 and v.host.nunique()==44
assert v.loc[v.Ms3 <= .8, "host"].tolist()==["HD219134"]
assert v.y_075.sum()==6 and v.y_inner.sum()==13 and v.y_095.sum()==10
alt = table("survey_rules")
assert alt[alt.survey=="combined"].orbits.tolist()==[125,111]
assert alt[alt.survey=="combined"].line075.tolist()==[19,15]
assert alt[alt.survey=="combined"].line095.tolist()==[29,24]
z = table("cls_zhang")
assert z.linked.sum()==26 and z.loc[z.linked, "host"].nunique()==18
assert z[z.by_id].host.nunique()==17
assert z.loc[z.linked & ~z.by_id, "host"].tolist()==["HD169830"]
assert z.loc[z.wide15,"host"].nunique()==10 and z.wide15.sum()==12
d = table("conditional_deletions")
b = d[(d["mode"]=="primary") & (d.sigma==.25)].set_index("removed")
assert b.change_vs_full.abs().idxmax()=="HD128311"
assert np.allclose(b.loc[["none","HD128311","HD219134"],"linear_minus_P"], [.412,-.041,.492], atol=.001)
p = table("one_per_host_256")
assert len(p)==256 and (p.linear_minus_P>0).sum()==148
assert np.allclose(np.quantile(p.linear_minus_P,[0,.5,1]),[-.764,.102,.954],atol=.001)
s = table("slope_forecast")
assert np.allclose(s.groupby(["n_orbit","sigma","response","truth"]).win4.sum(), 1.)
r = s[(s.n_orbit==52) & (s.sigma==.25) & s.response & (s.truth==1)].sort_values("alt")
assert np.allclose(r.choose_truth.iloc[[0,1,3]], [.7044,.6436,.5182], atol=.002)
assert len(table("low_mass_81"))==81 and table("low_mass_81").rv_all.sum()==78
t = table("injection_migration")
m = t[(t.group=="all") & (t.area=="within075")].iloc[0]
assert (m.ninj,m.recovered,m.mapped,m.keep_center,m.keep_class)==(5527,4545,4516,4469,4435)
assert table("toy_upper_tests").coverage.min()>=.95-1e-10
assert np.isclose(table("energy_sanity").iloc[5].v_proxy,29.89564,atol=.0001)
assert table("gaia_rule_summary").OO.tolist()==[448,403,403,367]
print("Passed: star masks, windows, recoveries, survey variants, host influence, slope simulations, energy scale and limiting cases.")

"""Summarise empirical RV warning incidence. All populations are by source."""
import pandas as pd
import numpy as np
h=pd.read_csv('../phot/hosts.csv').set_index('source_id')
v=pd.read_csv('rvscan.csv').set_index('source_id')
a=pd.read_csv('coverage.csv').set_index('source_id')
w=pd.read_csv('wilson.csv').set_index('source_id')
assert set(h.index)==set(v.index)==set(a.index) and set(w.index)<=set(a.index)
h=h.join(v).join(w[['twin_warn','twin_stress']],rsuffix='_rv')
sels={'all':np.ones(len(h),bool),'clean':h.clean_host,'clean_no_orbit':h.clean_host&h.no_orbit,'clean_new':h.clean_host&h.no_prior_known,'no_orbit':h.no_orbit,'no_prior_known':h.no_prior_known}
rows=[]
for key,sel in sels.items():
 t=h[sel]
 z=dict(group=key,N=len(t),any_rv=t.n.gt(0).sum(),usable=t.nu.gt(0).sum(),n10=t.n.ge(10).sum(),N10span3=(t.n.ge(10)&t.span_yr.ge(3)).sum(),
  flat_reject=t.p_flat.lt(1e-5).sum(),slope5=t.dchi_slope.gt(25).sum(),curve4=t.dchi_curve.gt(16).sum(),scan=t.P_long_yr.notna().sum(),short_win=t.short_warn.eq(True).sum(),long_win=t.long_curve.eq(True).sum(),
  twin_pair=t.twin_warn_rv.eq(True).sum(),twin_stress=t.twin_stress.eq(True).sum())
 rows.append(z)
d=pd.DataFrame(rows)
print(d.to_string(index=False))
d.to_csv('summary.csv',index=False)

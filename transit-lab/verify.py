"""Consistency checks for this frozen teaching release, including two recovery tests."""
import numpy as np,pandas as pd
from search import scan,load
from prepare import mono_window
s=pd.read_csv('data/all.csv');p=pd.read_csv('Gaia_Transit_Student_Catalog.csv')
v=pd.read_csv('data/gaia_fov.csv.gz');w=pd.read_csv('data/duo_windows.csv')
assert s.signal.is_unique and p.signal.is_unique and len(s)==840 and s.host.nunique()==834
assert len(p)==610 and p.host.nunique()==605 and p.gaia_dr4.nunique()==605
assert set(p.signal)==set(s[s.pool=='search'].signal)
assert not p.match_status.eq('hold').any()
assert p.groupby(['mission','kind']).size().to_dict()=={('Kepler','mono'):68,('Kepler','duo'):12,('TESS','mono'):468,('TESS','duo'):62}
assert s.gaia_dr4.str.fullmatch(r'Gaia DR4 [0-9]+').dropna().all()
assert s.gaia_dr4.nunique()==832 and s.gaia_dr4.isna().sum()==2
assert set(s.gaia_dr4.dropna())==set(v.gaia_dr4)
assert len(v)==73124 and not v.duplicated(['gaia_dr4','visit']).any()
assert v.keep_g.sum()==62117 and v[v.gaia_dr4.isin(p.gaia_dr4)].keep_g.sum()==44576
a=s.groupby('gaia_dr4').n_good.first().sort_index()
assert (v.groupby('gaia_dr4').keep_g.sum().sort_index()==a).all()
assert (v.loc[v.keep_g,'g_sigma_ppt']>0).all()
assert v.loc[v.keep_g,'g_bjd_tdb'].between(2456800,2458900).all()
assert np.all(s.t2_bjd.notna()==s.kind.eq('duo'))
assert np.allclose((s.t2_bjd-s.t1_bjd).dropna(),s.spacing_d.dropna(),rtol=0,atol=2e-8)
assert len(w)==8422 and set(w.signal)==set(s[s.kind=='duo'].signal)
q=w.merge(s[['signal','spacing_d']],on='signal')
assert abs(q.trial_d-q.spacing_d/q.n).max()<1.e-8
assert not (w.FoV_in<w.cycles_in).any()
assert len(pd.read_csv('data/first_pass.csv'))==17
assert p.query("mission=='TESS' and kind=='duo' and n_covered_above_min>0").shape[0]==50
k=p.query("mission=='Kepler' and kind=='duo'")
assert k.n_gap_only.sum()==14 and k.n_covered_gap_only.sum()==0
for key,n,expect in [('TIC384159646-01',10,(2,1)),('KIC7204722-01',1,(3,2))]:
 r,x=load(key);m,info=scan(r,x,10,2000,n=n)
 assert (int(m.FoV.iloc[0]),int(m.cycles.iloc[0]))==expect
 print(key,expect,'OK')
r,x=load('TIC224279805-01')
m,info=scan(r,x,10,2000,tests=20);assert (info['tested_intervals_or_aliases'],info['covered'],info['distinct_visit_sets'])==(42,24,14)
for key in ['TIC161686293-01','KIC11709124-01']:
 r,x=load(key);t=x.g_bjd_tdb.values-r.t1_bjd
 assert abs(mono_window(t,r.duration_h)-r.window_fraction)<1.e-6
 assert abs(mono_window(-t,r.duration_h)-r.window_fraction)<1.e-6
 m,info=scan(r,x,30,2000,tests=3)
 assert len(m)>1
print('All checks passed')

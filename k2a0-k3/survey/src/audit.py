"""Validate every target, counts, reconstructions and cluster-side receipts."""
from pathlib import Path
import json,csv,gzip,hashlib,re
import pandas as pd,numpy as np
from summarize import collect
z,folds=collect()
s=pd.read_csv('input/sample.csv',dtype={'source_id':str}).set_index('source_id')
ids=set(z.index)
assert z.index.is_unique and len(z)==1102 and ids==set(s.index)
assert (s.n.loc[z.index]==z.n).all() and z.n.sum()==99339
assert (s.side.loc[z.index]==z.side).all()
assert z.nraw.sum()==43056 and z.sb2_raw.sum()==2615
assert z.nrv.sum()==36098 and z.sb2_n.sum()==2610
assert z.nrv.le(z.nraw).all() and z.sb2_n.le(z.sb2_raw).all()
assert z.ninj.eq(64).all() and z.nsign.eq(511).all()
assert z[['rec1','rec2','rec4']].ge(0).all().all() and z[['rec1','rec2','rec4']].le(1).all().all()
assert z.bestP.between(9.999999,1500.00001).all() and z.e3.between(0,.880001).all()
assert z.old_flag.sum()==34 and (z.old_status!='ok').sum()==55
assert z.loc[z.flag,'deep_n'].notna().all()
assert z.loc[z.family_pass,'deep_n'].eq(131071).all()
assert z.loc[z.family_pass,'deep_exceed'].le(4).all()
assert z.loc[z.flag,'folds_ok'].notna().all()
assert z.loc[z.dyn_status.eq('tested'),'survived'].between(0,4).all()
assert not folds.duplicated(['source_id','k']).any()
for i in [0,1]:
 b=json.load(gzip.open('output/results%d.json.gz'%i))
 assert len(b['stars'])==551 and all(int(k)>0 for k in b['stars'])
 for k in ['input/sample.csv','input/controls.csv','input/K2A0_1102.csv','src/driver.py','src/model.py','src/search.py','src/follow.py','src/reduce.py','src/stress.py']:
    assert b['sha256'][k]==hashlib.sha256(Path(k).read_bytes()).hexdigest(),k
 assert all(len(b['sha256'][k])==64 for k in ('raw/pilot.al.vot','raw/survey.al.vot','raw/vel.csv'))
 assert len(b['stars'])==len(set(b['stars'])&ids)
for f,t in [('all_systems',z),('strong_signals',z[z.flag]),('additional_signals',z[z.new_screen])]:
 d=pd.read_csv('output/'+f+'.csv',dtype={'source_id':str})
 assert d.source_id.tolist()==list(t.index)
 for k in ['bic','free_bic','joint_bic','n','bestP','e3']:
    np.testing.assert_allclose(d[k],t[k],rtol=1e-10,atol=1e-10,equal_nan=True)
page=Path('output/explorer.html').read_text()
payload=json.loads(page.split('const D=')[1].split(';\nconst el=')[0])
assert [r['source_id'] for r in payload]==list(z.index)
assert sum(r['new_screen'] for r in payload)==z.new_screen.sum()
q=json.load(open('output/crosscheck.json'));assert q['al']['n']==116 and q['rvs']['n']==64
print('PASS',len(ids),'systems',z.n.sum(),'AL',z.nraw.sum(),'single RVS',z.sb2_raw.sum(),'double RVS',3*int(z.ninj.sum()),'injections')
print('CSV, HTML, counts, convergence flags, score ranges, model code hashes, source IDs and benchmark checked.')

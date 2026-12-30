from pathlib import Path
import os,sys,json,shutil
import pandas as pd,numpy as np
root=Path.cwd()
sys.path.insert(0,str(root/'../src'))
os.chdir('..')
from test_orbits import load_models,catalogue,read
m=load_models(); cats={k:catalogue(k) for k in m}
os.chdir(root)
stars=dict(gj='1515952176488267008',hd='3797206978968367616',nu='2907602738096182784',long='6423735473686817664',tau='163233981593016064',st='1310908754150989824')
out={}
v=pd.read_csv('raw/al.csv',dtype={'source_id':str})
r=pd.read_csv('raw/rv.csv',dtype={'source_id':str})
r=r[r.rv_validity_flag&~r.rv_assumed_sb2]
h={a['source_id']:a for a in read('../results/hipparcos.csv')}
init={a['source_id']:a for a in read('../../../input/sample.csv')}
sel={a['source_id']:a for a in read('../../validation_targets.csv')}
c=pd.read_csv('../../../input/controls.csv')
for name,k in stars.items():
    a=init[k]
    z=v[v.source_id==k]
    assert len(z)==m[k]['n'] and len(r[r.source_id==k])==int(sel[k]['selected_single_rvs'])
    dist=((c.G-float(a['phot_g_mean_mag']))/.5)**2+((c.c-float(a['bp_rp']))/.4)**2+4*(c.gate!=z.gate.mode().iat[0])
    co=c.loc[dist.nsmallest(20).index][['s4','c4','s6','c6']].values
    mu=np.median(co,0);sd=np.maximum(.002,1.4826*np.median(abs(co-mu),0))
    out[name]=dict(sid=k,cat=cats[k],model=m[k],hip=h.get(k,{}).get('file',''),mu=mu.tolist(),sd=sd.tolist(),jitter=max(.08,float(a['astrometric_jitter'])))
Path('raw/inits.json').write_text(json.dumps(out,indent=1))
for f in [x['hip'] for x in out.values() if x['hip']]:shutil.copy('../raw/'+f,'raw/'+f)
shutil.copy('../results/literature_epochs.csv','raw/')
print('Verified',len(v),len(r),len(pd.read_csv('raw/sb2.csv')))

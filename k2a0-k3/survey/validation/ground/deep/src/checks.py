"""Supplementary checks and compact results."""
import numpy as np,pandas as pd,json
from itertools import product
from pathlib import Path
df=pd.read_csv('results/window.csv')
s=pd.read_csv('results/cadence.csv')
T=df.filter(regex='^triple').values.T;U=df.filter(regex='^two_pairs').values.T
D=(U[:,None,:]-T[None,:,:]).reshape(-1,len(df))
def metric(ix,slope=False):
 z=D[:,ix];z=z-z.mean(1,keepdims=True)
 if slope:
    x=ix-ix.mean();z-=np.outer(z@x,x)/(x@x)
 return np.min(np.linalg.norm(z,axis=1))
rows=[]
for a in s.itertuples():
 i=np.flatnonzero(df.date_16UTC.isin(a.dates.split()))
 assert abs(metric(i)-a.score)<1.e-6
 alt=[i+v for v in np.array(list(product([-1,0,1],repeat=6)))]
 q=np.array([[metric(ix),metric(ix,True),df.min_split.values[ix].min()] for ix in alt])
 rows.append(dict(threshold=a.threshold,offset=metric(i),offset_slope=metric(i,True),one_day_worst=q[:,0].min(),one_day_slope_worst=q[:,1].min(),one_day_split_min=q[:,2].min(),one_day_median=np.median(q[:,0]),worst_slope_drop=min(metric(np.delete(i,j),True) for j in range(6))))
r=pd.DataFrame(rows);print(r.round(3).to_string(index=False));r.to_csv('results/cadence_stress.csv',index=False)
tracks=pd.read_csv('results/tau_tracks.csv').groupby('mjd').mean(numeric_only=True)
tracks['left']=tracks.mid-tracks.split/2;tracks['right']=tracks.mid+tracks.split/2
cat=pd.read_csv('../results/v1096_components.csv')
out=[]
for o in cat[cat.RVel3.notna()].itertuples():
 row=tracks.loc[int(o.HJD)]
 assert abs(row.jd-2400000-o.HJD)<.015 and row.resolved
 for comp,v,e,w in zip(['left','central','right'],*[x for x in zip(*sorted([(o.RVel1,o.e_RVel1),(o.RVel2,o.e_RVel2),(o.RVel3,o.e_RVel3)]))],row[['left','central','right']]):
    out.append(dict(mjd=int(o.HJD),line=comp,Kounkel=v,sigma=e,profile=w,difference=w-v,scaled=(w-v)/e))
z=pd.DataFrame(out);print('APOGEE differences',z.difference.abs().max(),np.mean(z.difference**2)**.5,z.scaled.abs().max())
z.to_csv('results/tau_compare.csv',index=False)
# Check exact IDs without conversion to floating point.
A=pd.read_csv('raw/al.csv',dtype={'source_id':str});R=pd.read_csv('raw/rv.csv',dtype={'source_id':str})
R=R[R.rv_validity_flag&~R.rv_assumed_sb2]
p=pd.read_csv('raw/sb2.csv')
assert len(p)==67 and set(p.transit_id)==set(pd.read_csv('raw/pair.csv').transit_id)
assert not R.duplicated(['source_id','transit_id']).any() and len(R)==236 and len(A)==599
print('Counts',R.groupby('source_id').size().to_dict())
joint=pd.read_csv('results/pi/joint.csv')
assert len(joint)==30
print('Joint converged',joint[joint.base_ok & joint.extra_ok].groupby('target').delta_BIC.agg(['min','max','count']))
for name in ['physical','limits']:
 from physical import Physical,unpack,xy
 tab=pd.read_csv('results/'+name+'.csv')
 for row in tab.itertuples():
    a=Physical(row.target,row.scan)
    z=np.array(json.loads(row.z));g,h,w=unpack(z)
    assert np.max(abs(g@g.T+np.outer(h,h)-np.eye(2)))<1.e-9
    v=a.eval(z,True)
    assert np.allclose(v['K'],row.K) and abs(sum(a.orig[0]['chi'])-sum(v['chi'])-7*np.log(a.n)-row.delta_BIC)<1.e-5
    # Test derivative sign and dimensional scale with a symmetric finite difference.
    t=np.linspace(-30,30,29)
    el=v['el'][-1:]
    diff=(xy(t+1.e-5,el)@h-xy(t-1.e-5,el)@h)/2.e-5
    vel=xy(t,el,True)@np.array([h[1],-h[0]])*2*np.pi/el[0,0]/np.sqrt(1-el[0,1]**2)
    assert np.allclose(diff,vel,rtol=2.e-6,atol=2.e-8)
 print(name,'geometry, RV sign, scales, BIC checked on',len(tab))

"""Rebuild K3 from ESA CCDs, then derive scan coefficients on reference stars only."""
from pathlib import Path
from zipfile import ZipFile
import json, io
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
F=ROOT/'field'
O=ROOT/'results'
SID=1310908754150989824
cols=['s4','c4','s6','c6']

def arr(v):
    def num(y):
        if y in ('true','false','null'):return {'true':1.,'false':0.,'null':np.nan}[y]
        return float(y)
    return np.array([[num(y.strip()) for y in x.strip('()[]').lower().split(',')] if isinstance(x,str)
                     else [np.nan]*10 for x in v])

def reduce(d):
    assert not d.duplicated(['source_id','transit_id']).any()
    time=arr(d.obs_time_tcb)/8.64e13-2739.375
    ang=np.deg2rad(arr(d.scan_pos_angle))
    y=arr(d.centroid_pos_al)
    e=arr(d.centroid_pos_error_al)
    g=arr(d.gates)
    ok=(arr(d.used_by_agis_al)==1)&np.isfinite(time+ang+y+e+g)&(e>0)
    ix=(ok.sum(1)>=3)&np.isfinite(d.parallax_factor_al+d.obs_time_bary_corr).values
    w=np.where(ok[ix],e[ix]**-2,0.)
    se=1/np.sqrt(w.sum(1))
    w/=w.sum(1,keepdims=True)
    def avg(a):return np.sum(np.where(ok[ix],a[ix],0)*w,axis=1)
    # Average angles on the circle. The K3 scans never straddle a wrap.
    a=np.arctan2(avg(np.sin(ang)),avg(np.cos(ang)))
    z=d.loc[ix,['source_id','transit_id']].copy()
    z['tcb']=avg(time)
    z['t']=z.tcb+d.obs_time_bary_corr[ix].values/8.64e13
    z['ang']=a
    z['y']=avg(y)
    z['se']=se
    z['pf']=d.parallax_factor_al[ix].values
    z['nccd']=ok[ix].sum(1)
    for i in range(13):z['g'+str(i)]=avg(g==i)
    z['gate']=np.argmax(z[['g'+str(i) for i in range(13)]].values,axis=1)
    return z.sort_values(['source_id','t']).reset_index(drop=True)

def design(v):
    a=v.ang.values
    t=v.t.values/365.25
    return np.column_stack([np.sin(a),np.cos(a),v.pf,np.sin(a)*t,np.cos(a)*t]+
                           [f(i*a) for i in (3,5,4,6) for f in (np.sin,np.cos)])

def fit(v):
    W=1/np.hypot(v.se.values,.07)
    X=design(v)
    D=X*W[:,None]
    b,_,rank,_=np.linalg.lstsq(D,v.y.values*W,rcond=None)
    err=v.y.values-X@b
    residual=v.y.values-X[:,:9]@np.linalg.lstsq(D[:,:9],v.y.values*W,rcond=None)[0]
    stats=dict(n=len(v),rank=rank,rms=np.sqrt(np.mean(err**2)),gate=int(v.gate.mode()[0]),gate10=v.g10.mean())
    stats.update(zip(cols,b[-4:]))
    return stats,residual

def robust(q):
    y=q[cols].values
    center=np.median(y,axis=0)
    sd=1.4826*np.median(np.abs(y-center),axis=0)
    assert (sd>0).all()
    return dict(n=len(q),center_mas=center.tolist(),sd_mas=sd.tolist())

def target():
    d=pd.read_csv(F/'source.raw')
    assert set(d.source_id)=={SID}
    v=reduce(d)
    raw=v[['t','ang','y','se','pf']].values
    orig=np.loadtxt(ROOT/'work/six/al.dat')
    delta=np.max(np.abs(raw-orig),axis=0)
    print('raw / used / retained CCDs',len(d),len(v),v.nccd.sum(),'max absolute differences',delta,flush=True)
    assert np.all(delta<[1e-8,1e-9,1e-6,1e-7,1e-6])
    (O/'audit.json').write_text(json.dumps(dict(raw=len(d),used=len(v),ccd=int(v.nccd.sum()),
        max_abs_diff=dict(zip(['time_days','angle_rad','position_mas','formal_mas','factor'],delta))),indent=2))
    v.to_csv(O/'target.csv',index=False)
    print('target gates',v.gate.value_counts().to_dict())
    return v

def load(first_only=False):
    tables=[]
    for j in range(1 if first_only else 4):
        with ZipFile(F/f'group{j}.zip') as z:
            assert z.testzip() is None
            for name in z.namelist():
                if name.lower().endswith('.csv'):
                    tables.append(pd.read_csv(io.BytesIO(z.read(name))))
    d=pd.concat(tables,ignore_index=True)
    return d

def main(first_only=False):
    t=target()
    stars=pd.read_csv(F/'selected.csv')
    if first_only:stars=stars[(stars.dg.abs()<=.5)&(stars.dc.abs()<=.3)]
    d=load(first_only)
    assert set(d.source_id)==set(stars.source_id) and SID not in set(d.source_id)
    v=reduce(d)
    print('reference stars and transit counts',len(stars),len(d),len(v))
    rows=[]
    for sid,q in v.groupby('source_id'):
        stats,residual=fit(q)
        rows.append(dict(source_id=sid,**stats))
        v.loc[q.index,'base_resid']=residual
    stars=stars.merge(pd.DataFrame(rows),on='source_id',validate='1:1')
    assert len(stars)==(13 if first_only else 60)
    ok=(stars.n>=40)&(stars['rank']==13)
    tight=(stars.dg.abs()<=.5)&(stars.dc.abs()<=.3)
    stars['tight']=ok&tight
    stars['use']=stars.tight if stars.tight.sum()>=8 else ok
    stars['samegate']=ok&(stars.gate==int(t.gate.mode()[0]))
    v.to_csv(O/'control_visits.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    stars.to_csv(O/'controls.csv',index=False)
    pr={'field':robust(stars[stars.use]),'wide':robust(stars[ok])}
    if stars.samegate.sum()>=5:pr['gate']=robust(stars[stars.samegate])
    if (O/'prior.json').exists():assert pr['field']==json.loads((O/'prior.json').read_text())['field']
    (O/'prior.json').write_text(json.dumps(pr,indent=2))
    print(pr)
    rows=[]
    for _,r in t.iterrows():
        good=(abs(v.tcb-r.tcb)<=15/1440)&(np.cos(v.ang-r.ang)>np.cos(np.deg2rad(5)))
        row={}
        for col,mask in [('all',ok),('tight',stars.tight),('gate',stars.samegate)]:
            q=v[good&v.source_id.isin(stars.source_id[mask])]
            assert not q.source_id.duplicated().any()
            row[col+'_n']=len(q)
            row[col+'_med']=float(q.base_resid.median()) if len(q) else np.nan
        rows.append(row)
    matched=pd.DataFrame(rows)
    matched.to_csv(O/'shared.csv',index=False)
    print(matched.filter(regex='_n').describe())

if __name__=='__main__':
    import sys
    main('--tight-only' in sys.argv)

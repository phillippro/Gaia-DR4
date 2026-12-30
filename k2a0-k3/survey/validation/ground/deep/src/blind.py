"""Repeat period selection inside training folds. Only prior K2 catalogue and target identity supplied."""
import os,sys,json
from pathlib import Path
root=Path.cwd()
os.chdir('../../..')
sys.path.insert(0,str(Path('src').resolve()))
from search import Model,library,calib,coordinates
import numpy as np,pandas as pd
sample=pd.read_csv('input/sample.csv',dtype={'source_id':str})
os.chdir(root)
visits=pd.read_csv('raw/al.csv',dtype={'source_id':str})
I=json.load(open('raw/inits.json'))
def predict(m,train,test,fit):
    def base(v):
        t=v.t.to_numpy();a=v.a.to_numpy();s=np.sin(a);c=np.cos(a)
        X=np.column_stack([s,c,v.pf.values,t*s/365.25,t*c/365.25]+[f(k*a) for k in (3,5) for f in (np.sin,np.cos)])
        H=np.column_stack([f(k*a) for k in (4,6) for f in (np.sin,np.cos)])
        x,y=coordinates(t,fit.els)
        D=np.stack([x*s,x*c,y*s,y*c],axis=1).reshape(-1,len(t)).T
        return np.c_[X,D]@fit.beta,H
    mu,sd,_=calib(m.r,train)
    p,H=base(train)
    assert np.allclose(m.L@(train.y.to_numpy()-H@mu-p),fit.R,atol=1.e-6)
    W=H*m.w[:,None]
    u=np.linalg.solve(W.T@W+np.diag(sd**-2),W.T@((train.y.to_numpy()-p-H@mu)*m.w))
    pred,H=base(test)
    return (test.y.to_numpy()-pred-H@(mu+u))/np.hypot(test.se.values,max(.08,m.r.astrometric_jitter))
rows=[]
for k in ['hd','gj','tau','st','nu','long']:
    sid=I[k]['sid']
    s=sample[sample.source_id==sid].iloc[0].copy()
    # Explicitly suppress every field from the earlier third-orbit search.
    s=s[['source_id','period','period2','eccentricity','eccentricity2','t_periastron','t_periastron2','astrometric_jitter','phot_g_mean_mag','bp_rp']]
    v=visits[visits.source_id==sid].sort_values('t')
    folds=np.floor((v.t-v.t.min())/30).astype(int)%5
    for j in range(5):
        train=v[folds!=j];test=v[folds==j]
        if not len(test):continue
        m=Model(s,train)
        b=m.fit(maxeval=230)
        if not b.ok:
            zz=m.init.copy();zz[2:4]=np.clip(zz[2:4],.08,.74);zz[4:]=[.025,-.025]
            b2=m.fit(zz,maxeval=300)
            if b2.ok or b2.rss<b.rss:b=b2
        q,els,bank=library(m,b)
        R=b.R-q@(q.T@b.R)
        power=np.sum((bank.reshape(-1,m.n)@R.astype('f')).reshape(-1,4)**2,axis=1)
        seeds=[]
        for i in np.argsort(-power):
            f=m.span/els[i,0]
            if all(abs(f-z[0])>.6 for z in seeds):seeds.append([f,*els[i,1:]])
            if len(seeds)==3:break
        ds=[m.fit(np.r_[b.z,seed],maxeval=190) for seed in seeds]
        d=min(ds,key=lambda a:(not a.ok,a.rss))
        r0=predict(m,train,test,b);r1=predict(m,train,test,d)
        P=d.els[2,0];near=abs(P/I[k]['model']['elements'][2][0]-1)<.05
        rows.append(dict(target=k,fold=j,n_train=len(train),n_test=len(test),bank=len(els),chosen=P,within_5pct=near,k2_ok=b.ok,k3_ok=d.ok,bound=d.bound,Q2=r0@r0,Q3=r1@r1,ratio=(r1@r1)/(r0@r0),train_delta=m.n*np.log(b.rss/d.rss)-7*np.log(m.n),seed_periods=str([round(m.span/z[0],3) for z in seeds])))
        print(k,j,round(P,3),near,b.ok,d.ok,round(rows[-1]['ratio'],3),flush=True)
        pd.DataFrame(rows).to_csv('results/blind.csv',index=False)

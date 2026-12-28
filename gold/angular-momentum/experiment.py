"""Run from gold/angular-momentum, alongside gold/earth-jupiter."""
import os,sys
from pathlib import Path
here=Path(__file__).resolve().parent
os.chdir(here.parent/'earth-jupiter')
sys.path.insert(0,os.getcwd())
import inject as I, model as md
import numpy as np,pandas as pd
from multiprocessing import get_context
original=I.draw
def draw(x,r,n):
    # Retain noise, single, pair, and Jupiter-Saturn states.
    st,L=original(x,r,n)
    take=st!=5
    st=st[take];L=[[z[take] for z in v] for v in L]
    for k,el in enumerate(L):
        idx=st==1+k
        el[0][idx]=np.exp(r.uniform(0,np.log(8),n))
        el[1][idx]=np.exp(r.uniform(np.log(.3),np.log(13),n))
    idx=st==3
    for _ in range(200):
        z=idx.sum()
        if not z: break
        for k,(a,m,e,*_) in enumerate(L):
            a[idx]=np.exp(r.uniform(0,np.log(8),z))
            m[idx]=np.exp(r.uniform(np.log(.3),np.log(13),z))
            e[idx]=r.beta(.867,3.03,z)
        a,m,e=L[0][:3];b,j,g=L[1][:3]
        rh=((m+j)/(3*md.mj*x.M))**(1/3)*(a+b)/2
        idx=(st==3)&((e>.75)|(g>.75)|(a*(1+e)>=b*(1-g))|(b-a<np.sqrt(12)*rh))
    assert not idx.any()
    return st,L
I.draw=draw
def run(name):
    x=md.observations(name);n=256
    st,L,P,V,Y=I.simulate(x,n,np.random.default_rng(729100+int(x.row.hip)))
    out=I.blind(x,V,Y);rv=I.blind(x,V,Y,True)
    d=dict(name=name,M=x.M,state=st,rec=I.hits(out,*P),tight=I.hits(out,*P,tol=.10),rv=I.hits(rv,*P),trigger=(out[:,1:,3]>0).any(0))
    for k,el in enumerate(L):
        for a,z in zip('ame',el):d[a+str(k)]=np.where(np.isfinite(P[k]),z,0.)
    return pd.DataFrame(d),dict(x.info,**{'hit'+p.j:t for p,t in zip(x.planets,I.assigned(out,x.planets,.15))})
if __name__=='__main__':
    stars=md.load()
    with get_context('fork').Pool(6) as pool:
        res=list(pool.imap(run,stars))
    pd.concat([z[0] for z in res],ignore_index=True).to_parquet(here/'sim.parquet')
    pd.DataFrame([z[1] for z in res]).to_csv(here/'observations.csv',index=False)

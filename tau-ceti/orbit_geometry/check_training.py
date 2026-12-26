"""Audit the offset fractions using direct regressions on held CCD reductions.

The reference calibration fitter and bootstrap generator are reused. Everything
from the corrected visit values to the constrained one-dimensional optimization
is evaluated without the offset training module or its stored prediction matrices.
"""
from pathlib import Path
import os,sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
HERE=Path(__file__).resolve().parent
CORE=Path(os.environ.get("TAU_STUDY",HERE.parent/"independent_validation")).resolve()
sys.path.insert(0,str(CORE))
import study as st

def solve(x,y):
    b,_,rank,_=np.linalg.lstsq(x,y,rcond=None)
    assert rank==x.shape[1]
    return b

def calibration(p,i,m,samples):
    count=(samples==i).sum(axis=1)
    use=np.flatnonzero(count)
    assert use[0]==0
    out=np.zeros((len(samples),st.NTERM))
    for k in set(count[use]):
        ix=np.flatnonzero(count==k)
        a=samples[ix]
        ids=a[a!=i].reshape((len(ix),len(p.train)-k))
        assert not np.any(ids==i)
        out[ix]=st.fit(p,m,'visits',ids,excluded=[i])
    return use,count[use],out[use]

def predict(s,m,b):
    # Refit independently after removing each group. The CCD fold already
    # omits this group when estimating per-detector corrections.
    x=s.X
    tm=s.a.year_offset.to_numpy()*365.25*2*np.pi/385.2
    a=np.c_[x[:,:2]*np.cos(tm[:,None]),x[:,:2]*np.sin(tm[:,None])]
    z=np.c_[x,np.ones(len(x))]
    w=np.c_[x,a,np.ones(len(x))]
    corr=s.corr(b).T
    error=np.empty((3,len(x),len(b)))
    for j,g in enumerate(np.unique(s.g)):
        t=s.g!=g
        y=s.fold[j,:,m,None]-corr
        y0=solve(z[t],y[t])[-1]
        y1=solve(w[t],y[t])[-1]
        for k,shift in enumerate((0.,y0,y1)):
            u=y-shift
            error[k,~t]=u[~t]-x[~t]@solve(x[t],u[t])
    return error

def main():
    if not __debug__:raise RuntimeError('Run without -O')
    p=st.original()
    assert len(p.train)==58
    rows=np.r_[0,np.linspace(1,st.BOOT,32,dtype=int)]
    rng=np.random.default_rng(st.TRAIN_SEED)
    samples=np.vstack([p.train,rng.choice(p.train,(st.BOOT,len(p.train)))])[rows]
    for m,key in enumerate(st.METHODS):
        pieces=[[] for _ in rows]
        seen=0
        for i in p.train:
            used,n,b=calibration(p,i,m,samples)
            errors=predict(p.stars[i],m,b)
            for col,q in enumerate(used):
                pieces[q].append((n[col],errors[:,:,col].copy()))
            seen+=len(np.unique(p.stars[i].g))
        assert all(sum(z for z,_ in parts)==58 for parts in pieces)
        for h,flavour in enumerate(('offset','preserve'),start=1):
            file=HERE/(flavour+'_draws.tsv')
            archive=pd.read_csv(file,sep='\t')
            a=archive[archive.method==key].set_index('draw').loc[rows]
            checks=[]
            for bits in pieces:
                # Stack visit errors. Each star has equal total weight per copy
                # after scaling by its own combined endpoint sum of squares.
                e0,e1=[],[]
                for n,e in bits:
                    factor=np.sqrt(n/(np.sum(e[0]**2)+np.sum(e[h]**2))/58.)
                    e0.extend(factor*e[0])
                    e1.extend(factor*e[h])
                l,r=map(np.asarray,(e0,e1))
                def loss(t):return np.square((1.-t)*l+t*r).sum()
                fit=minimize_scalar(loss,bounds=(0.,1.),method='bounded',options={'xatol':1.e-11})
                assert fit.success
                best=min((0.,1.,fit.x),key=loss)
                checks.append((best,loss(0.),loss(1.),loss(best)))
            ref=a[['fraction','loss_fixed','loss_free','loss_mixed']].to_numpy()
            delta=np.max(np.abs(np.array(checks)-ref),axis=0)
            print(key,flavour,seen,'held groups,',len(rows),'samples, max differences',delta,flush=True)
            assert delta[0]<2.e-6 and max(delta[1:])<1.e-7
    print('Direct held-group fits and numerical minimization agree with both rules.')
if __name__=='__main__':main()

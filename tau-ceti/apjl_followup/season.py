"""Instrument, seasonal prediction and velocity reductions of the near-year RV feature."""
from paths import *
import erfa
from joint import labels,rvground,veldata
from velocities import nuis
from aspect import basis
import astrometry as ast

RVS_MAX=363.577326246925
SEASONS=2451649.5 # approximately 15 April 2000, near conjunction
GRID=np.unique(np.r_[np.arange(310.,410.+.001,.25),Y,385.2,RVS_MAX])
SEED=2026122626
N=9999
def series():
    r=labels()['Tau Ceti']
    d=veldata(r)[0]
    d['scale']=rvground(r).sig
    yield 'joint_RV',d
    x=d[d.series=='RVBank']
    yield 'HARPS',x
    yield 'Lick',d[d.series=='Fischer']
    for j,v in x.groupby('era'):yield j,v
    z=out('shared_nights')
    for k,s in z[z.HD==10700].groupby('series'):
        yield k,s.assign(scale=1.)
def regression(t,p):
    th=2.*np.pi*(t-EPOCH)/p
    return np.stack([np.cos(th),-np.sin(th)],axis=-1)
def matrix(d,mode,u):
    t=d.t.values
    off=nuis(d)
    unit=regression(t,Y)
    if mode=='annual':return np.column_stack([off]+[off*unit[:,i,None] for i in range(2)])
    if mode=='berv':
        rv=erfa.epv00(EPOCH,t-EPOCH)[1]['v']@u*(AU/86400./30000.)
        return np.c_[off,off*rv[:,None]]
    if mode=='trend':return np.c_[off,(t-t.mean())/Y]
    return off
def clean(X,y):
    Q=np.linalg.qr(X)[0]
    return y-Q@(Q.T@y)
def cv(X,D,y,g):
    F=np.c_[X,D]
    err=np.zeros((len(y),2))
    pv=[]
    for k in np.unique(g):
        use=g!=k
        for j,W in enumerate([X,F]):
            good=np.any(abs(W[use])>0,axis=0)
            T=W[use][:,good]
            b,_,rank,_=np.linalg.lstsq(T,y[use],rcond=None)
            if rank<T.shape[1]:return np.nan,np.nan,np.nan,np.nan,np.nan,np.nan
            e=y[~use]-W[~use][:,good]@b
            # Remove nuisance columns for an era unseen in training, if any.
            if not good.all():
                A=W[~use][:,~good]
                e=e-A@np.linalg.lstsq(A,e,rcond=None)[0]
            err[~use,j]=e
        pv.append(np.hypot(*b[-2:]))
    s0,s1=np.sqrt(np.mean(err**2,axis=0))
    delta=err[:,0]**2-err[:,1]**2
    return s0,s1,min(pv),max(pv),max(np.sum(delta[g==k]) for k in np.unique(g)),np.sum(delta)
def calculate(label,d,mode,u,rng):
    t=d.t.to_numpy()
    s=d.scale.values if label=='joint_RV' else np.ones(len(d))
    g=np.floor((t-SEASONS)/Y).astype(int)
    block=np.unique(g)
    Z=1.*(g[:,None]==block[None,:])
    y=d.rv.values/s
    X=matrix(d,mode,u)/s[:,None]
    v=clean(X,y)
    rv2=v@v
    assert np.linalg.matrix_rank(X)==X.shape[1]
    periods=GRID[GRID!=Y] if mode=='annual' else GRID
    raw=regression(t,periods[:,None])/s[None,:,None]
    Q=np.linalg.qr(X)[0]
    A=raw-Q@(Q.T@raw)
    U,T=np.linalg.qr(A)
    assert np.min(abs(T.diagonal(axis1=1,axis2=2)))>1e-7
    W=U.transpose(0,2,1).reshape(-1,len(y)).copy()
    SSR=np.sum((W@v).reshape(-1,2)**2,axis=1)
    imax=SSR.argmax()
    # Randomized seasons include entire blocks of the null residuals.
    G=v[:,None]*Z
    M=W@G
    norm=clean(X,G)
    H=norm.T@norm
    null=[]
    for first in range(0,N,500):
        signs=2.*rng.integers(0,2,size=(len(block),min(N-first,500)))-1.
        ss=np.sum(signs*(H@signs),axis=0)
        peak=np.sum((M@signs).reshape(-1,2,signs.shape[1])**2,axis=1).max(0)
        null.extend(peak/ss)
    n_exc=np.sum(np.asarray(null)>=SSR[imax]/rv2-1.e-10)
    p=(n_exc+1.)/(N+1.)
    base=dict(series=label,model=mode,n=len(d),eras=d.era.nunique(),seasons=len(block),iters=N,
         best_P=periods[imax],best_power=SSR[imax]/rv2,exceed=n_exc,sign_p=p,span=t.max()-t.min())
    ref=nuis(d)/s[:,None]
    B0=np.linalg.qr(ref)[0]
    T0=raw-B0@(B0.T@raw)
    rel=np.sum(A*A,axis=(1,2))/np.sum(T0*T0,axis=(1,2))
    tab=pd.DataFrame(dict(series=label,model=mode,period=periods,power=SSR/rv2,improvement=SSR,retained=rel))
    points=[];best=[]
    for val in np.unique([periods[imax],RVS_MAX,Y,385.2]):
        if val not in periods:continue
        i=np.flatnonzero(periods==val)[0]
        a=A[i]
        b=np.linalg.lstsq(a,v,rcond=None)[0]
        dv=v-a@b
        y2=dv@dv
        K=np.linalg.norm(b)
        phase=np.degrees(np.arctan2(b[1],b[0]))%360
        dof=len(y)-len(X.T)-2
        cov=np.linalg.inv(a.T@a)*y2/dof
        se=np.sqrt(b@cov@b)/K
        u0,u1,minK,maxK,top,net=cv(X,raw[i],y,g)
        # Non-independent matched HARPS extractions are kept separate.
        z=dict(**base,P=val,peak=i==imax,amplitude=K,se=se,c=b[0],s=b[1],phase=phase,
            ss=SSR[i],power=SSR[i]/rv2,retained=rel[i],minK=minK,maxK=maxK,
            cv0=u0,cv1=u1,gain=u0-u1,score_max=top,score_total=net,cond=np.linalg.cond(a))
        best.append(z)
        if val==RVS_MAX and mode=='offset':
            points.append(pd.DataFrame(dict(series=label,t=t,season=g,v=v*s,model=a@b*s,sigma=s,era=d.era.values)))
    return best,tab,points
def main():
    r=labels()['Tau Ceti']
    star=ast.bright().loc[r.source_id]
    u,_=basis(star.ra,star.dec)
    t_path=OUT/'tau_peaks.tsv'
    if t_path.exists():
        p=out('tau_peaks')
        z=p[(p.method=='median')&(p.model=='visits')&(p.variant=='base')&(p.window=='year')]
        np.testing.assert_allclose(z.P.iloc[0],RVS_MAX,atol=.01)
    rng=np.random.default_rng(SEED)
    rows=[];grids=[];points=[]
    for label,d in series():
        for mode in ['offset','trend','berv','annual']:
            b,theta,q=calculate(label,d,mode,u,rng)
            rows.extend(b);grids.append(theta);points.extend(q)
        print('Completed',label)
    result=save('rv_season',rows,16)
    save('rv_scan',pd.concat(grids,ignore_index=True),14)
    save('rv_season_points',pd.concat(points,ignore_index=True),17)
    cols=['series','model','best_P','sign_p','amplitude','phase','retained','gain']
    print(result[(result.P==RVS_MAX)&(result.model.isin(['offset','annual']))][cols].round(4).to_string(index=False))
if __name__=='__main__':main()

"""Velocity predictions, two node choices, date sensitivity and ephemeris tests."""
from paths import *
from kepler import Esolve,rvorbit,unit_rv,ks
from spectra import select
from scipy.stats import t as student,f as fisherF
from scipy.optimize import minimize
def rms(x):return np.sqrt(np.mean(x*x,axis=-1))
def nuis(data,trend=False,harmonics=0):
    X=pd.get_dummies(data.era,dtype=float).to_numpy()
    t=data.t.to_numpy()
    if trend:X=np.c_[X,(t-np.mean(t))/Y]
    for k in range(harmonics):
        phase=2*np.pi*(k+1)*(t-EPOCH)/4.4790
        X=np.c_[X,np.cos(phase),np.sin(phase)]
    assert np.linalg.matrix_rank(X)==X.shape[1]
    return X
def residual(X,y):
    q=np.linalg.qr(X)[0]
    return y-q@(q.T@y)
def robust(X,rv,sv,x,nu=4.):
    # A single extra dispersion for this diagnostic, with tabulated errors.
    # The unweighted primary fit is kept even for the anomalous night.
    A=np.column_stack([X,x])
    b=np.linalg.lstsq(A,rv,rcond=None)[0]
    dev=rv-A@b
    spread=max(.05,1.48*np.median(abs(dev-np.median(dev))))
    def score(b):
        err=rv-A@b[:-1]
        j2=np.exp(2*b[-1])
        v=sv*sv+j2
        r=err*err/v
        s=.5*np.sum(np.log(v)+(nu+1)*np.log1p(r/nu)) if np.isfinite(nu) else .5*np.sum(np.log(v)+r)
        w=(nu+1)/(nu+r) if np.isfinite(nu) else 1.
        return s,np.r_[-A.T@(w*err/v),np.sum((1-w*r)*j2/v)]
    best=None
    for init in [b,np.r_[np.linalg.lstsq(X,rv,rcond=None)[0],0.]]:
        z=minimize(score,np.r_[init,np.log(spread)],jac=True,method='L-BFGS-B',bounds=[(None,None)]*len(b)+[(-10,12)],options={'ftol':2.e-14,'maxiter':2000,'gtol':1e-9})
        if best is None or best.fun>z.fun:best=z
    assert best.success or np.max(abs(best.jac))<.001
    return best.x[-2],np.exp(best.x[-1])
def fixed(data,r,trend=False,harmonics=0,extras=True):
    F=nuis(data,trend,harmonics)
    rv=data.rv.to_numpy()
    x=unit_rv(data.t.to_numpy(),r)
    y,v=residual(F,np.column_stack([rv,x])).T
    B=(y@v)/(v@v)
    dof=len(y)-F.shape[1]-1
    residuals=y-B*v
    se=np.linalg.norm(residuals)/np.sqrt(dof*(v@v))
    d=se*student.ppf(.975,dof)
    result=dict(label=r.label,HD=r.HD,N=len(y),eras=data.era.nunique(),span=np.ptp(data.t.to_numpy()),slope=trend,
       nrot=harmonics,df=dof,P=r.P,e=r.e,K=r.K,b=B,se=se,lo=B-d,hi=B+d,abs95=abs(B)+d,
       ratio=B/r.K,sign=1 if B>=0 else -1,baseline=rms(y),projected_K_rms=rms(r.K*v),
       plus=rms(y-r.K*v),minus=rms(y+r.K*v),bestfixed=rms(y-np.copysign(r.K,B)*v),scaled=rms(residuals),
       min_z=(r.K-abs(B))/se,bic_gain_scaled=len(y)*np.log((y@y)/(residuals@residuals))-np.log(len(y)),
       rss0=y@y,rss_scale=residuals@residuals,vv=v@v,vy=v@y,sample_norm=np.sqrt(v@v),largest_gap=1.)
    phi=np.sort((data.t.to_numpy()/r.P)%1)
    result['largest_gap']=np.max(np.diff(np.r_[phi,phi[0]+1.]))
    if extras:
        # Rank-one coefficient downdates for every deletion, including nuisance refit.
        L=np.c_[F,x];pinv=np.linalg.pinv(L)
        h=np.einsum('ij,ji->i',L,pinv)
        good=h<1-1e-9
        deletion=B-pinv[-1,good]*residuals[good]/(1-h[good])
        result.update(deletion_min=np.min(deletion),deletion_max=np.max(deletion),deletion_n=good.sum())
        for name,nu in [('t4',4.),('normal',np.inf)]:
            c,j=robust(F,rv,data.sigma.values,x,nu)
            result[name+'_K']=c
            result[name+'_jitter']=j
    return result,pd.DataFrame(dict(label=r.label,era=data.era,t=data.t,phase=((data.t-EPOCH-r.t0)/r.P)%1.,
           projected_data=y,projected_unit=v,prediction=r.K*v,scaled=B*v,residual=residuals,raw_unit=x,raw_rv=rv,sigma=data.sigma))
def phase_calculator(d,r,trend=False,harmonics=0):
    """For any P,e,T, minimize unit scatter analytically over omega.

    A simultaneous 2-D coefficient ellipse implies a conservative upper
    envelope on K at that P,e,T. Maximising over T relaxes the Gaia phase.
    All angular grid bounds depend on the assumed orbit, nuisances and noise.
    """
    X=nuis(d,trend,harmonics)
    Q=np.linalg.qr(X)[0]
    t=d.t.to_numpy()-d.t.mean()
    y=residual(X,d.rv.values)
    df=len(t)-X.shape[1]-2
    factor=2*fisherF.ppf(.95,2,df)
    def fun(P,e,M0):
        P,e,M0=np.broadcast_arrays(*[np.atleast_1d(x) for x in (P,e,M0)])
        M=M0[:,None]+(2*np.pi/P[:,None])*t
        A=rvorbit(Esolve(M,e[:,None]),e[:,None])
        B=A-Q@(Q.T@A)
        G=B.transpose(0,2,1)@B
        l=np.maximum(np.linalg.eigvalsh(G)[:,0],0.)
        h=B.transpose(0,2,1)@y
        coef=np.linalg.solve(G,h[...,None])[...,0]
        rss=np.maximum(0,y@y-(coef*h).sum(1))
        upper=np.linalg.norm(coef,axis=1)+np.sqrt(rss*factor/(df*l))
        cov=np.sqrt(l/len(t))
        return np.stack([cov*ks(P,e,r.alpha,r.plx,r.inc),upper,upper/ks(P,e,r.alpha,r.plx,r.inc),cov],axis=1)
    return fun
def search(d,r,pmin,pmax,emin,emax,trend=False,harmonics=0,fine=False):
    """Regular grid plus local refinement. Values are numerical, not certified extrema."""
    fn=phase_calculator(d,r,trend,harmonics)
    step=2 if fine else 1
    P=[pmin] if pmin==pmax else np.linspace(pmin,pmax,(128 if emax==emin else 40)*step+1)
    e=[emin] if emax==emin else np.linspace(emin,emax,11*step+1)
    M=[0.] if emax==0 else np.linspace(-np.pi,np.pi,(256 if emax==emin else 80)*step,endpoint=False)
    grid=np.stack(np.meshgrid(P,e,M,indexing='ij'),axis=-1).reshape(-1,3)
    batch=max(50,160000//len(d))
    score=np.vstack([fn(*grid[i:i+batch].T) for i in range(0,len(grid),batch)])
    info=dict(label=r.label,trend=trend,nrot=harmonics,pmin=pmin,pmax=pmax,emin=emin,emax=emax,trials=len(grid))
    for j,name in enumerate(['min_rms','upper','upper_ratio']):
        sign=1. if j==0 else -1.
        order=np.argsort(score[:,j]*sign)
        i=order[0]
        orig=score[i,j]
        best=orig*sign
        loc=grid[i,:]
        if len(grid)>1:
            chosen=[]
            scale=np.array([max(1.,pmax-pmin),1.,2*np.pi])
            for z in order:
                x=grid[z]
                if any(np.linalg.norm((q-x)/scale)<.06 for q in chosen):continue
                chosen.append(x)
                op=minimize(lambda y:sign*fn(*y)[0,j],x,method='L-BFGS-B',
                     bounds=[(pmin,pmax),(emin,emax),(-2*np.pi,2*np.pi)] if emax else [(pmin,pmax),(0,0),(0,0)],
                     options={'maxiter':300,'ftol':1.e-12})
                if op.fun<best:best,loc=op.fun,op.x
                if len(chosen)>=(5 if emax!=emin else 3) or len(chosen)*4>=len(grid):break
        info[name]=sign*best
        info[name+'_grid']=orig
        for key,v in zip(['P','e','M'],loc):info[name+'_'+key]=v
    return info
def uncertainty(d,r):
    """Jitter older plotted data by substantially more than vector rounding."""
    rng=np.random.default_rng(11272422+r.HIP)
    y=d.rv.values+rng.uniform(-.1,.1,(4096,len(d)))
    x=unit_rv(d.t.values+rng.uniform(-1,1,y.shape),r)
    x-=x.mean(1)[:,None];y-=y.mean(1)[:,None]
    b=(x*y).sum(1)/(x*x).sum(1)
    m=rms(y-np.copysign(r.K,b)[:,None]*x)
    return dict(label=r.label,iterations=len(b),p01=np.quantile(b,.01),p99=np.quantile(b,.99),
       min_rms=np.min(m),max_rms=np.max(m),med_rms=np.median(m))
def main():
    a=out('velocities')
    q=out('orbits')
    basic=[];pts=[];unc=[]
    for r in q.itertuples():
        if r.HD not in set(a.HD):continue
        modes=['primary']+{10700:['harps','lick'],30652:['all_lick'],190248:['omit_single_night'],
                          128898:['no_rotation','single_rotation','alt_tell']}.get(r.HD,[])
        for mode in modes:
            d=select(a,r.HD,mode)
            nrot=(0 if mode=='no_rotation' else 1 if mode=='single_rotation' else 2) if r.HD==128898 else 0
            for trend in [False,True]:
                w,z=fixed(d,r,trend,nrot)
                basic.append(dict(series=mode,**w))
                if mode=='primary' and not trend:
                    pts.append(z)
                    if r.HIP in GIANTS:unc.append(uncertainty(d,r))
                    print(r.label,'K',round(r.K,1),'measured',round(w['b'],1),'+-',round(w['se'],2),'RMS',round(w['baseline'],2),'fixed',round(w['bestfixed'],2),'robust',round(w['t4_K'],1))
    save('velocity_test',basic)
    save('velocity_residuals',pd.concat(pts,ignore_index=True),16)
    save('digitization_jitter',unc)
if __name__=='__main__':main()

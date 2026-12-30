"""Fit nuisance terms with no exposure in the test window in training.

Control timings in a sector are treated identically to a candidate
timing. The remaining local loss and its white-noise transfer are
computed by explicit linear operators. These overlapping controls are
for uncertainty and sensitivity checks, not a global false alarm rate.
"""
from dip_test import *
from scipy.linalg import solve
from scipy.interpolate import BSpline
from itertools import product
import time
W=U/'wide'
MODES=('stellar','point','outer','joint','weak')
def inputs(s):
    with np.load(W/f'astro_{s}.npz')as z:
        t=z['t'];dt=float(z['dt']);quiet=z['quiet']
        labels=[(k,p)for k in z['models'].tolist()for p in ('ABCDN'if k=='near'else 'ABCDH')]
        y=z['data'].reshape(len(t),len(labels)).astype(float)
        x=z['z'].astype(float);q=int(z['nx'])
    assert len(labels)==35 and q==12
    v=SimpleNamespace(t=t,dt=np.full(len(t),dt),quiet=quiet,y=y,labels=labels,x=x,q=q)
    return v
def matrix(a,kind):
    t=a.t;u=(t-t.mean())/np.ptp(t)
    knots=np.r_[[t[0]]*4,np.arange(t[0]+2.4,t[-1]-1.3,2.4),[t[-1]]*4]
    T=BSpline(knots,np.eye(len(knots)-4),3)(t)
    v=[]
    for p,n in [(1.0302603352086,4),(.26681877991595415,1),(.545861608711826,1)]:
        for j in range(1,n+1):
            y=2.*np.pi*j*(t-2500.)/p;v.extend([np.cos(y),np.sin(y)])
    for i in np.flatnonzero(np.diff(t)>.42):
        if min(i+1,len(t)-i-1)>26:v.append((t>t[i]).astype(float))
    X=np.column_stack([T]+v)
    floor=np.full(X.shape[1],.00001)
    x=a.x
    if kind!='stellar':
        p=x[:,:8]
        q=x[:,-a.q:]
        z={'point':p,'outer':q,'joint':x,'weak':x}[kind]
        mu=np.median(z[a.quiet],axis=0);scale=1.4826*np.median(abs(z[a.quiet]-mu),axis=0)
        z=(z-mu)/np.maximum(scale,1.e-8)
        # Protect all modes against a single extreme frame. Do not
        # condition the relative pixel photometry on this operation.
        z=np.clip(z,-12.,12.)
        X=np.c_[X,z]
        floor=np.r_[floor,np.full(z.shape[1],4. if kind=='weak'else .1)]
    assert np.all(np.isfinite(X))
    G=X[a.quiet].T@X[a.quiet]
    d=np.maximum(np.diag(G),1.e-5)
    ridge=np.diag(floor*d)
    return X,G,X[a.quiet].T@a.y[a.quiet],ridge
def probe(a,m,c,w,r,b,k,observed=False):
    X,G,C,R=m
    z=extract(a,c,w,r,b,k)
    if z is None:return
    lo,hi=np.searchsorted(a.t,[c-b,c+b])
    x=X[lo:hi];wt=z.weight
    keep=a.quiet[lo:hi]
    Q=x[keep]
    A=G-Q.T@Q
    h=x.T@wt
    g=solve(A+R,h,assume_a='pos',check_finite=False)
    p=C-Q.T@a.y[lo:hi][keep]
    loss=z.loss-g@p
    s2=wt@wt
    transfer=np.sqrt(1.+(g@A@g)/s2)
    if observed:
        good=a.quiet.copy();good[lo:hi]=False
        v=X[good]@g
        check=max(np.max(abs(loss-(wt@a.y[lo:hi]-v@a.y[good]))),
                  abs(np.linalg.norm(v)**2+s2-s2*transfer**2))
        assert check<.00001,check
        # Inject a source-shaped 2 e/s loss in B. Every instrument
        # channel was verified to be orthogonal to this spatial response.
        sky=np.array([float(label=='B')for scheme,label in a.labels])
        injected=wt@(a.y[lo:hi]-2.*z.wave[:,None]*sky)-v@a.y[good]
        assert max(abs(injected-loss-2.*sky))<1.e-5
        err=max(check,max(abs(injected-loss-2.*sky)))
        coef=solve(A+R,p,assume_a='pos',check_finite=False)
        resid=a.y[lo:hi]-x@coef
        u=z.off/b
        B=np.column_stack([u**j for j in range(k+1)]+[-z.wave])
        values=np.linalg.lstsq(B,resid,rcond=1.e-9)[0]
        white=np.sqrt(np.sum((resid-B@values)**2,axis=0)/z.dof*s2)*transfer
        profile=resid-B[:,:-1]@values[:-1]
        verify=max(abs(loss-values[-1]));assert verify<1.e-5
        return z,loss,transfer,white,err,profile,good.sum()
    return z,loss,transfer
def analyse(s,kind,tag):
    started=time.perf_counter()
    a=inputs(s);obj=matrix(a,kind)
    out=W/tag;out.mkdir(exist_ok=True)
    rows=[];paths=[]
    for lab in ['box','tce']:
        g=events(s,'FFI',lab)
        if not g:continue
        w,r=trial()[lab][2:]
        for label,b,k in [('line',.52,1),('curved',.64,2),('short',.31,1)]:
            shifts=np.arange(a.t[0]+b*.3,a.t[-1]-b*.3,.0416666666666667)
            active=a.t[~a.quiet]
            losses=[];err=[]
            for c0 in shifts:
                if len(active)and min(abs(active-c0))<b:continue
                v=probe(a,obj,c0,w,r,b,k)
                if v is not None and v[0].clean:
                    losses.append(v[1]);err.append(v[2])
            assert len(losses)>20
            v=np.stack(losses)
            mu=np.median(v,axis=0);mad=1.4826*np.median(abs(v-mu),axis=0)
            robust=(np.percentile(v,84.,axis=0)-np.percentile(v,16.,axis=0))/2.
            scatter=np.std(v,axis=0)
            for n,c in g:
                z,delta,trans,white,test,profile,count=probe(a,obj,c,w,r,b,k,True)
                factor=max(1.,trans/np.median(err))
                se=np.maximum(np.maximum.reduce([mad,scatter,robust])*factor,white)
                for j,(channel,col)in enumerate(a.labels):
                    obs=delta[j]
                    info=dict(sector=s,mode=kind,name=lab,cycle=n,baseline=label,model=channel,site=col)
                    rows.append(dict(**info,coverage=z.rate,complete=int(z.clean),left=z.pre,right=z.post,n=z.n,train=count,
                        controls=len(losses),projection=test,noise_gain=trans,reference_gain=np.median(err),check=z.norm,
                        uncorrected=z.loss[j],predicted=z.loss[j]-obs,loss=obs,white=white[j],scatter=scatter[j],mad=mad[j],
                        control_mu=mu[j],error=se[j],snr=(obs-mu[j])/se[j],rank=np.mean(v[:,j]>=obs)))
                    if label=='line'and col in ('B','D','N')and channel in ('small','wide','both','near')and kind in ('stellar','joint','outer'):
                        for tau in np.arange(-9,9,.5):
                            good=(z.off*24.>=tau)&(z.off*24.<tau+.5)
                            if good.any():
                                paths.append(dict(**info,lo=tau,n=sum(good),t=24.*z.off[good].mean(),
                                    loss=-profile[good,j].mean(),err=white[j]/trans*np.sqrt(z.support/sum(good)),wave=z.wave[good].mean()))
    print(s,kind,len(rows),len(paths),time.perf_counter()-started,flush=True)
    save(out/f'stats_{s}_{kind}.csv',rows)
    if paths:save(out/f'flux_{s}_{kind}.csv',paths)
def main():
    tag,s,models=sys.argv[1:4]
    job=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    case=MODES if models=='all'else models.split(',')
    k,m=list(product(map(int,s.split(',')),case))[job]
    analyse(k,m,tag)
if __name__=='__main__':main()

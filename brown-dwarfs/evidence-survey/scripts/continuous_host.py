"""Recompute the largest allowed B mass with a continuous circular A nuisance.
Needs only the corresponding linear_N.npz, NumPy and SciPy. The circular B
period is fixed. A has 0-13 Mj and all periods in [10,1000] days. Numerical
upper bounds cover orientation and the interpolation of the A signal.
"""
from pathlib import Path
import os,csv,math,sys,time
import numpy as np
from scipy.stats import chi2,ncx2
from scipy.integrate import quad
from scipy.optimize import brentq
import circle_host as c
import host_linear as l
from host_snapshot import read,cover
from orbit_search import search
CASES=[(7,p)for p in l.P]+[(15,p)for p in [100.,171.4,365.25,500.,600.,800.,1000.]]
CASES+=[(3,p)for p in [100.,500.,800.,1000.]]
CASES+=[(task,p)for task in [20,21,22,23,24]for p in [100.,171.4,500.,600.,800.]]
AU=149597870700.
# Stabilize two exactly null columns in the no-RV control only. The
# deterministic increase of T on the physical domain is at most ETA*RIDGE**2.
RIDGE=.01
def shifted(eps):
    # Worst tail with total noncentrality <= eps**2 is attained in the
    # more heavily weighted projection. Check the Poisson expansion too.
    w=c.ETA
    def cdf(x):
        return quad(lambda z:ncx2.cdf(x-w*z,4,eps**2)*chi2.pdf(z,6),0.,x/w,
                    epsabs=1.e-11,epsrel=1.e-11)[0]
    v=brentq(lambda x:cdf(x)-.99,13.,40.,xtol=1.e-12)
    from scipy.stats import poisson
    t=np.arange(21);p=poisson.pmf(t,.5*eps**2)
    second=quad(lambda z:chi2.pdf(z,6)*(chi2.cdf(v-w*z,4+t*2)@p),0.,v/w,
                epsabs=1.e-10,epsrel=1.e-10)[0]
    assert abs(second-.99)<1.e-9
    return v+1.e-9
def design(d):
    t=np.r_[d.ti,d.tg,d.tr]-d.ref
    ma,mb,_,plx=d.meta[4:8]
    ni=len(d.ti);ng=len(d.tg);nr=len(d.tr)
    j=2*ni;k=j+ng
    def matrices(pa,include=True):
        p=np.atleast_1d(pa)
        q=np.zeros((len(p),len(d.r),6 if include else 4))
        co=l.trig(t,p)
        q[:,:j:2,:2]=co[:,:ni];q[:,1:j:2,2:4]=co[:,:ni]
        if not include:
            q[:,:j]*=np.repeat(d.bb,2)[None,:,None]
        else:
            q[:,j:k,:2]=-co[:,ni:ni+ng]*d.s[None,:,None]
            q[:,j:k,2:4]=-co[:,ni:ni+ng]*d.c[None,:,None]
            q[:,k:-1,4]=co[:,-nr:,1]
            q[:,k:-1,5]=-co[:,-nr:,0]
        return q
    def star(p):
        p=np.atleast_1d(p)
        Z=matrices(p)
        a=13.*l.scale(ma*l.J,plx,p)
        Z[:,:,:4]*=a[:,None,None]
        Z[:,:,4:]*=(a/plx*AU*2.*np.pi/(86400.*p))[:,None,None]
        return Z
    return matrices,star
def gap(d,blocks,star):
    # Evaluate each end of an actual cell with both orientations aligned at
    # its pivot, using a whitened matrix operator and random physical orbits.
    rng=np.random.default_rng(6169)
    keep=d.keep
    L=np.linalg.cholesky(d.C[np.ix_(keep,keep)])
    W=np.linalg.inv(L)
    biggest=0.;rat=0.
    for z in blocks:
        f=z['start']+z['width']*rng.integers(z['count'])
        around=f+z['width']*.5
        orientation=np.linalg.qr(rng.normal(size=(3,2)),mode='reduced')[0]
        out=[]
        for a in (f,around,f+z['width']):
            phase=2*np.pi*(float(d.ref)-z['center'])*a
            b=orientation@np.array([[np.cos(phase),-np.sin(phase)],[np.sin(phase),np.cos(phase)]])
            out.append(star(1./a)[0]@b.ravel())
        for j in [0,2]:
            delta=np.linalg.norm(W@(out[j]-out[1])[keep])
            biggest=max(biggest,delta)
            rat=max(rat,delta/z['max_norm'])
    assert rat<1.+1.e-7,rat
    return biggest,rat
def pair(d,p,a_period,a,b):
    f,star=design(d)
    ma,mb,_,plx=d.meta[4:8]
    X=f(p,False)[0]*l.scale(mb,plx,p)
    Z=star(a_period)[0]
    Y=d.r-X@b-Z@a
    # Direct joint least squares in a Cholesky metric. Differences of
    # RSS avoid the compressed 10-parameter representation entirely.
    from scipy.linalg import solve_triangular
    W=solve_triangular(np.linalg.cholesky(d.C[np.ix_(d.keep,d.keep)]),np.eye(int(sum(d.keep))),lower=True)
    v=W@Y[d.keep]
    def rss(M):
        h=W@M[d.keep]
        h=h/np.maximum(np.linalg.norm(h,axis=0),1.e-20)
        r=v-h@np.linalg.lstsq(h,v,rcond=2.e-9)[0]
        return r@r
    c0=rss(d.H);c1=rss(np.c_[d.H,Z]);c2=rss(np.c_[d.H,Z,X])
    return c1-c2+c.ETA*(c0-c1)
def execute(job,eps=.2,n=40,write=False,test=False):
    started=time.perf_counter()
    task,p=CASES[job]
    d=read(task)
    V,r,info=l.whiten(d.H,d.C,d.r,d.keep)
    ma,mb,_,plx=d.meta[4:8]
    k=l.scale(mb,plx,p)
    f,star=design(d)
    B=V@f(p,False)[0]*k
    blocks=cover(d,eps)
    counts=sum(z['count'] for z in blocks)
    assert counts<500000,counts
    missing=str(d.version)=='noRV'
    c.CUT=shifted(eps)+(c.ETA*RIDGE**2 if missing else 0.)
    grid=1./np.concatenate([z['start']+(np.arange(z['count'])+.5)*z['width']for z in blocks])
    grid=np.unique(np.r_[grid,p,l.P])
    maxnorm=max(z['max_norm']for z in blocks)
    biggest,rat=gap(d,blocks,star)
    print(job,task,p,'grid',len(grid),'n',n,'eps',eps,'cut',c.CUT,'gap',maxnorm,rat,flush=True)
    if missing:
        # Depth is unidentified. Add exact zero rows with design
        # RIDGE*I_2 solely to invert a nonsingular system. Compensate in
        # the cutoff. The actual residual comparison uses only real rows.
        assert not d.keep[-1-len(d.tr):-1].any()
        assert np.max(abs((V@star(100.)[0])[:,4:]))==0.
        from scipy.linalg import block_diag
        V=block_diag(V,np.eye(2))
        B=np.vstack([B,np.zeros((2,4))])
        r=np.r_[r,0.,0.]
        def bank(pa):
            y=star(pa)
            tail=np.broadcast_to(RIDGE*np.eye(2,6,4),(len(y),2,6))
            return np.concatenate((y,tail),axis=1)
    else:bank=star
    aa,bb,best,up,op,hp,free,free_low,fp,calls,qa,baseline,ex=search(
        B,r,V,bank,grid,n,True,task,str(d.name),p,job)
    a=aa.reshape(3,2)
    sz=np.linalg.norm(aa)/np.sqrt(2.)
    assert sz<=1.+1.e-8
    assert np.linalg.norm(a.T@a-sz*sz*np.eye(2))<1.e-8
    assert abs(np.linalg.norm(bb.reshape(2,2),ord=2)-best)<1.e-8
    value=pair(d,p,op,aa,bb)
    adjust=c.ETA*RIDGE**2*(aa[4:]@aa[4:]) if missing else 0.
    assert abs(value+adjust-c.CUT)<2.e-6,(value,adjust,c.CUT)
    result=dict(job=job,task=task,hd=str(d.name),case=str(d.version),period=p,mb=mb,ma=ma,plx=plx,k=k,
                weight=c.ETA,cut=c.CUT,eps=eps,max_change=maxnorm,test_norm=biggest,test_fraction=rat,
                grid=len(grid),cells=counts,n=n,processed=qa,calls=calls,
                control=baseline['upper_mj'],free_hi=free,free_lo=free_low,free_period=fp,
                achieved=best,ceiling=up,bracket=up/best-1.,period_lower=op,period_upper=hp,
                mass_a=13.*sz,stat=value,regularization=adjust,**{'a%d'%i:v for i,v in enumerate(aa)},
                **{'b%d'%i:v for i,v in enumerate(bb)})
    print(job,str(d.name),p,'bounds',best,up,'free',free,'n',qa,'seconds',time.perf_counter()-started,flush=True)
    if write:
        prefix=('continuous_probe_' if test else 'continuous_')+str(job)
        l.emit(prefix+'_limit',[result])
        l.emit(prefix+'_top',sorted(ex,key=lambda r:-r['upper'])[:14])
        if job==[v[0]for v in CASES].index(task):l.emit(prefix+'_partition',blocks)
    return result

if __name__=='__main__':
    if sys.argv[1] in ('check','run'):
        test=sys.argv[1]=='check'
        execute(int(os.environ['SLURM_ARRAY_TASK_ID']),.8 if test else .2,32 if test else 40,True,test)
    else:
        job=int(sys.argv[1])
        res=execute(job)
        with (l.R/f'continuous_{job}_limit.csv').open()as fp:old,=list(csv.DictReader(fp))
        for k in ('ceiling','achieved','free_hi'):
            assert abs(res[k]/float(old[k])-1.)<2.e-4,(k,res[k],old[k])
        print('Independent execution matches',job)

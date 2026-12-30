"""Common free-parallax search on AL 189 B and the field, blind to signal phase.

Report both the integrated likelihood of an arbitrary coherent 2D
sinusoid and the ranking of the target under exactly the same optical
measurement model. Use of the independent A parallax would make that
comparison asymmetric. No scan from the primary enters this test.
"""
from model import *
from scipy.special import logsumexp
from numpy.polynomial.legendre import leggauss
from fit import qtile
from collections import defaultdict
import sys,time
F=P/'field'/os.environ.get('AL_SAMPLE','')
def uniform(a,b,n):
    x,w=leggauss(n)
    return np.exp(np.log(a)+np.log(b/a)*(.5+.5*x)),np.log(w*.5)
def compute(rows,n=34,k=300,err='standard',test=None):
    t,u,v,c,y,pf,s=map(lambda key:col(rows,key),['day','u','v','colour','y','pf','scaled'])
    t-=EPOCH
    X=np.column_stack([u,v,u*t/YEAR,v*t/YEAR,c,pf])
    if len(t)<18 or np.ptp(t)<1100. or np.linalg.matrix_rank(X)<6:return
    theta=np.arctan2(u,v);dt=theta[:,None]-theta
    d=np.diag(s**2)+sum(np.cos(a*dt) for a in (3,5))
    gr=groups(t)
    g=.65*np.eye(len(t))+.35*(gr[:,None]==gr)
    Z,l,off=projector(X,d,g)
    p0=np.linalg.lstsq(X,y,rcond=None)[0]
    r=Z@(y-X@p0)
    assert np.max(abs(r-Z@y))<1.e-6
    j,w=uniform(.03,14.,n)
    h=1./(1.+l[None]*j[:,None]**2)
    a0=.5*np.log(h).sum(axis=1)-.5*h@(r*r)
    l0=logsumexp(w+a0)
    # Grid the frequency with a 1/f prior. Fractional endpoint bins.
    f=np.linspace(1./2000.,1./300.,k)
    wp=1./f;wp[[0,-1]]*=.5;wp=np.log(wp/wp.sum())
    P=1./f
    angle=TAU*t[None]*f[:,None];cs=np.cos(angle);sn=np.sin(angle)
    D=np.stack([u*cs,v*cs,u*sn,v*sn],axis=2)
    U=Z@D
    amp,wa=uniform(.03,14.,n)
    layers=[];chis=[]
    for jj,iv in enumerate(h):
        t0=iv*r
        M=U.transpose(0,2,1)@(iv[None,:,None]*U)
        val,vec=np.linalg.eigh(M)
        assert val.min()>-1e-8
        val=np.maximum(0.,val)
        g2=np.einsum('kic,ki->kc',vec,U.transpose(0,2,1)@t0)**2
        V=amp[:,None,None]**2
        scale=1.+val[None]*V
        term=.5*np.sum(g2[None]*V/scale-np.log(scale),axis=2)
        layers.append(logsumexp(term+wa[:,None],axis=0)+a0[jj]+w[jj])
        chis.append(a0[jj]+.5*np.sum(g2/(val+1.e-10),axis=1))
    lk=logsumexp(layers,axis=0)-l0
    z=logsumexp(wp+lk);post=np.exp(wp+lk-z);jj=np.argmax(lk)
    q=qtile(P,post)
    # Single-frequency support is a sensitivity test after selection.
    focus=abs(P-730.)<60.;fixed=lk[np.argmin(abs(P-730.5))]
    pred=None
    if test is not None:
        # Marginalize each nuisance and estimate the projection of the
        # externally predicted AL 189 displacement without using a field fit
        # to choose its orientation, sign or orbital frequency.
        tmp=Z@np.array(test)
        g1=h@(tmp*r);h1=h@(tmp*tmp)
        log1=g1-.5*h1
        log_fixed=logsumexp(a0+w+log1)-l0
        W=np.exp(a0+w-l0)
        pred=dict(log_fixed=log_fixed,score=W@g1,information=W@h1,scale=(W@g1)/(W@h1))
    out=dict(n=len(y),span=np.ptp(t),ng=len(set(gr)),sigma_med=np.median(s),
             period=P[jj],ln=z,ln_peak=lk[jj],ln_730=fixed,ln_near=logsumexp(wp[focus]+lk[focus])-logsumexp(wp[focus]),
             prob=post@focus,grid_low=q[1],grid_mid=q[2],grid_high=q[3],ln_max=np.max(chis)-max(a0),
             jitter=qtile(j,np.exp(w+a0-l0))[2],parallax_fit=p0[-1],**(pred or {}))
    return out
def run(batch,total):
    data=read(F/'measurements.csv')
    a=defaultdict(list)
    for r in data:a[r['source_id'],r['mode']].append(r)
    from scipy.interpolate import CubicSpline
    grid=read(P/'field'/'posterior_grid.csv')
    fn=CubicSpline(col(grid,'day'),np.column_stack([col(grid,k) for k in ('east','north')]),extrapolate=False)
    out=[]
    for i,r in enumerate(read(F/'sample.csv')):
        if (i//2)%total!=batch:continue
        g=a[r['source_id'],r['mode']]
        pm=fn(col(g,'day'))
        assert np.isfinite(pm).all()
        track=pm[:,0]*col(g,'u')+pm[:,1]*col(g,'v')
        q=compute(g,test=track,n=48,k=448)
        if not q:continue
        d=dict(r);d.update(q)
        if r['target']=='1' or i%13==0:
            c=compute(g,n=84,k=740)
            d['resolution']=abs(c['ln']-q['ln'])
            assert d['resolution']<.06,d
        out.append(d)
        print(r['source_id'],r['mode'],q['n'],round(q['period'],2),round(q['ln'],3),flush=True)
    if out:save(F/('filtered_%02d.csv'%batch),out)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

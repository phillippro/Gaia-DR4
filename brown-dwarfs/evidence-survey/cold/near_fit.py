"""Matched comparison stars at fixed Kepler shapes.

An unknown common variance and an additional source variance are
indistinguishable within any one independent track. Use unconditional
neighbours to bound their sum. Use a common mask and a proper jitter
integral for both models. A fixed-shape control rank is not the
probability of discovery in a blind search.
"""
from select_list import *
import numpy as np,os,sys
from scipy.stats import chi2,f
from scipy.special import logsumexp
from scipy.optimize import brentq
from scipy.linalg import solve_triangular
from collections import defaultdict
from functools import lru_cache
Y=365.25;T=2.*np.pi
N=P/'near'
F=P/'data/field'
def roll(t,q,d,u,v):
    period,e,t0=(float(q[k])for k in ('P','e','T'))
    M=T*((t+2455197.5+7.5*Y-t0)/period+.5);M=M%T-np.pi
    E=M+np.copysign(.85*e,M)
    for j in range(20):
        z=(E-e*np.sin(E)-M)/(1.-e*np.cos(E));E-=z
        if abs(z).max()<1.e-12:break
    assert abs(E-e*np.sin(E)-M).max()<1.e-10
    x=(np.cos(E)-e)*d;y=np.sqrt(1.-e*e)*np.sin(E)*d
    return np.c_[x*u,y*u,x*v,y*v]
def fit(A,y,b):
    s=np.sqrt(b);Z=A/s[:,None]
    Q,R=np.linalg.qr(Z);a=y/s
    v=Q.T@a
    res=a-Q@v
    chi=res@res
    c=solve_triangular(R,v)
    return chi,c,res*s,1.-np.sum(Q*Q,axis=1)
def variance(A,y,b):
    # Q_j(variance) decreases monotonically. Endpoints describe a
    # goodness-of-fit interval, truncated at the nonnegative boundary.
    n=len(y)-A.shape[1]
    def solveq(chi):
        def loss(q):return fit(A,y,b+q*q)[0]-chi
        if loss(0.)<=0.:return 0.
        return brentq(loss,0.,max(2.*np.ptp(y),100.),xtol=1.e-10)
    low,high=chi2.ppf([.05,.95],n)
    return solveq(high),solveq(n),solveq(low)
@lru_cache(None)
def grid(n):
    q,w=np.polynomial.legendre.leggauss(n)
    return (.006*np.exp(4.5*(q+1.)))**2,np.log(.5*w)
def integral(A,y,b,D,sigma,floor,steps):
    # Contrast basis eliminates common unconstrained columns. The
    # extra four columns have the normalized N(0,sigma^2) prior.
    n=len(y);Q,R=np.linalg.qr(A,mode='complete')
    U=Q[:,A.shape[1]:]
    B=U.T@(U*b[:,None]);z=U.T@y
    X=U.T@D
    j,lw=grid(steps)
    vals=[]
    for C in (B,B+sigma*sigma*X@X.T):
        h,V=np.linalg.eigh(C)
        assert h.min()>0.
        q=(z@V)**2
        var=h[None,:]+floor**2+j[:,None]
        w=-.5*(np.log(var)+q[None,:]/var).sum(1)
        vals.append(logsumexp(lw+w))
    return vals[1]-vals[0]
def dense(A,y,b,D,sigma,noise):
    # Normalized direct augmented QR at fixed extra variance, with
    # nuisance offsets removed to avoid large coordinate subtraction.
    t=np.sqrt(b+noise*noise);v=[]
    for M in [A,np.c_[A,sigma*D]]:
        X=np.c_[M,y]/t[:,None]
        if M.shape[1]>A.shape[1]:
            q=np.zeros((4,X.shape[1]));q[:,A.shape[1]:-1]=np.eye(4)
            X=np.vstack((X,q))
        Q,R=np.linalg.qr(X[:,:-1]);r=X[:,-1]-Q@(Q.T@X[:,-1])
        v.append(-np.log(abs(R.diagonal())).sum()-.5*r@r)
    U=np.linalg.qr(A,mode='complete')[0][:,A.shape[1]:]
    s=U.T@y;L=U.T@(U*(b[:,None]+noise*noise));H=sigma*U.T@D
    def d(C):return -.5*(np.linalg.slogdet(C)[1]+s@np.linalg.solve(C,s))
    q=abs(v[1]-v[0]-d(L+H@H.T)+d(L))
    return q
def clock(t,u,v,y,b,A,d,q,main):
    cond=int(q['condition']);width=float(q['width'])
    D=roll(t,q,d,u,v)
    if cond==1:A=np.c_[A,roll(t,main,d,u,v)]
    if cond==2:A=np.c_[A,u*(t/Y)**2,v*(t/Y)**2]
    W=np.c_[A,D]
    y=y-A@np.linalg.lstsq(A,y,rcond=None)[0]
    dof=len(t)-W.shape[1]
    assert dof>=4 and np.linalg.matrix_rank(W)==W.shape[1]
    q1,q2,q3=variance(A,y,b);r1,r2,r3=variance(W,y,b)
    nv=q2*q2+b;wv=r2*r2+b
    _,c0,y0,h0=fit(A,y,nv)
    _,c1,y1,h1=fit(W,y,wv)
    assert h0.min()>0. and h1.min()>0.
    amp=np.linalg.svd(c1[-4:].reshape(2,2),compute_uv=False)[0]
    delta=dict(dof=dof,plain05=q1,plain=q2,plain95=q3,orbit05=r1,orbit=r2,orbit95=r3,
         alpha=amp,loo0=np.sqrt(np.mean((y0/h0)**2)),loo1=np.sqrt(np.mean((y1/h1)**2)),
         med0=np.median(abs(y0/h0)),med1=np.median(abs(y1/h1)),max_hat=1.-h1.min())
    # Held-out visits use fixed full-sample variance estimates here.
    # No cross-validation or discovery claim uses this diagnostic.
    delta['qr']=dense(A,y,b,D,width,max(r2,.025))
    for floor in [.010,.025,.080,.200]:
        tag='%03d'%int(round(floor*1.e3))
        c0=fit(A,y,b+floor**2)[0];c1=fit(W,y,b+floor**2)[0]
        test=(c0-c1)*dof/(4.*c1)
        delta['F'+tag]=test
        delta['p'+tag]=f.sf(test,4,dof)
        delta['low'+tag]=chi2.cdf(c1,dof)
        v=integral(A,y,b,D,width,floor,128);w=integral(A,y,b,D,width,floor,224)
        delta['Z'+tag]=w
        delta['err'+tag]=abs(w-v)
    return delta,y0,y1,h0,h1
def analyze(ref,g,clock_rows,target):
    t,u,v,y,pf,c,s,z=np.array([[float(r[k]) for k in 't u v y pf colour scaled formal'.split()]for r in g]).T
    # Use measured radial motion and first-order scaling. In the
    # absence of catalogue parallax, estimate it once from this track.
    pi=ref.get('parallax','');rv=float(ref.get('radial_velocity','')or 0.)
    if pi:pi=float(pi)
    else:pi=np.linalg.lstsq(np.c_[u,v,u*t/Y,v*t/Y,c,pf],y,rcond=None)[0][-1]
    d=1.-rv*(t*86400./149597870.7)*(pi/1000.)/206264.806247
    A=np.c_[u,v,u*d*t/Y,v*d*t/Y,c,pf*d]
    key=g[0]['field'];src=g[0]['source_id']
    out=[];res=[]
    head=dict(field=key,source_id=src,target=int(target),n=len(t),ccd=sum(int(q['n'])for q in g),
                span=np.ptp(t),G=ref['phot_g_mean_mag'],dG=ref.get('dG',''),dc=ref.get('dc',''),
                distance=ref.get('distance',''),ruwe=ref['ruwe'],rv=rv,perspective_pi=pi,med_s=np.median(s),med_formal=np.median(z))
    main,=[q for q in clock_rows if q['clock']=='main']
    for q in clock_rows:
        q0,e0,e1,h0,h1=clock(t,u,v,y,s*s,A,d,q,main)
        out.append(dict(**head,clock=q['clock'],**q0))
        if q['clock']=='main':
            for x,a,b,f0,f1 in zip(g,e0,e1,h0,h1):
                res.append(dict(field=key,source_id=src,target=int(target),transit_id=x['transit_id'],t=x['t'],
                       u=x['u'],v=x['v'],s=x['scaled'],res0=a,res1=b,h0=f0,h1=f1))
    return out,res
def run(folder,field):
    meta={x['source_id']:x for x in rd(N/'sample.csv')if x['field']==field}
    targets={x['source_id']:x for x in rd(P/'input/perspective.csv')+rd(F/'g235.csv')if x['source_id']not in meta}
    # Preserve the published perspective distances if query columns
    # are null for systems routed to the non-single star catalogue.
    for x in rd(P/'input/perspective.csv'):
        if x['source_id']in targets:targets[x['source_id']]=x
    clock_rows=[r for r in rd(N/'clocks.csv')if r['field']==field]
    g=defaultdict(list)
    for f in (['times','targets'] if folder.name=='test'else ['unique','targets']):
        for a in rd(folder/(f+'.csv')):
            if a['field']==field:g[a['source_id']].append(a)
    out=[];res=[]
    for sid,v in g.items():
        if len(v)<20:continue
        reference=meta.get(sid)or targets[sid]
        a,b=analyze(reference,sorted(v,key=lambda q:float(q['t'])),clock_rows,sid not in meta)
        out+=a;res+=b
    assert len([a for a in out if a['target']])==len(clock_rows)
    print(field,len(g),len(out),max(a['qr']for a in out),max(a['err025']for a in out),flush=True)
    save(folder/('field_'+field+'.csv'),out)
    save(folder/('innov_'+field+'.csv'),res)
if __name__=='__main__':
    j=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    run(N/'test' if 'test'in sys.argv else N,sys.argv[1].split(',')[j])

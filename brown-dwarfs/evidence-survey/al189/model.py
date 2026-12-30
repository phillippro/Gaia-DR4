"""Joint AL 189 model with shared distance, Gaia scans of both, Ks positions and A RVs.

Marginalize one reference position per frame, a proper motion per source,
two colour corrections and the primary velocity offset with flat measures.
After this projection diagonalize C0+j^2 C1 once for each independent block.
Only one common scalar, the parallax correction, still connects these blocks.
Include the angular scale of the proposed Kepler motion in its coefficient.
"""
import numpy as np, math,csv,ctypes as ct,os
from pathlib import Path
from scipy.linalg import null_space,solve_triangular,cholesky,eigh
from functools import lru_cache
P=Path(__file__).resolve().parent
D=P/'data'
YEAR=365.25;EPOCH=YEAR*7.5;JD=2455197.5+EPOCH
TAU=math.tau;KV=149597870.7/86400.;MJ=1047.35
MAS=206264806.247
TAGS=['base','gaia','paw','strict','flux','scan','correl','nocorr','linear','IRfloat','bright','wide','red','year','all','short','old','ironly','blend','fast','precise','rvfree','white','plus','spread','tiny','two','decay','clock','odd','even','ptight','red2','lightgp','brightgaia','step','year2']
# Fixed blocks in B observation time. Preserve every A measurement.
CV=[a+str(i) for a in ('cv','kc') for i in range(1,8)]
TAGS.extend(CV)
def keep_cv(t,num):
    group=1+np.searchsorted([-570.,-190.,190.,570.],t)
    if num==6:return group<=3
    if num==7:return group>=3
    return group!=num
def parent(tag):
    assert tag in CV
    return 'gaia' if tag.startswith('cv') else 'base'
MODELS=['none','A','B','AB','binaryB','A_binaryB','binaryA','m13B']
SLOTS=[(),(0,),(1,),(0,1),(1,),(0,1),(0,),(1,)]
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
def save(p,rows):
    with open(p,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def col(r,k):return np.array([float(a[k]) for a in r])
sources={('A' if r['source_id']=='4649547357748828672' else 'B'):r for r in read(D/'sources.csv')}
PI=float(sources['A']['parallax']);SPEED=float(sources['A']['radial_velocity'])
def projector(x,d,g):
    # Q is an orthonormal basis for the complement of the nuisance columns.
    # Include the volume factor of the eliminated flat-prior coefficients.
    q=null_space(x.T).T
    assert len(q)==len(d)-x.shape[1] and abs(q@x).max()<5e-10
    L=cholesky(q@d@q.T,lower=True)
    u=solve_triangular(L,q,lower=True)
    lam,v=eigh(u@g@u.T)
    assert min(lam)>-1.e-6*max(1.,max(lam))
    z=v.T@u
    off=-np.log(L.diagonal()).sum()-.5*np.linalg.slogdet(x.T@x)[1]-.5*len(q)*math.log(TAU)
    return z,np.maximum(0.,lam),off
def groups(t):
    a=np.argsort(t);b=np.cumsum(np.r_[1,np.diff(t[a])>1.])
    return b[np.argsort(a)]
def block(k,tag):
    if tag in CV:
        b=block(k,parent(tag))
        if k!='B':return b
        n=b['n'];use=keep_cv(b['t'][:n],int(tag[-1]))
        sel=np.r_[use,np.ones(len(b['t'])-n,bool)]
        assert 0<sum(use)<n and all(len(set(use[v==groups(b['t'][:n])]))==1 for v in np.unique(groups(b['t'][:n])))
        return {s:(int(sum(use)) if s=='n' else z[np.ix_(sel,sel)] if s in ('d','g') else z[sel]) for s,z in b.items()}
    if k=='RV':
        r=read(D/'rv.csv')
        t=col(r,'bjd_tcb')-JD;y=col(r,'rv_kms')-SPEED
        v=np.zeros_like(t);x=np.ones((len(t),1));d=np.diag(col(r,'sigma_kms')**2)
        return dict(t=t,u=v,v=v,pf=v,y=y,d=d,g=np.eye(len(t)),x=x,ir=v,n=len(t))
    mode='strict' if tag in ('strict','plus') else 'standard'
    r=[a for a in read(D/'al.csv') if a['mode']==mode and a['body']==k]
    if k=='B' and tag in ('odd','even'):
        g=groups(col(r,'day'))
        r=[a for h,a in zip(g,r) if h%2==int(tag=='odd')]
    if tag in ('flux','plus'):
        r=[a for a in r if float(a['g_flux'])>10*float(a['g_flux_error'])]
    n=len(r)
    a=sources[k]
    t=col(r,'day')-EPOCH
    u,v,pf,to=map(lambda name:col(r,name),['u','v','pf','colour'])
    mu=u*float(a['pmra'])+v*float(a['pmdec'])
    y=col(r,'y')-pf*PI-mu*t/YEAR
    err=col(r,'formal' if tag in ('old','precise') else 'scaled')
    if tag=='old':err=np.hypot(err,.2)
    ir=[]
    if k=='B' and tag not in ('gaia','brightgaia'):
        ir=[b for b in read(D/'vista.csv') if b['images']==('paw' if tag=='paw' else 'vista') and
            b['profile']=='moffat' and (b['band']=='Ks' or tag=='all')]
        assert len(ir)==(24 if tag=='all' else 16)
        ii=len(ir)
        t=np.r_[t,np.tile(col(ir,'t'),2)];u=np.r_[u,np.ones(ii),np.zeros(ii)];v=np.r_[v,np.zeros(ii),np.ones(ii)]
        piir=np.r_[col(ir,'pfe'),col(ir,'pfn')]
        y=np.r_[y,np.r_[col(ir,'east'),col(ir,'north')]-piir*(PI-float(a['parallax']))]
        err=np.r_[err,np.r_[col(ir,'se'),col(ir,'sn')]*(1.5 if tag=='spread' else 1.)]
        pf=np.r_[pf,piir];to=np.r_[to,np.zeros(2*ii)]
    # Define position and proper motion relative to the catalogue tangent point,
    # but permit them to float freely. Apply a fixed perspective correction.
    mu=u*float(a['pmra'])+v*float(a['pmdec'])
    y+=mu*(t/YEAR)**2*SPEED/4.74047*PI/MAS
    s=(np.arange(len(t))<n);p=~s;theta=np.arctan2(u,v)
    X=[s*u,s*v,to];Xp=[t*u/YEAR,t*v/YEAR]
    cov=[]
    if ir:
        for band in sorted({b['band'] for b in ir}):
            sel=np.r_[np.zeros(n),np.tile([b['band']==band for b in ir],2)]
            X.extend([sel*u,sel*v])
        if tag=='IRfloat':X.extend([p*z for z in Xp])
        elif tag not in ('linear','old'):
            # Finite tie for an independent near-IR frame drift, mas/yr.
            cov.extend([.65*p*z for z in Xp])
    X.extend(Xp)
    if tag not in ('linear','old','white'):
        # Scan-angle nuisance. One is absorbed by the position. Allow the next
        # two odd harmonics, separately for the bright and faint component.
        for harmonic in ((2,3,4,5,6,7,8,9) if k=='B' and tag=='clock' else (3,5)):
            err_scan=(1.0 if k=='B' else .025)*(4. if tag in ('scan','clock') else 1.)
            cov.extend([s*err_scan*np.cos(harmonic*theta),s*err_scan*np.sin(harmonic*theta)])
        if k=='B' and tag in ('flux','plus'):
            f=col(r,'g_flux');f=np.r_[f/np.median(f)-1.,np.zeros(p.sum())]
            # Gaia photocentre response to measured flux, treated as a
            # sensitivity test, with a 40 mas scale per unit fractional flux.
            cov.extend([40.*f*s*u,40.*f*s*v])
    if k=='B' and tag=='step':
        tmid=np.median(t[:n])
        cov.extend([5.*s*(t>tmid)*z for z in (u,v)])
    x=np.column_stack(X)
    d=np.diag(err**2)
    if cov:
        V=np.column_stack(cov);d+=V@V.T
    if k=='B':
        d+=np.outer(pf,pf)*.012**2 # allowance for line-of-sight separation
    g=np.zeros_like(d)
    tp=t[:n];dt=abs(tp[:,None]-tp[None,:])
    b=groups(tp)
    rr=.35 if tag not in ('nocorr','linear','old','white') else 0.
    if tag in ('correl','plus'):rr=.80
    J=np.eye(n);K=(b[:,None]==b)
    g[:n,:n]=(1-rr)*J+rr*K
    if k=='B' and tag in ('fast','red','year','two','decay','red2','lightgp','year2'):
        dot=np.cos(theta[:n,None]-theta[None,:n])
        if tag in ('year','year2'):
            K=np.cos(TAU*dt/YEAR)*dot
            if tag=='year2':
                K=(K+np.cos(TAU*dt/(2.*YEAR))*dot)*.5
        elif tag in ('two','decay','red2','lightgp'):
            # Deliberately point a noise component at the fitted period.
            # It follows Gaia alone, while an actual orbit extends to Ks.
            a=dt*np.sqrt(3.)/(2.*YEAR)
            K=(1.+a)*np.exp(-a)*dot
            if tag!='red2':
                K=(dot if tag=='two' else K)*np.cos(TAU*dt/(2.*YEAR))
        else:
            a=np.sqrt(3.)*dt/(35. if tag=='fast' else 260.)
            K=dot*(1.+a)*np.exp(-a)
        f=.995 if tag in ('two','year2') else .8
        g[:n,:n]=(1.-f)*g[:n,:n]+f*K
    assert np.linalg.eigvalsh(g).min()>-1e-9
    return dict(t=t,u=u,v=v,pf=pf,y=y,d=d,g=g,x=x,ir=p.astype(float),n=n)
@lru_cache(None)
def data(tag):
    assert tag in TAGS
    out=[];buf=[]
    for k in ['A','B']+([] if tag=='rvfree' else ['RV']):
        b=block(k,tag);out.append(b)
        Z,a,off=projector(b['x'],b['d'],b['g'])
        buf.extend([np.array([Z.shape[1],Z.shape[0],off]),np.column_stack([b['t'],b['u'],b['v'],b['ir']]).ravel(),
                    np.column_stack([Z@b['y'],Z@b['pf'],a]).ravel(),Z.ravel()])
    return out,np.ascontiguousarray(np.r_[PI,len(out),np.concatenate(buf)])
def logrange(u,lo,hi):return lo*np.exp(u*np.log(hi/lo))
def periods(tag):return {'wide':(10.,3000.),'short':(10.,300.),'tiny':(1.,100.),'ptight':(600.,900.)}.get(tag,(300.,2000.))
class Model:
    def __init__(self,tag,j):
        self.tag=tag;self.j=j
        self.dat,self.buf=data(tag)
        self.slots=SLOTS[j]
        self.islight=tag in ('bright','plus','blend','lightgp','brightgaia') and j in (4,5)
        self.dim=len(self.dat)+8*len(self.slots)+2*self.islight
        self.names=['J_A','J_B']+(['J_RV'] if len(self.dat)==3 else [])
        for k in self.slots:
            self.names.extend([p+('B' if k else 'A') for p in ['P','e','phi','cosi','Omega','omega','M','q']])
        if self.islight:self.names.extend(['etaG','etaK'])
        assert len(self.names)==self.dim
        self.v=np.zeros(21);self.out=np.zeros(14)
        self.a=self.buf.ctypes.data;self.b=self.v.ctypes.data;self.c=self.out.ctypes.data
    def transform(self,u):
        x=u.copy();x[0]=logrange(u[0],.001,.7);x[1]=logrange(u[1],.03,14.)
        i=len(self.dat)
        if i==3:x[2]=logrange(u[2],.01,6.)
        for k in self.slots:
            lo,hi=periods(self.tag)
            x[i]=logrange(u[i],lo,hi)
            x[i+1]=u[i+1]*.75
            x[i+2]=TAU*u[i+2];x[i+3]=u[i+3]*2.-1.
            x[i+4:i+6]=TAU*u[i+4:i+6]
            M=(.060+.015*u[i+6]) if k else (.43+.06*u[i+6])
            if self.j in (4,5) and k==1 or self.j==6 and k==0:
                q=logrange(u[i+7],.1,1.)
            elif self.j==7:q=logrange(u[i+7],1.,13.)/(M*MJ)
            elif k:q=logrange(u[i+7],.001,.10)
            else:q=logrange(u[i+7],.03,13.)/(M*MJ)
            x[i+6:i+8]=M,q
            i+=8
        if self.islight:
            # Illustrative flux ratios q^eta, not a fitted cooling sequence.
            x[i+1]=2.+4.*u[i+1];x[i]=x[i+1]+6.*u[i]
        return x
    def pack(self,x):
        i=len(self.dat);self.v[:i]=x[:i]
        for k in self.slots:
            self.v[3+k*8:11+k*8]=x[i:i+8];i+=8
        if self.islight:self.v[19:]=x[i:]
        return self.v
    def __call__(self,x):
        self.pack(x)
        return lib.al_eval(self.a,self.b,self.c)
    def result(self,x):return self(x),self.out.copy()
p=ct.c_void_p
lib=None
if (P.parent/'lib/al189.so').is_file():
    lib=ct.CDLL(str(P.parent/'lib/al189.so'))
    lib.al_eval.argtypes=[p,p,p];lib.al_eval.restype=ct.c_double

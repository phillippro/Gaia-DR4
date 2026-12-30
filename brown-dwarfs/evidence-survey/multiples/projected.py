"""Known primary subsystem in both hypotheses. Conditional inference on the
residual orbit around A or B from the same absolute, relative and RV data.
All astrometric times are Gaia TCB days. Velocities are in km/s.
"""
import csv,ctypes as ct,os,math
import numpy as np
from pathlib import Path
from scipy.linalg import cholesky,eigh,solve_triangular
from functools import lru_cache
R=Path(__file__).resolve().parent
OUT=R.parent/'outputs'/'multiples'
Y=365.25;EPOCH=7.5*Y;JD=2455197.5+EPOCH
TAU=math.tau;MJ=1047.35;KMS=149597870.7/86400.
import paircov
NAMES=('j1559','j1633')
IDS=['1384769474242031616','5809399363316632064']
BASE=('known','A','B','AB','binaryB','B13')
TAGS=('full','strict','sky','gaia','scan','red','freepi','lin','wide','visible','catalog','xcorr','halfday',
      'node','cold','heavy','optical','short','long','formal','noisy','independent','extra','infra','test13','vtest')+paircov.TAGS
LABELS='chi pi spi alpha0 cosi0 K0phot llrv pnode mA mB alphaA alphaB KA KB lightG lightK K0 C H llsky'.split()
EXTRA='xA yA dxA dyA cA xB yB dxB dyB cB B0 G0 A0 F0 pi0'.split()
def read(f):
    with open(f) as h:return list(csv.DictReader(h))
def save(f,r):
    with open(f,'w',newline='') as h:
        a=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for t in r for k in t)));a.writeheader();a.writerows(r)
def col(r,k):return np.array([float(t[k]) for t in r])
def libfile():return Path(os.environ.get('BD_MULTIPLE',R.parent/'lib'/'multiple.so'))
@lru_cache(None)
def dll():
    a=ct.CDLL(str(libfile()))
    a.mul_ell.argtypes=[ct.c_void_p]*3;a.mul_ell.restype=ct.c_double
    return a.mul_ell
def groups(t):
    a=np.argsort(t)
    return np.cumsum(np.r_[1,np.diff(t[a])>1.])[np.argsort(a)]
def sep(M):
    # Gnomonic separation about A at the reference epoch in local east,north.
    a,b=np.deg2rad(col(M,'ra'));d,e=np.deg2rad(col(M,'dec'))
    c=np.sin(d)*np.sin(e)+np.cos(d)*np.cos(e)*np.cos(b-a)
    return np.array([np.sin(b-a)*np.cos(e),np.sin(e)*np.cos(d)-np.cos(e)*np.sin(d)*np.cos(b-a)])*206264806.247/c
def prep(k,rows,sys,tag,meta,ab):
    # Remove an arbitrary known linear motion for conditioning only. The
    # two remaining barycentric positions and motions are unconstrained.
    sig=col(meta,'parallax')[1]
    mu=np.column_stack([col(meta,'pmra'),col(meta,'pmdec')])
    scale=np.linalg.norm(ab)/sig
    if k<2:
        r=[d for d in rows if d['body']=='AB'[k]]
        t,u,v,pf,c,err,y=[col(r,s) for s in ('day','u','v','pf','colour','formal' if tag=='formal' else 'scaled','y')]
        t-=EPOCH;y-=(mu[k,0]*u+mu[k,1]*v)*t/Y
        g=groups(t);theta=np.arctan2(u,v)
        rho=.30 if tag!='independent' else 0.
        J=(1.-rho)*np.eye(len(t))+rho*(g[:,None]==g)
        V=np.diag(err**2)
        # Relative parallax zero-point uncertainty including colour.
        zero=1.5 if tag=='freepi' and k else .025
        V+=np.outer(pf,pf)*zero**2
        step=((.025,.08) if sys=='j1559' else (.045,.055))[k]
        if tag=='scan':step*=5.
        for a in (3,5):
            V+=step**2*np.cos(a*(theta[:,None]-theta))
        if tag=='red':
            x=np.abs(t[None]-t[:,None])*np.sqrt(3.)/130.
            V+=np.median(err)**2*(1.+x)*np.exp(-x)*np.cos(theta[:,None]-theta)
    else:
        r=read(R/sys/'images.csv')
        # Eastern and northern tangent coordinates. The epoch ranges of
        # rounded early measurements are accounted for as an extra noise.
        t=np.repeat(col(r,'jd')-JD,2)
        u=np.tile([1.,0.],len(r));v=1.-u;pf=c=t*0
        y=np.column_stack([col(r,'east'),col(r,'north')]).ravel()
        y-=ab[0]*u+ab[1]*v
        y-=((mu[1,0]-mu[0,0])*u+(mu[1,1]-mu[0,1])*v)*t/Y
        sx=col(r,'sigma_east');sy=col(r,'sigma_north');z=sx*sy*col(r,'rho')
        V=np.diag(np.column_stack([sx**2,sy**2]).ravel())
        V+=np.diag(np.repeat((.20*col(r,'epoch_width_d'))**2,2))
        for l,o in enumerate(z):V[2*l,2*l+1]=V[2*l+1,2*l]=o
        J=V*0.
    acc=(u*ab[0]+v*ab[1])*.5*(t/Y*TAU)**2/scale**3
    if tag=='lin':acc*=0.
    X=np.column_stack([u,v,u*t/Y,v*t/Y,c])
    static=np.column_stack([y,acc,pf,X])
    L=cholesky(V,lower=True);ld=2.*np.log(np.diag(L)).sum()
    inv=solve_triangular(L,np.eye(len(L)),lower=True)
    lam,U=eigh(inv@J@inv.T);Z=U.T@inv
    assert min(lam)>-1.e-6
    ws=np.r_[len(y),np.maximum(lam,0.),(Z@static).ravel(),Z.ravel(),np.column_stack([t,u,v]).ravel()]
    return dict(t=t,u=u,v=v,pf=pf,X=X,V=V,J=J,Z=Z,lam=lam,acc=acc,y=y,ld=ld,ws=ws)

def velocities(sys,tag):
    if sys!='j1559' or tag in ('sky','gaia','test13'):return []
    obs=read(R/sys/'visible.csv')
    out=[]
    if tag!='infra':
        for s in ('FIES','ESPaDOnS'):
            a=[r for r in obs if r['instrument']==s]
            t=col(a,'hjd_short')+2400000.+(.5 if tag=='halfday' else 0.)-JD
            out.append(np.column_stack([t,col(a,'rv_kms'),col(a,'error_kms')**2]))
    if tag not in ('visible','optical'):
        a=read(R/sys/'rv_changes.csv')
        rv=col(a,tag if tag in ('xcorr','catalog') else 'clean')
        # A common instrumental floor exceeds the worst injection-centering
        # error. The sky spectrum provides an independent check of the scale.
        v=col(a,'block_se')**2+.20**2 if tag not in ('catalog','xcorr') else np.full(len(a),.35**2)
        out.append(np.column_stack([col(a,'jd')-JD,rv,v]))
    return out
def quant(v,w):
    ix=np.argsort(v)
    return np.interp([.05,.16,.5,.84,.95],(np.cumsum(w[ix])-.5*w[ix])/w.sum(),v[ix])
class Fit:
    def __init__(self,sys='j1559',tag='full',j=0,quad=True):
        self.sys=sys;self.j=j;self.tag=tag
        assert sys in NAMES and tag in TAGS and j in range(len(BASE))
        a=NAMES.index(sys)
        self.src=meta=sorted(read(R/sys/'sources.csv'),key=lambda r:r['source_id']!=IDS[a])
        self.ab=sep(meta)
        obs=[r for r in read(R/sys/'al.csv') if r['mode']==('strict' if tag in ('strict','pairedStrict') else 'standard')]
        self.dat=[prep(k,obs,sys,tag,meta,self.ab) for k in range(3 if a==0 and tag!='gaia' else 2)]
        self.rv=velocities(sys,tag)
        z=[sum(u['ld'] for u in self.dat),len(self.dat),len(self.rv),int(quad)]
        self.buf=np.concatenate([z]+[u['ws'] for u in self.dat]+[np.r_[len(q),q.ravel()] for q in self.rv])
        if tag in paircov.TAGS:self.buf=paircov.setup(self,quad)
        self.par=np.zeros(32);self.par[8:10]=1.;self.out=np.zeros(60)
        self.bounds=[]
        def add(i,name,lo,hi,log=False):
            assert 0<=i<32 and hi>lo
            self.bounds.append((i,name,lo,hi,log))
        add(0,'J0',.004 if not a else .009,2.5 if tag!='noisy' else 45.,True)
        add(1,'J1',.007,3.,True)
        if not a:
            add(2,'P0',246.,254.,True);add(3,'T0',-19.,28.);add(4,'e0',.18,.44)
            add(5,'MA',.55,1.05)
            add(6,'MB',25./MJ,61./MJ)
        else:
            add(2,'P0',1850.,2500.,True);add(3,'T0',200.,320.);add(4,'e0',.36,.68)
            add(5,'MA',.132,.222);add(6,'MB',(.055 if tag!='heavy' else .04),(.080 if tag!='heavy' else .11))
        if tag!='lin':add(7,'depth',0.,.94)
        if len(self.dat)==3:add(8,'ir',0.,1.25)
        if self.rv:
            if tag!='node':add(9,'Kscale',1.,1.9)
            if tag!='infra':add(10,'Jvis',.05,6.,True)
            if len(self.rv)==3:add(11,'Jir',.05,6.,True)
            if tag=='infra':add(10,'Jir',.05,6.,True)
        paircov.addparam(self,add)
        self.tail=[]
        if j==4 and tag!='cold':
            add(13,'etaG',0.,6.);add(14,'etaK',2.,6.)
        for h in range(2):
            if (h==0 and j not in (1,3)) or (h and j not in (2,3,4,5)):continue
            i=16+8*h
            which='AB'[h]
            # A is a same-band kinematic stress test of a second signal.
            # Its mass scale refers to the whole unresolved A subsystem.
            limits={'short':(10.,200.),'long':(200.,1200.),'wide':(2.,2300.)}.get(tag,(10.,1000.))
            if tag in ('paired32','standard32'):limits=(28.,36.)
            add(i,'P'+which,*limits,True);add(i+1,'e'+which,0.,.75)
            add(i+2,'phi'+which,0.,TAU);add(i+3,'cosi'+which,-1.,1.)
            add(i+4,'Omega'+which,0.,TAU);add(i+5,'omega'+which,0.,TAU)
            if j==4:lo,hi=.10,1.
            elif j==5:lo,hi=1.,13.
            elif h:lo,hi=.001,.10
            else:lo,hi=.03,13.
            add(i+6,'q'+which,lo,hi,True)
            self.tail.append(h)
        self.names=[r[1] for r in self.bounds]
        self.idx=np.array([r[0] for r in self.bounds],int)
        self.dim=len(self.idx);self.ptr=(self.buf.ctypes.data,self.par.ctypes.data,self.out.ctypes.data)
    def transform(self,u):
        x=u.copy()
        for i,(_,name,lo,hi,log) in enumerate(self.bounds):
            x[i]=lo*(hi/lo)**u[i] if log else lo+(hi-lo)*u[i]
            if name=='qA' or (name=='qB' and self.j==5):
                x[i]/=MJ*x[5 if name=='qA' else 6]
        if 'etaG' in self.names:x[self.names.index('etaG')]+=x[self.names.index('etaK')]
        return x
    def populate(self,x):
        self.par[self.idx]=x
        return self.par
    def __call__(self,x):
        self.populate(x)
        return (paircov.call() if self.tag in paircov.TAGS else dll())(*self.ptr)
    def result(self,x):return self(x),self.out.copy()

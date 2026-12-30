"""Eccentric, host-resolved search in epsilon Indi B.

The likelihood integrates the frame, parallax and four Thiele-Innes
terms conditionally. A Gaussian draw in the last five ensures that the
change from the linear measure to a physical orbit prior is exact.
"""
import numpy as np
import csv,ctypes as ct,sys,hashlib
from pathlib import Path
from scipy.special import ndtri,logsumexp
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
D=Path(__file__).resolve().parent
O=D.parent/'outputs'/'indi'
T=2*np.pi;Y=365.25;J=1047.35
lo=np.array([np.log(6.),0.,-.5,np.log(.35)])
hi=np.array([np.log(20.),.9,.5,np.log(1.45)])
p0=np.array([np.log(11.),.54,-.33,np.log(.79)])
a0=.00055;a1=.14
names='chi lncond lnprior lnimportance ma mb sa sb fa fb axis ci alpha_a alpha_b plx loglik logphys logscore east north ve vn chromA chromB pi X1 X2 Y1 Y2'.split()
dim=13
selections=['full','base','plain','gaia','paired','weighted','cluster','withoutA','plates','short','legacy','wide','space','framed','exact','edge','local','moons']
def read(tag):return list(csv.DictReader(open(D/(tag+'.csv'))))
def save(tag,out):
    path=D/(tag+'.csv');path.parent.mkdir(exist_ok=True)
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for u in out for k in u)));w.writeheader();w.writerows(out)
def data(case):
    assert case in selections
    # Common observation coordinate in the Ba tangent plane at J2017.5.
    key='weighted' if case=='weighted' else 'median'
    g=[r for r in read('visits') if r['stream']==key]
    img=read('images')
    raw=-40.035*86400.*Y/149597870.7*.275/206264.806
    if case=='paired':
        from collections import Counter
        ct=Counter(r['pair'] for r in g)
        g=[r for r in g if ct[r['pair']]==2]
    if case=='base':img=[r for r in img if r['kind']=='NACO']
    if case=='gaia':img=[]
    if case=='space':img=[r for r in img if r['kind'] not in ('FORS2','Jextra')]
    if case=='edge':img=[r for r in img if not int(r['edge'])]
    buf=[]
    def append(t,u,v,y,s,pf,col,host,width,scale,group,factor):
        buf.append([t,u,v,y,s,pf,col,host,width,scale,group,factor])
    ordered=sorted(g,key=lambda r:float(r['t']))
    last=-1.e6;block=-1
    for r in ordered:
        t,u,v,y,s,pf,col,host=[float(r[k]) for k in 't x y obs sd pf col side'.split()]
        if case=='legacy':col=0.
        if t-last>1.:block+=1
        last=t
        h=block if case=='cluster' else int(r['pair'])
        append(t,u,v,y,s,pf,col,host,0.,1.-raw*t/Y,h,1.)
    for j,r in enumerate(img):
        t,u,v,y,s,d=[float(r[k]) for k in 't x y obs sd width'.split()]
        kind=r['kind']
        # Rank-1 scale or angle error per observing season. The transverse
        # coefficient uses the separation in the radial row of that night.
        k=1000+j;c=0.
        if kind=='NACO' and case not in ['plain','legacy']:
            year=int(r['label'][:4]);axis=int(r['dir'])
            dist=next(float(q['obs']) for q in img if q['kind']==kind and q['label']==r['label'] and q['dir']=='0')
            c=dist*(.001 if case=='plates' else .0005)
            k=5000+2*(year-2000)+axis
        scale=1.-raw*t/Y if case!='legacy' else 1.
        append(t,u,v,y,s,0.,0.,2 if kind=='NACO' else 3,d if case!='legacy' else 0.,scale,k,c)
    if case!='withoutA':
        q=read('primary')[7 if case=='framed' else 0]
        append(0.,0.,0.,float(q['mean']),float(q['sigma_final']),0.,0.,4,0.,1.,10001,0.)
    for h in range(2):append(0.,0.,0.,0.,.15,0.,0.,5+h,0.,1.,10002+h,0.)
    return np.ascontiguousarray(sorted(buf,key=lambda a:a[10]),dtype=float)
def orbit(t,p,e,phi):
    m=(phi+t/p+.5)%1.-.5
    m=m*T
    E=m.copy()
    for _ in range(24):
        d=(E-e*np.sin(E)-m)/(1.-e*np.cos(E))
        E-=d
        if np.max(abs(d))<1.e-13:break
    assert np.max(abs(E-e*np.sin(E)-m))<1.e-10
    return np.cos(E)-e,np.sin(E)*np.sqrt(1.-e**2)
def reflex(t,w,u,v,a):
    p,e,l,q,c,node,peri=a
    cs=np.cos(node);sn=np.sin(node);g=np.cos(peri);f=np.sin(peri)
    amp=275.*q*np.cbrt(60./J*(p/Y)**2)
    coeff=amp*np.array([[cs*g-sn*c*f,-cs*f-sn*c*g],[sn*g+cs*c*f,-sn*f+cs*c*g]])
    X,Z=orbit(t,p,e,l)
    ix=w>0.
    if ix.any():
        x,y=np.polynomial.legendre.leggauss(48)
        a1,b1=orbit(t[ix,None]+w[ix,None]*x/2.,p,e,l)
        X[ix]=a1@(y/2.);Z[ix]=b1@(y/2.)
    return np.einsum('ij,ij->i',np.c_[u,v]@coeff,np.c_[X,Z])
def design(d,x,mask):
    t,u,v,y,sd,pf,col,h,w,z,c,l=d.T
    scan=h<2;ba=h==0;bb=h==1;im=(h==2)|(h==3)
    P=np.exp(x[0]);q=np.exp(x[3]);f=q/(1.+q)
    m=z*(scan*(h-f)+im)
    a,b=orbit(t,P*Y,x[1],x[2])
    H=np.column_stack([u*scan,v*scan,u*scan*t/Y*z,v*scan*t/Y*z,
             col*ba+(h==5),col*bb+(h==6),pf*z+(h==4),u*m*a,u*m*b,v*m*a,v*m*b])
    y=y.copy()
    if mask&1:y-=z*(ba.astype(float)-im)*reflex(t,w,u,v,x[13:20])
    if mask&2:y-=z*(bb|im)*reflex(t,w,u,v,x[20:27])
    return H,y
def errors(d,j):
    h=d[:,7];k=d[:,10];g=d[:,11]*np.where(h<2,j[2],1.)
    s=d[:,4]**2+(h==0)*j[0]**2+(h==1)*j[1]**2+(h==2)*j[3]**2
    return np.diag(s)+np.outer(g,g)*(k[:,None]==k)
def root(d,legacy=False):
    # Only construct an integration proposal. Its density is divided out
    # of every sample. No binary estimates enter again as prior data.
    C=errors(d,[0.,0.,.50,0.])
    W=np.linalg.inv(np.linalg.cholesky(C))
    def fun(x,extra=False):
        H,y=design(d,x,0)
        # The older model used perspective scaling only for proper
        # motion and parallax. Replicate that convention for its audit.
        if legacy:H[:,7:]/=d[:,9:10]
        A=W@H;b=W@y
        fit=np.linalg.lstsq(A,b,rcond=None)[0]
        if extra:return fit
        return b-A@fit
    s=least_squares(fun,p0,bounds=(lo,hi),xtol=2.e-12,ftol=2.e-12)
    cov=np.linalg.inv(s.jac.T@s.jac)
    if legacy:
        return s.x,fun(s.x,True),s.fun@s.fun,cov
    return s.x,cov
def window(case):
    if case=='short':return 1.,10.
    if case=='wide':return 180.,300.
    if case=='local':return 60.,130.
    if case=='moons':return 10.,130.
    return 10.,180.
def pos(key,rep,j):return O/f'{key}_{rep}_{j}.npz'
class Setup:
    def __init__(self,key,shared=None):
        self.key=key
        self.d=data(key)
        self.center,V=root(self.d) if shared is None else shared
        self.L=np.linalg.cholesky(V)
        self.W=np.linalg.inv(self.L);self.lnvol=np.log(self.L.diagonal()).sum()
        self.width=np.log(hi-lo).sum()
        self.args=np.ascontiguousarray(np.r_[self.center,self.W.ravel(),self.lnvol,self.width])
        self.range=window(key)
        self.factor=0. if key=='legacy' else 1.
        self.meta=None
        lib=ct.CDLL(str(D.parent/'lib'/'indi.so'));p=ct.c_void_p;iv=ct.c_int
        lib.ind_new.restype=p;lib.ind_new.argtypes=[iv,p,p]
        lib.ind_one.argtypes=[p,p,iv,p];lib.ind_one.restype=ct.c_double
        lib.ind_many.argtypes=[p,iv,p,iv,p,p];lib.ind_many.restype=iv
        lib.ind_free.argtypes=[p];lib.ind_free.restype=None
        self.lib=lib;self.ptr=lib.ind_new(len(self.d),self.d.ctypes.data,self.args.ctypes.data)
    def __del__(self):
        if getattr(self,'ptr',None):self.lib.ind_free(self.ptr)
    def draw(self,U):
        u=U.copy()
        j=np.searchsorted([.56,.80,.92],u[0])
        u[0]=(u[0]-[0.,.56,.80,.92][j])/[.56,.24,.12,.08][j]
        x=u.copy()
        if j==3:x[:4]=lo+(hi-lo)*u[:4]
        else:x[:4]=self.center+[1.7,5.,20.][j]*(self.L@ndtri(np.clip(u[:4],1.e-16,1.-1.e-16)))
        if not self.factor:x[4:8]=[0.,0.,.5,0.]
        else:x[4:8]=[.01*500.**u[4],.01*1200.**u[5],.025*80.**u[6],.01*300.**u[7]]
        x[8:13]=ndtri(u[8:13])
        l,h=self.range
        for i in range(13,len(x),7):
            x[i]=l*(h/l)**u[i];x[i+1]=.6*u[i+1]
            x[i+3]=a0*(a1/a0)**u[i+3]
            x[i+4]=2.*u[i+4]-1.
            x[i+5:i+7]*=T
        return x
    def many(self,x,mask):
        x=np.ascontiguousarray(x,dtype=float)
        assert x.shape[1]==DIMS and len(x)>0
        z=np.zeros((len(x),32));r=np.empty(len(x))
        assert self.lib.ind_many(self.ptr,len(x),x.ctypes.data,mask,z.ctypes.data,r.ctypes.data)==0
        assert np.isfinite(r).all()
        return r,z[:,:len(names)]
    def single(self,p,mask):
        return self.lib.ind_one(self.ptr,p.ctypes.data,mask,None)
    def check(self,x,j):
        H,y=design(self.d,x,j);C=errors(self.d,x[4:8])
        L=np.linalg.cholesky(C)
        X=solve_triangular(L,H,lower=True);z=solve_triangular(L,y,lower=True)
        Q,R=np.linalg.qr(X)
        b=np.linalg.solve(R,Q.T@z)
        chi=np.sum((z-X@b)**2)
        den=-.5*(len(X)-len(b))*np.log(T)-np.log(L.diagonal()).sum()-np.log(abs(R.diagonal())).sum()
        R*=np.sign(R.diagonal())[:,None]
        b+=np.linalg.solve(R,np.r_[np.zeros(6),x[8:13]])
        axis,minor=np.linalg.svd(b[7:].reshape(2,2),compute_uv=False)
        ci=np.linalg.det(b[7:].reshape(2,2))/axis**2
        pi=b[6];m=(axis/pi)**3/np.exp(2*x[0]);q=np.exp(x[3])
        prior=np.log(3./(50.*np.log(.16/.075)*T*T*axis**4*(1.-ci*ci)))
        z=np.linalg.solve(self.L,x[:4]-self.center)
        c=np.array([1.7,5.,20.])
        wt=np.log([.56,.24,.12])-2.*np.log(T)-4.*np.log(c)-self.lnvol-.5*(z@z)/c**2+self.width
        weight=-logsumexp(np.r_[wt,np.log(.08)])
        w=np.array([m/(1.+q),q*m/(1.+q)])
        alpha=275.*x[[16,23]]*np.cbrt(60./J*(x[[13,20]]/Y)**2)*np.array([bool(j&1),bool(j&2)])
        frac=alpha/(pi*np.cbrt(w*(x[[13,20]]/Y)**2))
        ll=den-.5*chi
        return np.r_[chi,den,prior,weight,w*J,w*frac*J,frac,axis,ci,alpha,pi,ll,ll+prior,ll+prior+weight,b]
DIMS=27
idle=np.array([62.,.2,.5,.005,0.,0.,0.])
def expand(x,j):
    p=np.r_[x[:dim],idle,idle]
    if j&1:p[13:20]=x[13:20]
    if j&2:p[20:27]=x[-7:]
    return p
def match(x,source):
    # Flip longitude of the ascending node at fixed I and pericenter.
    # Only velocity is invisible here. On the sky the orbit changes sign.
    i=13 if source==1 else 20;k=33-i
    y=x.copy();y[...,k:k+7]=x[...,i:i+7];y[...,k+5]=(y[...,k+5]+np.pi)%T
    return y
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def validate():
    r=np.random.default_rng(287516)
    x,b,chi,C=root(data('legacy'),True)
    p,q=np.exp(x[0]),np.exp(x[3]);tp=2017.5-(1.+x[2])*p
    # The stellar parallax compression omitted the independent QR residual.
    chi+=float(read('primary')[0]['chi'])
    print('Reference',p,q,b[6],tp,chi,flush=True)
    # Pseudo-observations have no residual in the legacy colour model.
    ref=[11.02128539617023,.7914217051874952,274.79587525216715,2010.1589958748084,208.62913116767157]
    np.testing.assert_allclose([p,q,b[6],tp,chi],ref,rtol=0.,atol=1.e-4)
    tests=[]
    for tag in ['full','legacy','base','weighted','cluster','paired','withoutA','short','wide','plates','gaia','space']:
        h=Setup(tag)
        for m in range(4):
            qc=[];clone=[]
            for _ in range(1000):
                u=r.uniform(.001,.9999,DIMS);u[0]*=.80
                p=h.draw(u)
                if tag=='short':p[[13,20]]=[1.003,1.363];p[[14,21]]=.596
                score=h.single(p,m)
                if score<-1.e80:continue
                a,b=h.many(p[None],m)
                assert abs(a[0]-score)<1.e-9
                ref=h.check(p,m)
                err=max(abs(ref-b[0]));qc.append(err)
                assert err<.00006,(tag,m,err,ref,b[0])
                s=h.d;ix=(s[:,7]==2)|(s[:,7]==3)
                if ix.any():
                    t,u,v,w=s[ix,0],s[ix,1],s[ix,2],s[ix,8]
                    y=match(p,1)
                    d=reflex(t,w,u,v,p[13:20])+reflex(t,w,u,v,y[20:27])
                    clone.append(max(abs(d)))
                if len(qc)==6:break
            assert len(qc)==6
            tests.append(dict(key=tag,j=m,n=len(qc),max_error=max(qc),clone_error=max(clone or [0.]),nrow=len(h.d)))
        print(tag,tests[-1],flush=True)
    save('validation',tests)
if __name__=='__main__':validate()

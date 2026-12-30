"""Exact wide Keplerian likelihood for each short arc. GQ Lup has KPIC
velocities on B and a single CRIRES differential datum. The other four
have Gaia velocities on A, two also have C-A and HD 1160 has absolute C scans.
Linear offsets, proper motion and colour nuisance terms are integrated out.
Additional bodies are signed, finite-mass Keplerians with free geometry.
"""
from pathlib import Path
import numpy as np,csv,sys,time,ctypes as ct
from scipy.linalg import solve_triangular
from scipy.special import ndtr,ndtri,logsumexp
from scipy.stats import qmc
D=Path(__file__).resolve().parent
R=D/'tables';R.mkdir(exist_ok=True)
O=D.parent/'outputs'/'young'
keys=['gqlup','hd1160','hr3549','hip64892','hip81208']
hosts=['','A','B','AB','AA']
M=1047.35;Y=365.25;AU=149597870700.;TAU=2.*np.pi
def write(fn,rows):
    with (R/(fn+'.csv')).open('w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def read(fn):
    with (R/(fn+'.csv')).open() as f:return list(csv.DictReader(f))
lib=ct.CDLL(str(D/'arc.so'))
ptr=ct.c_void_p;it=ct.c_int
lib.series.argtypes=[it,it,ptr,ptr,ct.c_char_p,ptr,ptr,ptr,it]
lib.series.restype=None
def ad(x):
    assert x.flags.c_contiguous and x.dtype==np.float64
    return x.ctypes.data
def trunc(a,b,lo,hi,u):
    l,h=ndtr((np.array([lo,hi])-a)/b)
    return a+b*ndtri(l+u*(h-l))
def proj(C,H):
    U=solve_triangular(np.linalg.cholesky(C),np.eye(len(C)),lower=True)
    Q,T=np.linalg.qr(U@H)
    ld=np.log(abs(np.diag(T))).sum()-np.log(np.diag(U)).sum()
    return U-Q@(Q.T@U),ld
def wquant(x,w,q=[.16,.5,.84]):
    ix=np.argsort(x);a=w[ix]
    return np.interp(q,(np.cumsum(a)-.5*a)/a.sum(),x[ix])
class Short:
    def __init__(self,k,case='base'):
        self.k=k;self.case=case;self.gq=k=='gqlup'
        stem=k+'_strict' if case=='strict' else k
        with np.load(D/'data'/(stem+'.npz'),allow_pickle=False) as f:
            d=dict(f)
        if k=='gqlup' and case in ('relative200','relative400','relative800'):
            # Replace the cross-epoch difference with two measured relative
            # velocities. The activity / template scale is an assumption.
            with (D/'data'/'gqlup_crires.csv').open() as f:a=list(csv.DictReader(f))
            v=np.array([float(r['relative_mps']) for r in a])
            e=np.array([float(r['relative_error_mps']) for r in a])
            assert len(v)==2 and d['category'][-1]==7 and np.diff(v).item()==d['y'][-1]
            d['y']=np.r_[d['y'][:-1],v]
            d['t']=np.r_[d['t'][:-1],[float(r['mjd']) for r in a]]
            d['category']=np.r_[d['category'][:-1],8,8]
            for key in ['lag','rv_days','ux','uy','pf']:d[key]=np.r_[d[key][:-1],0,0]
            H=d['H'];assert not H[-1].any()
            d['H']=np.vstack([H,H[-1]])
            from scipy.linalg import block_diag
            d['C']=block_diag(d['C'][:-1,:-1],np.diag(e**2+float(case[8:])**2))
        self.d=d
        self.cc=float(d['mc'])
        self.take=np.ones(len(d['y']),bool)
        classifier=d['category']
        sel=self.take
        if case=='noC':sel[(classifier==1)|(classifier==4)]=False
        if case=='noRV':sel[classifier>=5]=False
        if case=='noCross':sel[classifier==7]=False
        if case=='noAL':sel[(classifier==2)|(classifier==3)|(classifier==4)]=False
        if case.startswith('skiprv'):sel[d['rv_days']==int(case[6:])]=False
        if case.startswith('skipim'):
            x=int(case[6:]);sel[2*x:2*x+2]=False
        if case=='noGaia':sel[(classifier==2)|(classifier==4)]=False
        self.y=d['y'][sel];self.n=n=len(self.y)
        self.H=H=d['H'][sel];self.H=H[:,np.any(H!=0.,axis=0)]
        self.C=d['C'][sel][:,sel].copy()
        self.t=t=d['t'][sel]
        self.e=ux=d['ux'][sel];self.u=uy=d['uy'][sel];self.pf=pf=d['pf'][sel]
        self.cat=cat=classifier[sel]
        self.packed=np.ascontiguousarray(np.r_[n,d['tref'],d['pivot'],d['mc'],d['cc'],np.c_[t,ux,uy,pf,cat,d['lag'][sel]].ravel()],dtype=float)
        self.ga=cat==2;self.dv=cat==6
        cam=d['cam'][sel[:2*len(d['cam']):2]]
        self.image=np.arange(2*len(cam))
        assert np.array_equal(self.image,np.where(cat<2)[0])
        self.bg=bg=np.repeat(cam=='GRAVITY',2)
        self.jB=np.where(bg)[0];self.jC=np.where(~bg)[0]
        # Camera zero points shared by all its measurements, in each axis.
        self.extra=np.zeros_like(self.C)
        self.extra[:len(bg),:len(bg)]=np.kron(cam[:,None]==cam,np.eye(2))*np.where(bg[:,None],.020,.45)**2
        self.ag=np.where(self.ga)[0]
        g=np.cumsum(np.r_[0,np.diff(t[self.ga])>4]) if len(self.ag) else np.array([])
        self.batch=np.ix_(self.ag,self.ag);self.group=g[:,None]==g
        self.ra=np.where(cat==5)[0]
        days=d['rv_days'][sel][self.dv]
        self.br=np.ix_(self.dv,self.dv);self.nights=days[:,None]==days
        # A short-arc tangent chart only supplies the proposal. Two-body
        # propagation is exact in every final weight.
        dt=(t-d['pivot'])/Y
        beta=d['mb']/(M*d['ma']+d['mb'])
        z=np.select([cat==0,cat==1,(cat==2)|(cat==3)],[1.,beta,-beta],0.)
        self.T=np.c_[z*ux,z*uy,z*ux*dt,z*uy*dt,pf]
        g=np.flatnonzero((cat==0)&np.isin(np.arange(n),self.jB))[::2]
        assert len(g)>=2
        val=self.y.reshape(-1)[:self.image.size].reshape(-1,2)
        co=np.linalg.lstsq(np.c_[np.ones(len(g)),dt[g]],val[g//2],rcond=None)[0]
        self.guess=np.r_[co.ravel(),d['plx']]
        self.omit_vel=case=='noRV'
        self.L=[.003,.05,.004,50. if self.gq else 250.]
        self.U=[3.,8.,.7 if self.gq else .2,1600. if self.gq else 7000.]
        if self.gq:self.L+=[.012];self.U+=[.80]
        self.lo=np.log(self.L);self.span=np.log(self.U)-self.lo
        if case=='tight':self.span[0]=np.log(.10/.003)
        self.nnoise=len(self.lo)
        self.zaxis=1 if self.cc>0. else 0
        self.coord=[0,1,2,3,8]
        self.j0=d['j0']
        self.xref=np.array([*self.guess[:4],1.,0.,d['ma'],d['mb'],d['plx'],1.])
    def evaluate(self,X,h,rough=0):
        x=np.ascontiguousarray(X,dtype=float);n,d=x.shape
        assert d==10+7*len(h) and h in hosts
        m=np.zeros((n,8));p=np.zeros(n);out=np.zeros((n,self.n))
        lib.series(n,d,ad(self.packed),ad(x),h.encode(),ad(out),ad(m),ad(p),rough)
        return out,m,p
    def covariance(self,a,legacy=False):
        C=self.C.copy()
        if not legacy:C+=self.extra
        C[self.jB,self.jB]+=a[0]**2;C[self.jC,self.jC]+=a[1]**2
        C[self.batch]+=a[2]**2*self.group
        C[self.ra,self.ra]+=a[3]**2
        if self.gq:
            C[self.br]+=a[3]**2*self.nights
            C[self.ag,self.ag]+=a[4]**2
        return C
    def dim(self,h):return 4+self.zaxis+7*len(h)+6
    def sample(self,u,h):
        d=self.d
        n=len(u)
        assert u.shape==(n,self.dim(h))
        x=np.tile(self.xref,(n,1))
        # Uniform over bound velocities and sinh proposal for both signs
        # of radial distance. Include the exact Jacobians in the weights.
        R=np.arcsinh(160.)
        x[:,4]=np.sinh(R*(2.*u[:,0]-1.))
        x[:,5]=2.*u[:,1]-1.
        x[:,6]=trunc(d['ma'],d['sma'],.3,4.,u[:,2])
        x[:,7]=trunc(d['mb'],d['smb'],3.,150.,u[:,3]) if self.case!='flat' else 3.*np.exp(np.log(50.)*u[:,3])
        if self.cc:x[:,9]=6.*u[:,4]-3.
        log=np.log(4.*R*np.hypot(1.,x[:,4]))
        if getattr(self,'cauchy',False):
            L=.82
            x[:,4]=L*np.tan(np.pi*(u[:,0]-.5))
            log=np.log(2.*np.pi*L*(1.+(x[:,4]/L)**2))
        j=4+self.zaxis
        if h:
            low=[];high=[]
            for t in h:
                low.extend([np.log(10.),np.log(.03 if t=='A' else .001),0.,-1.,0.,0.,0.])
                high.extend([np.log(1000.),np.log(13. if t=='A' else .10),.8,1.,TAU,TAU,TAU])
            x=np.column_stack([x,np.asarray(low)+u[:,j:-6]*np.subtract(high,low)])
        return x,log
    def draw(self,a,u,h,retain=False):
        C=self.covariance(a)
        P,ld=proj(C,self.H)
        # Proposal conditional mean matches the short-arc polynomial and
        # the individual extra bodies, using all channels jointly.
        J=P@self.T
        scales=np.ones(5)*1.e-10
        if self.case=='noAL':scales[-1]=4.
        G=J.T@J+np.diag(scales)
        L=np.linalg.cholesky(np.linalg.inv(G))
        x,log=self.sample(u,h)
        rough=self.evaluate(x,h,1)[0]
        center=self.guess-(rough-self.y)@((J.T@P).T)@(L@L.T)
        g=ndtri(u[:,-5:])
        s=np.where(u[:,-6]>.12,1.08,2.70)
        step=g*s[:,None]
        norm=np.sum(step*step,axis=1)
        density=np.logaddexp(-.5*norm/1.08**2+np.log(.88)-5.*np.log(1.08),
                              -.5*norm/2.7**2+np.log(.12)-5.*np.log(2.7))
        log+=np.log(np.diag(L)).sum()+2.5*np.log(TAU)-density
        x[:,self.coord]=center+step@L.T
        out,meta,w=self.evaluate(x,h)
        valid=w>-1.e50
        r=(out[valid]-self.y)@P.T
        w[valid]+=log[valid]-ld-.5*(r*r).sum(1)
        if retain:return x,meta,w,log,ld,out,P
        return x,meta,w


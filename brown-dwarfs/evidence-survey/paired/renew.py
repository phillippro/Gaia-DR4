"""Independent integrations for the four paired stellar orbits that
showed poor agreement across nested sampling runs. One target per process.
Use the original likelihood, priors and host-specific displacement operator.
"""
from pathlib import Path
import os,sys,math,time,csv
from collections import defaultdict
import numpy as np
from scipy.special import ndtri,ndtr,logsumexp,expit
from scipy.optimize import brentq
import likelihood as ll
import search as sr
import ctypes as ct
E=Path(__file__).resolve().parent.parent
Y,T,J=ll.Y,ll.T,ll.J
D=E/'paired'/'renewal'
OUT=E/'outputs'/'renewal'
CASES=dict(j15=('duals','j1520',2),
           cir=('anchored','bcir-hip',2),
           hy=('contrast','hd37216-hip-ground-smallA-aged',2),
           bc=('coexisting','hd89744-ground-hip-matched-withc-java',3),
           inner=('coexisting','hd89744-ground-hip-matched-withc-inside-java',3))
key0=None
def init(key):
    global key0,LIB,H
    if key0:
        assert key==key0
        return
    key0=key
    kind='trend' if key in ('cir','hy') else 'base'
    LIB=ll.lib('renew_'+kind+'.so')
    I,C=ct.c_int,ct.c_void_p
    LIB.renew_many.argtypes=[C,I,I,C,I,I,C,C]
    LIB.renew_many.restype=None
    if kind=='trend':
        sys.path.insert(0,str(E/'extended'))
        if key=='cir':from anchors import Anchored as H
        else:from contrast import Fit as H
    elif key=='j15':H=ll.Likelihood
    else:
        import coexisting as co
        import planetary
        for fn in [LIB.ps_planet,LIB.ps_withc]:
            fn.argtypes=LIB.ps_eval.argtypes;fn.restype=ct.c_double
        planetary.engine=co.engine2=lambda:LIB
        H=co.Matched
class Eval:
    def __init__(self,key,j):
        init(key)
        self.folder,self.case,self.reps=CASES[key]
        self.h=h=H(self.case,j)
        self.key=key;self.j=j
        self.bc=key in ('bc','inner')
        self.d=h.dim;self.k=h.dim-7*len(h.planets)
        assert not h.law and len(h.u)>=60
        assert self.k==(21 if self.bc else 11 if h.close else 2+len(h.src))
        assert h.close==(key=='j15')
        if self.bc:assert self.k==h.iExtra and h.plus
        self.ref=h.u.copy()
        self.called=0
    def known(self,U,p):
        # Same prior mixture as accelerate_b.Improved. The second planet c
        # is free in all models and sampled from its original physical prior.
        h=self.h;k=h.iSig
        u=U[:,k+np.array([0,1,2,3,6])].copy()
        cos=U[:,k+4]
        prior=u[:,0]<h.prior
        u[prior,0]/=h.prior
        def o(z,c):
            return (.5*np.log(4.*c*(1.-c)/(1.-(.8*z[:,1])**2))-z[:,0]*np.log(264./250.)/3.)/np.log(100.)
        u[prior,3]+=o(u[prior],cos[prior])
        v=np.zeros_like(u)
        v[prior]=(u[prior]-h.mu)@h.inv.T
        a=np.flatnonzero(~prior)
        if len(a):
            k0=np.searchsorted(h.ct[1:3],u[a,0],side='right')
            x=u[a].copy()
            x[:,0]=(x[:,0]-h.ct[k0])/h.wt[k0]
            v[a]=h.scales[k0,None]*ndtri(np.clip(x,1.e-16,1.-1.e-16))
            u[a]=h.mu+v[a]@h.L.T
        w=-np.log(h.prior+np.exp(np.sum(v*v,axis=1)[:,None]*h.mul)@h.cf)
        ok=((u[:,[0,1,2,4]]>0.)&(u[:,[0,1,2,4]]<1.)).all(1)
        u[~ok]=.5
        u[:,3]-=o(u,cos)
        ok&=(u[:,3]>0.)&(u[:,3]<1.)
        w[~ok]=-np.inf
        P=250.*(264./250.)**u[:,0];M=h.meta[2]
        p[:,80:87]=np.column_stack((P,.80*u[:,1],(u[:,2]+h.shift[0])%1.,.001*100.**u[:,3]*(M*(P/Y)**2)**(1./3.),
                          2*cos-1.,T*U[:,k+5],T*((u[:,4]+h.shift[1])%1.)))
        a=U[:,k+7:k+14]
        P=h.crange[0]*(h.crange[1]/h.crange[0])**a[:,0]
        p[:,88:95]=np.column_stack((P,.8*a[:,1],a[:,2],(M*(P/Y)**2)**(1./3.)*(.1*300.**a[:,3])/(M*J),
                      2*a[:,4]-1.,T*a[:,5],T*a[:,6]))
        return w
    def vector(self,U):
        h=self.h
        assert self.d==U.shape[1] and U.min()>0. and U.max()<1.
        p=np.tile(self.ref,(len(U),1));w=np.zeros(len(U))
        i=0
        if h.close:
            p[:,0]=h.prange[0]*(h.prange[1]/h.prange[0])**U[:,0]
            p[:,1]=.85*U[:,1];p[:,2]=U[:,2]-.5;p[:,3]=h.qrange[0]*(h.qrange[1]/h.qrange[0])**U[:,3]
            i=4
        p[:,4:6]=.012*np.exp(math.log(50./.012)*U[:,i:i+2]);i+=2
        for k,s in enumerate(h.src):
            a,b=(.005,10.) if s=='Gaia' else (.0004,1.)
            p[:,49+k]=a*np.exp(np.log(b/a)*U[:,i]);i+=1
        if h.close:p[:,36:41]=ndtri(U[:,i:i+5]);i+=5
        if self.bc:w=self.known(U,p);i+=14
        assert i==self.k
        for pos,a,b in h.bound:
            z=U[:,i:i+7]
            P=h.period[0]*np.exp(h.lb*z[:,0])
            p[:,pos:pos+7]=np.column_stack((P,.8*z[:,1],z[:,2],a*(P/Y)**(2./3.)*np.exp(b*z[:,3]),
                                              2.*z[:,4]-1.,T*z[:,5],T*z[:,6]))
            i+=7
        assert i==self.d
        return np.ascontiguousarray(p),w
    def __call__(self,U,details=False):
        p,w=self.vector(U)
        a=np.zeros(len(U));m=np.zeros((len(p),12))
        LIB.renew_many(self.h.ptr,len(U),p.shape[1],p.ctypes.data,self.j,int(self.bc),a.ctypes.data,m.ctypes.data)
        self.called+=len(U)
        a+=w;a[(a<-1.e70)|~np.isfinite(a)]=-np.inf
        return (a,p,m,w) if details else a
    def archive(self,r,parts=False):
        z=E/'outputs'/self.folder/(self.case+'_'+str(self.j)+'_'+str(r%self.reps)+'.npz')
        with np.load(z) as d:
            if parts:return d['U'],d['ll'],d['w'],float(d['logz']),d['p'],d['meta']
            return d['U'],d['ll'],d['w'],float(d['logz'])
def validate(key,archive=False):
    rng=np.random.default_rng(67841)
    reports=[]
    for j in range(4):
        h=Eval(key,j);q=h.h
        diffs=[]
        U=rng.uniform(.017,.983,(96,h.d))
        if archive:
            a,b,w,ln,p,m=h.archive(0,True)
            ix=rng.choice(len(b),size=256,p=w)
            U=np.r_[U,a[ix]]
        L,P,M,W=h(U,True)
        n=0
        for i,u in enumerate(U):
            t,p1,m1=q.get(u)
            if np.isfinite(W[i]):
                assert abs(t)<1.e70 or L[i]==-np.inf
                if t>=-1.e70:
                    e=abs(t-L[i])
                    v=np.max(abs(p1-P[i]))
                    d=np.max(abs(m1[[4,5,6,7,36,37,38,39,40,50,51,9]]-M[i]))
                    assert e<.00004 and v<2.e-8 and d<.00003,(key,j,e,v,d)
                    diffs.append([e,v,d]);n+=1
            else:assert t<-1.e70
        if archive:
            v=np.max(abs(b[ix]-L[-len(ix):]));assert v<2.e-5,(key,j,v)
            s=np.max(abs(p[ix]-P[-len(ix):]));assert s<.000001
        else:v=s=0.
        e,b,d=np.max(diffs,axis=0) if diffs else [0.,0.,0.]
        z=dict(key=key,j=j,n=n,ell=e,param=b,derived=d,saved=v,savedp=s)
        print(z,flush=True);reports.append(z)
        if archive:assert n>=len(ix)
    D.mkdir(parents=True,exist_ok=True)
    ll.write(D/('check_'+key+('_pi' if archive else '_local')+'.csv'),reports)
if __name__=='__main__':
    if sys.argv[1]=='check':validate(sys.argv[2],len(sys.argv)>3)


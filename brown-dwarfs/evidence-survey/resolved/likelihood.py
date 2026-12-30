"""Full joint prior and an independent dense evaluator for SCR J1845."""
import numpy as np
import csv,ctypes as ct,math,os
from pathlib import Path
from scipy.special import ndtri,logsumexp
P=Path(__file__).resolve().parent
D=P/'data'
J=1047.35;Y=365.25;T=math.tau;KV=149597870.7/86400.
A,B='6439125097427143808','6439125097428575360'
pointer=ct.c_void_p
engine=ct.CDLL(str(P.parent/'lib'/('scr_track.so' if os.environ.get('SCR_FIXED')=='1' else 'scr.so')))
engine.scr_data.argtypes=[ct.c_int]*3+[pointer]*3
engine.scr_data.restype=pointer
engine.scr_free.argtypes=[pointer];engine.scr_free.restype=None
engine.scr_eval.argtypes=[pointer,pointer,ct.c_int,pointer]
engine.scr_eval.restype=ct.c_double
def read(f):return list(csv.DictReader(open(f)))
def write(f,items):
    with open(f,'w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(items[0]));w.writeheader();w.writerows(items)
def orbit(days,p,e,t):
    M=T*((days/p+t+.5)%1.-.5);E=M.copy()
    for k in range(18):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    assert max(abs(E-e*np.sin(E)-M))<2.e-12
    co,si=np.cos(E),np.sin(E)
    b=np.sqrt(1.-e**2);k=T/p/(1.-e*co)
    return np.array([co-e,b*si]),np.array([-si*k,b*co*k])
def rotate(t):
    p,e,ph,amp,ci,O,w=t
    return amp*np.array([[np.cos(O),-np.sin(O)*ci],[np.sin(O),np.cos(O)*ci],
                         [0.,np.sqrt(1-ci*ci)]])@np.array([[np.cos(w),-np.sin(w)],[np.sin(w),np.cos(w)]])
def minimum_and_maximum(k,lim=.10):
    # Inclusive ranges of the apparent amplitude for P=1 yr. Independent of
    # the Gaussian astrometry proposal conditional on the 4 wide elements.
    if k==0:
        lo,hi=.08/2.2,.225/1.1
        a,b=225.*.03/(J*hi**(2./3)),280.*13./(J*lo**(2./3))
        return a,b,math.log(math.log(b/a)/math.log(13./.03))
    lo,hi=.08/11.,.225*1.2/2.2
    a,b=225.*.001*lo**(1./3),280.*lim*hi**(1./3)
    return a,b,math.log(math.log(b/a)/math.log(lim/.001))
def inputs(which):
    scans=read(D/'scans.csv')
    if which!='allpeaks':scans=[r for r in scans if r['multi']=='False']
    if which=='paired':scans=[r for r in scans if r['sid']==A or r['paired']=='True']
    if which=='omit':scans=[r for r in scans if r['tid']!='60760371612357243']
    def row(r):
        ss=float(r['formal'])
        if which not in ['quoted','sibling'] and r['sid']==B:
            ss*=max(1.,math.sqrt(float(r['red'])))
        return (float(r['days']),float(r['east']),float(r['north']),float(r['value']),ss,
                float(r['pf']),float(r['colour']),int(r['sid']==B))
    z=[row(r) for r in scans];ng=len(z)
    images=read(D/'images.csv')
    if which=='old':images=images[:4]
    if which=='noERIS':images=[r for r in images if r['mode']!='ERIS']
    if which=='noImages':images=[]
    nm=len(images);ni=2*nm
    cov=np.zeros((ni,ni));modes=['NACO','ERIS']
    for j,r in enumerate(images):
        v=float(r['rho']);a=np.deg2rad(float(r['pa']))
        z.append((float(r['days']),np.sin(a),np.cos(a),v,0.,0.,0.,1.))
        cov[j,j]=float(r['sr'])**2
    for j,r in enumerate(images):
        a=np.deg2rad(float(r['pa']))
        z.append((float(r['days']),np.cos(a),-np.sin(a),0.,0.,0.,0.,1.))
        cov[j+nm,j+nm]=float(r['st'])**2
    for typ in modes:
        for k,part in enumerate(('rs','rt')):
            w=np.zeros(ni)
            w[k*nm:(k+1)*nm]=[float(r[part]) if r['mode']==typ else 0. for r in images]
            cov+=np.diag(w*w) if which=='independent' else np.outer(w,w)
    if which=='double':cov*=4.
    z=np.array(z)
    # First-order perspective scaling at 4 pc, v_r=-18.2 km/s.
    scale=1.+18.2*z[:,0]/KV*.250/206264.806
    z=np.column_stack((z,scale))
    vv=[(float(r['days']),float(r['rv']),float(r['sigma']),float(r['inst']=='RVS'))
        for r in read(D/'velocity.csv') if which not in ['noRV','sibling'] and (r['inst']=='CRIRES' or which=='rvs')]
    assert all(abs(v[1])<1000. for v in vv)
    return z,ng,ni,cov,np.array(vv,dtype=float).reshape(-1,4)
class Likelihood:
    def __init__(self,which='main',model=0):
        self.which=which;self.model=model
        self.rvs=which=='rvs'
        self.planets=[j for j in [0,1] if model&(1<<j)]
        self.dim=11+3*self.rvs+7*len(self.planets)
        self.data,self.ng,self.ni,self.cov,self.rv=inputs(which)
        self.W=np.ascontiguousarray(np.linalg.inv(np.linalg.cholesky(self.cov)))
        assert all(m.flags.c_contiguous for m in (self.data,self.W,self.rv))
        self.ptr=engine.scr_data(self.ng,self.ni,len(self.rv),self.data.ctypes.data,self.W.ctypes.data,self.rv.ctypes.data)
        self.u=np.zeros(30);self.o=np.zeros(39);self.up=self.u.ctypes.data;self.op=self.o.ctypes.data
        self.u[14]=self.u[21]=1.
        self.u[29]=.25 if which=='high' else .10
        self.period={'short':(65.,80.),'oldpeak':(142.,158.),'long':(10.,1000.)}.get(which,(10.,300.))
        self.lb=math.log(self.period[1]/self.period[0])
        self.bound=[]
        for j in self.planets:
            a,b,k=minimum_and_maximum(j,self.u[29])
            self.bound.append((14+7*j,a,math.log(b/a)));self.u[28]+=k
    def __del__(self):
        if hasattr(self,'ptr') and engine:engine.scr_free(self.ptr)
    def vector(self,z):
        k=self.u
        k[0]=15.*math.exp(z[0]*math.log(220./15.))
        k[1]=.93*z[1];k[2]=z[2];k[3]=.1*math.exp(math.log(12.)*z[3])
        k[4]=.01*math.exp(math.log(1200. if self.which=='relax' else 150.)*z[4]);k[5]=.05*math.exp(math.log(320.)*z[5])
        k[6:11]=ndtri(z[6:11])
        if self.which=='sibling':k[4]=.2;k[5]=math.hypot(.2,2.5)
        l=11
        if self.rvs:
            k[11]=-60.+80.*z[11];k[12]=z[12];k[13]=.05*math.exp(math.log(200.)*z[13]);l=14
        for j,a,w in self.bound:
            k[j]=self.period[0]*math.exp(self.lb*z[l]);k[j+1]=.80*z[l+1];k[j+2]=z[l+2]
            k[j+3]=a*(k[j]/Y)**(2./3)*math.exp(w*z[l+3])
            k[j+4]=2*z[l+4]-1.;k[j+5]=T*z[l+5];k[j+6]=T*z[l+6];l+=7
        return k
    def __call__(self,z):
        self.vector(z)
        return engine.scr_eval(self.ptr,self.up,self.model,self.op)
    def get(self,z):
        self.o.fill(np.nan)
        y=self(z)
        return y,self.u.copy(),self.o.copy()
    def direct(self,p,model=None):
        self.u[:]=p
        self.o.fill(np.nan)
        return engine.scr_eval(self.ptr,self.up,self.model if model is None else model,self.op),self.o.copy()


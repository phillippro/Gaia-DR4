"""Shared parallax with a Keplerian on either or both wide components.
See ../al189/model.py for elimination of flat-prior nuisance coordinates.
Use one reduction per underlying observation, even if the archive has two.
"""
from pathlib import Path
import sys,os,math,csv,ctypes as ct
import numpy as np
from functools import lru_cache
W=Path(__file__).resolve().parent
sys.path.insert(0,str(W.parent/'al189'))
from model import col,read,save,projector,groups,logrange,YEAR,EPOCH,JD,TAU,KV,MJ,MAS,SLOTS,MODELS
systems=['k1','g1048','m1510']
choices=['full','gaia','noB','rvonly','strict','flux','scan','red','independent','peaks','linear',
         'primary','supplement','light','broad','young','annual','dropA','noinner','alt','tight','long','short','irfree','corr','pair','extra','hip']
# Period-extension controls use precisely the same data/model behavior as
# their unsuffixed counterparts, except for a wider period prior on B.
LONG={k+'8k':k for k in ('full','gaia','strict','scan','red','annual','flux','light','peaks','young','primary','arc','curve','slow','smooth')}
choices.extend(LONG)
names={'k1':'Königstuhl 1','g1048':'GJ 1048','m1510':'2M1510'}
A_id={'k1':'4992138830007506048','g1048':'5125414998097353600','m1510':'6212595980928732032'}
def source(n,side):
    a,=[r for r in read(W/n/'data/sources.csv') if (r['source_id']==A_id[n])==(side==0)]
    return a
def parallax(n):return float(source(n,0)['parallax'])
def star(n,side,tag):
    if n=='k1':return (.097,.109) if side==0 else ((.038,.055) if tag=='young' else (.075,.083))
    if n=='g1048':return (.72,.82) if side==0 else (50./MJ,82./MJ)
    return (.0660,.0666) if side==0 else (34./MJ,50./MJ)
def inner(t):
    # Published two-body solution. 2017.5 epoch residuals are in TCB days.
    # t0 converted with astropy at capture. Project out the uncertain line
    # of nodes with a weak, nearly edge-on photocentre prior.
    z=read(W/'m1510'/'data'/'time.csv')[0]
    dt=(t-float(z['peritcb']))/float(z['clock'])
    mean=TAU*(dt/20.907495%1.)
    E=mean.copy();e=.36035
    for j in range(14):E-=(E-e*np.sin(E)-mean)/(1-e*np.cos(E))
    w=np.deg2rad(284.33-343./3600.*dt/YEAR)
    a=(np.cos(E)-e);b=np.sqrt(1.-e*e)*np.sin(E)
    return a*np.cos(w)-b*np.sin(w),np.cos(np.deg2rad(88.5))*(a*np.sin(w)+b*np.cos(w))
def sky(n,tag,k):
    side='AB'[k]
    d=W/n/'data';r=[a for a in read(d/'al.csv') if a['body']==side and a['mode']==('strict' if tag=='strict' else 'standard')]
    if tag=='peaks' and (d/'peaks.csv').exists():
        r=sorted(r+[a for a in read(d/'peaks.csv') if a['body']==side],key=lambda r:float(r['day']))
    if tag=='flux':
        r=[a for a in r if float(a['g_flux'])>10*float(a['g_flux_error'])]
    src=source(n,k);pi=parallax(n)
    speed={'g1048':16.27,'k1':4.,'m1510':-12.}[n]
    t=col(r,'day')-EPOCH
    u,v,pf,c=map(lambda key:col(r,key),['u','v','pf','colour'])
    mu=u*float(src['pmra'])+v*float(src['pmdec'])
    y=col(r,'y')-pi*pf-mu*t/YEAR+mu*(t/YEAR)**2*speed/4.74047*pi/MAS
    sigma=col(r,'formal' if tag in ('linear','independent') else 'scaled')
    C=np.diag(sigma*sigma)
    X=np.column_stack([u,v,c,t*u/YEAR,t*v/YEAR])
    h=np.arctan2(u,v)
    if k==1:C+=np.outer(pf,pf)*(.012 if n=='k1' else .005)**2
    if tag not in ('linear','independent'):
        scale=(.30 if k else .20 if n=='m1510' else .024 if n=='g1048' else .060)
        if tag=='scan':scale*=5.
        for l in [3,5]:C+=scale**2*np.cos(l*(h[:,None]-h))
    if tag=='flux':
        f=col(r,'g_flux');f=f/np.median(f)-1.
        C+=np.outer(f,f)*np.cos(h[:,None]-h)*(25. if k else 5.)**2
    if n=='m1510' and not k and tag!='noinner':
        a,b=inner(t)
        Z=np.column_stack([u*a+v*b,v*a-u*b])
        C+=(.25 if tag=='extra' else .11)**2*(Z@Z.T)
    rr={'corr':.8,'independent':0.,'linear':0.}.get(tag,.35)
    grp=groups(t)
    G=rr*(grp[:,None]==grp)+(1-rr)*np.eye(len(t))
    if k and tag in ('arc','curve'):
        dt=t/YEAR
        G2=4.*dt*dt/2.
        C+=np.outer(G2,G2)*np.cos(h[:,None]-h)
        if tag=='curve':
            G3=4.*dt**3/6.
            C+=np.outer(G3,G3)*np.cos(h[:,None]-h)
    if k and tag in ('red','annual','slow','smooth'):
        dt=abs(t[:,None]-t)
        s=dt*np.sqrt(3.)/(650. if tag=='slow' else 180.)
        Z=np.cos(TAU*dt/YEAR) if tag=='annual' else np.exp(-.5*(dt/650.)**2) if tag=='smooth' else (1+s)*np.exp(-s)
        G=.20*G+.80*Z*np.cos(h[:,None]-h)
    jitter=(.01,15.) if k else (.001,.8)
    return dict(name='sky'+side,k=k,t=t,u=u,v=v,x=X,y=y,pf=pf,d=C,g=G,jitter=jitter)
def velocity(n,tag,want):
    r0=read(W/n/'data/vel.csv')
    if want=='B':
        no={'k1':'HIRES','g1048':'UVES','m1510':'UVES'}[n]
        cut=tag=='primary' or (n=='g1048' and tag!='supplement')
        r=[a for a in r0 if a['source']=='B' and (not cut or a['inst']!=no)]
        jt=(.015,4.)
    else:
        name=('har2' if tag=='alt' else 'har') if want=='Har' else 'Gaia'
        r=[a for a in r0 if a['source']=='A' and a['inst']==name]
        jt=(.0005,.25) if want=='Har' else (.003,3.)
    t=col(r,'t');y=col(r,'y');y-=np.median(y);u=t*0.
    X=np.ones((len(r),1))
    C=np.diag(col(r,'s')**2)
    for inst in {a['inst'] for a in r}:
        p=np.array([max(float(a['prior']),1.5 if a['inst']=='UVES' and n=='g1048' else 0.)*
            (a['inst']==inst) for a in r])
        C+=np.outer(p,p)*(3. if tag=='supplement' else 1.)**2
    if want=='B' and n=='k1':
        # 2010 used a different slit. Protect against tying its calibration to 2001.
        p=np.array([float(a['t'])>-3000. for a in r],float)
        C+=np.outer(p,p)*(.5 if tag!='supplement' else 1.)**2
    if want=='Har':C+=np.outer(t/YEAR,t/YEAR)*.0003**2
    return dict(name='RV'+want,k=3 if want=='B' else 2,t=t,u=u,v=u,x=X,y=y,pf=u,d=C,g=np.eye(len(y)),jitter=jt)
def IR(n,tag):
    assert n=='m1510'
    d=W/n/'data';r=read(d/'images_clock.csv')
    assert len(r)==7 and all(a['observable']=='relative position' for a in r)
    t=np.repeat(col(r,'tcb'),2);u=np.tile([1.,0.],len(r));v=1-u
    y=np.column_stack([col(r,'east_mas'),col(r,'north_mas')]).ravel()
    y=y+u*3300.+v*5900.
    X=np.column_stack([u,v,u*t/YEAR,v*t/YEAR])
    s=np.column_stack([col(r,'sigma_e_mas'),col(r,'sigma_n_mas')]).ravel()
    C=np.diag(s*s)
    for i,a in enumerate(r):
        C[2*i,2*i+1]=C[2*i+1,2*i]=float(a['cov_en_mas2'] or 0.)
    for inst in {a['instrument'] for a in r}:
        z=np.repeat([a['instrument']==inst for a in r],2)*5.
        for w in (u,v):C+=np.outer(w*z,w*z)
    if tag!='noinner':
        a,b=inner(t);Z=np.column_stack([u*a+v*b,v*a-u*b]);C+=.12**2*(Z@Z.T)
    return dict(name='IR',k=4,t=t,u=u,v=v,x=X,y=y,pf=t*0,d=C,g=np.zeros_like(C),jitter=None)
@lru_cache(None)
def inputs(n,tag):
    assert n in systems and tag in choices
    tag=LONG.get(tag,tag)
    b=[sky(n,tag,k) for k in [0,1]]
    if tag not in ('gaia','noB'):b.append(velocity(n,tag,'B'))
    if n=='g1048' and tag not in ('gaia','dropA'):
        b.extend([velocity(n,tag,'Har'),velocity(n,tag,'Gaia')])
    if n=='m1510' and tag not in ('gaia','irfree'):b.append(IR(n,tag))
    if tag=='hip':
        assert n=='g1048'
        from hip import hip
        b.append(hip(parallax(n)))
    buf=[]
    for a in b:
        Z,l,off=projector(a['x'],a['d'],a['g'])
        buf.extend([np.array([Z.shape[1],Z.shape[0],off,a['k']]),np.column_stack([a['t'],a['u'],a['v']]).ravel(),
            np.column_stack([Z@a['y'],Z@a['pf'],l]).ravel(),Z.ravel()])
    return b,np.ascontiguousarray(np.r_[parallax(n),len(b),np.concatenate(buf)])
def period(n,tag,k):
    if tag in LONG and k:return 10.,8000.
    p={'broad':(1.,3000.),'short':(10.,300.),'long':(300.,3000.),'tight':(300.,550.)}.get(tag,(10.,1000.))
    if n=='m1510' and not k:return (200.,max(1000.,p[1]))
    return p
p=ct.c_void_p
lib=None
if (W.parent/'lib/wide.so').exists():
    lib=ct.CDLL(str(W.parent/'lib/wide.so'));lib.joint_wide.argtypes=[p]*3;lib.joint_wide.restype=ct.c_double
class Model:
    def __init__(self,n,tag,j):
        self.n=n;self.tag=tag;self.j=j;self.dat,self.buf=inputs(n,tag)
        self.slots=SLOTS[j];self.faint=LONG.get(tag,tag)=='light' and j in (4,5)
        self.names=['J'+r['name'] for r in self.dat if r['jitter']]
        self.start=len(self.names)
        for k in self.slots:self.names.extend([p+'AB'[k] for p in ['P','e','phi','cosi','Omega','omega','M','q']])
        if self.faint:self.names+=['etaG','etaK']
        self.dim=len(self.names)
        self.v=np.zeros(24);self.out=np.zeros(17)
        self.a=self.buf.ctypes.data;self.b=self.v.ctypes.data;self.c=self.out.ctypes.data
        self.bounds=[star(n,k,LONG.get(tag,tag)) for k in range(2)]
    def transform(self,u):
        x=u.copy()
        for i,a in enumerate(self.dat[:self.start]):x[i]=logrange(u[i],*a['jitter'])
        i=self.start
        for k in self.slots:
            lo,hi=period(self.n,self.tag,k)
            x[i]=logrange(u[i],lo,hi)
            maxe=.75
            if self.n=='m1510' and not k:maxe=min(maxe,1.-4.*(20.907495/x[i])**(2./3.))
            x[i+1]=u[i+1]*maxe
            x[i+2]=TAU*u[i+2];x[i+3]=u[i+3]*2.-1.;x[i+4:i+6]=TAU*u[i+4:i+6]
            ma,mb=self.bounds[k];M=ma+(mb-ma)*u[i+6]
            if (k==1 and self.j in (4,5)) or (k==0 and self.j==6):
                q=logrange(u[i+7],.1,1.)
            elif self.j==7:q=logrange(u[i+7],1.,13.)/(M*MJ)
            elif k:q=logrange(u[i+7],.001,.10)
            else:q=logrange(u[i+7],.03,13.)/(M*MJ)
            x[i+6:i+8]=M,q;i+=8
        if self.faint:x[i+1]=2.+4.*u[i+1];x[i]=x[i+1]+6.*u[i]
        return x
    def pack(self,x):
        self.v[:self.start]=x[:self.start];i=self.start
        for k in self.slots:self.v[6+8*k:14+8*k]=x[i:i+8];i+=8
        if self.faint:self.v[22:]=x[i:]
        return self.v
    def __call__(self,x):
        self.pack(x)
        return lib.joint_wide(self.a,self.b,self.c)
    def result(self,x):return self(x),self.out.copy()

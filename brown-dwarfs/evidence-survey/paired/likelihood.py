"""Two resolved absolute astrometry streams. Short signals in A, B, or both.
Lengths in mas, Julian years, days, au, solar and Jupiter masses, km/s.
"""
from pathlib import Path
import math,csv,ctypes as ct
import numpy as np
from scipy.special import ndtri,logsumexp
P=Path(__file__).resolve().parent
D=P/'input'
J=1047.35;Y=365.25;T=math.tau;KV=149597870.7/86400.
JD=2455197.5+7.5*Y
def read(f):
    with open(f) as h:return list(csv.DictReader(h))
def write(f,items):
    with open(f,'w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for r in items for k in r)));w.writeheader();w.writerows(items)
def qrow(r,*keys):return [float(r[k]) for k in keys]
SYSTEMS={r['key']:r for r in read(P/'targets.csv')}
GA={r['source_id']:r for r in read(P/'data'/'gaia.csv')}
CLOSE={'scr83','sips','j1520','j1707','j0915'}
# Conditional mass scales for the wide group, not individual mass estimates.
# A in solar masses, B in Jupiter masses. Close pairs marginalize both.
SCALES={'l347':(.45,50.),'2m0219':(.11,13.9),'delorme':(.36,13.),
        'futau':(.05,15.71),'g196':(.45,25.),'g203':(.15,69.13),
        'g210':(.26,50.),'hd89744':(1.4,50.),'hd221356':(1.0,50.)}
WEAK={'g203','g210'}
def parse(which):
    x=which.split('-')
    return x[0],set(x[1:])
def imrows(key,tags):
    if 'gaia' in tags or 'noim' in tags:return []
    r=[x for x in read(D/'images.csv') if x['key']==key]
    if 'early' in tags and key=='j1520':
        return [x for x in r if x['cam']=='SpeX']
    if 'paper' in tags and key=='j1520':
        return [x for x in r if x['use']=='published' or x['cam']=='SpeX']
    if 'hst' in tags:return [x for x in r if x['use']=='core' and x['cam'] in ('WFC3','NICMOS','UVIS')]
    return [x for x in r if x['use']=='core']
def velocities(key,tags):
    vv=[];src=[]
    if 'gaia' not in tags and 'noRV' not in tags and (key not in WEAK or 'rvs' in tags):
        cat=GA[SYSTEMS[key]['a_id']]
        if (D/'stellar_rv.csv').is_file():
            rows=[r for r in read(D/'stellar_rv.csv') if r['key']==key]
        else:
            assert key in CLOSE
            rows=[]
        # Perspective acceleration (km/s/yr), common plane; independent zero points.
        acc=2.298e-8*(float(cat['pmra'])**2+float(cat['pmdec'])**2)/float(cat['parallax'])
        for r in rows:
            if r['rv_validity_flag']!='true' or r['rv_outlier']!='no' or r['rv_assumed_sb2']!='false':continue
            if r['single_method']!='1' and 'rvs' not in tags:continue
            t,y,s=qrow(r,'bjd_tcb','rv_kms','sigma_kms');t-=JD
            assert abs(t)<1320. and s>0. and abs(t+7.5*Y-float(r['obs_time_rv']))<1.e-6
            vv.append([t,y-t/Y*acc,s,0])
        if vv:src.append('Gaia')
    return np.array(vv,dtype=float).reshape(-1,4),src
def scans(key,tags):
    select='all' if key in ('scr83','delorme') else 'standard'
    for m in ('strict','agis','all','median'):
        if m in tags:select=m
    x=[r for r in read(D/(key+'.csv')) if r['mode']==select]
    floor=.20
    if 'loose' in tags:floor=.45
    if 'sharp' in tags:floor=.08
    grouped='ind' not in tags
    # Assemble matched rows consecutively, only in unresolved time windows.
    nn=[];ix=0
    while ix<len(x):
        r=x[ix];pair=False
        if ix+1<len(x) and grouped:
            a=x[ix+1]
            pair=a['body']!=r['body'] and abs(float(a['day'])-float(r['day']))*86400<35. and np.hypot(float(a['u'])-float(r['u']),float(a['v'])-float(r['v']))<.002
        nn.append((r,0))
        if pair:ix+=1;nn.append((x[ix],1))
        ix+=1
    rows=[];attrs=[]
    for r,pair in nn:
        sf=float(r['formal' if 'formal' in tags else 'scaled'])
        if select=='median':sf=max(sf,float(r['sigma']))
        s=np.hypot(sf,floor)
        if (int(r['multi']) or int(r['blended'])) and key!='scr83':
            s=np.hypot(s,2.)
        rows.append(qrow(r,'t','u','v','y')+[s]+qrow(r,'pf','colour')+[int(r['body']=='B'),1.,pair,0.])
        attrs.append(r)
    for l in 'AB':assert sum(r['body']==l for r in attrs)>=9,(key,l,select)
    return rows,attrs,(min(.2,floor)**2 if grouped else 0.)
def setup(which):
    key,tags=parse(which)
    close=key in CLOSE and 'arc' not in tags
    if close:ma,mb=.1,.05;K=11
    else:
        ma,b=SCALES.get(key,(.075,55.));mb=b/J
        if 'heavy' in tags:mb*=1.5
        if 'light' in tags:mb*=.5
        K=19 if ('jerk' in tags or (key in ['2m0219','delorme'] and 'quad' not in tags)) else 15
    rows,attrs,cm=scans(key,tags)
    ng=len(rows)
    im=imrows(key,tags)
    for r in im:
        t,s,p,sr,st=qrow(r,'t','sep','pa','sigma_r','sigma_t')
        p=np.deg2rad(p);c=np.cos(p);v=np.sin(p)
        if 'double' in tags:sr*=2;st*=2
        # The rotation is an area-preserving map into radial and transverse coordinates.
        rows.append([t,v,c,s,sr,0.,0.,1.,1.,0.,0.])
        rows.append([t,c,-v,0.,st,0.,0.,1.,1.,0.,0.])
    r=np.array(rows,dtype=float)
    g=GA[SYSTEMS[key]['a_id']]
    # Kinematic first-order perspective corrections. Set unknown radial motion to zero.
    rv=float(g['radial_velocity'] or (-70 if key=='j1520' else 0))
    if 'noper' in tags:rv=0.
    pi=float(g['parallax'])
    r[:,8]=1.-rv*r[:,0]/KV*(pi/1000.)/206264.806247
    sep=float(SYSTEMS[key]['sep'])*1000./pi
    coeff=T*T*pi/sep**2
    # These priors allow independent projected accelerations, including known
    # unresolved subsystems. Gaia astrometry alone need not fix the outer mass.
    wA=max(.025,coeff*mb);wB=max(.035,coeff*ma)
    if key=='delorme':wA=12.
    if key=='2m0219':wA=2.5
    if key=='futau':wA=.3
    if 'loose' in tags:wA*=3.;wB*=3.
    # Last four priors: absolute angular acceleration & jerk per coordinate.
    meta=np.array([.035,.30,ma,mb,cm,wA,wB,.40*wA,.40*wB,0.,0.,0.])
    v,labels=velocities(key,tags)
    assert np.isfinite(r).all() and np.isfinite(v).all()
    return K,r,ng,im,attrs,v,labels,meta
def lib(name='paired.so'):
    t=ct.CDLL(str(P.parent/'lib'/name));d=ct.c_void_p
    t.ps_create.argtypes=[ct.c_int]*5+[d]*3;t.ps_create.restype=d
    t.ps_free.argtypes=[d];t.ps_free.restype=None
    t.ps_eval.argtypes=[d,d,ct.c_int,d];t.ps_eval.restype=ct.c_double
    return t
class Likelihood:
    def __init__(self,which,model=0):
        self.which=which;self.model=model;key,tags=parse(which)
        self.key=key;self.tags=tags;self.planets=[j for j in (0,1) if model&(1<<j)]
        self.K,self.data,self.ng,self.im,self.attrs,self.rv,self.src,self.meta=setup(which)
        self.close=self.K==11;self.ni=2*len(self.im)
        self.law=int('t' in tags or 'robust' in tags)
        self.dim=2+4*self.close+len(self.src)+7*len(self.planets)+(self.K if self.law else 5*self.close)
        assert all(m.flags.c_contiguous for m in (self.data,self.rv,self.meta))
        self.engine=lib()
        self.ptr=self.engine.ps_create(self.ng,self.ni,len(self.rv),self.K,self.law,
            self.data.ctypes.data,self.rv.ctypes.data,self.meta.ctypes.data)
        self.u=np.zeros(60);self.o=np.zeros(62);self.up=self.u.ctypes.data;self.op=self.o.ctypes.data
        self.u[0]=self.u[14]=self.u[21]=1.;self.u[29]=.10
        self.period=(10.,300.)
        if 'short' in tags:self.period=(1.,100.)
        if 'long' in tags:self.period=(10.,1000.)
        if 'hdP' in tags:self.period=(250.,264.)
        self.prange=(12.,210.) if key=='scr83' else (24.,1600.)
        if 'outer' in tags:self.prange=(8.,3400.)
        self.qrange=(.22,1.4)
        self.bound=[]
        for j in self.planets:
            idx=14+7*j
            if self.close:
                # Superset in angular amplitude for the whole stated physical support.
                q0,q1=self.qrange
                lo=self.meta[0]*(q0/(1.+q0) if j else 1./(1.+q1))
                hi=self.meta[1]*(q1/(1.+q1) if j else 1./(1.+q0))
                a=.001*lo**(1./3);b=200.*self.u[29]*hi**(1./3)
                w=math.log(b/a);self.u[28]+=math.log(w/math.log(self.u[29]/.001))
            else:
                a=.001*self.meta[2+j]**(1./3);w=math.log(self.u[29]/.001)
            self.bound.append((idx,a,w))
        self.lb=math.log(self.period[1]/self.period[0])
    def __del__(self):
        if getattr(self,'ptr',None):self.engine.ps_free(self.ptr)
    def vector(self,z):
        p=self.u;l=0
        if self.close:
            p[0]=self.prange[0]*(self.prange[1]/self.prange[0])**z[0]
            p[1]=.85*z[1];p[2]=z[2]-.5;p[3]=self.qrange[0]*(self.qrange[1]/self.qrange[0])**z[3];l=4
        for j in (0,1):
            p[4+j]=.012*math.exp(math.log(50./.012)*z[l]);l+=1
        for j,h in enumerate(self.src):
            p[49+j]=.005*math.exp(math.log(10./.005)*z[l]);l+=1
        if self.law:
            p[30:30+self.K]=ndtri(z[l:l+self.K]);l+=self.K
        elif self.close:
            p[36:41]=ndtri(z[l:l+5]);l+=5
        for pos,a,w in self.bound:
            p[pos]=self.period[0]*math.exp(self.lb*z[l]);p[pos+1]=.8*z[l+1];p[pos+2]=z[l+2]
            p[pos+3]=a*(p[pos]/Y)**(2./3)*math.exp(z[l+3]*w)
            p[pos+4]=2*z[l+4]-1;p[pos+5]=T*z[l+5];p[pos+6]=T*z[l+6];l+=7
        assert l==len(z)
        return p
    def __call__(self,z):
        self.vector(z)
        return self.engine.ps_eval(self.ptr,self.up,self.model,self.op)
    def get(self,z):
        self.o.fill(np.nan);v=self(z)
        return v,self.u.copy(),self.o.copy()
    def direct(self,p,model=None):
        self.o.fill(np.nan);self.u[:]=p
        return self.engine.ps_eval(self.ptr,self.up,self.model if model is None else model,self.op),self.o.copy()

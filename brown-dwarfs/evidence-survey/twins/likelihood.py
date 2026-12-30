"""Joint absolute, relative, and differential velocities for two BD hosts.
The four models use a shared wide orbit and matched inner priors on either side.
"""
from pathlib import Path
import ctypes as ct,csv,math
import numpy as np
from scipy.special import ndtri,logsumexp
P=Path(__file__).resolve().parent
D=P/'input'
J=1047.35;Y=365.25;T=math.tau;KV=149597870.7/86400.
JD=2455197.5+7.5*Y
def read(f):return list(csv.DictReader(open(f)))
def write(f,items):
    with open(f,'w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for r in items for k in r)));w.writeheader();w.writerows(items)
def qrow(r,*keys):return [float(r[k]) for k in keys]
def mode(c):
    if c=='base' or c=='gaussian':return 0
    if c in ['solo','exsolo']:return 1
    if c in ['mix','exmix']:return 3
    return 2
def aux(c,g,x):
    if mode(c)==0:return np.zeros((g,2))
    # Proposal only. The final, normalized t or Gaussian mixture likelihood
    # retains every scan in the selected set. These inflations divide out.
    inflate={r['transit_id']:abs(float(r['delta'])) for r in read(P/'outliers.csv') if r['mode']=='standard'}
    ret=np.zeros((g,2))
    for k,r in enumerate(x):
        if mode(c)==2 and r['body']=='B':
            near=[j for j,u in enumerate(x) if u['body']=='A' and abs(float(u['t'])-float(r['t']))*86400<30
                and np.hypot(float(r['u'])-float(u['u']),float(r['v'])-float(u['v']))<.001]
            if near:
                j,=near;assert ret[j,1]==0
                ret[j,1]=k+1;ret[k,1]=j+1
        a=inflate.get(r['transit_id'],0.)
        ret[k,0]=(a if a>3. else 0.)*(.35 if c=='proposal' else 1.)
    return ret
both_filters={'colour':.50,'colweak':0.,'colstrong':.80,'colflc':.50}
def colour_systems(c):
    # The two filters have different photons at different times in the
    # same visit. Replacing a reduction here never appends it a second time.
    assert c in (*both_filters,'bluefull','bluestamps')
    ground,cal=systems('extended')
    ground=[r for r in ground if r[0] not in ('HST','FLC')]
    cal={k:v for k,v in cal.items() if k not in ('HST','FLC')}
    assert len(ground)==34
    images=[]
    for band,path in [('F606W','bluevis.csv'),('F814W','new.csv')]:
        if c not in both_filters and band=='F814W':continue
        rows=read(D/path)
        assert len(rows)==15
        for j,r in enumerate(rows):
            assert int(r['visit'])==j
            if j<12 and c not in ('bluestamps','colflc'):
                q=[v for v in read(D/'hst.csv') if v['band']==band and int(v['visit'])==j]
                assert len(q)==(1 if band=='F606W' else 2)
                u=np.array([qrow(v,'t','east_mas','north_mas','sigma_mas') for v in q])
                t,e,n=u[:,:3].mean(0);s=np.hypot(.2,np.sqrt(np.mean(u[:,3]**2)))
                method='published'
            else:
                t,e,n,s=qrow(r,'t','east','north','error')
                method='reduced'
            cam=band+'_'+method
            cal[cam]=(.0006,.0007,.25)
            images.append((cam,t,e,n,s,s))
    return images+ground,cal
def systems(c):
    if c in (*both_filters,'bluefull','bluestamps'):return colour_systems(c)
    # HST F814W has two images per visit. Combine once at full quoted RMS.
    cc='F606W' if c in ('blue','exblue') else 'F814W'
    z=[];cals={}
    if c!='gaia':
        f=[r for r in read(D/'hst.csv') if r['band']==cc]
        for v in sorted(set(int(r['visit']) for r in f)):
            t,x,y,e=np.array([qrow(r,'t','east_mas','north_mas','sigma_mas') for r in f if int(r['visit'])==v]).T
            if c=='replay':continue
            s=np.sqrt(np.mean(e**2)+.20**2)
            z.append(('HST',t.mean(),x.mean(),y.mean(),s,s))
        cals['HST']=(.0006,.0007,.25)
        if c in ['replay','extended','exsolo','exmix','double','exstrict','exwide','exnoRV','exmedian','exalias','exshort','exred','exall','exblue']:
            # exred uses one WFC3 calibration across the reduction boundary.
            camera='HST' if c=='exred' else 'FLC'
            for r in read(D/'new.csv'):
                if int(r['visit'])<12 and c!='replay':continue
                t,x,y,s=qrow(r,'t','east','north','error')
                z.append((camera,t,x,y,s,s))
            if camera=='FLC':cals['FLC']=(.0006,.0007,.25)
        if c not in ['hst','alt','onlyold']:
            for r in read(D/'ground.csv'):
                t,x,y,a,b=qrow(r,'mjd','east_mas','north_mas','sigma_east_mas','sigma_north_mas')
                cam=r['instrument'].split('/')[0]
                floor={'FORS2':.65,'GeMS':.36}.get(cam,0.)
                z.append((cam,t+2400000.5+.0008-JD,x,y,np.hypot(a,floor),np.hypot(b,floor)))
            cals.update(FORS2=(.001,.002,1.5),GeMS=(.0008,.0015,.8))
        if c=='noold':z=[r for r in z if r[0]=='HST' or r[0]=='FLC']
    return z,cals
def inputs(c):
    v=read(P/'gaia'/'visits.csv')
    tag=dict(all='all',median='median',strict='strict',exall='all',exstrict='strict',exmedian='median').get(c,'standard')
    x=[r for r in v if r['mode']==tag]
    obs=[]
    for r in x:
        b=float(r['body']=='B')
        s=float(r['sigma'])
        if tag!='median' and c not in ('nominal','exwide'):s=max(s,float(r['scaled']))
        if c in ['all','exall'] and int(r['blended'])+int(r['multi']):s=np.hypot(s,3.)
        obs.append(qrow(r,'t','u','v','y')+[s]+qrow(r,'pf','colour')+[b])
    g=len(obs)
    im,cal=systems(c);n=2*len(im)
    cov=np.diag([e**2 for r in im for e in r[4:6]])
    if c in both_filters:
        # Correlation within each visit, plus independent scale, orientation
        # and translation terms for each filter and reduction below.
        for i in range(15):
            q,p=im[i],im[i+15]
            assert q[0].startswith('F606W_') and p[0].startswith('F814W_') and abs(q[1]-p[1])<.10
            for j in range(2):
                k=i*2+j
                cov[k,k+30]=cov[k+30,k]=q[4+j]*p[4+j]*both_filters[c]
    for cam,(sig_sc,sig_rot,shift) in cal.items():
        X=np.zeros((n,4))
        for i,(a,t,e,v,*_) in enumerate(im):
            if a!=cam:continue
            X[2*i]=sig_sc*e,-sig_rot*v,shift,0
            X[2*i+1]=sig_sc*v,sig_rot*e,0,shift
        cov+=X@X.T
    if c=='double':cov*=4.
    if c=='quoted':cov=np.diag(np.diag(cov))
    for a,t,e,v,*_ in im:
        obs.append([t,1.,0.,e,0.,0.,0.,1.])
        obs.append([t,0.,1.,v,0.,0.,0.,1.])
    # First-order perspective. 22.2 km/s receding. A common tangent plane.
    z=np.array(obs)
    z=np.column_stack([z,1.-22.2*z[:,0]/KV*.501731/206264.806247])
    vv=[];obs_times=read(D/'times.csv')
    if c not in ['gaia','noRV','hst','exnoRV']:
        for i,r in enumerate(read(D/'nights.csv')):
            v,s=qrow(r,'graph_kms' if c=='graph' else 'dv_kms','working_kms')
            if c=='half':s*=.5
            t=[float(a['tcb_from_epoch']) for a in obs_times if a['night']==r['night']]
            assert len(t)>0 and abs(np.mean(t)-float(r['bjd_tdb'])+JD)<.001
            vv.append([i,np.mean(t),v,s,len(t),*t])
    mx=max([len(y) for y in vv]+[5]);r=np.zeros((len(vv),mx))
    for i,row in enumerate(vv):r[i,:len(row)]=row
    assert n==len(cov) and len(obs)==g+n and len(r) in (0,11)
    return z,g,n,cov,r,aux(c,g,x)
def engine_load():
    v=ct.c_void_p
    a=ct.CDLL(str(P.parent/'lib'/'twins.so'))
    a.lu_data.argtypes=[ct.c_int]*4+[v]*4;a.lu_data.restype=v
    a.lu_eval.argtypes=[v,v,ct.c_int,v];a.lu_eval.restype=ct.c_double
    a.lu_free.argtypes=[v];a.lu_free.restype=None
    return a
class Likelihood:
    def __init__(self,which='base',model=0):
        self.which=which;self.model=model
        self.rvs=False
        self.planets=[j for j in [0,1] if model&(1<<j)]
        self.law=mode(which)
        self.dim=11+6*bool(self.law)+7*len(self.planets)
        self.data,self.ng,self.ni,self.cov,self.rv,self.extra=inputs(which)
        self.W=np.ascontiguousarray(np.linalg.inv(np.linalg.cholesky(self.cov)))
        assert all(m.flags.c_contiguous for m in (self.data,self.W,self.rv))
        self.engine=engine_load()
        self.ptr=self.engine.lu_data(self.ng,self.ni,*self.rv.shape,self.data.ctypes.data,self.W.ctypes.data,self.rv.ctypes.data,self.extra.ctypes.data)
        self.u=np.zeros(36);self.u[11]=self.law;self.o=np.zeros(39);self.up=self.u.ctypes.data;self.op=self.o.ctypes.data
        self.u[14]=self.u[21]=1.
        self.u[29]=.10
        self.period={'long':(10.,1000.),'short':(1.,100.),'alias':(200.,230.),'exalias':(200.,230.),
                     'Apeak':(27.,30.),'Bpeak':(43.,49.),'exshort':(1.,100.)}.get(which,(10.,300.))
        self.lb=math.log(self.period[1]/self.period[0]);self.bound=[]
        for j in self.planets:
            # Guaranteed superset of the physical amplitude support.
            lo=.035/(1.+1.5) if j==0 else .035*.45/(1.+.45)
            hi=.10/(1.+.45) if j==0 else .10*1.5/(1.+1.5)
            a=475.*.001*lo**(1./3);b=525.*self.u[29]*hi**(1./3)
            w=math.log(b/a)
            self.bound.append((14+7*j,a,w));self.u[28]+=math.log(w/math.log(self.u[29]/.001))
    def __del__(self):
        if getattr(self,'ptr',None):self.engine.lu_free(self.ptr)
    def vector(self,z):
        k=self.u
        k[0]=15.*math.exp(z[0]*math.log(4.))
        k[1]=.8*z[1];k[2]=z[2]-.5;k[3]=.45*math.exp(math.log(1.5/.45)*z[3])
        k[4]=.03*math.exp(math.log(1000.)*z[4]);k[5]=.03*math.exp(math.log(1000.)*z[5])
        k[6:11]=ndtri(z[6:11])
        l=11
        if self.law:
            k[30:36]=ndtri(z[l:l+6]);l+=6
        for j,a,w in self.bound:
            k[j]=self.period[0]*math.exp(self.lb*z[l]);k[j+1]=.8*z[l+1];k[j+2]=z[l+2]
            k[j+3]=a*(k[j]/Y)**(2./3)*math.exp(w*z[l+3])
            k[j+4]=2*z[l+4]-1.;k[j+5]=T*z[l+5];k[j+6]=T*z[l+6];l+=7
        return k
    def __call__(self,z):
        self.vector(z)
        return self.engine.lu_eval(self.ptr,self.up,self.model,self.op)
    def get(self,z):
        self.o.fill(np.nan)
        y=self(z)
        return y,self.u.copy(),self.o.copy()
    def direct(self,p,model=None):
        self.u[:]=p;self.o.fill(np.nan)
        return self.engine.lu_eval(self.ptr,self.up,self.model if model is None else model,self.op),self.o.copy()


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
